#!/usr/bin/env python3
"""Run the low-Mach asymptotic sweep and regenerate its committed plot.

Scope: **case 1 only** — the Guillard & Viozat (RR-3160, 1997) low-Mach
pressure-scaling test on a fully periodic Taylor-Green vortex, five Mach
numbers at a fixed grid. Case 2 (the Gresho rotating-vortex four-level ladder,
`gresho.toml`) is declared in this directory but is **WITHHELD** — it is the
follow-on rung and belongs to a separate goal. See README.md. This script
refuses to gate or plot it, so there is no way for an un-run case to acquire a
verdict here.

The Rust binary gates whatever complete set it ran. This script re-evaluates
*every* declared band independently from the raw per-run JSONL records, so a
gate that is wrong in the binary and right here (or the reverse) shows up as a
disagreement rather than as a silent pass.

A record carrying `"truncated": true` hit the binary's `--max-secs` wall-clock
cap and so reached a different physical time from its neighbours. It is **not**
a measurement: it is excluded from every fit and reported as WITHHELD. The
asymptotic exponent is only meaningful across runs that share `t_final`.

Usage
-----
  sweep.py                 run every shard through `mac-run` (two Mac minis,
                           several shards at once), then merge, gate and plot
  sweep.py --local         same, but run the shards locally with cargo
  sweep.py --merge-only    skip running; gate and plot the committed records
  sweep.py --jobs N        max concurrent shards (default 4 = 2 per Mac)
  sweep.py --max-secs S    per-run wall-clock cap handed to the binary
"""

from __future__ import annotations

import argparse
import json
import math
import shlex
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover - the Macs and elizabeth-hpc are both >= 3.11
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "bench_low_mach"
RESULTS = CASE / "results"
PLOTS = CASE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

# Miczek, Roepke & Edelmann, A&A 576 A50 (2015), Table 1, 40x40 cells, one
# revolution, percentages of the initial kinetic energy. Kept here as the target
# the WITHHELD Gresho follow-on will be compared against; nothing in this script
# gates against it, because the Gresho case was not run.
MICZEK_TABLE1 = {
    "not preconditioned": {1e-1: 94.47, 1e-2: 74.52, 1e-3: 49.24},
    "preconditioned": {1e-1: 98.70, 1e-2: 98.72, 1e-3: 98.72},
}

# Guillard & Viozat, RR-3160 (1997), Fig. 2: printed pressure min/max on a fixed
# 3114-node mesh around a NACA0012 at three inflow Mach numbers. These are the
# report's own numbers; the normalised fluctuation and its fitted exponent are
# computed from them below, and are what the continuous theory (eq. 10-12) says
# should have been proportional to M^2.
GUILLARD_FIG2 = {1e-1: (71.0919, 73.5268), 1e-2: (7138.77, 7159.34), 1e-3: (714244.0, 714446.0)}


# ─── shards ──────────────────────────────────────────────────────────────────


def shards() -> list[tuple[str, str, list[str]]]:
    """(config stem, tag, extra argv) for every independently runnable piece.

    Case 1 only, one shard per declared `(group, M, N)`. The runs do not talk to
    each other, and their costs span ~10^4: with explicit stepping the step
    count goes as `N/M` and the work per step as `N^2`, so one run costs
    `~ t_final * N^3 / (L * M)`. Sharding at the finest grain therefore matters
    twice over — both Macs stay busy, and the single most expensive run
    (lowest M on the finest grid) gets a slot to itself instead of sitting
    behind four cheap runs in the same process.
    """
    acfg = load_config("asymptotic")
    domain = 2.0 * math.pi
    out: list[tuple[str, str, list[str], float]] = []
    for g in acfg["group"]:
        for m in g["machs"]:
            for n in g["resolutions"]:
                cost = acfg["run"]["t_final"] * n**3 / (domain * m)
                out.append(
                    (
                        "asymptotic",
                        f"{g['name']}-m{m:g}-n{n}",
                        ["--group", g["name"], "--mach", repr(float(m)), "--n", str(n)],
                        cost,
                    )
                )
    # Longest first, so the critical-path shard starts in the first wave.
    out.sort(key=lambda s: -s[3])
    return [(s, tag, e) for s, tag, e, _ in out]


def load_config(stem: str) -> dict:
    with (CASE / f"{stem}.toml").open("rb") as f:
        return tomllib.load(f)


# `mac-run` exit 75: no usable Mac — unreachable, unhealthy, or no free slot
# within --wait. Its own documentation says to run locally via qsub in that
# case, so a 75 is a scheduling answer, not a failure of this benchmark.
EX_NOMAC = 75


RECORD_MARKER = "RECORD_JSON "


def harvest_records(name: str, log: str) -> int:
    """Write the records the binary printed on stdout into `results/`.

    This, not `--pull`, is the reliable transport. Concurrent `mac-run` jobs
    launched from the same worktree share ONE remote directory, and every job
    rsyncs the worktree when it starts — which deletes a sibling job's output
    file before that sibling can pull it. Observed on 2026-12-05: a 746 s run
    completed on mini-2 and its record was wiped by a later shard's sync, so the
    sweep came back 4 records short with every shard reporting success. stdout
    is streamed back per job and cannot be clobbered.
    """
    found = []
    for line in log.splitlines():
        line = line.strip()
        # mac-run streams the remote stdout, which can carry ANSI colour codes.
        if RECORD_MARKER in line:
            payload = line[line.index(RECORD_MARKER) + len(RECORD_MARKER):].strip()
            try:
                json.loads(payload)
            except json.JSONDecodeError:
                continue
            found.append(payload)
    if not found:
        return 0
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{name}.jsonl").write_text("\n".join(found) + "\n")
    return len(found)


def shard_argv(stem: str, tag: str, extra: list[str], max_secs: float | None) -> list[str]:
    rel_cfg = f"examples/bench_low_mach/{stem}.toml"
    rel_out = f"examples/bench_low_mach/results/{stem}-{tag}.jsonl"
    cap = ["--max-secs", repr(float(max_secs))] if max_secs else []
    return [
        "cargo", "run", "--release", "-p", "dev_field_efvm",
        "--bin", "bench_low_mach", "--", rel_cfg, *extra, "--out", rel_out, *cap,
    ]


BUILD_ENV = Path.home() / "projects" / ".build-env"


def _run(cmd: list[str]) -> tuple[int, str]:
    proc = subprocess.run(
        cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT
    )
    return proc.returncode, proc.stdout


def _run_local(argv: list[str]) -> tuple[int, str]:
    """A local cargo run, through this box's build environment.

    elizabeth-hpc needs `~/projects/.build-env` on the environment for the
    workspace to configure: without it cargo tries to build `mpi-sys`, whose
    build script then fails for want of an MPI toolchain. The Macs carry their
    own `~/compute/env.sh`, which `mac-run` sources for us.
    """
    inner = " ".join(shlex.quote(a) for a in argv)
    if BUILD_ENV.exists():
        return _run(["bash", "-lc", f"source {shlex.quote(str(BUILD_ENV))} && {inner}"])
    return _run(argv)


def run_shard(
    stem: str,
    tag: str,
    extra: list[str],
    local: bool,
    max_secs: float | None,
    mac_wait: int,
    fallback_local: bool,
) -> tuple[str, int, str, str]:
    """Run one shard. Returns (name, exit code, log, where it actually ran)."""
    inner = shard_argv(stem, tag, extra, max_secs)
    name = f"{stem}-{tag}"
    if local:
        rc, log = _run_local(inner)
        harvest_records(name, log)
        return name, rc, log, "local"

    rel_out = f"examples/bench_low_mach/results/{stem}-{tag}.jsonl"
    rc, log = _run(
        [str(MAC_RUN), "--host", "auto", "--wait", str(mac_wait),
         "--pull", rel_out, "--", " ".join(inner)]
    )
    harvest_records(name, log)
    if rc == EX_NOMAC and fallback_local:
        # Documented contract, not a workaround: both Macs are reachable and
        # healthy but every slot is held by other work, so this shard runs here
        # instead. The host lands in the record either way, so the provenance of
        # every number stays visible.
        log += (
            f"\n[sweep] {name}: mac-run exited {EX_NOMAC} (no free slot within "
            f"{mac_wait}s); falling back to a local run, per mac-run's own contract\n"
        )
        rc, local_log = _run_local(inner)
        harvest_records(name, local_log)
        return name, rc, log + local_log, "local (mac-run 75)"
    return name, rc, log, "mac"


def run_all(
    local: bool,
    jobs: int,
    max_secs: float | None,
    mac_wait: int,
    fallback_local: bool,
    only_missing: bool,
) -> None:
    todo = shards()
    if not local and not MAC_RUN.exists():
        raise SystemExit(f"{MAC_RUN} not found; re-run with --local")
    RESULTS.mkdir(parents=True, exist_ok=True)
    if only_missing:
        # Resume: keep what is already on disk and run only the gaps. Useful
        # because the expensive shards are precisely the ones a wall-clock or
        # scheduling problem is most likely to cost you.
        before = len(todo)
        todo = [(s, tag, e) for s, tag, e in todo if not (RESULTS / f"{s}-{tag}.jsonl").exists()]
        print(f"--only-missing: {before - len(todo)} shard(s) already have records, skipping")
        if not todo:
            print("nothing to run")
            return
    else:
        for stale in RESULTS.glob("*.jsonl"):
            stale.unlink()
    print(f"launching {len(todo)} shards ({'local' if local else 'mac-run'}), {jobs} at a time")
    failures, where = [], {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [
            pool.submit(run_shard, s, t, e, local, max_secs, mac_wait, fallback_local)
            for s, t, e in todo
        ]
        for fut in futures:
            name, rc, out, ran_on = fut.result()
            where[name] = ran_on
            print(f"--- shard {name}: exit {rc} [{ran_on}]")
            print(out, end="" if out.endswith("\n") else "\n")
            if rc != 0:
                failures.append((name, rc, ran_on))
    n_mac = sum(1 for v in where.values() if v == "mac")
    print(f"\nshards: {n_mac} on a Mac, {len(where) - n_mac} local")
    if failures:
        # Do not stop: a shard can fail and still leave a usable record, and the
        # gate below decides on the records that exist. What must never happen
        # is a missing gated row passing unnoticed, and check_declared_product
        # refuses that.
        print(f"WARNING: {len(failures)} shard(s) exited non-zero: {failures}")


# ─── merge + independent gating ──────────────────────────────────────────────


def load_records() -> tuple[list[dict], list[dict]]:
    """(usable records, truncated records) for case 1, newest shard winning."""
    recs: list[dict] = []
    for path in sorted(RESULTS.glob("*.jsonl")):
        for line in path.read_text().splitlines():
            if line.strip():
                recs.append(json.loads(line))
    if not recs:
        raise SystemExit(f"no records in {RESULTS}; run without --merge-only first")
    # A shard re-run can leave duplicates; keep the last for each key.
    uniq: dict[tuple, dict] = {}
    for r in recs:
        uniq[(r["case"], r["group"], round(r["mach"], 12), r["n"])] = r
    mine = [r for r in uniq.values() if r["case"] == "asymptotic"]
    if not mine:
        raise SystemExit(
            f"{RESULTS} holds records, but none for case \"asymptotic\"; this script "
            "gates case 1 only (see the module docstring)"
        )
    # A truncated run reached a different physical time, so it cannot enter an
    # asymptotic fit. Split it off rather than silently averaging it in.
    good = [r for r in mine if not r.get("truncated", False)]
    bad = [r for r in mine if r.get("truncated", False)]
    return good, bad


def log_log_slope(xs: list[float], ys: list[float]) -> float:
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    m = len(lx)
    sx, sy = sum(lx), sum(ly)
    sxx = sum(x * x for x in lx)
    sxy = sum(x * y for x, y in zip(lx, ly))
    return (m * sxy - sx * sy) / (m * sxx - sx * sx)


def check_declared_product(
    cfg: dict, recs: list[dict], truncated: list[dict]
) -> list[tuple[str, float, int]]:
    """Require the *gated* group whole and untruncated; report the rest.

    The gate is evaluated on one group only (`[asymptotic].gated_group`). A
    missing or truncated row **there** means there is no measurement, and this
    refuses rather than fitting an exponent through four points when five were
    declared. The ungated robustness rows exist to show whether the exponent is
    a property of the scheme or of the gated grid; losing one of those to the
    wall-clock cap costs context, not the result, so it is returned as WITHHELD
    and reported, not treated as a failure of the gate.
    """
    gated_group = cfg["asymptotic"]["gated_group"]
    have = {(r["group"], round(r["mach"], 12), r["n"]) for r in recs}
    trunc_keys = {(r["group"], round(r["mach"], 12), r["n"]) for r in truncated}

    missing_gated, withheld = [], []
    for g in cfg["group"]:
        for m in g["machs"]:
            for n in g["resolutions"]:
                key = (g["name"], round(float(m), 12), int(n))
                if key in have:
                    continue
                (missing_gated if g["name"] == gated_group else withheld).append(key)

    if missing_gated:
        note = ""
        hit = [k for k in missing_gated if k in trunc_keys]
        if hit:
            note = (
                f"\n  {len(hit)} of them hit the --max-secs cap and are WITHHELD, not "
                f"measurements: {sorted(hit)}"
            )
        raise SystemExit(
            f"asymptotic: the gated group \"{gated_group}\" is missing "
            f"{len(missing_gated)} declared run(s): {sorted(missing_gated)}{note}\n"
            "  The A1/A2 exponents are fits across the whole declared Mach range; "
            "refusing rather than fitting a shorter range under the same band."
        )
    return sorted(withheld)


def gate_asymptotic(cfg: dict, recs: list[dict]) -> dict:
    g = cfg["asymptotic"]
    rows = sorted(
        (r for r in recs if r["group"] == g["gated_group"]), key=lambda r: r["mach"]
    )
    if len(rows) < 3:
        raise SystemExit(
            f"the gated group \"{g['gated_group']}\" has {len(rows)} usable row(s); "
            "fitting an exponent needs at least 3 Mach numbers at the same t_final"
        )
    t_finals = {round(r["t_final"], 12) for r in rows}
    if len(t_finals) != 1:
        raise SystemExit(
            f"the gated rows do not share t_final ({sorted(t_finals)}); an asymptotic "
            "exponent across different end times is not a measurement"
        )
    machs = [r["mach"] for r in rows]
    q = log_log_slope(machs, [r["dp_rel"] for r in rows])
    s = log_log_slope(machs, [r["vel_l2_err"] for r in rows])
    worst = max(r["vel_l2_err"] for r in rows)

    # REPORTED, NOT GATED. A1 fits the *total* fluctuation
    # (p_max - p_min)/p_bar. This initial condition is deliberately well
    # prepared, so at t = 0 that quantity is exactly gamma*M^2 — the physically
    # correct O(M^2) scaling is already present before a single step is taken,
    # and the vortex is steady, so it stays. Any spurious O(M) component the
    # scheme manufactures is therefore measured *on top of* an O(M^2) pedestal,
    # and A1 only sees it once it exceeds that pedestal. The excess
    #     (dp/p)(t_final) - (dp/p)(0)
    # removes the pedestal and is the sensitive form of the same measurement.
    # It is reported rather than gated because no band for it was declared
    # before the run, and declaring one now from these numbers is exactly the
    # band-fitting this benchmark refuses to do.
    excess = [r["dp_rel"] - r["dp_rel_initial"] for r in rows]
    q_excess = (
        log_log_slope(machs, excess) if all(e > 0.0 for e in excess) else float("nan")
    )

    # How much power does A1 actually have? Suppose the scheme manufactures a
    # spurious pressure mode of amplitude C*M, as RR-3160 eq. (24) describes.
    # Measured against a well-prepared pedestal of gamma*M^2, that shows up as a
    # RELATIVE deviation of C*M / (gamma*M^2) = C / (gamma*M). Attributing the
    # whole observed relative deviation to such a mode therefore bounds
    #     |C| <= |excess/pedestal| * gamma * M
    # at each Mach number, and the tightest bound comes from the smallest M.
    # The same algebra says a mode of coefficient C only overtakes the pedestal
    # below M ~ C/gamma, which is what tells a follow-on how much further down
    # in Mach it would have to go. This is a bound derived from this sweep's own
    # numbers, not a band: nothing is gated on it.
    gamma = float(cfg["case"]["gamma"])
    rel_dev = [abs(e) / r["dp_rel_initial"] for e, r in zip(excess, rows)]
    c_bounds = [rd * gamma * r["mach"] for rd, r in zip(rel_dev, rows)]
    c_bound = min(c_bounds)
    mach_needed = c_bound / gamma

    a1 = g["pressure_exponent_lo"] <= q <= g["pressure_exponent_hi"]
    a2 = s >= g["velocity_exponent_lo"]
    a3 = worst <= g["velocity_error_max"]
    return {
        "rows": rows,
        "q": q,
        "q_excess": q_excess,
        "excess": excess,
        "rel_dev": rel_dev,
        "c_bound": c_bound,
        "mach_needed": mach_needed,
        "gamma": gamma,
        "s": s,
        "worst_err": worst,
        "A1": a1,
        "A2": a2,
        "A3": a3,
        "godunov_confirmed": q <= g["pressure_exponent_godunov_max"],
        "inverse_mach_confirmed": s <= g["velocity_exponent_inverse_mach_max"],
        "pass": a1 and a2 and a3,
        "band": g,
    }


# ─── plots ───────────────────────────────────────────────────────────────────

OK, BAD = "#4477aa", "#cc6677"


def plot_asymptotic(res: dict, recs: list[dict]) -> None:
    band = res["band"]
    rows = res["rows"]
    gated_n = rows[0]["n"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=150)

    by_n: dict[int, list[dict]] = {}
    for r in recs:
        by_n.setdefault(r["n"], []).append(r)
    for n in sorted(by_n):
        rs = sorted(by_n[n], key=lambda r: r["mach"])
        ms = [r["mach"] for r in rs]
        style = "o-" if n == gated_n else "s--"
        lw = 2.0 if n == gated_n else 1.0
        label = f"N = {n}" + (" (gated)" if n == gated_n else "")
        ax.loglog(ms, [r["dp_rel"] for r in rs], style, lw=lw, label=label)
        bx.loglog(ms, [r["vel_l2_err"] for r in rs], style, lw=lw, label=label)

    ms = [r["mach"] for r in rows]
    dps = [r["dp_rel"] for r in rows]
    anchor = dps[-1] / ms[-1] ** 2
    ax.loglog(ms, [anchor * m**2 for m in ms], ":", color="#117733",
              label=r"$M^2$: continuous Euler (RR-3160 eq. 10-12)")
    anchor1 = dps[-1] / ms[-1]
    ax.loglog(ms, [anchor1 * m for m in ms], ":", color=BAD,
              label=r"$M^1$: Godunov scheme (RR-3160 Prop. 3.1, eq. 24)")
    ax.loglog(ms, [r["dp_rel_initial"] for r in rows], "^-", ms=4, color="#999933",
              label=r"initial condition ($\Delta p/p=\gamma M^2$, well prepared)")
    # The excess over the well-prepared pedestal: the sensitive form of the same
    # measurement. Reported, never gated -- see readme_block().
    exc = res.get("excess") or []
    if exc and all(e > 0.0 for e in exc):
        ax.loglog(ms, exc, "v-", ms=4, color="#44aa99",
                  label=f"excess over $\\gamma M^2$ (not gated, fitted "
                        f"{res['q_excess']:.2f})")
    gm = sorted(GUILLARD_FIG2)
    ax.loglog(
        gm,
        [(hi - lo) / lo for lo, hi in (GUILLARD_FIG2[m] for m in gm)],
        "x",
        ms=8,
        color="#882255",
        label="Guillard & Viozat Fig. 2 (NACA0012, fixed mesh)",
    )
    ax.set_xlabel("reference Mach number $M$")
    ax.set_ylabel(r"$(p_{\max}-p_{\min})\,/\,\bar p$ at $t_{\rm final}$")
    ax.set_title(f"Pressure-fluctuation scaling\nfitted $q$ = {res['q']:.3f} "
                 f"(band [{band['pressure_exponent_lo']}, {band['pressure_exponent_hi']}]): "
                 f"{'PASS' if res['A1'] else 'FAIL'}")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.5, loc="best")

    errs = [r["vel_l2_err"] for r in rows]
    bx.loglog(ms, [errs[0]] * len(ms), ":", color="#117733", label=r"$M^0$: bounded")
    bx.loglog(ms, [errs[-1] * ms[-1] / m for m in ms], ":", color=BAD,
              label=r"$M^{-1}$: inverse-Mach growth")
    bx.axhline(band["velocity_error_max"], color="#332288", ls="--", lw=1,
               label=f"A3 limit {band['velocity_error_max']}")
    bx.set_xlabel("reference Mach number $M$")
    bx.set_ylabel(r"relative $L_2$ velocity error vs. incompressible limit")
    bx.set_title(f"Velocity error\nfitted $s$ = {res['s']:.3f} "
                 f"(requires $s \\geq$ {band['velocity_exponent_lo']}): "
                 f"{'PASS' if res['A2'] else 'FAIL'}")
    bx.grid(True, which="both", alpha=0.25)
    bx.legend(fontsize=6.5, loc="best")

    fig.suptitle(
        "Case 1 - low-Mach asymptotic scaling, periodic Taylor-Green vortex "
        f"($t_{{\\rm final}}$ = {rows[0]['t_final']:g}, HLLC + MUSCL/MC + RK3)",
        fontsize=10,
    )
    fig.tight_layout()
    PLOTS.mkdir(exist_ok=True)
    fig.savefig(PLOTS / "asymptotic.png")
    plt.close(fig)


# ─── README block ────────────────────────────────────────────────────────────

BEGIN = "<!-- SWEEP:BEGIN - generated by sweep.py; edit the prose outside this block -->"
END = "<!-- SWEEP:END -->"


def verdict(ok: bool) -> str:
    return "**PASS**" if ok else "**FAIL**"


def readme_block(
    ares: dict, recs: list[dict], truncated: list[dict], withheld: list[tuple] | None = None
) -> str:
    hosts = sorted({f"{r['host']} ({r['arch']})" for r in recs})
    a, ab = ares, ares["band"]
    lines: list[str] = [BEGIN, ""]
    lines.append("## Measured result")
    lines.append("")
    lines.append(
        f"Run on: {', '.join(hosts)}. "
        f"{len(recs)} runs, {sum(r['steps'] for r in recs):,} RK3 steps total, "
        f"{sum(r['wall_s'] for r in recs) / 60:.1f} core-minutes. "
        "Every number below was produced by `sweep.py`, which re-evaluates each "
        "band from the raw JSONL records independently of the Rust binary's own gate."
    )
    lines.append("")
    lines.append(
        "**Scope: case 1 only.** Case 2 (the Gresho rotating-vortex ladder) is "
        "declared in `gresho.toml` and was **not run** — see "
        "[_Case 2 ... WITHHELD_](#case-2--the-gresho-rotating-vortex-at-low-mach-withheld)."
    )
    lines.append("")
    if truncated:
        keys = ", ".join(
            f"(M = {r['mach']:g}, N = {r['n']}, reached t = {r['t_reached']:.4g} "
            f"of {r['t_final']:g})"
            for r in sorted(truncated, key=lambda r: (r["n"], -r["mach"]))
        )
        lines.append(
            f"**WITHHELD:** {len(truncated)} run(s) hit the `--max-secs` wall-clock cap "
            f"and are excluded from every fit: {keys}. A truncated run reached a "
            "different physical time from its neighbours, so including it would fit an "
            "exponent across different problems."
        )
        lines.append("")

    lines.append("### Case 1 - low-Mach asymptotic scaling (Taylor-Green, periodic)")
    lines.append("")
    lines.append("![case 1](plots/asymptotic.png)")
    lines.append("")
    lines.append(
        f"Gated row: group `{ab['gated_group']}`, N = {a['rows'][0]['n']}, "
        f"t_final = {a['rows'][0]['t_final']:g}, identical at every Mach number."
    )
    lines.append("")
    lines.append(
        "| M | dp/p at t=0 | dp/p at t_final | L2 velocity error | Ekin(T)/Ekin(0) "
        "| RK3 steps | wall s | host |"
    )
    lines.append("|---|---|---|---|---|---|---|---|")
    for r in a["rows"]:
        lines.append(
            f"| {r['mach']:g} | {r['dp_rel_initial']:.4e} | {r['dp_rel']:.4e} | "
            f"{r['vel_l2_err']:.4e} | {r['ke_ratio']:.6f} | {r['steps']:,} | "
            f"{r['wall_s']:.1f} | {r['host']} ({r['arch']}) |"
        )
    lines.append("")
    archs = {r["arch"] for r in a["rows"]}
    if len(archs) > 1:
        lines.append(
            f"**The gated rows were not all produced on the same architecture** "
            f"({', '.join(sorted(archs))}). Shards are scheduled onto whichever Mac mini "
            "has a free slot and fall back to elizabeth-hpc when both are full, so a sweep "
            "run under contention can be mixed. The exponents here span decades while "
            "FMA-contraction and libm differences are last-bit, so this cannot move `q` or "
            "`s`; it is recorded because a per-host number should never be silently "
            "averaged across hosts."
        )
        lines.append("")
    lines.append(
        "Wall times are **not** comparable across hosts and were measured under "
        "contention from other fleet jobs; they are reported for cost, not performance."
    )
    lines.append("")
    lines.append(
        f"- **A1** pressure-fluctuation exponent `q` in `dp/p ~ M^q`: "
        f"measured **{a['q']:.4f}**, band "
        f"[{ab['pressure_exponent_lo']}, {ab['pressure_exponent_hi']}] -> {verdict(a['A1'])}"
    )
    if a["godunov_confirmed"]:
        lines.append(
            f"  - `q <= {ab['pressure_exponent_godunov_max']}`: this is the **O(M) pressure "
            "mode of Guillard & Viozat RR-3160 Proposition 3.1 / eq. (24)**, confirmed on "
            "this solver. It is a property of the collocated Godunov-type flux, not a "
            "tuning problem, and the band stays at the correct value `q = 2`."
        )
    lines.append(
        f"- **A2** velocity-error exponent `s` in `L2(u) ~ M^s`: measured **{a['s']:.4f}**, "
        f"requires `s >= {ab['velocity_exponent_lo']}` -> {verdict(a['A2'])}"
    )
    if a["inverse_mach_confirmed"]:
        lines.append(
            f"  - `s <= {ab['velocity_exponent_inverse_mach_max']}`: **inverse-Mach error "
            "growth confirmed** (`s = -1` is exactly `1/M`), as RR-3160 p. 12 predicts."
        )
    lines.append(
        f"- **A3** worst relative L2 velocity error {a['worst_err']:.4e}, "
        f"limit {ab['velocity_error_max']} -> {verdict(a['A3'])}"
    )
    lines.append("")
    lines.append(
        "#### What A1 is and is not sensitive to (reported, not gated)"
    )
    lines.append("")
    lines.append(
        "A1 fits the **total** fluctuation `(p_max - p_min)/p̄`. This initial condition is "
        "deliberately *well prepared*: at `t = 0` that quantity is exactly `γM²`, so the "
        "physically correct `O(M²)` scaling is already present before a single step is "
        "taken, and because the vortex is a steady solution it stays. A spurious `O(M)` "
        "component is therefore measured on top of an `O(M²)` pedestal, and A1 can only "
        "see it once it exceeds that pedestal. The table below removes the pedestal."
    )
    lines.append("")
    lines.append(
        "| M | dp/p at t=0 (= γM²) | dp/p at t_final | excess | excess / γM² | "
        "implied bound on C |"
    )
    lines.append("|---|---|---|---|---|---|")
    for r, e, cb in zip(a["rows"], a["excess"], 
                        [rd * a["gamma"] * rr["mach"] 
                         for rd, rr in zip(a["rel_dev"], a["rows"])]):
        lines.append(
            f"| {r['mach']:g} | {r['dp_rel_initial']:.4e} | {r['dp_rel']:.4e} | "
            f"{e:+.4e} | {e / r['dp_rel_initial']:+.4f} | {cb:.2e} |"
        )
    lines.append("")
    if a["q_excess"] == a["q_excess"]:  # not NaN
        lines.append(
            f"Fitted exponent of the **excess** alone: **{a['q_excess']:.4f}**. "
            "This is the sensitive form of the same measurement and has **no declared "
            "band** — it was not gated, because inventing a band for it from these very "
            "numbers is the band-fitting this benchmark exists to refuse."
        )
    else:
        lines.append(
            "**The excess is not even of one sign across the gated row**, so no exponent "
            "is fitted to it. That is itself the finding: the deviation from the "
            "well-prepared `γM²` pedestal is not a systematic `O(M)` mode here, it is at "
            "the level of this scheme's own truncation error on a smooth, well-resolved "
            "flow, and it changes sign."
        )
    lines.append("")
    lines.append(
        f"**How much power A1 has, from these numbers.** A spurious mode of amplitude "
        f"`C·M` (RR-3160 eq. 24) measured against a `γM²` pedestal appears as a relative "
        f"deviation `C/(γM)`. Attributing the *whole* observed deviation to such a mode "
        f"bounds `C` at each Mach number (last column); the tightest is "
        f"**|C| ≲ {a['c_bound']:.2e}**. The same algebra puts the cross-over, where such a "
        f"mode would finally overtake the pedestal, at `M ≈ C/γ ≈ "
        f"{a['mach_needed']:.1e}` — roughly "
        f"{a['rows'][0]['mach'] / a['mach_needed']:.0f}× below the lowest Mach number run "
        f"here, at ~{a['rows'][0]['mach'] / a['mach_needed']:.0f}× the cost per point, "
        f"since the step count goes as `1/M`. **So A1 passing is a real measurement with a "
        f"quantified reach, not a demonstration that this scheme is low-Mach consistent "
        f"in general.**"
    )
    lines.append("")
    lines.append(
        f"**Case 1 overall: {'PASS' if a['pass'] else 'FAIL'}** "
        + (
            ""
            if a["pass"]
            else "— recorded as a FAIL with the measured number. The band was not narrowed "
            "to the defect; the remedy is the preconditioned dissipation of RR-3160 §4, "
            "proposed as a follow-up."
        )
    )
    lines.append("")

    # The ungated robustness rows: is the exponent a property of the scheme or of N?
    if withheld:
        lines.append(
            f"**WITHHELD:** {len(withheld)} ungated robustness run(s) were not completed and "
            f"are absent from the table below: "
            + ", ".join(f"`{g}` M = {m:g}, N = {n}" for g, m, n in withheld)
            + ". These rows are context on whether the exponent depends on the grid; the "
            "gated row is complete and the A1/A2/A3 verdicts above do not rest on them."
        )
        lines.append("")

    others = sorted({r["n"] for r in recs} - {a["rows"][0]["n"]})
    if others:
        lines.append("#### Is the exponent a property of the scheme, or of N = 64? (not gated)")
        lines.append("")
        lines.append(
            "A fit over a shorter Mach range is not the same measurement as the gated one, "
            "so the range each row was fitted over is given explicitly."
        )
        lines.append("")
        lines.append(
            "| N | Mach numbers fitted | fitted q | fitted s | worst L2 velocity error |"
        )
        lines.append("|---|---|---|---|---|")
        gated_ms = sorted(r["mach"] for r in a["rows"])
        for n in sorted({r["n"] for r in recs}):
            rs = sorted((r for r in recs if r["n"] == n), key=lambda r: r["mach"])
            ms = [r["mach"] for r in rs]
            rng = ", ".join(f"{m:g}" for m in reversed(ms))
            same = " (same range)" if ms == gated_ms else " **(shorter range)**"
            tag = " (gated)" if n == a["rows"][0]["n"] else ""
            if len(rs) < 3:
                lines.append(
                    f"| {n}{tag} | {rng} | *only {len(rs)} usable point(s); not fitted* | | |"
                )
                continue
            qn = log_log_slope(ms, [r["dp_rel"] for r in rs])
            sn = log_log_slope(ms, [r["vel_l2_err"] for r in rs])
            wn = max(r["vel_l2_err"] for r in rs)
            lines.append(
                f"| {n}{tag} | {rng}{'' if n == a['rows'][0]['n'] else same} | "
                f"{qn:.4f} | {sn:.4f} | {wn:.4e} |"
            )
        lines.append("")

    lines.append(END)
    return "\n".join(lines)


def splice_readme(block: str) -> None:
    path = CASE / "README.md"
    text = path.read_text(encoding="utf-8")
    if BEGIN in text and END in text:
        pre = text.split(BEGIN)[0]
        post = text.split(END, 1)[1]
        path.write_text(pre + block + post, encoding="utf-8")
    else:
        path.write_text(text.rstrip() + "\n\n" + block + "\n", encoding="utf-8")


# ─── main ────────────────────────────────────────────────────────────────────


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--local", action="store_true", help="run shards locally instead of on the Macs")
    ap.add_argument("--merge-only", action="store_true", help="do not run; gate and plot only")
    ap.add_argument("--jobs", type=int, default=4, help="concurrent shards (default 4)")
    ap.add_argument(
        "--max-secs",
        type=float,
        default=None,
        help="hard per-run wall-clock cap handed to the binary; a run that hits it is "
        "recorded as truncated and excluded from every fit",
    )
    ap.add_argument(
        "--mac-wait",
        type=int,
        default=900,
        help="seconds a shard waits for a free Mac slot before falling back locally",
    )
    ap.add_argument(
        "--only-missing",
        action="store_true",
        help="keep the records already in results/ and run only the shards that have none",
    )
    ap.add_argument(
        "--no-fallback-local",
        action="store_true",
        help="fail a shard that cannot get a Mac slot instead of running it here",
    )
    args = ap.parse_args()

    if not args.merge_only:
        run_all(
            local=args.local,
            jobs=args.jobs,
            max_secs=args.max_secs,
            mac_wait=args.mac_wait,
            fallback_local=not args.no_fallback_local,
            only_missing=args.only_missing,
        )

    recs, truncated = load_records()
    acfg = load_config("asymptotic")
    withheld = check_declared_product(acfg, recs, truncated)

    ares = gate_asymptotic(acfg, recs)
    plot_asymptotic(ares, recs)
    splice_readme(readme_block(ares, recs, truncated, withheld))

    # Every gated number, printed AND written to results/gate.log beside the
    # band it was gated against. The log is a committed artefact for the same
    # reason the JSONL records are: examples/bench_low_mach/bench.toml reads
    # q, s and the worst L2 error out of it at index-generation time, so
    # examples/VALIDATION.md quotes this gate's own output rather than a number
    # retyped by hand. q and s are log-log fits ACROSS the five gated records,
    # so they exist in no single record's JSON -- the fit has to be written
    # down somewhere, and the honest place is the gate's own output.
    out: list[str] = []

    def emit(line: str = "") -> None:
        out.append(line)
        print(line)

    emit("\n=== independent re-evaluation of every declared band (case 1) ===")
    ab = ares["band"]
    emit(
        f"A1 pressure exponent q = {ares['q']:.4f}  band "
        f"[{ab['pressure_exponent_lo']}, {ab['pressure_exponent_hi']}] "
        f"-> {'PASS' if ares['A1'] else 'FAIL'}"
    )
    # The same A1 verdict as a one-sided deviation from the correct scaling.
    # Identical arithmetic -- |q - centre| <= half-width IS lo <= q <= hi -- and
    # it exists because the two-sided form cannot be re-derived downstream from
    # one captured number and one captured band. Both the centre and the
    # half-width come from the band declared in asymptotic.toml, so this line
    # cannot drift from the band above: centre is where the CORRECT exponent is
    # (q = 2, RR-3160 eq. 10-12), not where the measurement landed.
    q_centre = 0.5 * (ab["pressure_exponent_lo"] + ab["pressure_exponent_hi"])
    q_half = 0.5 * (ab["pressure_exponent_hi"] - ab["pressure_exponent_lo"])
    emit(
        f"A1 |q - {q_centre:g}| = {abs(ares['q'] - q_centre):.4f}  band {q_half:g} "
        f"(the same band, centred on the correct scaling q = {q_centre:g}) "
        f"-> {'PASS' if ares['A1'] else 'FAIL'}"
    )
    if ares["godunov_confirmed"]:
        emit(
            f"   >>> CONFIRMED Godunov O(M) pressure mode: q <= "
            f"{ab['pressure_exponent_godunov_max']} (RR-3160 Prop. 3.1 / eq. 24)"
        )
    emit(
        f"A2 velocity exponent s = {ares['s']:.4f}  requires s >= "
        f"{ab['velocity_exponent_lo']} -> {'PASS' if ares['A2'] else 'FAIL'}"
    )
    if ares["inverse_mach_confirmed"]:
        emit(
            f"   >>> CONFIRMED inverse-Mach error growth: s <= "
            f"{ab['velocity_exponent_inverse_mach_max']} (s = -1 is exactly 1/M)"
        )
    emit(
        f"A3 worst L2 error      = {ares['worst_err']:.4e} limit "
        f"{ab['velocity_error_max']} -> {'PASS' if ares['A3'] else 'FAIL'}"
    )
    emit(
        f"   reported, NOT gated: exponent of the excess over the well-prepared "
        f"gamma*M^2 pedestal = {ares['q_excess']:.4f} "
        f"(NaN = the excess changes sign, i.e. no systematic O(M) mode)"
    )
    emit(
        f"   reported, NOT gated: |C| <= {ares['c_bound']:.3e} for a spurious C*M mode; "
        f"it would overtake the gamma*M^2 pedestal only below M ~ {ares['mach_needed']:.2e}"
    )
    emit(
        f"   runs gated: {len(ares['rows'])} of {len(recs)} usable records; "
        f"{sum(r['steps'] for r in recs)} RK3 steps over the whole sweep"
    )
    if truncated:
        emit(f"WITHHELD: {len(truncated)} truncated run(s), excluded from every fit")
    if withheld:
        emit(
            f"WITHHELD: {len(withheld)} ungated robustness run(s) absent: {withheld}  "
            "(context, not the gate)"
        )
    emit("\nCase 2 (Gresho ladder): WITHHELD, not run here -- separate goal.")
    emit(f"\nOVERALL: {'PASS' if ares['pass'] else 'FAIL'}")
    # Written last so a crash in the gate above leaves no log claiming a verdict.
    # No wall clock, no host and no path goes in here: this file has to be
    # byte-reproducible by `--merge-only` from the committed records alone, or
    # `registry.py check` would go red on a re-gate that measured nothing new.
    (RESULTS / "gate.log").write_text("\n".join(out).strip() + "\n", encoding="utf-8")
    print(f"plot written to {PLOTS / 'asymptotic.png'}, README block spliced")
    # A truthfully recorded FAIL is a successful *measurement*; the exit code
    # still reports the gate, so CI and validation/run.sh see it.
    return 0 if ares["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
