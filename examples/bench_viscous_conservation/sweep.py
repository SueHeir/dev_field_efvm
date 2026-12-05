#!/usr/bin/env python3
"""`bench_viscous_conservation` sweep driver — build once per Mac, run the matrix
in parallel across both Macs, plot and tabulate from committed JSON.

Four explicit stages, run in this order. Each is a separate invocation on
purpose: nothing here can lose a finished case.

    sweep.py --plan      # print the case matrix and exit; no compute
    sweep.py --build     # cargo build --release, once per Mac host
    sweep.py --run       # launch every case concurrently, split across the Macs
    sweep.py --plot      # regenerate plots/ and the README tables from out/json/

Why it is shaped this way
-------------------------
1. **Build once per host.** `mac-run` keeps a persistent remote `target/` per
   worktree, so one `cargo build --release` per Mac makes every subsequent
   `cargo run --release` a no-op recompile.
2. **`--run` uses `mac-run --no-sync`.** mac-run uploads with
   `rsync -a --delete`; a second case starting while a first is still running
   would delete the first case's not-yet-pulled JSON. `--build` is the single
   upload point, so it must be re-run after *any* source edit even when nothing
   needs recompiling.
3. **One JSON per case, pulled the moment that case finishes.** A timeout, a
   killed sweep or a dead Mac cannot destroy work that already finished.
4. **A hard per-case wall clock, recorded.** The binary takes `--max-seconds`
   and stops itself, writing `stop_reason` into its JSON; a shell `timeout` at
   `cap + 120 s` is a backstop, and if *that* fires this driver writes a stub
   with `stop_reason = "killed_by_harness_timeout"`. A case cut short is
   reported `INCOMPLETE`, never PASS.
5. **Plots are a separate stage over committed JSON.** `--plot` touches no
   compute and no Mac.

The case matrix (see README §3 for why these and not others)
------------------------------------------------------------
(a) **mu sweep**, N = 64, 2000 steps, dt = 1.0e-5 s — the same dt for every mu,
    so "drift scales with step count, not with mu" is falsifiable. mu in
    {inviscid, 0, mu0/10, mu0, 10 mu0} x {box, shear}. The first two are the
    negative controls.
(b) **resolution ladder**, mu = mu0, 1000 steps, dt = 8.0e-7 s — the same dt and
    the same step count at every N, so every rung ends at the same physical
    time and h is the only thing that varies. N in {32, 64, 128, 256} x
    {box, shear}.
(c) **one non-gating diagnostic**: the shear layer with the solver's *default*
    Sutherland mu(T) instead of a constant mu. Variable mu breaks the
    telescoping of the discrete viscous momentum operator, so this is expected
    to lose momentum conservation; it is the configuration every entry-heating
    case would actually use. It is reported, not gated, because the
    pre-registered band was derived for constant mu.

dt choices and why they are stable
----------------------------------
rho0 = 1.225, p0 = 101325 => a0 = 340.3 m/s; U_ref = 34 m/s (M = 0.1).
mu0 = rho0 U L / 100 = 4.165e-1 Pa.s => nu0 = 0.34 m^2/s.
The two limits ADD -- that is what `cfd_solver::cfl_system` itself does:
  lambda = (|u| + a)(1/dx + 1/dy) + 2 nu (1/dx^2 + 1/dy^2),  need dt lambda <~ 0.3.
The first attempt used dt = 1.0e-5 for the mu sweep, which is inside each limit
taken SEPARATELY but gives dt lambda = 1.04 at 10 mu0 -- and the shear case duly
went non-physical and was recorded INCOMPLETE (never PASS) by the verdict logic.
dt was then reduced; no band was touched. The values now used:
  (a) mu sweep, N = 64,  h = 1.5625e-2, worst mu = 10 mu0 (nu = 3.4):
      lambda = 1.0362e5, dt = 2.5e-6  =>  dt lambda = 0.259.
      At mu0 (nu = 0.34): lambda = 5.3481e4  =>  dt lambda = 0.134.
  (b) ladder, N = 256, h = 3.906e-3, mu0: lambda = 2.8077e5, dt = 8.0e-7
      =>  dt lambda = 0.225. Coarser rungs are looser still (N = 32: 0.020).
Every case is well inside the combined limit, so no drift can be a stability
artefact.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

BIN = "bench_viscous_conservation"
CAP = 900  # hard per-case wall clock, seconds

# Reference viscosity, kept in sync with MU0 in main.rs: rho0 * U_ref * L / 100.
MU0 = 1.225 * 34.0 * 1.0 / 100.0

MU_SWEEP_N = 64
MU_SWEEP_STEPS = 2000
MU_SWEEP_DT = 2.5e-6

LADDER_NS = [32, 64, 128, 256]
LADDER_STEPS = 1000
LADDER_DT = 8.0e-7


def cases() -> list[dict]:
    out: list[dict] = []
    # (a) mu sweep at a single resolution, identical dt and step count.
    mus = [
        ("inviscid", "inviscid"),   # negative control A: viscous = false
        ("mu0e0", "0"),             # negative control B: viscous = true, mu = 0
        ("mulo", f"{MU0 / 10.0:.17e}"),
        ("mu0", f"{MU0:.17e}"),
        ("muhi", f"{MU0 * 10.0:.17e}"),
    ]
    for case in ("box", "shear"):
        for tag, mu in mus:
            out.append(
                dict(
                    id=f"{case}_musweep_{tag}",
                    group="musweep",
                    case=case,
                    gated=True,
                    args=["--case", case, "--n", str(MU_SWEEP_N), "--mu", mu,
                          "--dt", repr(MU_SWEEP_DT), "--steps", str(MU_SWEEP_STEPS),
                          "--sample-every", "20"],
                )
            )
    # (b) resolution ladder at mu0, identical dt and step count.
    for case in ("box", "shear"):
        for n in LADDER_NS:
            out.append(
                dict(
                    id=f"{case}_ladder_n{n}",
                    group="ladder",
                    case=case,
                    gated=True,
                    args=["--case", case, "--n", str(n), "--mu", f"{MU0:.17e}",
                          "--dt", repr(LADDER_DT), "--steps", str(LADDER_STEPS),
                          "--sample-every", "10"],
                )
            )
    # (c) non-gating diagnostic: variable (Sutherland) mu.
    out.append(
        dict(
            id="shear_sutherland",
            group="diagnostic",
            case="shear",
            gated=False,
            args=["--case", "shear", "--n", str(MU_SWEEP_N), "--mu", "sutherland",
                  "--dt", repr(MU_SWEEP_DT), "--steps", str(MU_SWEEP_STEPS),
                  "--sample-every", "20"],
        )
    )
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def stage_plan() -> int:
    cs = cases()
    gated = [c for c in cs if c["gated"]]
    print(f"{len(cs)} cases ({len(gated)} gated, {len(cs) - len(gated)} non-gating diagnostics)")
    print(f"mu0 = {MU0:.6e} Pa.s  (Re = rho U L / mu = 100)")
    print(f"{'id':26} {'group':12} {'gated':6} args")
    for c in cs:
        print(f"{c['id']:26} {c['group']:12} {str(c['gated']):6} {' '.join(c['args'])}")
    return 0


# ───────────────────────────── stage: --build ─────────────────────────────────

def stage_build(hosts: list[str]) -> int:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cmd = f"cargo build --release --bin {BIN}"
    rcs: dict[str, int] = {}

    def one(host: str) -> None:
        argv = [str(MAC_RUN), "--host", host, "--", cmd]
        print(f"[build] {host}: {cmd}", flush=True)
        log = LOG_DIR / f"build_{host}.log"
        with log.open("w") as fh:
            rcs[host] = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT, cwd=REPO)
        print(f"[build] {host}: rc={rcs[host]}  (log: {log})", flush=True)
        if rcs[host] != 0:
            for line in log.read_text(errors="replace").splitlines()[-30:]:
                print(f"    {line}")

    ts = [threading.Thread(target=one, args=(h,)) for h in hosts]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    bad = [h for h, rc in rcs.items() if rc != 0]
    if bad:
        print(f"[build] FAILED on: {', '.join(bad)}")
        return 1
    print("[build] all hosts OK")
    return 0


# ────────────────────────────── stage: --run ──────────────────────────────────

def run_one(c: dict, host: str) -> dict:
    """Run a single case as its own `mac-run` invocation. Kept for `--only`."""
    return run_batch([c], host)[0]


def stub_for(c: dict, host: str, rc: int, wall: float) -> None:
    """Record the *absence* of a result rather than leaving a silent hole."""
    jpath = REPO / f"examples/bench_viscous_conservation/out/json/{c['id']}.json"
    reason = ("killed_by_harness_timeout" if rc in (124, 137)
              else "mac_unavailable" if rc == 75
              else "ssh_failed" if rc == 255
              else f"no_json_rc_{rc}")
    jpath.parent.mkdir(parents=True, exist_ok=True)
    jpath.write_text(json.dumps(dict(
        label=c["id"], case=c["case"], group=c["group"], gated=c["gated"],
        verdict="NO_RESULT", stop_reason=reason, wall_seconds=round(wall, 1),
        max_seconds=CAP, host=host,
        note=f"no JSON produced; mac-run rc={rc}; see out/log/batch_{host}.macrun.log",
    ), indent=2) + "\n")


def run_batch(batch: list[dict], host: str) -> list[dict]:
    """Run every case in `batch` sequentially inside ONE `mac-run` invocation.

    One invocation per host rather than one per case, for two reasons:

    1. **Slot pressure.** Several fleet agents share the two Macs; `mac-run`
       allows 4 concurrent jobs per host and queues beyond that. 19 separate
       invocations would sit in that queue behind other agents' work for an
       unbounded time, while this benchmark's cases are seconds to a couple of
       minutes each. Two invocations take two slots and run the whole matrix.
    2. **Nothing finished is lost.** Each case writes its own JSON the moment it
       ends, and every one of this batch's JSON paths is listed as an explicit
       `--pull`. `mac-run` pulls after the run *even when the command failed*,
       so a batch killed partway still returns every case that had completed.
       Individual file pulls (not a directory pull) are deliberate: a directory
       pull from two hosts at once could delete the other host's results
       locally.
    """
    jrels = {c["id"]: f"examples/bench_viscous_conservation/out/json/{c['id']}.json"
             for c in batch}
    lrel = f"examples/bench_viscous_conservation/out/log/batch_{host}.log"
    for c in batch:
        jp = REPO / jrels[c["id"]]
        if jp.exists():
            jp.unlink()

    lines = ["mkdir -p examples/bench_viscous_conservation/out/json "
             "examples/bench_viscous_conservation/out/log",
             f'echo "batch host=$MAC_RUN_HOST '
             'target=$(uname -m)-$(uname -s | tr \"[:upper:]\" \"[:lower:]\")" '
             f'| tee {lrel}']
    for c in batch:
        inner = " ".join(
            ["cargo", "run", "--release", "--bin", BIN, "--"]
            + c["args"] + ["--label", c["id"], "--out", jrels[c["id"]],
                           "--max-seconds", str(CAP)]
        )
        lines.append(f'echo "=== case {c["id"]} ===" >> {lrel}')
        lines.append(f"timeout -k 10 {CAP + 120} {inner} >> {lrel} 2>&1; "
                     f'echo "[case {c["id"]}] rc=$?" | tee -a {lrel}')
    lines.append(f"tail -5 {lrel}")
    remote = " && ".join(lines[:1]) + " && " + " ; ".join(lines[1:])

    argv = [str(MAC_RUN), "--host", host, "--no-sync"]
    for c in batch:
        argv += ["--pull", jrels[c["id"]]]
    argv += ["--pull", lrel, "--", remote]

    t0 = time.time()
    print(f"[run ] batch -> {host}: {', '.join(c['id'] for c in batch)}", flush=True)
    driver_log = LOG_DIR / f"batch_{host}.macrun.log"
    with driver_log.open("w") as fh:
        rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT, cwd=REPO)
    wall = time.time() - t0
    print(f"[run ] batch on {host} finished rc={rc} in {wall:.0f}s", flush=True)

    out = []
    for c in batch:
        jp = REPO / jrels[c["id"]]
        ok = False
        if jp.exists():
            try:
                rec = json.loads(jp.read_text())
                rec["host"] = host
                rec["group"] = c["group"]
                rec["gated"] = c["gated"]
                jp.write_text(json.dumps(rec, indent=2) + "\n")
                print(f"[run ] {c['id']:26} {rec.get('verdict')}  "
                      f"stop_reason={rec.get('stop_reason')}  "
                      f"wall={rec.get('wall_seconds')}s", flush=True)
                ok = True
            except json.JSONDecodeError as e:
                print(f"[run ] {c['id']:26} JSON UNPARSEABLE: {e}", flush=True)
        if not ok:
            stub_for(c, host, rc, wall)
            print(f"[run ] {c['id']:26} NO_RESULT", flush=True)
        out.append(dict(id=c["id"], rc=rc, ok=ok))
    return out


def stage_run(hosts: list[str], only: list[str] | None) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cs = [c for c in cases() if not only or c["id"] in only]
    # Deal the cases round-robin across the hosts, biggest first, so the two
    # batches finish at about the same time.
    def nof(c: dict) -> int:
        return int(c["args"][c["args"].index("--n") + 1])
    cs.sort(key=lambda c: -nof(c))
    batches: dict[str, list[dict]] = {h: [] for h in hosts}
    for k, c in enumerate(cs):
        batches[hosts[k % len(hosts)]].append(c)

    results: list[dict] = []
    lock = threading.Lock()

    def worker(host: str) -> None:
        r = run_batch(batches[host], host)
        with lock:
            results.extend(r)

    ts = [threading.Thread(target=worker, args=(h,)) for h in hosts if batches[h]]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    bad = [r["id"] for r in results if not r["ok"]]
    print(f"\n[run ] {len(results) - len(bad)}/{len(results)} cases produced JSON")
    if bad:
        print(f"[run ] NO JSON for: {', '.join(bad)}")
        return 1
    return 0


# ───────────────────────────── stage: --plot ──────────────────────────────────

def load() -> dict[str, dict]:
    recs = {}
    for p in sorted(JSON_DIR.glob("*.json")):
        recs[p.stem] = json.loads(p.read_text())
    return recs


def fmt(v, prec=3):
    if v is None:
        return "—"
    if isinstance(v, str):
        return v
    return f"{v:+.{prec}e}"


def ratio_str(r: dict) -> str:
    """`-ΔE / ∫Φ dt`, or an em dash when there is no dissipation to compare to."""
    if not r.get("phi_integral"):
        return "—"
    v = r.get("minus_dE_over_phi_integral")
    return "—" if v is None else f"{v:.4f}"


def table_musweep(recs: dict[str, dict]) -> str:
    rows = []
    hdr = ("| case | transport | mu [Pa·s] | steps | band | Δmass/mass₀ | "
           "Δp_x/p_ref | ΔE/E₀ | ΔE per step | −ΔE/∫Φdt | verdict |")
    sep = "|---|---|---|---|---|---|---|---|---|---|---|"
    order = ["inviscid", "mu0e0", "mulo", "mu0", "muhi"]
    for case in ("box", "shear"):
        for tag in order:
            r = recs.get(f"{case}_musweep_{tag}")
            if not r:
                continue
            n = max(r.get("steps_done") or 1, 1)
            mu = r.get("mu")
            rows.append(
                f"| `{case}` | {r.get('transport')} | "
                f"{'—' if mu is None else f'{mu:.4e}'} | {r.get('steps_done')} | "
                f"{fmt(r.get('band'))} | {fmt(r.get('d_mass'))} | "
                f"{fmt(r.get('d_mom', [None])[0])} | {fmt(r.get('d_energy'))} | "
                f"{fmt((r.get('d_energy') or 0.0) / n)} | "
                f"{ratio_str(r)} | "
                f"**{r.get('verdict')}** |"
            )
    return "\n".join([hdr, sep] + rows)


def table_ladder(recs: dict[str, dict]) -> str:
    hdr = ("| case | N | cells | band | Δmass/mass₀ | Δp_x/p_ref | ΔE/E₀ | "
           "ΔE/E₀ ÷ band | −ΔE/∫Φdt | verdict |")
    sep = "|---|---|---|---|---|---|---|---|---|---|"
    rows = []
    for case in ("box", "shear"):
        for n in LADDER_NS:
            r = recs.get(f"{case}_ladder_n{n}")
            if not r:
                continue
            de = r.get("d_energy") or 0.0
            band = r.get("band") or float("nan")
            ratio = r.get("minus_dE_over_phi_integral")
            rows.append(
                f"| `{case}` | {n} | {r.get('n_cells')} | {fmt(band)} | "
                f"{fmt(r.get('d_mass'))} | {fmt(r.get('d_mom', [None])[0])} | "
                f"{fmt(de)} | {abs(de) / band:.3e} | "
                f"{'—' if ratio is None else f'{ratio:.4f}'} | **{r.get('verdict')}** |"
            )
    return "\n".join([hdr, sep] + rows)


def plots(recs: dict[str, dict]) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # pragma: no cover
        print(f"[plot] matplotlib unavailable ({e}); skipping figures")
        return
    PLOT_DIR.mkdir(parents=True, exist_ok=True)

    # Figure 1: drift vs step count, both cases, every mu. Log-log, with the band.
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
    keys = [("d_mass", "|Δmass| / mass₀"), ("d_mom_x", "|Δp_x| / p_ref"),
            ("d_energy", "|ΔE| / E₀")]
    tags = [("inviscid", "inviscid (control A)"), ("mu0e0", "μ=0 (control B)"),
            ("mulo", "μ₀/10"), ("mu0", "μ₀"), ("muhi", "10μ₀")]
    for row, case in enumerate(("box", "shear")):
        for col, (key, ylab) in enumerate(keys):
            ax = axes[row][col]
            for tag, lab in tags:
                r = recs.get(f"{case}_musweep_{tag}")
                if not r or "series" not in r:
                    continue
                xs = [s["step"] for s in r["series"] if s["step"] > 0]
                ys = [abs(s[key]) for s in r["series"] if s["step"] > 0]
                ax.loglog(xs, ys, marker="", lw=1.3, label=lab)
            # The pre-registered band, as a function of step count.
            r = recs.get(f"{case}_musweep_mu0")
            if r:
                k, eps, st = r.get("band_k", 20.0), 2.220446049250313e-16, r.get("stages", 3)
                nc = r.get("n_cells", MU_SWEEP_N ** 2)
                xs = [s["step"] for s in r["series"] if s["step"] > 0]
                ax.loglog(xs, [k * eps * st * x * nc ** 0.5 for x in xs],
                          "k--", lw=1.6, label="pre-registered band")
            ax.set_title(f"{case}: {ylab}")
            ax.grid(True, which="both", alpha=0.25)
            if row == 1:
                ax.set_xlabel("completed steps")
            if row == 0 and col == 2:
                ax.legend(fontsize=7, loc="upper left")
    fig.suptitle("bench_viscous_conservation — invariant drift vs step count "
                 f"(N={MU_SWEEP_N}, dt={MU_SWEEP_DT:g} s, fixed across μ)")
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "drift_vs_steps.png", dpi=130)
    plt.close(fig)

    # Figure 2: the two discriminators — drift vs mu, and drift vs resolution.
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axes[0]
    for case, mk in (("box", "o"), ("shear", "s")):
        pts = []
        for tag in ("mu0e0", "mulo", "mu0", "muhi"):
            r = recs.get(f"{case}_musweep_{tag}")
            if r and r.get("mu") is not None:
                pts.append((r["mu"], abs(r.get("d_energy") or 0.0),
                            abs(r.get("d_mass") or 0.0)))
        pts = [p for p in pts if p[0] > 0]
        if pts:
            ax.loglog([p[0] for p in pts], [p[1] for p in pts],
                      marker=mk, label=f"{case}: |ΔE|/E₀")
            ax.loglog([p[0] for p in pts], [p[2] for p in pts],
                      marker=mk, ls=":", label=f"{case}: |Δmass|/mass₀")
    r = recs.get("shear_musweep_mu0")
    if r:
        ax.axhline(r["band"], color="k", ls="--", lw=1.4, label="band")
        mus = [MU0 / 10, MU0, MU0 * 10]
        anchor = abs(recs["shear_musweep_mu0"].get("d_energy") or 1.0)
        ax.loglog(mus, [anchor * m / MU0 for m in mus], color="grey", lw=1.0,
                  alpha=0.7, label="slope 1 (∝ μ)")
    ax.set_xlabel("μ [Pa·s]")
    ax.set_ylabel("|relative drift| after 2000 steps")
    ax.set_title("discriminator 1: does the drift scale with μ?")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7)

    ax = axes[1]
    for case, mk in (("box", "o"), ("shear", "s")):
        ns, des, bands = [], [], []
        for n in LADDER_NS:
            r = recs.get(f"{case}_ladder_n{n}")
            if r and r.get("d_energy") is not None:
                ns.append(n)
                des.append(abs(r["d_energy"]))
                bands.append(r["band"])
        if ns:
            ax.loglog(ns, des, marker=mk, label=f"{case}: |ΔE|/E₀")
            ax.loglog(ns, bands, marker=mk, ls="--", alpha=0.6,
                      label=f"{case}: band")
    ax.set_xlabel("N (cells per side)")
    ax.set_ylabel("|ΔE| / E₀ after 1000 steps")
    ax.set_title("discriminator 2: does it shrink with h?")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "discriminators.png", dpi=130)
    plt.close(fig)
    print(f"[plot] wrote {PLOT_DIR}/drift_vs_steps.png and {PLOT_DIR}/discriminators.png")


def stage_plot() -> int:
    recs = load()
    if not recs:
        print("[plot] no JSON in out/json/; run --run first")
        return 1
    print("\n### Table 1 — μ sweep\n")
    print(table_musweep(recs))
    print("\n### Table 2 — resolution ladder\n")
    print(table_ladder(recs))
    d = recs.get("shear_sutherland")
    if d:
        print("\n### Diagnostic (NOT gated) — Sutherland μ(T)\n")
        print(f"shear, N={d.get('n')}, {d.get('steps_done')} steps: "
              f"Δmass/mass₀ = {fmt(d.get('d_mass'))}, "
              f"Δp_x/p_ref = {fmt(d.get('d_mom', [None])[0])}, "
              f"ΔE/E₀ = {fmt(d.get('d_energy'))}, band = {fmt(d.get('band'))}")
    print("\n### step-count exponents q (|drift| ∝ nᵠ)\n")
    for k in sorted(recs):
        q = recs[k].get("q_step") or {}
        print(f"  {k:26} mass {str(q.get('mass')):>10}  "
              f"mom_x {str(q.get('mom_x')):>10}  energy {str(q.get('energy')):>10}")
    plots(recs)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--hosts", default="mini-1,mini-2")
    ap.add_argument("--only", default="", help="comma-separated case ids")
    a = ap.parse_args()
    hosts = [h for h in a.hosts.split(",") if h]
    only = [s for s in a.only.split(",") if s]
    if a.plan:
        return stage_plan()
    if a.build:
        return stage_build(hosts)
    if a.run:
        return stage_run(hosts, only)
    if a.plot:
        return stage_plot()
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
