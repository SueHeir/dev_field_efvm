#!/usr/bin/env python3
"""`bench_ausm_entropy_fix` sweep driver — build once, run the matrix across both
Macs, plot from committed JSON.

Four explicit stages, in this order; each is a separate invocation so that a
finished case can never be lost by a later failure:

    sweep.py --plan      # print the case matrix and exit; no compute
    sweep.py --build     # cargo build --release, once per Mac host (also the
                         #   single point at which the worktree is uploaded)
    sweep.py --run       # launch every case, 2 slots x 2 Macs concurrently
    sweep.py --plot      # regenerate plots/ from out/json/ alone

Shape and discipline are inherited from `examples/bench_carbuncle/sweep.py`:
one JSON per case pulled the moment that case finishes, a hard per-case
`--max-seconds` recorded in the JSON, a shell `timeout` backstop that writes a
`NO_RESULT` stub rather than leaving a silent hole, and `mac-run --no-sync` on
every case because mac-run's upload is `rsync -a --delete` and would otherwise
delete a concurrent case's not-yet-pulled JSON.

Case matrix
-----------
(1) `--case stationary`: the stationary normal shock of Liou 2006 Fig. 4, three
    `a_1/2` variants x three resolutions. Gate: `err_max <= 1e-10`.
(2) `--case inverse`: Liou's inverse-shock (expansion-shock) problem, Figs. 5
    and 6, three variants x three resolutions. Gate: `jump_max <= 0.25` and
    `l1_rho <= 0.05`.
(3) Quirk's odd-even duct, 800 x 20 at CFL 0.5 over 2000 steps -- the SAME
    resolution and CFL as the committed `bench_ausm_plus_up` arm -- three
    variants, plus `quirk_carbuncle_binary_ausm`, which runs
    `bench_carbuncle_quirk --flux ausm` (the UNMODIFIED committed binary,
    `bench_carbuncle` is not edited) as the old-vs-new reference point and as
    the proof that adding the flag did not move the default path.
    Gate: `Dmax <= 1e-2`, bench_carbuncle's band, unchanged.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path
from queue import Queue

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host, not_rewritten, record_stamps  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
REL = "examples/bench_ausm_entropy_fix"
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

VARIANTS = ["mean", "eq28", "eq30"]
CAP_1D = 600
CAP_DUCT = 1500

BINS = [
    "bench_ausm_entropy_fix_shock1d",
    "bench_ausm_entropy_fix_quirk",
    "bench_carbuncle_quirk",
]


def cases() -> list[dict]:
    out: list[dict] = []
    # ── arm 1: stationary normal shock, exact capture ───────────────────────
    for ss in VARIANTS:
        for n in (40, 100, 200):
            out.append(dict(
                id=f"stationary_{ss}_n{n}", arm=1, bin=BINS[0], cap=CAP_1D,
                args=["--case", "stationary", "--sound-speed", ss,
                      "--n", str(n), "--mach1", "2.0", "--cfl", "0.5",
                      "--steps", "2000"],
                csv=True,
            ))
    # ── arm 2: Liou's inverse / expansion-shock problem ─────────────────────
    # N = 100 is Liou's own grid for Figs. 5 and 6.
    for ss in VARIANTS:
        for n in (100, 200, 400):
            out.append(dict(
                id=f"inverse_{ss}_n{n}", arm=2, bin=BINS[0], cap=CAP_1D,
                args=["--case", "inverse", "--sound-speed", ss,
                      "--n", str(n), "--mach1", "2.0", "--cfl", "0.5",
                      "--t-end", "0.4"],
                csv=True,
            ))
    # ── arm 3: Quirk duct replicate, same resolution and CFL as the
    #          committed bench_ausm_plus_up arm ─────────────────────────────
    for ss in VARIANTS:
        out.append(dict(
            id=f"quirk_{ss}", arm=3, bin=BINS[1], cap=CAP_DUCT,
            args=["--flux", "ausm", "--sound-speed", ss,
                  "--nx", "800", "--ny", "20", "--eps", "1e-6",
                  "--steps", "2000", "--cfl", "0.5"],
            csv=False,
        ))
    # The unmodified committed binary, for the old-vs-new comparison. Its
    # default a_1/2 is the arithmetic mean, so it must agree with
    # `quirk_mean` to all printed digits.
    out.append(dict(
        id="quirk_carbuncle_binary_ausm", arm=3, bin=BINS[2], cap=CAP_DUCT,
        args=["--flux", "ausm", "--nx", "800", "--ny", "20",
              "--eps", "1e-6", "--steps", "2000", "--cfl", "0.5"],
        csv=False,
    ))
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def stage_plan() -> int:
    cs = cases()
    print(f"{len(cs)} cases, all gated")
    print(f"{'id':32} {'arm':4} {'bin':34} {'cap[s]':7} args")
    for c in cs:
        print(f"{c['id']:32} {c['arm']:<4} {c['bin']:34} {c['cap']:<7} {' '.join(c['args'])}")
    return 0


# ───────────────────────────── stage: --build ─────────────────────────────────

def stage_build(hosts: list[str]) -> int:
    cmd = "cargo build --release " + " ".join(f"--example {b}" for b in BINS)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    rcs: dict[str, int] = {}

    def one(host: str) -> None:
        argv = [str(MAC_RUN), "--host", mac_host(host), "--", cmd]
        print(f"[build] {host}: {cmd}", flush=True)
        # Not `build_{host}.log`: git tracks those two, and what mac-run, ssh and
        # cargo print can hold addresses and home paths. This name is ignored.
        log = LOG_DIR / f"build_{host}.macrun.log"
        with log.open("w") as fh:
            rcs[host] = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
        print(f"[build] {host}: rc={rcs[host]}  (log: {log})", flush=True)
        if rcs[host] != 0:
            for line in log.read_text(errors="replace").splitlines()[-25:]:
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


def stage_build_local() -> int:
    """qsub fallback: one local release build (mac-fleet rule, exit 75)."""
    cmd = "cargo build --release " + " ".join(f"--example {b}" for b in BINS)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log = LOG_DIR / "build_local.log"
    print(f"[build] local: {cmd}", flush=True)
    with log.open("w") as fh:
        rc = subprocess.call(["bash", "-lc", cmd], cwd=REPO,
                             stdout=fh, stderr=subprocess.STDOUT)
    print(f"[build] local: rc={rc}  (log: {log})", flush=True)
    if rc != 0:
        for line in log.read_text(errors="replace").splitlines()[-25:]:
            print(f"    {line}")
    return rc


# ────────────────────────────── stage: --run ──────────────────────────────────

def paths(c: dict) -> tuple[str, str, str]:
    jrel = f"{REL}/out/json/{c['id']}.json"
    lrel = f"{REL}/out/log/{c['id']}.log"
    crel = f"{REL}/out/csv/{c['id']}.csv"
    return jrel, lrel, crel


def inner_cmd(c: dict) -> list[str]:
    jrel, _, crel = paths(c)
    argv = ["cargo", "run", "--release", "--example", c["bin"], "--"] + c["args"]
    argv += ["--json", jrel, "--max-seconds", str(c["cap"])]
    if c["csv"]:
        argv += ["--csv", crel]
    return argv


def remote_command(c: dict) -> str:
    jrel, lrel, _ = paths(c)
    inner = " ".join(inner_cmd(c))
    return (
        f"mkdir -p {REL}/out/json {REL}/out/log {REL}/out/csv && "
        f"timeout -k 10 {c['cap'] + 180} {inner} > {lrel} 2>&1; "
        f'rc=$?; echo "[case {c["id"]}] rc=$rc host=$MAC_RUN_HOST arch=$(uname -m)"; '
        f"tail -30 {lrel}; exit $rc"
    )


def stub(c: dict, rc: int, wall: float, host: str) -> None:
    jrel, _, _ = paths(c)
    reason = ("killed_by_harness_timeout" if rc in (124, 137)
              else "mac_unavailable" if rc == 75
              else "ssh_failed" if rc == 255
              else f"no_json_rc_{rc}")
    rec = dict(id=c["id"], arm=c["arm"], verdict="NO_RESULT",
               stop_reason=reason, wall_s=round(wall, 1), max_seconds=c["cap"],
               host=host, args=" ".join(c["args"]),
               note=f"no JSON produced; runner rc={rc}; see out/log/{c['id']}*.log")
    p = REPO / jrel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=2) + "\n")
    print(f"[run ] {c['id']:32} NO_RESULT  stop_reason={reason}  rc={rc}", flush=True)


def wall_of(rec: dict):
    """Wall-clock seconds out of a case record.

    The two drivers spell this key differently -- `shock_1d.rs` and `stub()`
    write `wall_s`, `quirk_duct_replicate.rs` writes `wall_seconds` -- so
    reading only one of them printed `wall=Nones` for the four duct cases.
    Cosmetic (no gated number reads it), but a progress line that says `None`
    about a case that did record its wall time is worth not shipping.
    """
    for k in ("wall_s", "wall_seconds"):
        if rec.get(k) is not None:
            return rec[k]
    return None


def report(c: dict, rc: int) -> bool:
    jrel, _, _ = paths(c)
    p = REPO / jrel
    if not p.exists():
        return False
    try:
        rec = json.loads(p.read_text())
    except json.JSONDecodeError as e:
        print(f"[run ] {c['id']:32} JSON UNPARSEABLE: {e}", flush=True)
        return False
    key = ("err_max" if c["arm"] == 1 else "jump_max" if c["arm"] == 2 else "dmax")
    print(f"[run ] {c['id']:32} {rec.get('verdict')}  {key}={rec.get(key)}  "
          f"stop={rec.get('stop_reason')}  wall={wall_of(rec)}s  "
          f"host={rec.get('host')}  rc={rc}", flush=True)
    return True


def run_one_mac(c: dict, host: str) -> int:
    jrel, lrel, crel = paths(c)
    jpath = REPO / jrel
    before = record_stamps([jpath])
    pulls = ["--pull", jrel, "--pull", lrel]
    if c["csv"]:
        pulls += ["--pull", crel]
    argv = ([str(MAC_RUN), "--host", mac_host(host), "--no-sync"] + pulls
            + ["--", remote_command(c)])
    t0 = time.time()
    print(f"[run ] {c['id']:32} -> {host}", flush=True)
    with (LOG_DIR / f"{c['id']}.macrun.log").open("w") as fh:
        rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
    if not_rewritten(before) and jpath.exists():
        return rc or 1
    if not report(c, rc):
        stub(c, rc, time.time() - t0, host)
    return rc


def run_one_local(c: dict) -> int:
    jrel, lrel, _ = paths(c)
    jpath, lpath = REPO / jrel, REPO / lrel
    jpath.parent.mkdir(parents=True, exist_ok=True)
    lpath.parent.mkdir(parents=True, exist_ok=True)
    (REPO / f"{REL}/out/csv").mkdir(parents=True, exist_ok=True)
    before = record_stamps([jpath])
    argv = ["timeout", "-k", "10", str(c["cap"] + 180)] + inner_cmd(c)
    env = dict(os.environ)
    env.pop("MAC_RUN_HOST", None)
    t0 = time.time()
    print(f"[run ] {c['id']:32} -> local (linux-x86_64)", flush=True)
    with lpath.open("w") as fh:
        rc = subprocess.call(argv, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT, env=env)
    if not_rewritten(before) and jpath.exists():
        return rc or 1
    if not report(c, rc):
        stub(c, rc, time.time() - t0, "local")
    return rc


def stage_run(hosts: list[str], slots: int, local: bool, only: str | None) -> int:
    cs = cases()
    if only:
        want = set(only.split(","))
        cs = [c for c in cs if c["id"] in want or str(c["arm"]) in want]
        if not cs:
            print(f"[run ] no case matches --only {only}")
            return 2
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    (HERE / "out" / "csv").mkdir(parents=True, exist_ok=True)

    # Longest cases first so the tail of the sweep is short ones.
    cs.sort(key=lambda c: -c["cap"])
    q: Queue = Queue()
    for c in cs:
        q.put(c)
    rcs: dict[str, int] = {}
    lock = threading.Lock()

    def worker(host: str | None) -> None:
        while True:
            try:
                c = q.get_nowait()
            except Exception:
                return
            rc = run_one_local(c) if host is None else run_one_mac(c, host)
            with lock:
                rcs[c["id"]] = rc
            q.task_done()

    if local:
        workers = [None] * max(1, slots)
    else:
        workers = [h for h in hosts for _ in range(slots)]
    ts = [threading.Thread(target=worker, args=(w,)) for w in workers]
    print(f"[run ] {len(cs)} cases over {len(workers)} workers "
          f"({'local' if local else ', '.join(hosts)})", flush=True)
    for t in ts:
        t.start()
    for t in ts:
        t.join()

    bad = {k: v for k, v in rcs.items() if v != 0}
    print(f"[run ] done: {len(rcs)} cases, {len(bad)} nonzero exit")
    for k, v in sorted(bad.items()):
        print(f"       {k}: rc={v}")
    # A nonzero rc is a harness problem; a FAIL verdict is a *result* and does
    # not make this stage fail.
    return 1 if bad else 0


# ───────────────────────────── stage: --plot ──────────────────────────────────

def load() -> list[dict]:
    recs = []
    for p in sorted(JSON_DIR.glob("*.json")):
        try:
            r = json.loads(p.read_text())
        except json.JSONDecodeError:
            continue
        r["_file"] = p.name
        recs.append(r)
    return recs


def stage_plot() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    recs = load()
    if not recs:
        print("[plot] no JSON in out/json; run --run first")
        return 2
    colour = {"mean": "#444444", "eq28": "#c1443c", "eq30": "#2b6cb0"}
    marker = {"mean": "o", "eq28": "s", "eq30": "^"}
    label = {"mean": "mean, Eq. (69)", "eq28": "Eq. (28)", "eq30": "Eq. (30)"}

    # ── 1: arm 1, err_max vs N ──────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    for ss in VARIANTS:
        pts = sorted((r["n"], r["err_max"]) for r in recs
                     if r.get("arm") == 1 and r.get("sound_speed") == ss
                     and "err_max" in r)
        if pts:
            ax.plot([p[0] for p in pts], [max(p[1], 1e-18) for p in pts],
                    marker=marker[ss], color=colour[ss], label=label[ss])
    ax.axhline(1e-10, ls="--", c="k", lw=1)
    ax.text(0.02, 0.06, "band 1e-10", transform=ax.transAxes, fontsize=8)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("cells N"); ax.set_ylabel(r"err$_{max}$ vs exact two-state profile")
    ax.set_title("Arm 1: stationary normal shock, 2000 steps\n(Liou 2006 §2.3.1, Fig. 4)")
    ax.legend(fontsize=8); ax.grid(alpha=.3, which="both")
    fig.tight_layout(); fig.savefig(PLOT_DIR / "arm1_stationary_err.png", dpi=140)
    plt.close(fig)

    # ── 2: arm 2, the expansion-shock indicator ─────────────────────────────
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for ss in VARIANTS:
        for ax, k, band in ((axs[0], "jump_max", 0.25), (axs[1], "l1_rho", 0.05)):
            pts = sorted((r["n"], r[k]) for r in recs
                         if r.get("arm") == 2 and r.get("sound_speed") == ss and k in r)
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts],
                        marker=marker[ss], color=colour[ss], label=label[ss])
    for ax, k, band, name in ((axs[0], "jump_max", 0.25, "max adjacent-cell $|\\Delta\\rho|/(\\rho_L-\\rho_R)$"),
                              (axs[1], "l1_rho", 0.05, "L1 density error vs exact Riemann")):
        ax.axhline(band, ls="--", c="k", lw=1)
        ax.text(0.03, 0.05, f"band {band}", transform=ax.transAxes, fontsize=8)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("cells N"); ax.set_ylabel(name)
        ax.legend(fontsize=8); ax.grid(alpha=.3, which="both")
    axs[0].set_title("Arm 2: is the expansion shock still there?")
    axs[1].set_title("Arm 2: accuracy against the exact solution")
    fig.suptitle("Liou's inverse-shock problem (Liou 2006 §2.3.2, Figs. 5 and 6)", fontsize=10)
    fig.tight_layout(); fig.savefig(PLOT_DIR / "arm2_inverse_shock.png", dpi=140)
    plt.close(fig)

    # ── 3: arm 2 density profiles at N = 100, Liou's own grid ───────────────
    csv_dir = HERE / "out" / "csv"
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    drew_exact = False
    for ss in VARIANTS:
        f = csv_dir / f"inverse_{ss}_n100.csv"
        if not f.exists():
            continue
        rows = [l.split(",") for l in f.read_text().splitlines()[1:] if l.strip()]
        x = [float(r[0]) for r in rows]
        rho = [float(r[1]) for r in rows]
        ex = [float(r[4]) for r in rows]
        if not drew_exact:
            ax.plot(x, ex, c="k", lw=1.4, label="exact Riemann solution")
            drew_exact = True
        ax.plot(x, rho, marker=marker[ss], ms=3, lw=0.9, color=colour[ss],
                label=f"AUSM$^+$-up, {label[ss]}")
    ax.set_xlabel("x"); ax.set_ylabel(r"$\rho$")
    ax.set_title("Arm 2: inverse-shock density, N = 100, CFL 0.5, t = 0.4\n"
                 "Eq. (28) preserves the entropy-violating jump; Eq. (30) does not")
    ax.legend(fontsize=8); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(PLOT_DIR / "arm2_density_profiles.png", dpi=140)
    plt.close(fig)

    # ── 4: arm 3, Quirk Dmax, old against new ───────────────────────────────
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ids, vals, cols = [], [], []
    for r in recs:
        if r.get("arm") == 3 or r.get("case") == "quirk_duct":
            if "dmax" not in r:
                continue
            ss = r.get("sound_speed", "mean (bench_carbuncle binary)")
            ids.append(r["_file"].replace(".json", "").replace("quirk_", ""))
            vals.append(r["dmax"])
            cols.append(colour.get(ss, "#888888"))
    if ids:
        order = sorted(range(len(ids)), key=lambda i: ids[i])
        ax.bar([ids[i] for i in order], [vals[i] for i in order],
               color=[cols[i] for i in order])
        ax.axhline(1e-2, ls="--", c="k", lw=1)
        ax.text(0.02, 0.9, "band 1e-2 (bench_carbuncle's, unchanged)",
                transform=ax.transAxes, fontsize=8)
        ax.set_yscale("log"); ax.set_ylabel(r"$D_{max}$")
        ax.set_title("Arm 3: Quirk odd-even duct, 800 x 20, CFL 0.5, 2000 steps")
        ax.tick_params(axis="x", labelrotation=20, labelsize=8)
        ax.grid(alpha=.3, axis="y", which="both")
    fig.tight_layout(); fig.savefig(PLOT_DIR / "arm3_quirk_dmax.png", dpi=140)
    plt.close(fig)

    # ── summary table to stdout ─────────────────────────────────────────────
    print(f"{'file':34} {'arm':4} {'a_1/2':6} {'metric':28} verdict")
    for r in sorted(recs, key=lambda r: (r.get("arm", 9), r["_file"])):
        arm = r.get("arm", "?")
        m = ("err_max=%.6e" % r["err_max"] if "err_max" in r and arm == 1
             else "jump=%.4e l1=%.4e" % (r["jump_max"], r["l1_rho"]) if arm == 2 and "jump_max" in r
             else "Dmax=%.6e" % r["dmax"] if "dmax" in r else "-")
        print(f"{r['_file']:34} {str(arm):4} {str(r.get('sound_speed','mean')):6} "
              f"{m:28} {r.get('verdict')}")
    n_fail = sum(1 for r in recs if r.get("verdict") not in ("PASS",))
    print(f"[plot] {len(recs)} records, {n_fail} not PASS; "
          f"figures in {PLOT_DIR.relative_to(REPO)}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--local", action="store_true",
                    help="run on linux-x86_64 instead of the Macs (mac-fleet fallback)")
    ap.add_argument("--hosts", default="macos-arm64-a,macos-arm64-b")
    ap.add_argument("--slots", type=int, default=2)
    ap.add_argument("--only", default=None,
                    help="comma-separated case ids, or an arm number")
    a = ap.parse_args()
    hosts = [h for h in a.hosts.split(",") if h]
    if a.plan:
        return stage_plan()
    if a.build:
        return stage_build_local() if a.local else stage_build(hosts)
    if a.run:
        return stage_run(hosts, a.slots, a.local, a.only)
    if a.plot:
        return stage_plot()
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
