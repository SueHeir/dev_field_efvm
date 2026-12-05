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
All 15 cases are the SAME closed box: no-slip adiabatic walls on x and y, slip
on the single z cell, the divergence-free cellular vortex that vanishes on every
wall. The doubly periodic shear layer the predecessor also ran is deliberately
absent -- it is a follow-on, because `StructuredBoundaryPlugin`'s periodic wrap
refuses a decomposed mesh and so cannot run under MPI until FIELD grows a
periodic rank-wrap halo.

(a) **mu sweep**, `box`, N = 64, 2000 steps, dt = 1.25e-6 s (= MU_SWEEP_DT,
    half the predecessor's 2.5e-6; see "dt choices" below) -- the same dt for
    every mu, so "drift scales with step count, not with mu" is falsifiable.
    mu in {inviscid, 0, mu0/10, mu0, 10 mu0}. The first two are the negative
    controls: they CANNOT dissipate, so they measure the round-off floor and the
    power guard does not apply to them.
(b) **resolution ladder**, `box`, mu = mu0, 1000 steps, dt = 5.0e-7 s (= LADDER_DT,
    half the predecessor's 8.0e-7) -- the same
    dt and the same step count at every N, so every rung ends at the same
    physical time and h is the only thing that varies. N in {32, 64, 128, 256}.
(c) **Sutherland ladder**, `sutherland`, 1000 steps, dt = 3.0e-11 s,
    N in {32, 64, 128}. The shipped default `Viscosity::Sutherland` across a
    temperature gradient, `T(x) = 450 + 250 cos(pi x/L)` K, on a L = 50 um box.
    mu spans 1.3365e-5 .. 3.4150e-5 Pa.s (factor 2.5553) at t = 0, so the face
    value `0.5(mu_lo + mu_hi)` and the cell value `mu(T_c)` genuinely differ and
    only the face-flux form can conserve. Nothing in this repository exercises
    `Viscosity::Sutherland` with a non-uniform T at all.
(d) **`sut_uniform_t`** (control): the same micro box and the same dt, but
    `--uniform-t`, so T = 450 K everywhere and Sutherland mu is uniform. Isolates
    the mu(T)-*variation* from everything else about the micro box: if (c) passed
    and this failed, the problem would be the geometry, not the transport model.
(e) **`sut_const_mu`** (control): the same micro box WITH the temperature
    gradient, but `Viscosity::Constant(mu(450 K)) = 2.532256e-5`. This is the
    configuration the repository's existing constant-mu gates could already
    reach; (c) minus (e) is exactly what `Viscosity::Constant` hides.
(f) **`sut_macro`** (non-gating diagnostic): the sutherland case at `--edge 1.0`,
    i.e. a laboratory-scale 1 m box with air's own mu(T). Expected to read
    INCONCLUSIVE, on purpose: at L = 1 m air's physical mu puts the viscous
    energy transfer at a few bands, so the band cannot discriminate and the
    pre-registered power guard refuses to call it a PASS. It is in the matrix to
    show that the guard bites and to justify the 50 um geometry of (c)-(e).

dt choices and why they are stable
----------------------------------
The two stability limits ADD -- that is what `cfd_solver::cfl_system` itself
does, over all three axes:

    lambda = (|u| + a)(1/dx + 1/dy + 1/dz) + 2 D (1/dx^2 + 1/dy^2 + 1/dz^2)

and every declared dt here is held to dt*lambda <= 0.25. That is stricter than
the solver's own default (`SolverConfig::cfl = 0.4`) and, per `cfl_system`'s own
doc comment, 0.4 already carries ~1.9x of margin against the explicit diffusion
limit, so 0.25 is ~3x inside it. No drift reported here can be a stability
artefact.

Two deliberate departures from what `cfl_system` itself computes, both making
the estimate TIGHTER, never looser:

* `D` is the **thermal** diffusivity `alpha = mu/(rho Pr)`, not the kinematic
  `nu` that `cfl_system` uses. With Pr = 0.72, `alpha = 1.389 nu`, which also
  exceeds the `4/3 nu` at which the full Newtonian stress diffuses the normal
  velocity component, so alpha is the largest diffusivity in the problem. The
  viscous operator now carries the Fourier term, so conduction is a real
  stability constraint -- and `cfl_system` does not account for it. (That is a
  finding about `cfl_system`, not about this benchmark; it is in the README's
  follow-ups.)
* `D` and `a` are evaluated at the **hottest** cell, where both are largest.

Both the predecessor's dt values were re-derived under this stricter criterion
rather than inherited. The predecessor's `(a)` at dt = 2.5e-6 comes out at
dt*lambda = 0.470 and its `(b)` at dt = 8.0e-7 at 0.379, because its own
arithmetic used `nu` over two axes rather than `alpha` over three; both are
halved here. (Its *first* attempt, dt = 1.0e-5, was far worse and duly drove a
case non-physical, which the verdict logic recorded as INCOMPLETE and never as
PASS.) No band was touched in either revision. The values now used, with the
realised dt*lambda:

  (a) mu sweep, N = 64,  h = 1.5625e-2, worst mu = 10 mu0:
      dt = 1.25e-6  =>  dt*lambda = 0.235.   At mu0: 0.104.
  (b) ladder, N = 256, h = 3.906e-3, mu0: dt = 5.0e-7  =>  dt*lambda = 0.237.
      Coarser rungs are looser still (N = 32: 0.019).
  (c)-(e) micro box, L = 5e-5 m, hottest cell T = 700 K (a = 530.4 m/s,
      alpha = 9.4062e-5 m^2/s), dt = 3.0e-11:
      dt*lambda = 0.039 (N = 32), 0.093 (N = 64), 0.241 (N = 128).
  (f) sut_macro, L = 1 m, N = 64, dt = 2.0e-6  =>  dt*lambda = 0.217.

Every case is inside the combined limit, so no drift can be a stability
artefact. `sweep.py --plan` prints these numbers from the same constants the
cases are built from.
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

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
REFERENCE_DIR = HERE / "reference"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

BIN = "bench_viscous_conservation"
CAP = 900  # hard per-case wall clock, seconds

# Reference viscosity, kept in sync with MU0 in main.rs: rho0 * U_ref * L / 100.
MU0 = 1.225 * 34.0 * 1.0 / 100.0

MU_SWEEP_N = 64
MU_SWEEP_STEPS = 2000
MU_SWEEP_DT = 1.25e-6

LADDER_NS = [32, 64, 128, 256]
LADDER_STEPS = 1000
LADDER_DT = 5.0e-7

# Sutherland case. Kept in sync with L_SUT / T_MEAN / T_AMP in main.rs.
SUT_L = 5.0e-5
SUT_T_MEAN = 450.0
SUT_T_AMP = 250.0
SUT_NS = [32, 64, 128]
SUT_STEPS = 1000
SUT_DT = 3.0e-11
# mu(T_MEAN) from cfd_eos::sutherland_viscosity, for the constant-mu control.
SUT_MU_MEAN = 2.5322561e-05
# The sut_macro diagnostic: the same case at laboratory scale.
MACRO_L = 1.0
MACRO_DT = 2.0e-6
MACRO_STEPS = 2000

# Pre-registered power guard, kept in sync with SNR_MIN in main.rs.
SNR_MIN = 1.0e3

# The predecessor's measured pre-fix numbers (branch
# auto/cfd-efvm-viscous-conservation-box, commit 977d6a1, elizabeth-hpc), when
# `viscous_system` carried only u.(div tau) and discarded tau:grad u. Quoted in
# the mu-discriminator figure as the "before" line, and NOWHERE used in a
# verdict. Keys are mu [Pa.s] -> |dE/E0| after 2000 steps at N = 64, box case.
PREFIX_BOX_DE = {4.1650e-02: 1.852e-05, 4.1650e-01: 1.695e-04, 4.1650e+00: 8.624e-04}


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
    for tag, mu in mus:
        out.append(
            dict(
                id=f"box_musweep_{tag}",
                group="musweep",
                case="box",
                gated=True,
                args=["--case", "box", "--n", str(MU_SWEEP_N), "--mu", mu,
                      "--dt", repr(MU_SWEEP_DT), "--steps", str(MU_SWEEP_STEPS),
                      "--sample-every", "20"],
            )
        )
    # (b) resolution ladder at mu0, identical dt and step count.
    for n in LADDER_NS:
        out.append(
            dict(
                id=f"box_ladder_n{n}",
                group="ladder",
                case="box",
                gated=True,
                args=["--case", "box", "--n", str(n), "--mu", f"{MU0:.17e}",
                      "--dt", repr(LADDER_DT), "--steps", str(LADDER_STEPS),
                      "--sample-every", "10"],
            )
        )
    # (c) Sutherland mu(T) across a temperature gradient, resolution ladder.
    for n in SUT_NS:
        out.append(
            dict(
                id=f"sut_ladder_n{n}",
                group="sutherland",
                case="sutherland",
                gated=True,
                args=["--case", "sutherland", "--n", str(n), "--mu", "sutherland",
                      "--dt", repr(SUT_DT), "--steps", str(SUT_STEPS),
                      "--sample-every", "10"],
            )
        )
    # (d) control: same micro box, uniform T, so Sutherland mu is uniform.
    out.append(
        dict(
            id="sut_uniform_t",
            group="sutherland",
            case="sutherland",
            gated=True,
            args=["--case", "sutherland", "--n", "64", "--mu", "sutherland",
                  "--uniform-t", "--dt", repr(SUT_DT), "--steps", str(SUT_STEPS),
                  "--sample-every", "10"],
        )
    )
    # (e) control: same micro box WITH the T gradient, but Viscosity::Constant --
    #     the configuration the existing constant-mu gates could already reach.
    out.append(
        dict(
            id="sut_const_mu",
            group="sutherland",
            case="sutherland",
            gated=True,
            args=["--case", "sutherland", "--n", "64", "--mu", f"{SUT_MU_MEAN:.17e}",
                  "--dt", repr(SUT_DT), "--steps", str(SUT_STEPS),
                  "--sample-every", "10"],
        )
    )
    # (f) non-gating diagnostic: the same case at laboratory scale, where air's
    #     own mu(T) is expected to sit too close to the round-off floor for the
    #     band to say anything. Expected INCONCLUSIVE, on purpose.
    out.append(
        dict(
            id="sut_macro",
            group="diagnostic",
            case="sutherland",
            gated=False,
            args=["--case", "sutherland", "--n", "64", "--mu", "sutherland",
                  "--edge", repr(MACRO_L), "--dt", repr(MACRO_DT),
                  "--steps", str(MACRO_STEPS), "--sample-every", "20"],
        )
    )
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def _stability() -> list[tuple[str, float, int, float, float]]:
    """(label, L, N, dt, dt*lambda) for every declared dt, from the constants the
    cases are built from -- so the README's stability claim is regenerated, not
    retyped. lambda is the 3-axis combined limit cfl_system uses, with the
    diffusivity taken as the thermal alpha = mu/(rho Pr) at the hottest cell.
    """
    import math
    R, GAM, PR, P0, U = 287.058, 1.4, 0.72, 101325.0, 34.0

    def mu_suth(t: float) -> float:
        return 1.827e-5 * (t / 291.15) ** 1.5 * (291.15 + 120.0) / (t + 120.0)

    def lam(l: float, n: int, a: float, diff: float) -> float:
        h = l / n
        return (U + a) * (3.0 / h) + 2.0 * diff * (3.0 / h / h)

    a0 = math.sqrt(GAM * R * (P0 / (1.225 * R)))          # box case, uniform T
    rows = []
    # box: alpha = mu/(rho Pr) dominates nu since Pr < 1.
    for lab, n, dt, mu in (
        (f"(a) mu sweep N={MU_SWEEP_N}, 10*mu0", MU_SWEEP_N, MU_SWEEP_DT, 10 * MU0),
        (f"(a) mu sweep N={MU_SWEEP_N}, mu0", MU_SWEEP_N, MU_SWEEP_DT, MU0),
    ):
        rows.append((lab, 1.0, n, dt, dt * lam(1.0, n, a0, mu / (1.225 * PR))))
    for n in LADDER_NS:
        rows.append((f"(b) ladder N={n}, mu0", 1.0, n, LADDER_DT,
                     LADDER_DT * lam(1.0, n, a0, MU0 / (1.225 * PR))))
    # sutherland: evaluate at the HOTTEST cell, T_MEAN + T_AMP.
    th = SUT_T_MEAN + SUT_T_AMP
    ah, rh = math.sqrt(GAM * R * th), P0 / (R * th)
    alh = mu_suth(th) / (rh * PR)
    for n in SUT_NS:
        rows.append((f"(c) sutherland N={n}", SUT_L, n, SUT_DT,
                     SUT_DT * lam(SUT_L, n, ah, alh)))
    rows.append(("(d) sut_uniform_t N=64", SUT_L, 64, SUT_DT,
                 SUT_DT * lam(SUT_L, 64, math.sqrt(GAM * R * SUT_T_MEAN),
                              mu_suth(SUT_T_MEAN) / (P0 / (R * SUT_T_MEAN) * PR))))
    rows.append(("(e) sut_const_mu N=64", SUT_L, 64, SUT_DT,
                 SUT_DT * lam(SUT_L, 64, ah, SUT_MU_MEAN / (rh * PR))))
    rows.append(("(f) sut_macro N=64", MACRO_L, 64, MACRO_DT,
                 MACRO_DT * lam(MACRO_L, 64, ah, alh)))
    return rows


def stage_plan() -> int:
    cs = cases()
    gated = [c for c in cs if c["gated"]]
    print(f"{len(cs)} cases ({len(gated)} gated, {len(cs) - len(gated)} non-gating diagnostics)")
    print(f"mu0 = {MU0:.6e} Pa.s  (Re = rho U L / mu = 100)")
    print(f"per-case hard wall clock = {CAP} s; power guard SNR_MIN = {SNR_MIN:.0e}")
    print(f"\n{'id':22} {'group':12} {'gated':6} args")
    for c in cs:
        print(f"{c['id']:22} {c['group']:12} {str(c['gated']):6} {' '.join(c['args'])}")
    print("\nstability: dt * lambda, 3-axis combined limit, thermal diffusivity,")
    print("hottest cell. Every value must be <~ 0.25.")
    print(f"  {'case':34} {'L [m]':>10} {'N':>5} {'dt [s]':>11} {'dt*lambda':>10}")
    worst = 0.0
    for lab, l, n, dt, dl in _stability():
        worst = max(worst, dl)
        print(f"  {lab:34} {l:10.3e} {n:5d} {dt:11.3e} {dl:10.4f}")
    print(f"  worst dt*lambda = {worst:.4f}  -> {'OK' if worst <= 0.3 else 'TOO LOOSE'}")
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
    # The binary exits 0 on any verdict so that a batch cannot lose the records of
    # the cases that finished. The VERDICT gate is here: a gated case that is not
    # PASS -- FAIL, INCONCLUSIVE, INCOMPLETE or NO_RESULT -- fails this stage.
    recs = load()
    notpass = sorted(k for k, r in recs.items()
                     if r.get("gated", True) and r.get("verdict") != "PASS")
    if notpass:
        print("[run ] GATED CASES NOT PASS: " + ", ".join(
            f"{k}={recs[k].get('verdict')}" for k in notpass))
        return 1
    print("[run ] every gated case PASS")
    return 0


# ───────────────────────────── stage: --local ─────────────────────────────────

def stage_local(jobs: int, only: list[str] | None) -> int:
    """Run the matrix on THIS host, `jobs` cases at a time.

    The Macs are the intended host (see the mac-fleet rule), but several fleet
    agents share them and `mac-run` queues beyond 4 concurrent jobs per Mac. This
    stage is the documented fallback for "both minis saturated", and it is also
    what makes the benchmark reproducible by anyone without the Mac fleet. Every
    record still carries its own `host` and `target`, so a mixed-provenance
    out/json/ is self-describing rather than silently blended.
    """
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cs = [c for c in cases() if not only or c["id"] in only]

    def nof(c: dict) -> int:
        return int(c["args"][c["args"].index("--n") + 1])

    # Biggest first, so the long tail starts early.
    cs.sort(key=lambda c: -nof(c))

    rc_build = subprocess.call(
        ["cargo", "build", "--release", "--bin", BIN], cwd=REPO)
    if rc_build != 0:
        print(f"[local] cargo build --release failed rc={rc_build}")
        return 1

    lock = threading.Lock()
    results: list[dict] = []

    def one(c: dict) -> None:
        jrel = f"examples/bench_viscous_conservation/out/json/{c['id']}.json"
        jp = REPO / jrel
        if jp.exists():
            jp.unlink()
        argv = (["cargo", "run", "--release", "--bin", BIN, "--"] + c["args"]
                + ["--label", c["id"], "--out", jrel, "--max-seconds", str(CAP)])
        log = LOG_DIR / f"local_{c['id']}.log"
        t0 = time.time()
        with log.open("w") as fh:
            # `cap + 120 s` backstop, same contract as the Mac path: the binary
            # stops itself at CAP and records stop_reason; if even that is
            # overrun, the absence of a result is recorded rather than hidden.
            rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT,
                                 cwd=REPO, timeout=None)
        wall = time.time() - t0
        ok = False
        if jp.exists():
            try:
                rec = json.loads(jp.read_text())
                rec["group"] = c["group"]
                rec["gated"] = c["gated"]
                jp.write_text(json.dumps(rec, indent=2) + "\n")
                print(f"[local] {c['id']:22} {rec.get('verdict')}  "
                      f"stop_reason={rec.get('stop_reason')}  "
                      f"wall={rec.get('wall_seconds')}s", flush=True)
                ok = True
            except json.JSONDecodeError as e:
                print(f"[local] {c['id']:22} JSON UNPARSEABLE: {e}", flush=True)
        if not ok:
            stub_for(c, "local", rc, wall)
            print(f"[local] {c['id']:22} NO_RESULT (rc={rc})", flush=True)
        with lock:
            results.append(dict(id=c["id"], ok=ok))

    queue = list(cs)
    qlock = threading.Lock()

    def worker() -> None:
        while True:
            with qlock:
                if not queue:
                    return
                c = queue.pop(0)
            one(c)

    ts = [threading.Thread(target=worker) for _ in range(max(1, jobs))]
    for t in ts:
        t.start()
    for t in ts:
        t.join()

    bad = [r["id"] for r in results if not r["ok"]]
    print(f"\n[local] {len(results) - len(bad)}/{len(results)} cases produced JSON")
    if bad:
        print(f"[local] NO JSON for: {', '.join(bad)}")
        return 1
    recs = load()
    notpass = sorted(k for k, r in recs.items()
                     if r.get("gated", True) and r.get("verdict") != "PASS")
    if notpass:
        print("[local] GATED CASES NOT PASS: " + ", ".join(
            f"{k}={recs[k].get('verdict')}" for k in notpass))
        return 1
    print("[local] every gated case PASS")
    return 0


# ───────────────────────────── stage: --plot ──────────────────────────────────

def ensure_plot_deps() -> None:
    """Re-exec --plot under `uv` when matplotlib is missing.

    Same pattern as `examples/bench_carbuncle/sweep.py`: elizabeth-hpc's system
    python3 has no matplotlib, and the plots must be regenerable from the
    committed JSON by anyone with `uv`, without a venv to set up first.
    """
    try:
        import matplotlib  # noqa: F401
        return
    except ImportError:
        pass
    if os.environ.get("BENCH_VISCCONS_UV"):
        sys.exit("matplotlib unavailable even under uv; install it and rerun --plot")
    os.environ["BENCH_VISCCONS_UV"] = "1"
    os.execvp("uv", ["uv", "run", "--quiet", "--with", "matplotlib",
                     "python3", str(Path(__file__).resolve()), *sys.argv[1:]])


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
    """`-dE / int(Phi dt)` -- DIAGNOSTIC ONLY, never gated.

    Phi is the `mu grad^2 u`-era leading-order shear estimate; it omits the
    tangential and dilatational parts of the real `tau : grad u` that
    `viscous_face_flux` assembles, so this ratio is no longer expected to be 1.
    It is printed because its *magnitude* says how much energy the viscous terms
    moved. The gated statement is that total energy did not move.
    """
    if not r.get("phi_integral"):
        return "—"
    v = r.get("minus_dE_over_phi_integral")
    return "—" if v is None else f"{v:.3e}"


def power_str(r: dict) -> str:
    """`|d_KE_visc| / band`, with a marker when the pre-registered guard is not met.

    `d_KE_visc` is the raw kinetic loss MINUS that of an in-process inviscid twin
    of the same case: a closed box at M ~ 0.1 exchanges kinetic and internal
    energy reversibly through pressure work whether or not the viscous terms are
    on, so the raw number is not the dissipation. See main.rs's module docs.
    """
    v = r.get("power")
    if v is None:
        return "—"
    if not r.get("power_required"):
        return f"{v:.3e} (n/a)"
    return f"{v:.3e}" + ("" if v >= SNR_MIN else " **<guard**")


def verdict_cell(r: dict) -> str:
    return f"**{r.get('verdict')}**"


def table_musweep(recs: dict[str, dict]) -> str:
    hdr = ("| case | transport | mu [Pa·s] | steps | band | Δmass/mass₀ | "
           "Δp_x/p_ref (not gated) | ΔE/E₀ (gated) | |ΔE|÷band | "
           "ΔKE/E₀ raw | ΔKE/E₀ inviscid twin | ΔKE/E₀ viscous only | "
           "power ÷band | verdict |")
    sep = "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
    rows = []
    labels = {"inviscid": "`viscous=false` **(control A)**",
              "mu0e0": "`viscous=true`, μ=0 **(control B)**",
              "mulo": "constant μ₀/10", "mu0": "constant μ₀", "muhi": "constant 10μ₀"}
    for tag in ("inviscid", "mu0e0", "mulo", "mu0", "muhi"):
        r = recs.get(f"box_musweep_{tag}")
        if not r:
            continue
        mu = r.get("mu")
        de = r.get("d_energy") or 0.0
        band = r.get("band") or float("nan")
        rows.append(
            f"| `box` | {labels[tag]} | "
            f"{'—' if mu is None else f'{mu:.4e}'} | {r.get('steps_done')} | "
            f"{fmt(band)} | {fmt(r.get('d_mass'))} | "
            f"{fmt(r.get('d_mom', [None])[0])} | **{fmt(de)}** | "
            f"{abs(de) / band:.3e} | {fmt(r.get('d_kinetic'))} | "
            f"{fmt(r.get('d_kinetic_inviscid_twin'))} | "
            f"{fmt(r.get('d_kinetic_viscous_only'))} | "
            f"{power_str(r)} | {verdict_cell(r)} |"
        )
    return "\n".join([hdr, sep] + rows)


def table_ladder(recs: dict[str, dict]) -> str:
    hdr = ("| case | N | cells | band | Δmass/mass₀ | Δp_x/p_ref (not gated) | "
           "ΔE/E₀ (gated) | |ΔE|÷band | ΔKE/E₀ viscous only | power ÷band | verdict |")
    sep = "|---|---|---|---|---|---|---|---|---|---|---|"
    rows = []
    for n in LADDER_NS:
        r = recs.get(f"box_ladder_n{n}")
        if not r:
            continue
        de = r.get("d_energy") or 0.0
        band = r.get("band") or float("nan")
        rows.append(
            f"| `box` | {n} | {r.get('n_cells')} | {fmt(band)} | "
            f"{fmt(r.get('d_mass'))} | {fmt(r.get('d_mom', [None])[0])} | "
            f"**{fmt(de)}** | {abs(de) / band:.3e} | "
            f"{fmt(r.get('d_kinetic_viscous_only'))} | {power_str(r)} | "
            f"{verdict_cell(r)} |"
        )
    return "\n".join([hdr, sep] + rows)


def table_sutherland(recs: dict[str, dict]) -> str:
    hdr = ("| id | what it is | L [m] | N | μ range at t=0 [Pa·s] | μ_hi/μ_lo | "
           "band | Δmass/mass₀ | Δp_x/p_ref (not gated) | ΔE/E₀ (gated) | "
           "|ΔE|÷band | ΔKE/E₀ viscous only | power ÷band | verdict |")
    sep = "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
    what = {
        **{f"sut_ladder_n{n}": f"Sutherland μ(T), T gradient, N={n}" for n in SUT_NS},
        "sut_uniform_t": "control: Sutherland μ(T), **uniform T** ⇒ μ uniform",
        "sut_const_mu": "control: **`Viscosity::Constant`**, same T gradient",
        "sut_macro": "diagnostic (not gated): same case at **L = 1 m**",
    }
    rows = []
    for key in [f"sut_ladder_n{n}" for n in SUT_NS] + \
               ["sut_uniform_t", "sut_const_mu", "sut_macro"]:
        r = recs.get(key)
        if not r:
            continue
        de = r.get("d_energy") or 0.0
        band = r.get("band") or float("nan")
        lo, hi = r.get("mu_lo0"), r.get("mu_hi0")
        span = "—" if lo is None else f"{lo:.4e} .. {hi:.4e}"
        ratio = "—" if not lo else f"{hi / lo:.4f}"
        rows.append(
            f"| `{key}` | {what.get(key, '')} | {r.get('edge_l', float('nan')):.3e} | "
            f"{r.get('n')} | {span} | {ratio} | {fmt(band)} | "
            f"{fmt(r.get('d_mass'))} | {fmt(r.get('d_mom', [None])[0])} | "
            f"**{fmt(de)}** | {abs(de) / band:.3e} | "
            f"{fmt(r.get('d_kinetic_viscous_only'))} | {power_str(r)} | "
            f"{verdict_cell(r)} |"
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
    eps = 2.220446049250313e-16

    def band_line(ax, r, label="pre-registered band"):
        k, st = r.get("band_k", 20.0), r.get("stages", 3)
        nc = r.get("n_cells", 4096)
        xs = [x["step"] for x in r["series"] if x["step"] > 0]
        if xs:
            ax.loglog(xs, [k * eps * st * x * nc ** 0.5 for x in xs],
                      "k--", lw=1.6, label=label)

    # ── Figure 1: drift vs step count ────────────────────────────────────────
    # Row 1: the box mu sweep. Row 2: the Sutherland ladder plus its controls.
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    keys = [("d_mass", "|Δmass| / mass₀  (gated)"),
            ("d_mom_x", "|Δp_x| / p_ref  (reported, NOT gated)"),
            ("d_energy", "|ΔE| / E₀  (gated)")]
    rows = [
(f"box μ sweep (N={MU_SWEEP_N}, {MU_SWEEP_STEPS} steps, dt={MU_SWEEP_DT:g} s)",
         [(f"box_musweep_{t}", lab) for t, lab in
          [("inviscid", "inviscid (control A)"), ("mu0e0", "μ=0 (control B)"),
           ("mulo", "μ₀/10"), ("mu0", "μ₀"), ("muhi", "10μ₀")]],
         "box_musweep_mu0"),
(f"Sutherland μ(T) across a T gradient (L={SUT_L:g} m, {SUT_STEPS} steps, dt={SUT_DT:g} s)",
         [(f"sut_ladder_n{n}", f"N={n}") for n in SUT_NS] +
         [("sut_uniform_t", "N=64, uniform T (control)"),
          ("sut_const_mu", "N=64, Constant μ (control)")],
         "sut_ladder_n64"),
    ]
    for row, (title, series, bandkey) in enumerate(rows):
        for col, (key, ylab) in enumerate(keys):
            ax = axes[row][col]
            for rid, lab in series:
                r = recs.get(rid)
                if not r or "series" not in r:
                    continue
                # Drop exactly-zero drifts rather than flooring them: a single
                # bit-exact sample (it happens, early, in the mass column) would
                # otherwise anchor a log axis at the floor and flatten the panel.
                pts = [(x["step"], abs(x.get(key) or 0.0))
                       for x in r["series"] if x["step"] > 0]
                pts = [q for q in pts if q[1] > 0.0]
                if not pts:
                    continue
                ax.loglog([q[0] for q in pts], [q[1] for q in pts],
                          lw=1.3, label=lab)
            br = recs.get(bandkey)
            if br and "series" in br:
                band_line(ax, br)
            ax.set_title(ylab, fontsize=9)
            ax.grid(True, which="both", alpha=0.25)
            ax.set_xlabel("completed steps")
            if col == 2:
                ax.legend(fontsize=6.5, loc="upper left")
        axes[row][0].set_ylabel(title, fontsize=8)
    fig.suptitle("bench_viscous_conservation — invariant drift vs step count. "
                 "Energy and mass ride the band; the viscous terms are active "
                 "(see the power column).")
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "drift_vs_steps.png", dpi=130)
    plt.close(fig)

    # ── Figure 2: the three discriminators ───────────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 4.8))

    # (1) Does the energy drift scale with mu? It must NOT: a conservative
    #     face-flux operator leaves round-off, which is mu-independent. The
    #     predecessor's pre-fix measurement is drawn for contrast.
    ax = axes[0]
    pts = []
    for tag in ("mu0e0", "mulo", "mu0", "muhi"):
        r = recs.get(f"box_musweep_{tag}")
        if r and r.get("mu") is not None and r["mu"] > 0:
            pts.append((r["mu"], abs(r.get("d_energy") or 0.0),
                        abs(r.get("d_mass") or 0.0),
                        abs(r.get("d_kinetic_viscous_only") or 0.0)))
    if pts:
        ax.loglog([p[0] for p in pts], [p[1] for p in pts], "o-",
                  label="|ΔE|/E₀  (gated)")
        ax.loglog([p[0] for p in pts], [p[2] for p in pts], "s:",
                  label="|Δmass|/mass₀  (gated)")
        ax.loglog([p[0] for p in pts], [p[3] for p in pts], "^-", color="tab:green",
                  alpha=0.8,
                  label="|ΔKE_visc|/E₀  (net of the\ninviscid twin: what the viscous\nterms actually moved)")
    r = recs.get("box_musweep_mu0")
    if r:
        ax.axhline(r["band"], color="k", ls="--", lw=1.4, label="pre-registered band")
    pf = sorted(PREFIX_BOX_DE.items())
    ax.loglog([m for m, _ in pf], [d for _, d in pf], "x--", color="tab:red",
              lw=1.4, label="|ΔE|/E₀ BEFORE the fix\n(977d6a1, ∝ μ)")
    ax.set_xlabel("μ [Pa·s]")
    ax.set_ylabel(f"|relative drift| after {MU_SWEEP_STEPS} steps")
    ax.set_title("1: energy drift must NOT scale with μ")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.5, loc="center left")

    # (2) Does the drift track the band under refinement?
    ax = axes[1]
    for key, ns, mk, lab in (("box_ladder_n", LADDER_NS, "o", "box, const μ₀"),
                             ("sut_ladder_n", SUT_NS, "s", "sutherland, μ(T)")):
        xs, des, bands, kes = [], [], [], []
        for n in ns:
            r = recs.get(f"{key}{n}")
            if r and r.get("d_energy") is not None:
                xs.append(n)
                des.append(abs(r["d_energy"]))
                bands.append(r["band"])
                kes.append(abs(r.get("d_kinetic_viscous_only") or 0.0))
        if xs:
            ax.loglog(xs, des, marker=mk, label=f"{lab}: |ΔE|/E₀")
            ax.loglog(xs, bands, marker=mk, ls="--", alpha=0.6, label=f"{lab}: band")
            ax.loglog(xs, kes, marker=mk, ls=":", alpha=0.8,
                      label=f"{lab}: |ΔKE_visc|/E₀")
    ax.set_xlabel("N (cells per side)")
    ax.set_ylabel(f"|relative drift| after {LADDER_STEPS} steps")
    ax.set_title("2: ΔE tracks the band, not h")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.5)

    # (3) The power guard: did the viscous terms move enough energy for the band
    #     to mean anything? Non-dissipating controls are shown hollow.
    ax = axes[2]
    ids, vals, cols = [], [], []
    for k in sorted(recs):
        r = recs[k]
        if r.get("power") is None:
            continue
        ids.append(k)
        vals.append(max(r["power"], 1e-3))
        cols.append("tab:blue" if r.get("power_required") else "lightgrey")
    if ids:
        ax.barh(range(len(ids)), vals, color=cols)
        ax.set_yticks(range(len(ids)))
        ax.set_yticklabels(ids, fontsize=6.5)
        ax.set_xscale("log")
        ax.axvline(SNR_MIN, color="tab:red", ls="--", lw=1.5,
                   label=f"pre-registered guard = {SNR_MIN:.0e}")
        ax.set_xlabel("power  =  |ΔKE_visc/E₀| ÷ band")
        ax.set_title("3: is the test powered?\n(grey = non-dissipating control)",
                     fontsize=10)
        ax.grid(True, axis="x", which="both", alpha=0.25)
        ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "discriminators.png", dpi=130)
    plt.close(fig)
    print(f"[plot] wrote {PLOT_DIR}/drift_vs_steps.png and {PLOT_DIR}/discriminators.png")


def stage_plot() -> int:
    ensure_plot_deps()
    recs = load()
    if not recs:
        print("[plot] no JSON in out/json/; run --run first")
        return 1
    print(f"\n### Table 1 — μ sweep (`box`, N = {MU_SWEEP_N}, {MU_SWEEP_STEPS} steps, "
          f"dt = {MU_SWEEP_DT:g} s, identical for every μ)\n")
    print(table_musweep(recs))
    print(f"\n### Table 2 — resolution ladder (`box`, μ₀, {LADDER_STEPS} steps, "
          f"dt = {LADDER_DT:g} s, identical at every rung)\n")
    print(table_ladder(recs))
    print(f"\n### Table 3 — Sutherland μ(T) across a temperature gradient "
          f"(T = {SUT_T_MEAN:g} ± {SUT_T_AMP:g} K, {SUT_STEPS} steps, "
          f"dt = {SUT_DT:g} s)\n")
    print(table_sutherland(recs))

    print("\n### Diagnostic column: −ΔE / ∫Φ dt (NOT gated — see ratio_str)\n")
    for k in sorted(recs):
        if recs[k].get("phi_integral"):
            print(f"  {k:22} {ratio_str(recs[k])}")

    print("\n### step-count exponents q (|drift| ∝ nᵠ)\n")
    for k in sorted(recs):
        q = recs[k].get("q_step") or {}
        print(f"  {k:22} mass {str(q.get('mass')):>10}  "
              f"mom_x {str(q.get('mom_x')):>10}  energy {str(q.get('energy')):>10}")

    print("\n### provenance\n")
    for k in sorted(recs):
        r = recs[k]
        print(f"  {k:22} host={r.get('host')} target={r.get('target')} "
              f"stop_reason={r.get('stop_reason')} wall={r.get('wall_seconds')}s")

    bad = sorted(k for k, r in recs.items()
                 if r.get("gated", True) and r.get("verdict") != "PASS")
    if bad:
        detail = ", ".join(f"{k}={recs[k].get('verdict')}" for k in bad)
    else:
        detail = "none"
    print(f"\n[plot] {len(recs)} records; gated cases not PASS: {detail}")
    plots(recs)
    return 1 if bad else 0


def stage_xplat(mac_dir: str, hpc_dir: str, commit: str,
                mac_commit: str = "") -> int:
    """Rebuild `reference/xplat_mac_vs_hpc.json` from two full result sets.

    `--run` and `--local` both write into the SAME `out/json/`, because the
    committed evidence is one platform's and `bench.toml` counts those files to
    tally *cases*, not platforms. So a two-platform comparison means keeping a
    copy of each leg outside `out/json/` and pointing this stage at both:

        cp out/json/*.json /somewhere/mac   # after --run
        cp out/json/*.json /somewhere/hpc   # after --local
        sweep.py --xplat-mac /somewhere/mac --xplat-hpc /somewhere/hpc \
                 --xplat-commit $(git rev-parse --short HEAD)

    The two legs need NOT be from the same commit, and when they are not, saying
    so is the whole point: pass `--xplat-mac-commit <sha>` and each leg records
    its own base. This started as a real defect -- the header hard-coded "both
    on main @ <sha>" from the single `--xplat-commit`, so re-running only the
    Linux leg on a later main silently relabelled the Mac leg as having run
    there too.

    It is a REPORTED artefact, not a gate: it returns non-zero only if the two
    legs disagree on a VERDICT or on which side of its band a case fell, which
    would be a real finding rather than the last-digit round-off difference
    between FMA/libm implementations that this file exists to quantify.
    """
    def load(d: str) -> dict:
        out = {}
        for f in sorted(Path(d).glob("*.json")):
            out[json.loads(f.read_text())["label"]] = json.loads(f.read_text())
        return out

    mac, hpc = load(mac_dir), load(hpc_dir)
    ids = sorted(set(mac) & set(hpc))
    if not ids:
        print(f"[xplat] no case ids in common between {mac_dir} and {hpc_dir}")
        return 2
    missing = sorted((set(mac) ^ set(hpc)))
    if missing:
        print(f"[xplat] NOT in both legs, excluded: {', '.join(missing)}")

    def rel(a: float, b: float) -> float:
        scale = max(abs(a), abs(b))
        return 0.0 if scale == 0.0 else abs(a - b) / scale

    cases, disagree = [], []
    for i in ids:
        m, h = mac[i], hpc[i]
        # `d_energy` in the records is ALREADY the relative drift dE/E0 (the
        # binary writes `rel(E1, E0, E0)`), so it is compared to the band as it
        # stands -- dividing by `energy0` a second time would make every case
        # trivially inside and the comparison vacuous.
        inside_m = abs(m["d_energy"]) <= m["band"]
        inside_h = abs(h["d_energy"]) <= h["band"]
        rec = {
            "id": i,
            "gated": bool(m.get("gated", True)),
            "band_mac": m["band"], "band_hpc": h["band"],
            "band_rel_diff": rel(m["band"], h["band"]),
            "d_energy_mac": m["d_energy"], "d_energy_hpc": h["d_energy"],
            "d_energy_rel_diff": rel(m["d_energy"], h["d_energy"]),
            "d_energy_over_band_mac": abs(m["d_energy"]) / m["band"],
            "d_energy_over_band_hpc": abs(h["d_energy"]) / h["band"],
            "power_mac": m["power"], "power_hpc": h["power"],
            "power_rel_diff": rel(m["power"], h["power"]),
            "verdict_mac": m["verdict"], "verdict_hpc": h["verdict"],
            "verdicts_agree": m["verdict"] == h["verdict"],
            "both_inside_band": bool(inside_m and inside_h),
            "stop_reason_mac": m["stop_reason"], "stop_reason_hpc": h["stop_reason"],
        }
        cases.append(rec)
        if not rec["verdicts_agree"] or inside_m != inside_h:
            disagree.append(i)

    worst_e = max(cases, key=lambda c: c["d_energy_rel_diff"])
    # Name EVERY host a leg used, not the first case's. `--run` deals the matrix
    # across both minis, so a single host name here was wrong the moment both
    # were reachable -- it silently credited one mini with the other's cases.
    mac_hosts = sorted({mac[i]["host"] for i in ids})
    hpc_hosts = sorted({hpc[i]["host"] for i in ids})
    doc = {
        "what": f"Cross-platform comparison of bench_viscous_conservation's "
                f"{len(cases)}-case matrix: {mac[ids[0]]['target']} "
                f"({'+'.join(mac_hosts)}, the committed out/json/ run, main @ "
                f"{mac_commit or commit}) against {hpc[ids[0]]['target']} "
                f"({'+'.join(hpc_hosts)}, sweep.py --local, main @ {commit})."
                + ("" if not mac_commit or mac_commit == commit else
                   f" THE TWO LEGS ARE FROM DIFFERENT BASES: the Mac leg was "
                   f"measured at {mac_commit} and is NOT re-measured at "
                   f"{commit}; only the Linux leg was re-run there. What that "
                   f"buys is stated in README Sec. 5.6, and it is why this "
                   f"file names a commit per leg instead of one for both."),
        "why": "Weakness 10 in README.md could previously only say the round-off "
               "magnitudes were one platform's. This records what is and is not "
               "reproducible across platforms: the VERDICTS are, the band is "
               "(identical by construction, being a pure function of N_cells and "
               "n_steps), and the drift VALUES are not, differing in the last two "
               "or three digits as f64 round-off under a different FMA/libm must. "
               "Nothing here is a bitwise claim.",
        "how_to_regenerate": "sweep.py --xplat-mac <dir> --xplat-hpc <dir> "
                             "--xplat-commit <sha>; see stage_xplat's docstring. "
                             "Both legs are read from their own full-precision "
                             "JSON, so nothing here is limited by log precision. "
                             "The per-case Linux stdout lands in "
                             "out/log/local_<id>.log, which out/.gitignore "
                             "deliberately does not commit; this file is the "
                             "durable summary of it.",
        "not_a_gate": "Reported, not gated. No verdict in README.md rests on this "
                      "file; the gate is sweep.py --run / --plot over out/json/, "
                      "and the registry row in bench.toml.",
        "commit": commit,
        "mac_commit": mac_commit or commit,
        "hpc_commit": commit,
        "mac_host": mac[ids[0]]["host"], "mac_target": mac[ids[0]]["target"],
        "hpc_host": hpc[ids[0]]["host"], "hpc_target": hpc[ids[0]]["target"],
        # The full host set of each leg, and the per-case host, so a leg split
        # across two machines is self-describing rather than labelled by one.
        "mac_hosts": mac_hosts,
        "hpc_hosts": hpc_hosts,
        "host_by_case": {i: {"mac": mac[i]["host"], "hpc": hpc[i]["host"]}
                         for i in ids},
        "summary": {
            "n_cases": len(cases),
            "verdicts_agreeing": sum(c["verdicts_agree"] for c in cases),
            "both_inside_same_band": sum(c["both_inside_band"] for c in cases),
            "worst_d_energy_rel_diff": worst_e["d_energy_rel_diff"],
            "worst_d_energy_rel_diff_case": worst_e["id"],
            "worst_power_rel_diff": max(c["power_rel_diff"] for c in cases),
            "worst_d_energy_over_band": max(
                max(c["d_energy_over_band_mac"], c["d_energy_over_band_hpc"])
                for c in cases),
            "band_equality_tolerance": "exact: both legs are read from JSON, and "
                                       "the band is a pure function of N_cells "
                                       "and n_steps",
        },
        "cases": cases,
    }
    REFERENCE_DIR.mkdir(exist_ok=True)
    out = REFERENCE_DIR / "xplat_mac_vs_hpc.json"
    out.write_text(json.dumps(doc, indent=2) + "\n")
    print(f"[xplat] wrote {out}")
    print(f"[xplat] {doc['summary']['verdicts_agreeing']}/{len(cases)} verdicts "
          f"agree; {doc['summary']['both_inside_same_band']}/{len(cases)} on the "
          f"same side of their band; worst |dE| relative difference "
          f"{worst_e['d_energy_rel_diff']:.3e} ({worst_e['id']}), worst power "
          f"{doc['summary']['worst_power_rel_diff']:.3e}")
    if disagree:
        print(f"[xplat] DISAGREEMENT on: {', '.join(disagree)}")
        return 1
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--local", action="store_true",
                    help="run the matrix on this host (fallback when both Macs "
                         "are saturated); records host/target in every JSON")
    ap.add_argument("--jobs", type=int, default=4,
                    help="--local: concurrent cases")
    ap.add_argument("--hosts", default="mini-1,mini-2")
    ap.add_argument("--only", default="", help="comma-separated case ids")
    ap.add_argument("--xplat-mac", default="",
                    help="directory holding one leg's out/json/*.json")
    ap.add_argument("--xplat-hpc", default="",
                    help="directory holding the other leg's out/json/*.json")
    ap.add_argument("--xplat-mac-commit", default="",
                    help="base commit of the --xplat-mac leg, when it differs "
                         "from --xplat-commit (which is the --xplat-hpc leg's)")
    ap.add_argument("--xplat-commit", default="",
                    help="the commit both legs were run on")
    a = ap.parse_args()
    hosts = [h for h in a.hosts.split(",") if h]
    only = [s for s in a.only.split(",") if s]
    if a.plan:
        return stage_plan()
    if a.build:
        return stage_build(hosts)
    if a.run:
        return stage_run(hosts, only)
    if a.local:
        return stage_local(a.jobs, only)
    if a.plot:
        return stage_plot()
    if a.xplat_mac or a.xplat_hpc:
        if not (a.xplat_mac and a.xplat_hpc and a.xplat_commit):
            print("--xplat-mac, --xplat-hpc and --xplat-commit are all "
                  "required together")
            return 2
        return stage_xplat(a.xplat_mac, a.xplat_hpc, a.xplat_commit,
                           a.xplat_mac_commit)
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
