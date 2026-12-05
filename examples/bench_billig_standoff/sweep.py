#!/usr/bin/env python3
"""
Billig bow-shock standoff benchmark driver, M = 4, 6, 8 — dev_field_efvm.

Rung 1.1 / top-10 #5 of the fleet CFD validation ladder: the anchor benchmark for
the re-entry north star. A 2-D cylinder bow shock is run on the existing
`cfd_ibm::Cylinder` immersed body with `cfd_boundary::SupersonicInflow`, the
shock standoff distance is measured from the density-gradient maximum along the
stagnation line, and the measurement is gated against the Billig (1967)
correlation at **M = 4, 6 and 8** -- each after it has been shown grid-converged
over four resolutions (R/dx = 10, 20, 40, 80, refinement ratio 2) measured on
ONE host.

SCOPE, grown by exactly two rungs. An earlier 30-case form of this sweep
(M = 3, 4, 6, 8, 10 x 4 grids x schemes, plus a shock-shape comparison against
Billig's hyperbola) did not finish inside its budget and produced no verdict at
all; the form that replaced it ran M = 6 alone and closed. This driver adds the
SECOND rung: M = 4 and M = 8, each with the same four-grid ladder, nothing else.
M = 3, M = 10 and the shock-shape comparison remain the NEXT rung and are argued
for in README.md ("What is still cut, and why it is the next rung"). Nothing
about the pass band, the correlation, its coefficients, its validity range or
its stated accuracy claim changed when the scope grew -- growing scope is not
permission to widen a band any more than cutting it was.

Reference
---------
    F. S. Billig, "Shock-Wave Shapes around Spherical- and Cylindrical-Nosed
    Bodies", Journal of Spacecraft and Rockets 4(6):822-823, June 1967.
    DOI 10.2514/3.28969.  Read directly from the PDF (fleet papers library);
    every coefficient below is transcribed from the primary text, not from
    benchmarks.csv and not from memory.

    Cylinder standoff      Delta/R   = 0.386 exp(4.67 / M^2)     Billig Eq. (3)

That is the ONLY equation this driver uses, because the standoff is the only
thing it gates.  Billig's vertex-curvature fit Eq. (5) and shape hyperbola
Eq. (1) are quoted in README.md for provenance but are deliberately NOT
implemented here -- see SCOPE above.

ATTRIBUTION.  Billig introduces Eq. (3) as *not his own*: "Ambrosio and
Wortman^3 correlated the experimental results for standoff distance from several
sources as ... Wedge-cylinders: Delta/R = 0.386 exp(4.67/M^2)" (Ambrosio & Wortman,
ARS J. 32, 281, 1962).  Eqs. (1), (4) and (5) are Billig's own.  The composite
method (Eqs. 1+3+5) is what the literature calls "the Billig correlation", so
the name here keeps the Billig prefix -- but the standoff coefficients belong to
Ambrosio & Wortman.  See README.md section "Provenance".

Commands (run from anywhere):
    sweep.py generate            # write the per-case TOMLs
    sweep.py start               # build + run the sweep on ONE Mac mini
    sweep.py graph               # aggregate -> grid convergence -> plots -> PASS/FAIL
    sweep.py                     # generate, start, graph

    sweep.py exec --tags a,b,c --jobs 6
                                 # run cases in-process; this is what `start`
                                 # invokes ON a Mac via mac-run
    sweep.py harvest             # rebuild data/case_*.{json,csv} from the
                                 # `[json]` lines in macrun_*.log, for a sweep
                                 # that was killed before `mac-run --pull` ran

`graph` needs matplotlib + numpy, which on elizabeth-hpc live in $BENCH_PYTHON
($HOME/.venvs/bench/bin/python3) and not in the system python. `graph` re-execs
itself under $BENCH_PYTHON automatically when the imports are missing.
"""

import argparse
import csv
import json
import glob
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
REL_DIR = os.path.relpath(SCRIPT_DIR, REPO_ROOT)  # examples/bench_billig_standoff

SWEEP_DIR = os.path.join(SCRIPT_DIR, "sweep")
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
PLOT_DIR = os.path.join(SCRIPT_DIR, "plots")
REL_DATA_DIR = os.path.join(REL_DIR, "data")
BIN_NAME = "bench_billig_standoff"
MAC_RUN = os.path.expanduser("~/projects/fleet/bin/mac-run")

# ── Sweep definition ─────────────────────────────────────────────────────────

# THREE Mach numbers: the M = 6 rung that closed, plus the two this rung adds.
# See SCOPE in the module docstring and the README section "The second rung:
# which two Mach numbers, and why these two".
#
#   M = 4  is a direct condition of Billig's OWN cylinder figure (Fig. 2 is
#          drawn at M = 1.8, 2.7, 4 and 6), so like M = 6 it is inside the
#          envelope of a figure he actually plots -- not an extrapolation.
#   M = 6  the rung that already closed (its four cases and two scheme
#          cross-checks are committed in data/ and are NOT re-run here).
#   M = 8  is above the highest cylinder condition Billig plots, but inside the
#          supporting data of the STANDOFF fit this benchmark gates against
#          (which reaches M = 12.3, his Makofski point), so the Delta/R
#          comparison is legitimate there. It is also where Billig puts the
#          onset of real-gas effects on the shape -- "greater than about 8 and
#          then not too significantly" -- which is recorded as a weakness, not
#          as a reason to move the band.
#
# M = 3 and M = 10 are deliberately still out: see the README. Taking exactly
# two more rather than all four is what keeps the finest grids affordable, and
# the fine grids are what this ladder's cost is made of.
MACHS = [4.0, 6.0, 8.0]
GRIDS = [10, 20, 40, 80]            # cells per body radius; refinement ratio 2
FINEST = GRIDS[-1]
XCHECK_GRID = 40                    # grid the scheme cross-checks run on
# The scheme cross-checks stay at M = 6 ONLY, and that is a cost decision
# stated rather than hidden. Two extra cases per Mach number would be four more
# processes competing for memory bandwidth with the three R/dx = 80 rungs, which
# are the sweep's long pole and the cases that exhaust their declared step cap.
# The scheme question -- does the verdict depend on the flux? -- is
# answered once, at M = 6, and bench_carbuncle answers it independently at
# M = 10 and M = 20. Extending the cross-checks to M = 4 and M = 8 is a listed
# follow-up.
XCHECK_MACHS = [6.0]

# (name, flux, muscl, limiter)
SCHEMES = {
    "hllc_fo": ("hllc", False, "minmod"),
    "rusanov_fo": ("rusanov", False, "minmod"),
    "hllc_muscl": ("hllc", True, "minmod"),
}
# The primary scheme is 1st-order HLLC: it is the only inviscid discretisation
# the repo's ghost-cell immersed boundary has a validated case for
# (examples/cylinder_drag_validation). The other two are cross-checks that bound
# scheme sensitivity and expose the carbuncle, not alternative claims.
PRIMARY = "hllc_fo"

# ── Pass band and grid-convergence gate ──────────────────────────────────────
# BAND_REL: accepted |Delta / Delta_Billig - 1|.
#   Billig states NO numeric accuracy figure. His accuracy claim is qualitative:
#   "The adequacy of this method is demonstrated by the close correspondence of
#   data and theory for both spherical- and cylindrical-nosed bodies", and
#   Ambrosio & Wortman likewise "justify their use on the close correspondence
#   with the data". The only quantitative scales the paper itself puts on
#   "close" are (a) Eq. (4) at M -> infinity giving R_c/R = 1.143 against the
#   theories of Hayes (1.126, 1.5% apart) and Serbin (1.133, 0.9% apart), and
#   (b) his real-gas example at M = 19.25, where a shock-shape ordinate moving
#   from y/R = 1.64 to 1.49 -- 9.1% -- is called a difference that "for many
#   calculations ... would be relatively unimportant". The +/-5% band sits
#   between those two: tighter than the excursion Billig himself calls
#   unimportant, looser than his own consistency check against theory. It is a
#   judgement bracketed by the paper, NOT a figure quoted from it, and the
#   README says so in those words.
# GRID_CONV_TOL: the measurement is only compared to the correlation once the
#   relative change between the two finest grids is below this. A Mach point
#   that does not clear it is reported WITHHELD, not PASS and not FAIL.
# The GATED quantity is the Richardson limit, not the finest-grid value: the
# primary scheme is formally 1st-order, so the finest grid carries a known O(dx)
# bias that the grid study has just quantified. The finest-grid deviation and the
# GCI are printed in the same row so the bias is visible, never hidden.
BAND_REL = 0.05
ORDER_SANE = (0.3, 3.0)             # plausible observed-order window
GCI_SAFETY = 1.25                   # Roache 3-grid factor of safety
# "Shown grid-converged" is tested the way four grids let you test it: TWO
# independent three-grid Richardson extrapolations (R/dx = 10,20,40 and
# 20,40,80) must agree on both the observed order and the extrapolated limit.
# That is the evidence that a single asymptotic rate governs the sequence, which
# is what makes the extrapolation legitimate -- and it is a stronger test than a
# raw fine-grid change threshold, which a formally 1st-order measurement of a
# quantity only a fraction of a body radius wide cannot reach at affordable
# resolution (see README "Grid convergence").
ORDER_CONSISTENCY = 0.30            # |p_fine - p_coarse|
RICH_CONSISTENCY = 0.02             # |rich_fine - rich_coarse| / |rich_fine|

# ── Case geometry / run control (mirrors config.toml) ────────────────────────
RADIUS = 1.0
X_LO, X_HI, Y_HALF, NG = -4.0, 2.0, 3.0, 2
P_INF, T_INF = 1000.0, 250.0
CFL = 0.4
# The +/-y stations that feed the SYMMETRY (carbuncle) metric. They are not
# comparison stations: there is no shock-shape comparison in this benchmark.
STATIONS = [0.5, 1.0, 1.5]
ROUGHNESS_BAND = 1.0
CARB_ROUGH_MARGIN = 5.0
CARB_ASYM_TOL = 0.5
MIN_FLOWTHROUGHS = 10.0
MIN_STEPS = 2000
SAMPLE_EVERY, WINDOW_SAMPLES, STEADY_PTP_TOL = 25, 60, 0.0015
# Drift/oscillation split of the steadiness test, and the HARD per-case wall
# cap. See README "Steadiness" and `main.rs` RunCfg.
DRIFT_REL_TOL = 2.0e-4
OSC_CONFIRM_SAMPLES = 120
# THE DECLARED DETERMINISTIC BUDGET, by resolution, in completed RK3 steps.
#
# WHY A STEP COUNT AND NOT A WALL CLOCK. Earlier versions of this sweep stopped
# a case on a hard per-case wall-clock cap (300 / 1200 / 1800 / 3600 s), and all
# three R/dx = 80 rungs of the landed ladder stopped that way. A wall clock is a
# property of the MACHINE: the step at which a `wall_cap` case stops, the
# physical time it reached and therefore every number it reports depend on how
# fast that host happened to be and on what else was running on it. Such a
# record cannot be reproduced on another machine and cannot be compared with one
# -- the repo's record audit had to skip this benchmark for exactly that reason.
# A step count is a property of the CASE: the same step is the same physical
# time and, in IEEE double arithmetic on the same build, the same field on every
# machine. So the budget exit is now `step_cap`, and the only other exits
# (`plateau`, `oscillatory`) were already deterministic.
#
# THE STEADINESS GATE IS UNCHANGED, and that is deliberate. A case is STEADY
# only when the peak-to-peak of the trailing 60-sample window of Delta(t) falls
# below 1.5e-3 past the 10-flow-through floor -- same window, same tolerance,
# same floor. A budget is a resource limit; a tolerance is a claim. Replacing
# one budget with another touches no claim.
#
# HOW EACH CAP WAS DERIVED, from the landed M = 4/6/8 histories in data/
# (one Mac mini, mini-2, Apple M6, aarch64-macos). Steps per domain
# flow-through is linear in R/dx and essentially independent of Mach number:
#
#   R/dx            10        20        40        80
#   steps/ft     303-334   602-672  1238-1361  2553-2770   (measured, all 3 M)
#   steps to      3275-     7925-    17950-     never reached: the wall cap
#     plateau      5050     58300     23050     fired at 25652-25964 steps
#
#   R/dx = 10: 40 000 steps ~ 120 flow-throughs, 7.9x the largest observed
#       settling run (M = 8, 5050 steps). Costs <= ~115 s.
#   R/dx = 20: 90 000 steps ~ 134 flow-throughs, 1.54x the largest observed
#       settling run -- which is M = 8's 58 300 steps / 96.9 flow-throughs, the
#       outlier this ladder found and the reason the cap is not sized on the
#       M = 6 rung's 7925. Costs <= ~820 s.
#   R/dx = 40: 40 000 steps ~ 29 flow-throughs, 1.74x the largest observed
#       settling run (M = 6, 23 050 steps). Costs <= ~1640 s.
#   R/dx = 80: 30 000 steps ~ 10.8-11.8 flow-throughs. NO plateau was ever
#       observed at this rung, so there is no settling run to scale from; the
#       cap is instead set so that EVERY R/dx = 80 case CLEARS THE
#       10-FLOW-THROUGH STEADINESS FLOOR and the gate is actually evaluated.
#       The slowest in flow-throughs per step is M = 4 at 2770 steps/ft, which
#       needs 27 704 steps to reach the floor; 30 000 leaves it ~92 samples of
#       gate evaluation past the floor. Under the old 3600 s wall cap M = 4 and
#       M = 6 stopped at 9.26 and 9.95 flow-throughs -- BELOW the floor, so the
#       steadiness gate never ran at all and the case could only be recorded
#       CUT-SHORT. Costs ~4200 s, and it is the sweep's long pole.
#
# WHAT THIS CAP IS NOT. It is not enough to settle the finest rung. Extrapolating
# the measured trend in flow-throughs-to-plateau (10.5 -> 12.6 -> 18.2 at
# R/dx = 10 -> 20 -> 40) puts R/dx = 80 at ~24 flow-throughs, i.e. ~66 000 steps
# and ~2.6 h for that one case, which does not fit one sitting alongside the rest
# of the ladder. That is recorded as a weakness and a follow-up, exactly as the
# wall cap was -- the difference is that 30 000 steps is a number anyone can
# re-run to on any machine and get the same field, where "3600 s on mini-2" is
# not. On the evidence of the carbuncle diagnostics a longer run would return a
# converged carbuncle, not a value.
STEP_CAP = {10: 40_000, 20: 90_000, 40: 40_000, 80: 30_000}
# WATCHDOG, seconds, by resolution -- NOT a stop criterion and NOT a gate. A
# case still running after this long is ABORTED (exit 3) and writes NO record,
# so a host too slow for the declared step budget leaves a MISSING case, which
# the grid gate reports as WITHHELD, instead of a truncated row that looks like
# a measurement and reproduces nowhere. Each value is ~1.7-8x the measured cost
# of that rung's step cap on mini-2, so in a healthy run none of them fires.
# This is machine protection: the failure mode it exists for is a pathological
# case eating the host, which is what happened to the first attempt at this
# benchmark.
ABORT_WALL_S = {10: 900.0, 20: 2400.0, 40: 4800.0, 80: 7200.0}
# Concurrency. This rung dispatches ALL FOURTEEN cases -- the M = 4, 6 and 8
# four-grid ladders plus the two M = 6 scheme cross-checks -- in ONE mac-run job
# on one 12-core Mac mini, and nothing is carried over from a previous sitting:
# the point of the deterministic step cap is that the whole ladder is re-measured
# on one host under one declared budget, so every committed row says which
# machine produced it and what budget it ran under.
#
# Fourteen concurrent processes on twelve cores is a deliberate mild
# oversubscription. Under the old wall caps it would have been a mistake, because
# contention lengthened the wall clock and the wall clock DECIDED WHERE A CASE
# STOPPED. With a step cap, contention changes only how long the sweep takes,
# never what it measures -- which is the second reason to prefer a step budget.
# Peak resident set is dominated by the three R/dx = 80 cases (230 400 cells,
# ~150 MB each); all fourteen together are ~1.0 M cells and stay well under a
# gigabyte, so there is still no reason to split into the two sequential phases
# the 30-case form needed. The nine cheap cases drain inside ~15 min and the
# three finest rungs then have the machine to themselves.
SWEEP_JOBS = 14


def tag_of(mach, r, scheme):
    return f"m{mach:g}_r{r}_{scheme}"


def all_cases():
    """The full case list: the primary grid study plus the scheme cross-checks."""
    cases = []
    for m in MACHS:
        for r in GRIDS:
            cases.append({"mach": m, "r": r, "scheme": PRIMARY})
    for name in SCHEMES:
        if name == PRIMARY:
            continue
        for m in XCHECK_MACHS:
            cases.append({"mach": m, "r": XCHECK_GRID, "scheme": name})
    for c in cases:
        c["tag"] = tag_of(c["mach"], c["r"], c["scheme"])
    return cases


def case_toml(c):
    flux, muscl, limiter = SCHEMES[c["scheme"]]
    stations = ", ".join(f"{s}" for s in STATIONS)
    return f"""# generated by {REL_DIR}/sweep.py -- do not edit by hand
[grid]
cells_per_radius = {c["r"]}
x_lo = {X_LO}
x_hi = {X_HI}
y_half = {Y_HALF}
ng = {NG}

[body]
radius = {RADIUS}

[flow]
mach = {c["mach"]}
p_inf = {P_INF}
t_inf = {T_INF}

[scheme]
flux = "{flux}"
muscl = {str(muscl).lower()}
limiter = "{limiter}"
cfl = {CFL}

[run]
min_flowthroughs = {MIN_FLOWTHROUGHS}
min_steps = {MIN_STEPS}
sample_every = {SAMPLE_EVERY}
window_samples = {WINDOW_SAMPLES}
steady_ptp_tol = {STEADY_PTP_TOL}
drift_rel_tol = {DRIFT_REL_TOL}
osc_confirm_samples = {OSC_CONFIRM_SAMPLES}
step_cap = {STEP_CAP[c["r"]]}
abort_wall_s = {ABORT_WALL_S[c["r"]]}

[diagnostics]
# +/-y symmetry stations for the carbuncle asymmetry metric; NOT shape-comparison
# stations -- this benchmark has no shock-shape comparison.
stations = [{stations}]
roughness_band = {ROUGHNESS_BAND}
carbuncle_rough_margin = {CARB_ROUGH_MARGIN}
carbuncle_asym_tol = {CARB_ASYM_TOL}

[output]
dir = "{REL_DATA_DIR}"
tag = "{c["tag"]}"
write_history = true
"""


# ── generate ─────────────────────────────────────────────────────────────────


def cmd_generate(args):
    os.makedirs(SWEEP_DIR, exist_ok=True)
    os.makedirs(DATA_DIR, exist_ok=True)
    cases = all_cases()
    for c in cases:
        path = os.path.join(SWEEP_DIR, f"{c['tag']}.toml")
        with open(path, "w") as f:
            f.write(case_toml(c))
    print(f"generated {len(cases)} case configs in {SWEEP_DIR}")
    for c in cases:
        print(f"  {c['tag']}")
    return 0


# ── exec (runs ON the compute host) ──────────────────────────────────────────


def cmd_exec(args):
    tags = [t for t in args.tags.split(",") if t] if args.tags else [
        c["tag"] for c in sorted(all_cases(), key=lambda c: (c["r"],
                                                             c["scheme"] != PRIMARY,
                                                             c["mach"]))
    ]
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(os.path.join(SCRIPT_DIR, "logs"), exist_ok=True)

    jobs = args.jobs or SWEEP_JOBS
    print(f"[exec] host={os.environ.get('MAC_RUN_HOST', 'local')} cases={len(tags)} "
          f"jobs={jobs}", flush=True)
    build = subprocess.run(
        ["cargo", "build", "--release", "--bin", BIN_NAME],
        cwd=REPO_ROOT,
    )
    if build.returncode != 0:
        print(f"[exec] FATAL: release build failed (exit {build.returncode})", flush=True)
        return build.returncode
    exe = os.path.join(REPO_ROOT, "target", "release", BIN_NAME)

    def run_one(tag):
        cfg = os.path.join(SWEEP_DIR, f"{tag}.toml")
        if not os.path.exists(cfg):
            print(f"[exec] {tag}: MISSING CONFIG {cfg}", flush=True)
            return tag, 64
        log = os.path.join(SCRIPT_DIR, "logs", f"{tag}.log")
        with open(log, "w") as lf:
            p = subprocess.run([exe, cfg], cwd=REPO_ROOT, stdout=lf,
                               stderr=subprocess.STDOUT)
        status = "ok" if p.returncode == 0 else f"EXIT {p.returncode}"
        # Echo this case's whole JSON record into the STREAMED log the moment it
        # finishes. `mac-run --pull` only copies data/ back when the job ends, so
        # without this a sweep killed mid-flight would lose the record of every
        # case that had already completed. With it, the streamed log is itself a
        # durable per-case artefact.
        jpath = os.path.join(DATA_DIR, f"case_{tag}.json")
        try:
            with open(jpath) as jf:
                print(f"[json] {tag} " + " ".join(jf.read().split()), flush=True)
        except OSError:
            print(f"[json] {tag} MISSING {jpath}", flush=True)
        # Echo the case's own verdict lines so the streamed mac-run log is useful.
        verdict = ""
        try:
            with open(log) as lf:
                for line in lf:
                    if line.startswith(("CASE-STATUS:", "CARBUNCLE:")) or \
                       "Delta/R measured" in line:
                        verdict += "  " + line.strip() + "\n"
        except OSError:
            pass
        print(f"[exec] {tag}: {status}\n{verdict}", end="", flush=True)
        return tag, p.returncode

    rc = 0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for tag, code in pool.map(run_one, tags):
            if code != 0:
                rc = code
    print(f"[exec] done, worst exit code {rc}", flush=True)
    return rc


# ── harvest (rebuild data/ from a streamed mac-run log) ─────────────────────


def cmd_harvest(args):
    """Rebuild `data/case_<tag>.{json,csv}` from the `[json]` lines in a log.

    `mac-run --pull` only copies `data/` back when the whole job ends, so a
    sweep that is killed mid-flight leaves nothing locally even for the cases
    that had already finished. `exec` therefore echoes each case's entire JSON
    record into the streamed log the moment that case completes, and this
    rebuilds the per-case artefacts from those lines.

    What it CANNOT recover is `shape_<tag>.csv` and `history_<tag>.csv` -- those
    are per-row and per-sample, far too large to echo. So a harvested sweep can
    produce the verdict table and the scalar diagnostics, but not the settling
    classification or the figures that read the histories. It is a recovery
    path, not an equivalent one, and `graph` will say which histories are
    missing.
    """
    logs = [t for t in args.tags.split(",") if t] or sorted(
        glob.glob(os.path.join(SCRIPT_DIR, "macrun_*.log")))
    if not logs:
        print("[harvest] no logs given and no macrun_*.log found", file=sys.stderr)
        return 1
    os.makedirs(DATA_DIR, exist_ok=True)
    n = 0
    for path in logs:
        with open(path, errors="replace") as f:
            for line in f:
                if not line.startswith("[json] "):
                    continue
                parts = line.split(" ", 2)
                if len(parts) < 3 or parts[2].startswith("MISSING"):
                    continue
                tag, blob = parts[1], parts[2].strip()
                try:
                    rec = json.loads(blob)
                except ValueError as e:
                    print(f"[harvest] {tag}: unparseable ({e})")
                    continue
                with open(os.path.join(DATA_DIR, f"case_{tag}.json"), "w") as jf:
                    json.dump(rec, jf, indent=2)
                with open(os.path.join(DATA_DIR, f"case_{tag}.csv"), "w",
                          newline="") as cf:
                    w = csv.writer(cf)
                    w.writerow(list(rec))
                    w.writerow([rec[k] for k in rec])
                n += 1
                print(f"[harvest] {tag} <- {os.path.basename(path)}")
    print(f"[harvest] rebuilt {n} case records in {DATA_DIR}")
    return 0 if n else 1


# ── start (dispatch to the Macs) ─────────────────────────────────────────────


def usable_macs():
    """Hosts from `mac-run --status` that are OK and have a free slot."""
    try:
        out = subprocess.run([MAC_RUN, "--status"], cwd=REPO_ROOT,
                             capture_output=True, text=True, timeout=120).stdout
    except (OSError, subprocess.TimeoutExpired) as e:
        print(f"[start] mac-run --status failed ({e})")
        return []
    hosts = []
    for line in out.splitlines():
        m = re.match(r"\s*(\S+)\s+(OK|BAD)\s+active=(\d+)/(\d+)", line)
        if not m:
            continue
        host, state, active, slots = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
        print(f"[start] {host}: {state} active={active}/{slots}")
        if state == "OK" and active < slots:
            hosts.append(host)
    return hosts


def cmd_start(args):
    cmd_generate(args)
    tags = [c["tag"] for c in all_cases()]
    if args.tags:
        want = set(args.tags.split(","))
        tags = [t for t in tags if t in want]

    if args.local:
        args.tags = ",".join(tags)
        return cmd_exec(args)

    # ONE HOST, ONE SHARD, on purpose.
    #
    # The first run of this benchmark sharded the Mach numbers across both Mac
    # minis and then fell back to elizabeth-hpc when no Mac slot opened, so the
    # committed ladder mixed aarch64-darwin and x86_64-linux rows. A
    # grid-convergence ladder is a difference of differences: two Richardson
    # extrapolations are compared at the 2% level, and a last-bits difference in
    # libm or FMA contraction between two machines is not bounded by anything in
    # that comparison. So the whole sweep -- the M = 6 four-grid ladder and both
    # scheme cross-checks -- runs as a single `mac-run` job on a single host,
    # and `graph` refuses to publish a ladder whose rows disagree about which
    # host they came from. Every CSV row and every per-case JSON carries the
    # host (from MAC_RUN_HOST) and the target triple, so the claim is checkable
    # from the data rather than from this comment.
    #
    # The cases are ordered cheap-first so an interrupted sweep still leaves the
    # coarse rungs rather than nothing. Within one host, `--jobs` is what keeps
    # the cores busy.
    hosts = [h for h in (args.hosts.split(",") if args.hosts else []) if h]
    if len(hosts) > 1:
        print(f"[start] FATAL: --hosts got {hosts}; this sweep must run on ONE host "
              "(see the comment in cmd_start)", file=sys.stderr)
        return 64
    if not hosts:
        free = usable_macs()
        hosts = [free[0]] if free else ["auto"]
        if free:
            print(f"[start] picked {hosts[0]} (free slot); the whole sweep runs there")
        else:
            print("[start] no Mac has a free slot right now; dispatching one "
                  "`--host auto` job, which queues for a slot")

    host = hosts[0]

    def order_key(t):
        c = next(x for x in all_cases() if x["tag"] == t)
        return (c["r"], c["scheme"] != PRIMARY, c["mach"])

    # ONE HOST, ONE JOB. The 30-case form of this sweep had to split into two
    # sequential `mac-run` phases so that five R/dx = 80 cases and fifteen
    # R/dx = 40 cases did not starve each other of memory bandwidth. This rung's
    # fourteen cases carry THREE R/dx = 80 cases and total ~1.0 M cells, under a
    # gigabyte, so they run as a SINGLE job: one rsync, one slot, one pull, and
    # no window in which phase 2's `rsync --delete` could wipe phase 1's output.
    #
    # That last clause is load-bearing, and the way to violate it is to dispatch
    # a SECOND mac-run job from the same worktree while the first is running:
    # mac-run uploads with `rsync -a --delete` into one per-worktree remote
    # directory, so the second job's upload deletes the first job's logs and the
    # data/ files it has already written but that do not exist locally yet. Use
    # `--no-sync` for any such re-run. (`--pull` is `rsync -a` with no --delete,
    # so pulling is safe either way.)
    shard = sorted(tags, key=order_key)
    jobs = args.jobs or SWEEP_JOBS
    remote = (f"python3 {REL_DIR}/sweep.py exec --jobs {jobs} "
              f"--tags {','.join(shard)}")
    cmd = [MAC_RUN, "--host", host, "--pull", REL_DATA_DIR,
           "--pull", os.path.join(REL_DIR, "logs"), "--", remote]
    print(f"[start] {len(shard)} cases on {host}, {jobs}-way, one job"
          f"\n         {remote}", flush=True)
    logpath = os.path.join(SCRIPT_DIR, f"macrun_{host}.log")
    with open(logpath, "w") as lf:
        rc = subprocess.Popen(cmd, cwd=REPO_ROOT, stdout=lf,
                              stderr=subprocess.STDOUT).wait()
    print(f"[start] mac-run exit {rc}  (log {logpath})", flush=True)
    done = len(glob.glob(os.path.join(DATA_DIR, "case_*.csv")))
    print(f"[start] {done}/{len(tags)} case CSVs present in {DATA_DIR}")
    return rc


# ── graph (aggregate, grid convergence, plots, verdict) ──────────────────────


def read_cases():
    rows = {}
    for path in sorted(glob.glob(os.path.join(DATA_DIR, "case_*.csv"))):
        with open(path, newline="") as f:
            for row in csv.DictReader(l for l in f if not l.startswith("#")):
                rows[row["tag"]] = row
    return rows


def fnum(row, key):
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return float("nan")


def _triplet(deltas, rs):
    """Observed order and Richardson limit from three grids with ratio 2."""
    f1, f2, f3 = (deltas[r] for r in rs)          # coarse -> fine
    e21, e32 = f2 - f1, f3 - f2
    if not (math.isfinite(e21) and math.isfinite(e32)) or e32 == 0.0:
        return float("nan"), float("nan")
    ratio = e21 / e32
    if ratio <= 0.0:                               # non-monotone: meaningless
        return float("nan"), float("nan")
    p = math.log(ratio) / math.log(2.0)
    return p, f3 + e32 / (2.0 ** p - 1.0)


def grid_study(deltas):
    """Four-grid convergence study on `deltas` = {cells_per_radius: Delta/R}.

    Returns a dict with the two independent three-grid estimates, the fine-grid
    change, the GCI, and the three booleans the gate is built from.
    """
    out = {
        "p_coarse": float("nan"), "p_fine": float("nan"),
        "rich_coarse": float("nan"), "rich_fine": float("nan"),
        "e_fine": float("nan"), "gci": float("nan"),
        "monotone": False, "order_consistent": False, "rich_consistent": False,
    }
    rs = sorted(deltas)
    if len(rs) < 3:
        return out
    out["p_fine"], out["rich_fine"] = _triplet(deltas, rs[-3:])
    if len(rs) >= 4:
        out["p_coarse"], out["rich_coarse"] = _triplet(deltas, rs[-4:-1])
    diffs = [deltas[rs[i + 1]] - deltas[rs[i]] for i in range(len(rs) - 1)]
    out["monotone"] = all(d < 0 for d in diffs) or all(d > 0 for d in diffs)
    f2, f3 = deltas[rs[-2]], deltas[rs[-1]]
    out["e_fine"] = abs((f3 - f2) / f3) if f3 else float("nan")
    if math.isfinite(out["p_fine"]):
        out["gci"] = GCI_SAFETY * out["e_fine"] / (2.0 ** out["p_fine"] - 1.0)
    if math.isfinite(out["p_fine"]) and math.isfinite(out["p_coarse"]):
        out["order_consistent"] = abs(out["p_fine"] - out["p_coarse"]) <= ORDER_CONSISTENCY
    if math.isfinite(out["rich_fine"]) and math.isfinite(out["rich_coarse"]) \
            and out["rich_fine"] != 0.0:
        out["rich_consistent"] = abs(
            (out["rich_fine"] - out["rich_coarse"]) / out["rich_fine"]
        ) <= RICH_CONSISTENCY
    return out


# Non-decay threshold for the settling classifier. A quantity decaying
# exponentially with an e-folding no longer than the span it is measured over
# falls to 1/e = 0.37 of its value across that span; 0.7 therefore still counts
# as "decaying" something slower than one e-fold over the ENTIRE post-floor
# record, and a ratio above it means the quantity is not decaying at all.
# Measured on this sweep's own histories (see README "the settling question"):
# M = 4, 6, 10 reach the plateau gate inside 13 flow-throughs; M = 8 decays with
# an e-folding of ~25 flow-throughs and reaches it at 97; M = 3 sits at
# osc_rel ~ 3e-2 and resid_rho ~ 1e-2 for 105 flow-throughs with ratios of 1.3
# and 1.1 -- a limit cycle, not an unfinished transient.
NO_DECAY = 0.7


def read_history(tag):
    """`history_<tag>.csv` as a list of dicts, comment lines skipped."""
    path = os.path.join(DATA_DIR, f"history_{tag}.csv")
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return [r for r in csv.DictReader(l for l in f if not l.startswith("#"))]


def _med(v):
    v = sorted(x for x in v if math.isfinite(x))
    return v[len(v) // 2] if v else float("nan")


def classify_settling(tag, steady):
    """Decide, from the committed transient, WHY a case did or did not settle.

    This is the settling criterion the data justifies, and it is applied here at
    analysis time rather than in the runner, because it was derived FROM these
    histories. The runner's own `oscillatory` stop is a drift test, and this
    sweep showed why a drift test is the wrong discriminator: the least-squares
    trend through a 60-sample window of a limit cycle is itself large and noisy
    (M = 3 held drift_rel ~ 1.4e-2 for 105 flow-throughs), so the drift stop
    never fired and the case ended on its budget cap instead. What separates
    "needs longer" from "will never settle" is whether the OSCILLATION AMPLITUDE
    and the WHOLE-FIELD RESIDUAL are decaying. Both are in the history file.

    Returns a dict with the measured settling time, the two decay ratios, and
    one of:
        PLATEAU      the peak-to-peak gate was met; `ft_settle` says when
        DECAYING     not settled, but osc_rel and/or resid_rho still falling:
                     more time would finish it, and `ft_needed` estimates how
                     much from the measured e-folding
        LIMIT-CYCLE  not settled and NEITHER decaying: more time cannot help
        CUT-SHORT    not settled, and the record is too short to say which --
                     the case stopped at or before the MIN_FLOWTHROUGHS floor,
                     so there is no post-floor half-to-half ratio to measure.
                     This is NOT a limit cycle; claiming one here would be an
                     unearned positive claim about the cause.
        NO-DATA      no transient record
    """
    out = {"kind": "NO-DATA", "ft_total": float("nan"), "ft_settle": float("nan"),
           "osc_ratio": float("nan"), "resid_ratio": float("nan"),
           "osc_efold_ft": float("nan"), "ft_needed": float("nan"),
           "osc_last": float("nan"), "resid_last": float("nan")}
    rows = read_history(tag)
    if not rows:
        return out
    ft = [float(r["flowthroughs"]) for r in rows]
    osc = [float(r["osc_rel"]) for r in rows]
    ptp = [float(r["ptp_rel"]) for r in rows]
    res = [float(r["resid_rho"]) for r in rows]
    out["ft_total"] = ft[-1]
    out["osc_last"] = osc[-1]
    out["resid_last"] = res[-1]
    if steady:
        out["kind"] = "PLATEAU"
        for f_, p_ in zip(ft, ptp):
            if math.isfinite(p_) and p_ <= STEADY_PTP_TOL and f_ >= MIN_FLOWTHROUGHS:
                out["ft_settle"] = f_
                break
    # decay ratios over the post-floor record, split in half
    tail = [i for i, f_ in enumerate(ft) if f_ >= MIN_FLOWTHROUGHS]
    if len(tail) >= 8:
        mid = tail[len(tail) // 2]
        a, b = tail[0], tail[-1]
        o1, o2 = _med(osc[a:mid]), _med(osc[mid:b + 1])
        r1, r2 = _med(res[a:mid]), _med(res[mid:b + 1])
        if o1 > 0:
            out["osc_ratio"] = o2 / o1
        if r1 > 0:
            out["resid_ratio"] = r2 / r1
        span = ft[b] - ft[a]
        if math.isfinite(out["osc_ratio"]) and 0 < out["osc_ratio"] < 1:
            # e-folding of osc_rel, from the half-to-half ratio over span/2
            out["osc_efold_ft"] = (0.5 * span) / math.log(1.0 / out["osc_ratio"])
            if not steady and o2 > STEADY_PTP_TOL:
                out["ft_needed"] = ft[b] + out["osc_efold_ft"] * math.log(
                    o2 / STEADY_PTP_TOL)
    if not steady:
        # Both ratios non-finite means the post-floor record was too short to
        # split, so NOTHING was measured about decay. The negated-comparison
        # idiom used below is the right conservatism for the steadiness GATE (a
        # NaN must never clear it) but it is the wrong idiom for attributing a
        # CAUSE: `not (nan < 0.7)` is True, which would silently promote "no
        # evidence" to "measured not to be decaying". Separate case.
        if not (math.isfinite(out["osc_ratio"])
                or math.isfinite(out["resid_ratio"])):
            out["kind"] = "CUT-SHORT"
        else:
            no_osc_decay = not (out["osc_ratio"] < NO_DECAY)
            no_res_decay = not (out["resid_ratio"] < NO_DECAY)
            out["kind"] = ("LIMIT-CYCLE" if (no_osc_decay and no_res_decay)
                           else "DECAYING")
    return out


def billig_delta_over_r(m):
    return 0.386 * math.exp(4.67 / (m * m))


# Billig's Eq. (5) vertex curvature and Eq. (1) shape hyperbola are deliberately
# NOT implemented: this benchmark gates the standoff only, and the shock-shape
# comparison is the next rung. See the module docstring under SCOPE.


def missing_case_reason(tag):
    """Why case `tag` produced no `data/case_<tag>` row, and where that was read.

    A cross-check that died before writing a row has no case row and no case
    JSON -- its only record is the `CASE-STATUS:` line the binary prints on its
    way out (main.rs: "NONPHYSICAL  (negative or non-finite state)").  That line
    lands in `logs/<tag>.log`, which is `.gitignored`, because the streamed
    solver logs are raw run output and not the benchmark's evidence.

    That is a reproducibility hole: run `graph` in a fresh clone and the reason
    silently degrades from a measured RESULT about that scheme to "not run",
    which is a different and weaker claim.  So the reason is persisted into the
    TRACKED file `data/status_<tag>.txt` the first time it is read off a log,
    and read back from there when the log is gone.  The log always wins when
    both exist, so a re-run overwrites a stale status file rather than being
    masked by it.

    Returns `(why, source)`.
    """
    log = os.path.join(SCRIPT_DIR, "logs", f"{tag}.log")
    status_path = os.path.join(DATA_DIR, f"status_{tag}.txt")
    if os.path.exists(log):
        why = "no case row written; log present but gives no reason"
        try:
            with open(log, errors="replace") as lf:
                for line in lf:
                    if line.startswith("CASE-STATUS:"):
                        why = line.split(":", 1)[1].strip()
        except OSError:
            pass
        try:
            os.makedirs(DATA_DIR, exist_ok=True)
            with open(status_path, "w") as f:
                f.write(
                    "# Durable record of a case that produced NO case row.\n"
                    "# Written by sweep.py graph from the (gitignored) streamed\n"
                    "# log logs/%s.log, so that `graph` in a fresh clone still\n"
                    "# reports this scheme's measured outcome instead of\n"
                    "# downgrading it to \"not run\".  Regenerated whenever the\n"
                    "# log is present; the log always wins.\n"
                    "tag=%s\n"
                    "host=%s\n"
                    "case_status=%s\n"
                    % (tag, tag, os.environ.get("MAC_RUN_HOST", "unknown"), why)
                )
        except OSError:
            pass
        return why, "log"
    if os.path.exists(status_path):
        why = None
        try:
            with open(status_path, errors="replace") as f:
                for line in f:
                    if line.startswith("case_status="):
                        why = line.split("=", 1)[1].strip()
        except OSError:
            pass
        if why:
            return why, "status-file"
    return "no case row, no log and no committed status; not run", "none"


def cmd_graph(args):
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        bench_py = os.environ.get("BENCH_PYTHON",
                                  os.path.expanduser("~/.venvs/bench/bin/python3"))
        if os.path.exists(bench_py) and os.path.realpath(sys.executable) != \
                os.path.realpath(bench_py):
            print(f"[graph] matplotlib/numpy missing; re-exec under {bench_py}")
            os.execv(bench_py, [bench_py, os.path.abspath(__file__)] + sys.argv[1:])
        print("[graph] FATAL: numpy + matplotlib are required and $BENCH_PYTHON "
              "was not usable", file=sys.stderr)
        return 1

    os.makedirs(PLOT_DIR, exist_ok=True)
    rows = read_cases()
    if not rows:
        print(f"[graph] FATAL: no case CSVs in {DATA_DIR}; run `sweep.py start` first",
              file=sys.stderr)
        return 1

    # SINGLE-HOST GATE. A grid-convergence ladder compares two Richardson
    # extrapolations at the 2% level; nothing in that comparison bounds a
    # last-bits libm/FMA difference between two machines, so a ladder assembled
    # from more than one host is not a ladder. The first run of this benchmark
    # mixed aarch64-darwin and x86_64-linux rows, which is why this is a hard
    # refusal and not a warning.
    hosts = sorted({r.get("host", "?") for r in rows.values()})
    arches = sorted({r.get("arch", "?") for r in rows.values()})
    targets = sorted({r.get("target", "?") for r in rows.values()})
    if len(hosts) != 1 or len(targets) != 1 or len(arches) != 1:
        print(f"[graph] FATAL: the case rows come from {len(hosts)} hosts {hosts} / "
              f"{len(arches)} arches {arches} / "
              f"{len(targets)} targets {targets}. A grid-convergence ladder must come "
              f"from ONE machine. Delete {DATA_DIR} and re-run `sweep.py start` "
              f"(which dispatches a single `mac-run` job to a single host).",
              file=sys.stderr)
        return 1
    RUN_HOST, RUN_ARCH, RUN_TARGET = hosts[0], arches[0], targets[0]
    # Every derived CSV below repeats host, arch and target on EVERY row, not
    # just in a banner: a row lifted out of one of these files into another
    # table has to carry its own provenance, which is the thing the repo's
    # record audit could not establish for this benchmark before.
    print(f"[graph] all {len(rows)} case rows from host {RUN_HOST} "
          f"({RUN_ARCH}, {RUN_TARGET})")
    caps = sorted({r.get("step_cap", "?") for r in rows.values()})
    print(f"[graph] declared step caps present in the case rows: {caps}")

    # ── per-Mach grid study on the primary scheme ───────────────────────────
    summary = []
    for m in MACHS:
        deltas, flags = {}, {}
        for r in GRIDS:
            row = rows.get(tag_of(m, r, PRIMARY))
            if row is None:
                continue
            d = fnum(row, "delta_over_r_meas")
            if math.isfinite(d):
                deltas[r] = d
            flags[r] = {
                "steady": row.get("steady") == "true",
                "carb": row.get("carbuncle_suspect") == "true",
                "rough": fnum(row, "rough_cells"),
                "rough_tol": fnum(row, "rough_tol_derived"),
                "rough_ratio": fnum(row, "rough_over_floor"),
                "floor": fnum(row, "quant_rough_cells"),
                "geom": fnum(row, "geom_rough_cells"),
                "w_cells": fnum(row, "w_cells_med"),
                "asym": fnum(row, "asym_cells"),
                "steps": fnum(row, "steps"),
                "ptp": fnum(row, "ptp_rel"),
                "drift": fnum(row, "drift_rel"),
                "osc": fnum(row, "osc_rel"),
                "stop": row.get("stop_reason", "?"),
                "ft": fnum(row, "flowthroughs"),
                "wall_s": fnum(row, "wall_s"),
                "step_cap": row.get("step_cap", "?"),
                "host": row.get("host", "?"),
                "arch": row.get("arch", "?"),
                "target": row.get("target", "?"),
            }
            flags[r]["settle"] = classify_settling(tag_of(m, r, PRIMARY),
                                                   flags[r]["steady"])
        billig = billig_delta_over_r(m)
        gs = grid_study(deltas)
        p, f_exact = gs["p_fine"], gs["rich_fine"]
        e_fine, gci = gs["e_fine"], gs["gci"]
        d_fine = deltas.get(FINEST, float("nan"))
        rel = d_fine / billig - 1.0 if math.isfinite(d_fine) else float("nan")
        rel_rich = f_exact / billig - 1.0 if math.isfinite(f_exact) else float("nan")

        n_missing = [r for r in GRIDS if r not in deltas]
        fine_flag = flags.get(FINEST, {})
        grid_converged = (
            gs["monotone"] and gs["order_consistent"] and gs["rich_consistent"]
            and math.isfinite(p) and ORDER_SANE[0] <= p <= ORDER_SANE[1]
        )
        all_steady = all(f.get("steady") for f in flags.values()) and not n_missing
        carb_clean = not fine_flag.get("carb", True)

        if n_missing:
            verdict, why = "WITHHELD", f"missing grids {n_missing}"
        elif not all_steady:
            bits = []
            for r in GRIDS:
                fl = flags[r]
                if fl["steady"]:
                    continue
                st = fl["settle"]
                extra = ""
                if st["kind"] == "LIMIT-CYCLE":
                    extra = (f"LIMIT CYCLE: osc_rel {st['osc_last']:.1e} with "
                             f"amplitude ratio {st['osc_ratio']:.2f} and residual "
                             f"ratio {st['resid_ratio']:.2f} over the post-floor "
                             f"record -- neither decaying, so more time cannot "
                             f"produce a value")
                elif st["kind"] == "CUT-SHORT":
                    extra = (f"CUT SHORT at the {MIN_FLOWTHROUGHS:g}-flow-through "
                             f"floor, so there is NO post-floor record to measure "
                             f"decay on: whether more time would settle it is "
                             f"UNKNOWN, not answered either way")
                elif st["kind"] == "DECAYING":
                    extra = (f"still DECAYING (osc_rel ratio {st['osc_ratio']:.2f}, "
                             f"e-folding {st['osc_efold_ft']:.0f} flow-throughs, "
                             f"would need ~{st['ft_needed']:.0f})")
                bits.append(
                    f"R/dx={r} stopped '{fl['stop']}' after {fl['ft']:.1f} flow-throughs "
                    f"(ptp {fl['ptp']:.1e}, osc {fl['osc']:.1e}){'; ' + extra if extra else ''}")
            why = "never reached a steady plateau: " + "; ".join(bits)
            # Steadiness is checked before the carbuncle because an unconverged
            # field cannot be diagnosed -- but if the carbuncle flags are
            # already up, the steadiness failure is NOT the load-bearing reason
            # and the recorded reason must say so, or a reader will conclude
            # that more wall clock would have produced a value.
            carb_rungs = [r for r in GRIDS if flags.get(r, {}).get("carb")]
            if carb_rungs:
                why += (f". NOTE this is not the load-bearing reason: the "
                        f"carbuncle flags are already up at R/dx = {carb_rungs} "
                        f"(finest: rough {fine_flag.get('rough', float('nan')):.3f} "
                        f"cells = {fine_flag.get('rough_ratio', float('nan')):.2f}x "
                        f"the measured locator floor, asym "
                        f"{fine_flag.get('asym', float('nan')):.3f} cells vs tol "
                        f"{CARB_ASYM_TOL}), so no amount of extra wall clock "
                        f"could have produced a reportable value")
            verdict = "WITHHELD"
        elif not carb_clean:
            verdict, why = ("WITHHELD",
                            f"carbuncle flags on the finest grid: rough="
                            f"{fine_flag['rough']:.3f} cells = "
                            f"{fine_flag['rough_ratio']:.2f}x the measured locator floor "
                            f"({fine_flag['floor']:.3f}), derived tol "
                            f"{fine_flag['rough_tol']:.3f}; asym={fine_flag['asym']:.3f} "
                            f"cells vs tol {CARB_ASYM_TOL}")
        elif not grid_converged:
            bits = []
            if not gs["monotone"]:
                bits.append("refinement not monotone")
            if not gs["order_consistent"]:
                bits.append(f"observed order unstable "
                            f"(p_coarse={gs['p_coarse']:.2f}, p_fine={p:.2f})")
            if not gs["rich_consistent"]:
                bits.append(f"Richardson limit moved "
                            f"{abs(gs['rich_fine'] / gs['rich_coarse'] - 1):.2%} "
                            f"when the finest grid was added")
            if math.isfinite(p) and not (ORDER_SANE[0] <= p <= ORDER_SANE[1]):
                bits.append(f"implausible observed order p={p:.2f}")
            verdict, why = "WITHHELD", "not grid-converged: " + "; ".join(bits or
                                                                         ["degenerate"])
        elif abs(rel_rich) <= BAND_REL:
            verdict, why = ("PASS",
                            f"Richardson limit {rel_rich:+.2%} within +/-{BAND_REL:.0%} "
                            f"(finest grid {rel:+.2%}, GCI {gci:.2%})")
        else:
            verdict, why = ("FAIL",
                            f"Richardson limit {rel_rich:+.2%} outside +/-{BAND_REL:.0%} "
                            f"(finest grid {rel:+.2%}, GCI {gci:.2%})")

        summary.append({
            "mach": m, "billig": billig, "deltas": deltas, "d_fine": d_fine,
            "order": p, "richardson": f_exact, "e_fine": e_fine, "gci": gci,
            "rel": rel, "rel_rich": rel_rich, "verdict": verdict, "why": why,
            "flags": flags, "gs": gs,
        })

    # ── cross-checks ────────────────────────────────────────────────────────
    #
    # A cross-check case that produced NO case row is NOT the same as a
    # cross-check that was not run, and it must not render as a blank cell. The
    # most likely reason for a missing row is that the run went non-physical and
    # exited before writing one, which is a RESULT about that scheme. Those tags
    # are collected here and reported by name.
    xchecks = []
    xcheck_missing = []
    for name in SCHEMES:
        for m in XCHECK_MACHS:
            tag = tag_of(m, XCHECK_GRID, name)
            row = rows.get(tag)
            if row is None:
                why, _src = missing_case_reason(tag)
                xcheck_missing.append({"scheme": name, "mach": m, "tag": tag,
                                       "why": why})
                continue
            xchecks.append({
                "scheme": name, "mach": m,
                "delta": fnum(row, "delta_over_r_meas"),
                "billig": billig_delta_over_r(m),
                "rel": fnum(row, "rel_err"),
                "steady": row.get("steady") == "true",
                "stop": row.get("stop_reason", "?"),
                "carb": row.get("carbuncle_suspect") == "true",
                "rough": fnum(row, "rough_cells"),
                "floor": fnum(row, "quant_rough_cells"),
                "ratio": fnum(row, "rough_over_floor"),
                "tol": fnum(row, "rough_tol_derived"),
                "asym": fnum(row, "asym_cells"),
            })

    # ── summary CSV ─────────────────────────────────────────────────────────
    sum_path = os.path.join(DATA_DIR, "summary.csv")
    with open(sum_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["host", "arch", "target", "mach", "billig_delta_over_r"]
                   + [f"delta_over_r_r{r}" for r in GRIDS]
                   + ["order_coarse_triplet", "order_fine_triplet",
                      "richardson_coarse_triplet", "richardson_fine_triplet",
                      "fine_grid_change", "gci_fine", "monotone",
                      "order_consistent", "richardson_consistent",
                      "rel_err_finest", "rel_err_richardson",
                      "steady_all_grids", "stop_reason_finest",
                      "step_cap_finest",
                      "carbuncle_suspect_finest", "rough_cells_finest",
                      "quant_rough_cells_finest", "rough_over_floor_finest",
                      "rough_tol_derived_finest", "asym_cells_finest",
                      "verdict", "reason"])
        for s in summary:
            ff = s["flags"].get(FINEST, {})
            gs = s["gs"]
            w.writerow([RUN_HOST, RUN_ARCH, RUN_TARGET, s["mach"], f"{s['billig']:.6f}"]
                       + [f"{s['deltas'].get(r, float('nan')):.6f}" for r in GRIDS]
                       + [f"{gs['p_coarse']:.4f}", f"{gs['p_fine']:.4f}",
                          f"{gs['rich_coarse']:.6f}", f"{gs['rich_fine']:.6f}",
                          f"{s['e_fine']:.6e}", f"{s['gci']:.6e}",
                          gs["monotone"], gs["order_consistent"],
                          gs["rich_consistent"],
                          f"{s['rel']:.6e}", f"{s['rel_rich']:.6e}",
                          all(x.get("steady") for x in s["flags"].values()),
                          ff.get("stop", "?"),
                          ff.get("step_cap", "?"),
                          ff.get("carb"), f"{ff.get('rough', float('nan')):.4f}",
                          f"{ff.get('floor', float('nan')):.4f}",
                          f"{ff.get('rough_ratio', float('nan')):.3f}",
                          f"{ff.get('rough_tol', float('nan')):.4f}",
                          f"{ff.get('asym', float('nan')):.4f}",
                          s["verdict"], s["why"]])
    print(f"[graph] wrote {sum_path}")

    xs_path = os.path.join(DATA_DIR, "crosschecks.csv")
    with open(xs_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["host", "arch", "target", "scheme", "mach", "cells_per_radius",
                    "delta_over_r", "billig_delta_over_r", "rel_err", "steady",
                    "stop_reason", "carbuncle_suspect", "rough_cells",
                    "quant_rough_cells", "rough_over_floor", "rough_tol_derived",
                    "asym_cells"])
        for x in xchecks:
            w.writerow([RUN_HOST, RUN_ARCH, RUN_TARGET, x["scheme"], x["mach"], XCHECK_GRID,
                        f"{x['delta']:.6f}", f"{x['billig']:.6f}", f"{x['rel']:.6e}",
                        x["steady"], x["stop"], x["carb"], f"{x['rough']:.4f}",
                        f"{x['floor']:.4f}", f"{x['ratio']:.3f}", f"{x['tol']:.4f}",
                        f"{x['asym']:.4f}"])
        for mm_ in xcheck_missing:
            w.writerow([RUN_HOST, RUN_ARCH, RUN_TARGET, mm_["scheme"], mm_["mach"],
                        XCHECK_GRID, "", f"{billig_delta_over_r(mm_['mach']):.6f}",
                        "", "false", mm_["why"], "", "", "", "", "", ""])
    print(f"[graph] wrote {xs_path}")

    # ── settling table: the evidence for the settling criterion ────────────
    set_path = os.path.join(DATA_DIR, "settling.csv")
    with open(set_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["host", "arch", "target", "mach", "cells_per_radius", "steady",
                    "stop_reason", "step_cap", "flowthroughs_run",
                    "flowthroughs_to_plateau",
                    "osc_rel_final", "osc_amplitude_ratio", "resid_rho_final",
                    "resid_ratio", "osc_efold_flowthroughs",
                    "flowthroughs_projected", "classification"])
        for s_ in summary:
            for r in GRIDS:
                fl = s_["flags"].get(r)
                if not fl:
                    continue
                st = fl["settle"]
                w.writerow([RUN_HOST, RUN_ARCH, RUN_TARGET, s_["mach"], r,
                            fl["steady"],
                            fl["stop"], fl["step_cap"], f"{st['ft_total']:.2f}",
                            f"{st['ft_settle']:.2f}", f"{st['osc_last']:.6e}",
                            f"{st['osc_ratio']:.4f}", f"{st['resid_last']:.6e}",
                            f"{st['resid_ratio']:.4f}", f"{st['osc_efold_ft']:.2f}",
                            f"{st['ft_needed']:.2f}", st["kind"]])
    print(f"[graph] wrote {set_path}")

    # ── plots ───────────────────────────────────────────────────────────────
    C_REF = "#1b1b1b"
    C_GRID = ["#9ecae1", "#5b9bd5", "#2166ac", "#0b3d66"]
    C_BAND = "#cfe3f3"
    C_FAIL = "#b2182b"
    C_WITHHELD = "#d98b00"

    def verdict_color(v):
        return {"PASS": "#1a7f37", "FAIL": C_FAIL, "WITHHELD": C_WITHHELD}[v]

    # 1. standoff vs Mach
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    mm = np.linspace(min(MACHS) - 0.8, max(MACHS) + 0.8, 300)
    bb = np.array([billig_delta_over_r(x) for x in mm])
    ax.plot(mm, bb, "-", color=C_REF, lw=1.8, label="Billig (1967) correlation")
    ax.fill_between(mm, bb * (1 - BAND_REL), bb * (1 + BAND_REL), color=C_BAND,
                    alpha=0.8, lw=0, label=f"pass band ±{BAND_REL:.0%}")
    for ci, r in enumerate(GRIDS):
        xs_ = [s["mach"] for s in summary if r in s["deltas"]]
        ys_ = [s["deltas"][r] for s in summary if r in s["deltas"]]
        ax.plot(xs_, ys_, "o--", ms=4.5, lw=0.9, color=C_GRID[ci], alpha=0.9,
                label=f"measured, R/dx = {r}")
    for s in summary:
        if math.isfinite(s["richardson"]):
            ax.plot([s["mach"]], [s["richardson"]], marker="*", ms=12,
                    color=verdict_color(s["verdict"]), ls="none", zorder=5,
                    label="Richardson limit (verdict colour)"
                    if s is summary[0] else None)
    ax.set_xlabel("freestream Mach number $M_\\infty$")
    ax.set_ylabel("standoff $\\Delta/R$")
    ax.set_title("Billig bow-shock standoff, M = "
                 + ", ".join(f"{m:g}" for m in MACHS)
                 + " — 2-D cylinder, ghost-cell IBM\nmeasured from the "
                 "stagnation-line density-gradient maximum\n"
                 f"host {RUN_HOST} ({RUN_TARGET})\nthe correlation is a curve; "
                 "only the marked Mach numbers were run", fontsize=9)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, ncol=2)
    fig.tight_layout()
    p1 = os.path.join(PLOT_DIR, "standoff_vs_mach.png")
    fig.savefig(p1, dpi=140)
    plt.close(fig)
    print(f"[graph] wrote {p1}")

    # 2. grid convergence
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.3))
    ax = axes[0]
    for s in summary:
        rs = sorted(s["deltas"])
        if not rs:
            continue
        ax.plot([1.0 / r for r in rs], [s["deltas"][r] for r in rs], "o-", ms=4,
                label=f"M = {s['mach']:g}")
        if math.isfinite(s["richardson"]):
            ax.plot([0.0], [s["richardson"]], "*", ms=11, color="k")
    ax.set_xlabel("$\\Delta x / R$")
    ax.set_ylabel("$\\Delta/R$")
    ax.set_title("grid refinement (★ = Richardson limit at $\\Delta x\\to 0$)",
                 fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    for s in summary:
        rs = sorted(s["deltas"])
        if not math.isfinite(s["richardson"]) or len(rs) < 3:
            continue
        h = np.array([1.0 / r for r in rs])
        err = np.array([abs(s["deltas"][r] - s["richardson"]) for r in rs])
        good = err > 0
        ax.loglog(h[good], err[good], "o-", ms=4,
                  label=f"M = {s['mach']:g}  (p = {s['order']:.2f})")
    # Reference slopes, anchored on the coarsest-grid error of the first Mach
    # point that has one, so they sit alongside the data rather than off-scale.
    anchor = next((abs(s["deltas"][min(s["deltas"])] - s["richardson"])
                   for s in summary
                   if s["deltas"] and math.isfinite(s["richardson"])), None)
    if anchor:
        hh = np.array([1.0 / GRIDS[0], 1.0 / GRIDS[-1]])
        ax.loglog(hh, anchor * hh / hh[0], "k--", lw=1, label="slope 1")
        ax.loglog(hh, anchor * (hh / hh[0]) ** 2, "k:", lw=1, label="slope 2")
    ax.set_xlabel("$\\Delta x / R$")
    ax.set_ylabel("$|\\Delta/R - (\\Delta/R)_{\\rm Richardson}|$")
    ax.set_title("observed order of the standoff measurement", fontsize=10)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    p2 = os.path.join(PLOT_DIR, "grid_convergence.png")
    fig.savefig(p2, dpi=140)
    plt.close(fig)
    print(f"[graph] wrote {p2}")

    # (There is no shock-shape plot. Billig's hyperbola comparison is the next
    # rung, not this one -- see the README. The measured front IS written out,
    # per row, to data/shape_<tag>.csv, because the carbuncle diagnostics and
    # the locator's measured quantisation floor are computed from it; it is just
    # not compared to anything here.)

    # 4. standoff history (the steadiness evidence)
    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    for i, m in enumerate(MACHS):
        hist = os.path.join(DATA_DIR, f"history_{tag_of(m, FINEST, PRIMARY)}.csv")
        if not os.path.exists(hist):
            continue
        st, dd = [], []
        with open(hist, newline="") as f:
            for row in csv.DictReader(l for l in f if not l.startswith("#")):
                st.append(float(row["step"]))
                dd.append(float(row["delta_over_r"]))
        b = billig_delta_over_r(m)
        ax.plot(st, np.array(dd) / b, "-", lw=1.1, label=f"M = {m:g}")
    ax.axhline(1.0, color=C_REF, lw=1.2)
    ax.axhspan(1 - BAND_REL, 1 + BAND_REL, color=C_BAND, alpha=0.7, lw=0)
    ax.set_xlabel("RK3 step")
    ax.set_ylabel("$(\\Delta/R) / (\\Delta/R)_{\\rm Billig}$")
    ax.set_ylim(0.0, 2.0)
    ax.set_title(f"standoff transient to a steady plateau, R/dx = {FINEST}\n"
                 "a run that never flattens is reported UNSTEADY, not averaged",
                 fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    p4 = os.path.join(PLOT_DIR, "standoff_history.png")
    fig.savefig(p4, dpi=140)
    plt.close(fig)
    print(f"[graph] wrote {p4}")

    # 5. carbuncle diagnostics + scheme cross-check
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.1))
    ax = axes[0]
    w = 0.2
    for ci, r in enumerate(GRIDS):
        xs_ = np.arange(len(MACHS)) + (ci - 1.5) * w
        ratio = [summary[i]["flags"].get(r, {}).get("rough_ratio", float("nan"))
                 for i in range(len(MACHS))]
        ax.bar(xs_, ratio, width=w, color=C_GRID[ci], label=f"R/dx = {r}")
    ax.axhline(1.0, color=C_REF, lw=1.0, label="the measured floor itself")
    ax.axhline(CARB_ROUGH_MARGIN, color=C_FAIL, lw=1.2, ls="--",
               label=f"flag threshold ({CARB_ROUGH_MARGIN:g} x floor)")
    ax.set_xticks(np.arange(len(MACHS)))
    ax.set_xticklabels([f"{m:g}" for m in MACHS])
    ax.set_xlabel("$M_\\infty$")
    ax.set_ylabel("front roughness / measured locator floor")
    ax.set_yscale("log")
    ax.set_title("carbuncle diagnostic, in units of the per-case locator\n"
                 "quantisation floor measured on a synthetic smooth front",
                 fontsize=10)
    ax.grid(alpha=0.25, axis="y", which="both")
    ax.legend(fontsize=7)

    ax = axes[1]
    marks = {"hllc_fo": "o", "rusanov_fo": "s", "hllc_muscl": "^"}
    for name in SCHEMES:
        pts = [x for x in xchecks if x["scheme"] == name]
        if not pts:
            continue
        pts.sort(key=lambda x: x["mach"])
        ax.plot([p_["mach"] for p_ in pts], [100 * p_["rel"] for p_ in pts],
                marks[name] + "-", ms=5, lw=1.0, label=name)
        for p_ in pts:
            if p_["carb"] or not p_["steady"]:
                ax.plot([p_["mach"]], [100 * p_["rel"]], "x", ms=11, color=C_FAIL,
                        mew=2)
    ax.axhspan(-100 * BAND_REL, 100 * BAND_REL, color=C_BAND, alpha=0.7, lw=0,
               label=f"±{BAND_REL:.0%} band")
    ax.axhline(0.0, color=C_REF, lw=1.0)
    ax.set_xlabel("$M_\\infty$")
    ax.set_ylabel("$\\Delta_{\\rm meas}/\\Delta_{\\rm Billig} - 1$  [%]")
    ax.set_title(f"scheme cross-check at R/dx = {XCHECK_GRID}\n"
                 "(red ×: UNSTEADY or carbuncle-flagged — not a clean point)",
                 fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    p5 = os.path.join(PLOT_DIR, "carbuncle_and_scheme.png")
    fig.savefig(p5, dpi=140)
    plt.close(fig)
    print(f"[graph] wrote {p5}")

    # 6. settling diagnostics — the evidence for the steadiness criterion
    #
    # Three channels, two resolutions. The question these panels answer is the
    # one the first run of this benchmark could not: when Delta(t) will not
    # flatten, is the transient still finishing (longer settling needed) or has
    # the solution converged onto a bounded oscillation fed by the subsonic base
    # region (no amount of extra time will produce a value)? The whole-field
    # density residual decides it: a finishing transient drives it down
    # monotonically; a limit cycle leaves it on a plateau. The base pressure says
    # where the oscillation lives.
    rows_r = [20, FINEST]
    fig, axes = plt.subplots(len(rows_r), 3, figsize=(13.2, 3.5 * len(rows_r)),
                             squeeze=False)
    for ri, r in enumerate(rows_r):
        for m in MACHS:
            hist = os.path.join(DATA_DIR, f"history_{tag_of(m, r, PRIMARY)}.csv")
            if not os.path.exists(hist):
                continue
            ft, dd, pb, rr = [], [], [], []
            with open(hist, newline="") as f:
                for row in csv.DictReader(l for l in f if not l.startswith("#")):
                    try:
                        ft.append(float(row["flowthroughs"]))
                        dd.append(float(row["delta_over_r"]))
                        pb.append(float(row["p_base_over_p_inf"]))
                        rr.append(float(row["resid_rho"]))
                    except (ValueError, KeyError):
                        continue
            ft = np.array(ft)
            lbl = f"M = {m:g}"
            axes[ri][0].plot(ft, np.array(dd) / billig_delta_over_r(m), lw=1.0,
                             label=lbl)
            axes[ri][1].plot(ft, pb, lw=1.0, label=lbl)
            rr = np.array(rr)
            ok = np.isfinite(rr) & (rr > 0)
            axes[ri][2].semilogy(ft[ok], rr[ok], lw=1.0, label=lbl)
        axes[ri][0].axhline(1.0, color=C_REF, lw=1.0)
        axes[ri][0].axhspan(1 - BAND_REL, 1 + BAND_REL, color=C_BAND, alpha=0.7, lw=0)
        axes[ri][0].axvline(MIN_FLOWTHROUGHS, color=C_WITHHELD, ls=":", lw=1.1)
        axes[ri][0].set_ylim(0.6, 2.0)
        axes[ri][0].set_ylabel(f"R/$\\Delta x$ = {r}\n"
                               "$(\\Delta/R)/(\\Delta/R)_{\\rm Billig}$")
        axes[ri][0].set_title("stagnation-line standoff", fontsize=9)
        axes[ri][1].axvline(MIN_FLOWTHROUGHS, color=C_WITHHELD, ls=":", lw=1.1)
        axes[ri][1].set_ylabel("$p_{\\rm base}/p_\\infty$")
        # matplotlib mathtext knows \\leq, not \\le.
        axes[ri][1].set_title("base-region pressure, $x\\in(R,1.25R]$, "
                              "$|y|\\leq 0.5R$", fontsize=9)
        axes[ri][2].axvline(MIN_FLOWTHROUGHS, color=C_WITHHELD, ls=":", lw=1.1)
        axes[ri][2].set_ylabel("RMS $d(\\rho/\\rho_\\infty)/d(tu_\\infty/R)$")
        axes[ri][2].set_title("whole-field density residual", fontsize=9)
        for k in range(3):
            axes[ri][k].set_xlabel("domain flow-throughs")
            axes[ri][k].grid(alpha=0.25, which="both")
        axes[ri][0].legend(fontsize=7, ncol=2)
        notes = []
        for s_ in summary:
            fl = s_["flags"].get(r)
            if not fl:
                continue
            st = fl["settle"]
            if st["kind"] == "PLATEAU":
                notes.append(f"M{s_['mach']:g}: plateau at {st['ft_settle']:.0f} ft")
            elif st["kind"] == "LIMIT-CYCLE":
                notes.append(f"M{s_['mach']:g}: LIMIT CYCLE (osc ratio "
                             f"{st['osc_ratio']:.2f})")
            elif st["kind"] == "DECAYING":
                notes.append(f"M{s_['mach']:g}: decaying, needs ~"
                             f"{st['ft_needed']:.0f} ft")
            elif st["kind"] == "CUT-SHORT":
                notes.append(f"M{s_['mach']:g}: cut short at "
                             f"{st['ft_total']:.1f} ft -- not classifiable")
        if notes:
            axes[ri][2].text(0.98, 0.98, "\n".join(notes), transform=
                             axes[ri][2].transAxes, ha="right", va="top",
                             fontsize=6.5, bbox=dict(boxstyle="round",
                                                     fc="white", alpha=0.75,
                                                     lw=0.4))
    fig.suptitle("settling diagnostics (dotted: the "
                 f"{MIN_FLOWTHROUGHS:g}-flow-through floor) — "
                 f"host {RUN_HOST} ({RUN_TARGET})", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    p6 = os.path.join(PLOT_DIR, "settling_diagnostics.png")
    fig.savefig(p6, dpi=140)
    plt.close(fig)
    print(f"[graph] wrote {p6}")

    # 7. where the carbuncle roughness tolerance comes from
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.1))
    ax = axes[0]
    for s_ in summary:
        rs = [r for r in GRIDS if r in s_["flags"]]
        if not rs:
            continue
        ax.plot([1.0 / r for r in rs],
                [s_["flags"][r]["floor"] for r in rs], "o-", ms=4,
                label=f"M = {s_['mach']:g} floor")
        ax.plot([1.0 / r for r in rs],
                [s_["flags"][r]["rough"] for r in rs], "s--", ms=4, alpha=0.65,
                label=f"M = {s_['mach']:g} measured")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("$\\Delta x / R$")
    ax.set_ylabel("front roughness metric [cells]")
    ax.set_title("measured locator quantisation floor (circles) vs the\n"
                 "roughness actually measured on the solution (squares)",
                 fontsize=9)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=6, ncol=2)

    ax = axes[1]
    for s_ in summary:
        rs = [r for r in GRIDS if r in s_["flags"]]
        if not rs:
            continue
        ax.plot([1.0 / r for r in rs], [s_["flags"][r]["w_cells"] for r in rs],
                "o-", ms=4, label=f"M = {s_['mach']:g}")
    ax.set_xscale("log")
    ax.set_xlabel("$\\Delta x / R$")
    ax.set_ylabel("captured front thickness [cells]")
    ax.set_title("the quantity the floor depends on: how many cells the\n"
                 "scheme spreads the shock over, measured per case", fontsize=9)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7)
    fig.tight_layout()
    p7 = os.path.join(PLOT_DIR, "roughness_floor.png")
    fig.savefig(p7, dpi=140)
    plt.close(fig)
    print(f"[graph] wrote {p7}")

    # ── verdict table ───────────────────────────────────────────────────────
    print()
    print("Billig bow-shock standoff — 2-D cylinder, perfect gas, ghost-cell IBM")
    print(f"host: {RUN_HOST} ({RUN_TARGET}) — every row, one machine, one mac-run job")
    print(f"primary scheme: {PRIMARY}   grids R/dx = {GRIDS}   band ±{BAND_REL:.0%}")
    print(f"grid-convergence gate: monotone refinement, |p_fine - p_coarse| <= "
          f"{ORDER_CONSISTENCY}, and the two Richardson limits within "
          f"{RICH_CONSISTENCY:.0%}")
    print("gated quantity: the Richardson limit (errRich%); the finest-grid "
          "deviation (errFin%) and GCI are reported, not gated.")
    print()
    hdr = (f"{'M':>5}  {'Billig':>8}  " +
           "  ".join(f"{'r=' + str(r):>8}" for r in GRIDS) +
           f"  {'p_c':>5}  {'p_f':>5}  {'Rich.':>8}  {'dfine%':>7}  {'GCI%':>6}  "
           f"{'errFin%':>8}  {'errRich%':>9}  {'verdict':<9} reason")
    print(hdr)
    print("-" * len(hdr))
    for s in summary:
        cells = "  ".join(
            f"{s['deltas'][r]:8.4f}" if r in s["deltas"] else f"{'--':>8}"
            for r in GRIDS)
        print(f"{s['mach']:5g}  {s['billig']:8.4f}  {cells}  "
              f"{s['gs']['p_coarse']:5.2f}  {s['order']:5.2f}  {s['richardson']:8.4f}  "
              f"{100 * s['e_fine']:7.3f}  {100 * s['gci']:6.3f}  "
              f"{100 * s['rel']:+8.2f}  {100 * s['rel_rich']:+9.2f}  "
              f"{s['verdict']:<9} {s['why']}")
    print()
    print("settling, per rung (the evidence for the settling criterion):")
    print(f"{'M':>5} {'R/dx':>5} {'stop':>12} {'ft run':>7} {'plateau':>8} "
          f"{'oscRatio':>9} {'resRatio':>9} {'eFold':>7} {'proj ft':>8}  class")
    for s_ in summary:
        for r in GRIDS:
            fl = s_["flags"].get(r)
            if not fl:
                continue
            st = fl["settle"]
            print(f"{s_['mach']:>5g} {r:>5} {fl['stop']:>12} "
                  f"{st['ft_total']:>7.1f} {st['ft_settle']:>8.1f} "
                  f"{st['osc_ratio']:>9.2f} {st['resid_ratio']:>9.2f} "
                  f"{st['osc_efold_ft']:>7.0f} {st['ft_needed']:>8.0f}  {st['kind']}")
    print(f"  (a ratio >= {NO_DECAY} means the quantity is NOT decaying; "
          f"LIMIT-CYCLE = more time cannot produce a value)")
    print()
    print(f"scheme cross-check at R/dx = {XCHECK_GRID}:")
    for name in SCHEMES:
        pts = sorted([x for x in xchecks if x["scheme"] == name],
                     key=lambda x: x["mach"])
        if not pts:
            continue
        txt = "  ".join(
            f"M{p_['mach']:g}:{100 * p_['rel']:+6.2f}%"
            + ("!" if (p_["carb"] or not p_["steady"]) else " ")
            for p_ in pts)
        print(f"  {name:<12} {txt}")
    for mm_ in xcheck_missing:
        print(f"  {mm_['scheme']:<12} M{mm_['mach']:g}: NO RESULT -- {mm_['why']}")
    print("  (! = UNSTEADY or carbuncle-flagged; reported, not averaged away)")

    # A markdown version of the same table, for pasting into the README's
    # Results section so the prose and the data cannot drift apart.
    md = os.path.join(DATA_DIR, "summary.md")
    with open(md, "w") as f:
        f.write("| M | Billig Δ/R | " + " | ".join(f"R/Δx={r}" for r in GRIDS)
                + " | p (coarse/fine) | Richardson Δ/R | GCI | finest err | "
                  "Richardson err | verdict |\n")
        f.write("|" + "---|" * (8 + len(GRIDS)) + "\n")
        for s in summary:
            cells = " | ".join(
                f"{s['deltas'][r]:.4f}" if r in s["deltas"] else "—" for r in GRIDS)
            f.write(f"| {s['mach']:g} | {s['billig']:.4f} | {cells} | "
                    f"{s['gs']['p_coarse']:.2f} / {s['order']:.2f} | "
                    f"{s['richardson']:.4f} | {100 * s['gci']:.1f}% | "
                    f"{100 * s['rel']:+.2f}% | {100 * s['rel_rich']:+.2f}% | "
                    f"**{s['verdict']}** |\n")
        f.write(f"\nSteadiness and carbuncle diagnostics on the finest grid "
                f"(R/Δx = {FINEST}). The roughness threshold is **not** a "
                f"constant and **not** an estimate: it is {CARB_ROUGH_MARGIN:g} x "
                f"each case's own measured locator quantisation floor, where the "
                f"floor is the same reduction evaluated on a synthetic front that "
                f"is smooth by construction and carries that case's own measured "
                f"standoff, curvature, jump and captured thickness.\n\n")
        f.write("| M | steady | stop | flow-throughs | ptp | drift | osc | "
                "rough [cells] | floor [cells] | rough/floor | derived tol | "
                "asym [cells] | front width [cells] | steps | step cap | "
                "wall [s] (cost only) |\n"
                + "|" + "---|" * 16 + "\n")
        for s in summary:
            ff = s["flags"].get(FINEST, {})
            if not ff:
                continue
            f.write(f"| {s['mach']:g} | {ff['steady']} | `{ff['stop']}` | "
                    f"{ff['ft']:.1f} | {ff['ptp']:.1e} | {ff['drift']:.1e} | "
                    f"{ff['osc']:.1e} | {ff['rough']:.3f} | {ff['floor']:.3f} | "
                    f"{ff['rough_ratio']:.2f}x | {ff['rough_tol']:.3f} | "
                    f"{ff['asym']:.3f} | {ff['w_cells']:.2f} | {ff['steps']:.0f} | "
                    f"{ff['step_cap']} | {ff['wall_s']:.0f} |\n")
        f.write(f"\nEvery row above, and every row of every table in this file, was "
                f"measured on **{RUN_HOST}** (`{RUN_ARCH}`, `{RUN_TARGET}`) in one "
                f"`mac-run` job. `sweep.py graph` refuses to emit this file at all "
                f"if the case rows disagree about the host, the arch or the "
                f"target. The `wall [s]` column is a COST, not a criterion: no "
                f"case in this benchmark stops on a wall clock any more. Each "
                f"case stops on its declared `step cap`, on `plateau`, or on "
                f"`oscillatory`, all three of which land on the same step on "
                f"any machine — which is what makes these rows re-runnable "
                f"somewhere other than {RUN_HOST}. Host, arch and target are "
                f"repeated on every row of every CSV in `data/`, including the "
                f"per-sample history and per-row shape files.\n")
        f.write("\nCarbuncle diagnostics on **every** rung, which is where the "
                "interesting behaviour is. `rough/floor` is the row-to-row "
                "roughness divided by THAT CASE's own measured locator "
                "quantisation floor, so it is a signal-to-noise ratio and is "
                "comparable across resolutions; the flag fires at "
                f"{CARB_ROUGH_MARGIN:g}x. `asym` is the front's `+y` against "
                f"its exact mirror row, flagged above {CARB_ASYM_TOL} cell, and "
                "it has no quantisation floor to subtract because the two rows "
                "are located identically:\n\n")
        f.write("| M | R/Δx | cells/D | rough [cells] | floor [cells] | "
                "rough/floor | derived tol | asym [cells] | front width [cells] "
                "| CARBUNCLE |\n" + "|" + "---|" * 10 + "\n")
        for s_ in summary:
            for r in GRIDS:
                fl = s_["flags"].get(r)
                if not fl:
                    continue
                f.write(f"| {s_['mach']:g} | {r} | {2 * r} | "
                        f"{fl['rough']:.3f} | {fl['floor']:.3f} | "
                        f"**{fl['rough_ratio']:.2f}x** | {fl['rough_tol']:.3f} | "
                        f"**{fl['asym']:.3f}** | {fl['w_cells']:.2f} | "
                        f"**{'SUSPECT' if fl['carb'] else 'CLEAN'}** |\n")

        f.write("\nFull per-grid steadiness ladder (all four grids, primary "
                "scheme):\n\n")
        f.write("| M | " + " | ".join(f"R/Δx={r}" for r in GRIDS) + " |\n"
                + "|" + "---|" * (1 + len(GRIDS)) + "\n")
        for s in summary:
            cells = []
            for r in GRIDS:
                fl = s["flags"].get(r)
                if not fl:
                    cells.append("—")
                    continue
                cells.append(f"{'STEADY' if fl['steady'] else 'UNSTEADY'} "
                             f"`{fl['stop']}` {fl['ft']:.0f} ft, ptp {fl['ptp']:.1e}")
            f.write(f"| {s['mach']:g} | " + " | ".join(cells) + " |\n")
        f.write("\nSettling, measured per rung. `plateau ft` is where the "
                "peak-to-peak gate was first met past the "
                f"{MIN_FLOWTHROUGHS:g}-flow-through floor; the two ratios compare "
                "the median over the second half of the post-floor record to the "
                "median over the first half, so a value near or above "
                f"{NO_DECAY} means the quantity is **not decaying**. "
                "`CUT-SHORT` means the case stopped at or before the floor, so "
                "there is no post-floor record and the ratios are undefined -- "
                "that is 'unknown', not 'will never settle':\n\n")
        f.write("| M | R/Δx | stop | ft run | plateau ft | osc ratio | "
                "resid ratio | osc e-fold [ft] | projected ft | classification |\n"
                + "|" + "---|" * 10 + "\n")
        for s_ in summary:
            for r in GRIDS:
                fl = s_["flags"].get(r)
                if not fl:
                    continue
                st = fl["settle"]
                def _f(x, d=2):
                    return "—" if not math.isfinite(x) else f"{x:.{d}f}"
                f.write(f"| {s_['mach']:g} | {r} | `{fl['stop']}` | "
                        f"{_f(st['ft_total'], 1)} | {_f(st['ft_settle'], 1)} | "
                        f"{_f(st['osc_ratio'])} | {_f(st['resid_ratio'])} | "
                        f"{_f(st['osc_efold_ft'], 0)} | {_f(st['ft_needed'], 0)} | "
                        f"**{st['kind']}** |\n")
        f.write(f"\nScheme cross-check at R/Δx = {XCHECK_GRID} "
                "(`Δ_meas/Δ_Billig − 1`). The cross-checks run at **M = "
                + ", ".join(f"{m:g}" for m in XCHECK_MACHS)
                + " only**, not at every Mach number of the ladder: four more "
                "R/Δx = 40 processes would compete for memory bandwidth with "
                "the R/Δx = 80 rungs, which are the sweep's long pole and the "
                "cases that exhaust their declared step cap. The Mach numbers "
                "with no column here were "
                "not cross-checked, which is different from being "
                "cross-checked and failing:\n\n")
        f.write("| scheme | " + " | ".join(f"M = {m:g}" for m in XCHECK_MACHS)
                + " |\n")
        f.write("|" + "---|" * (1 + len(XCHECK_MACHS)) + "\n")
        for name in SCHEMES:
            pts = {x["mach"]: x for x in xchecks if x["scheme"] == name}
            if not pts:
                continue
            miss = {x["mach"]: x for x in xcheck_missing if x["scheme"] == name}
            row = " | ".join(
                (f"{100 * pts[m]['rel']:+.2f}%"
                 + (" ⚠" if (pts[m]["carb"] or not pts[m]["steady"]) else ""))
                if m in pts
                else (f"**{miss[m]['why']}**" if m in miss else "—")
                for m in XCHECK_MACHS)
            f.write(f"| `{name}` | {row} |\n")
        for mm_ in xcheck_missing:
            if any(x["scheme"] == mm_["scheme"] for x in xchecks):
                continue
            f.write(f"| `{mm_['scheme']}` | **{mm_['why']}** |\n")
        if xcheck_missing:
            f.write("\nA cross-check with no number did **not** go unrun: it "
                    "produced no case row because the run ended before writing "
                    "one, and the reason above is that run's own last status "
                    "line. `data/crosschecks.csv` carries the same rows.\n")
    print(f"[graph] wrote {md}")

    # ── keep the README's STATUS block and Results table from drifting ─────
    # Three marked spans in README.md are machine-written from exactly the
    # numbers above, so the prose cannot disagree with the data. The headline
    # sentence is deliberately NOT one of them: it is a judgement and is written
    # by hand.
    def _splice(text, key, body):
        a, b = f"<!-- {key} -->", f"<!-- /{key} -->"
        if a not in text or b not in text:
            print(f"[graph] WARNING: README marker {key} missing; not updated")
            return text
        i, j = text.index(a) + len(a), text.index(b)
        return text[:i] + body + text[j:]

    readme = os.path.join(SCRIPT_DIR, "README.md")
    if os.path.exists(readme):
        n_p = sum(1 for s in summary if s["verdict"] == "PASS")
        n_f = sum(1 for s in summary if s["verdict"] == "FAIL")
        n_w = sum(1 for s in summary if s["verdict"] == "WITHHELD")
        verdicts = ", ".join(f"M = {s['mach']:g} {s['verdict']}" for s in summary)
        txt = open(readme).read()
        txt = _splice(txt, "STATUS-RESULT",
                      f"{n_p} PASS, {n_f} FAIL, {n_w} WITHHELD of "
                      f"{len(summary)} Mach points — {verdicts}")
        txt = _splice(txt, "STATUS-HOST",
                      f"**{RUN_HOST}** (`{RUN_TARGET}`) — every one of the "
                      f"{len(rows)} committed case rows, on one machine")
        with open(md) as f:
            table = f.read()
        txt = _splice(txt, "RESULTS", "\n" + table + "\n")
        with open(readme, "w") as f:
            f.write(txt)
        print(f"[graph] updated the STATUS block and Results table in {readme}")

    n_pass = sum(1 for s in summary if s["verdict"] == "PASS")
    n_fail = sum(1 for s in summary if s["verdict"] == "FAIL")
    n_wh = sum(1 for s in summary if s["verdict"] == "WITHHELD")
    print()
    print(f"VALIDATION: {n_pass} PASS, {n_fail} FAIL, {n_wh} WITHHELD "
          f"out of {len(summary)} Mach points")
    for s in summary:
        print(f"  M = {s['mach']:g}: {s['verdict']}  ({s['why']})")
    return 1 if n_fail else 0


# ── main ─────────────────────────────────────────────────────────────────────


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    for name in ("generate", "start", "exec", "graph", "harvest", "all"):
        s = sub.add_parser(name)
        s.add_argument("--tags", default="", help="comma-separated case tags")
        s.add_argument("--jobs", type=int, default=0,
                       help="concurrent cases on the compute host; 0 = use "
                            "SWEEP_JOBS")
        s.add_argument("--hosts", default="",
                       help="comma-separated mac-run hosts (default: autodetect)")
        s.add_argument("--local", action="store_true",
                       help="run the cases here instead of on a Mac")
    args = ap.parse_args()
    cmd = args.cmd or "all"
    if cmd == "generate":
        return cmd_generate(args)
    if cmd == "exec":
        return cmd_exec(args)
    if cmd == "start":
        return cmd_start(args)
    if cmd == "graph":
        return cmd_graph(args)
    if cmd == "harvest":
        return cmd_harvest(args)
    rc = cmd_start(args)
    if rc != 0:
        print(f"[all] start exited {rc}; graphing whatever landed")
    return cmd_graph(args) or rc


if __name__ == "__main__":
    sys.exit(main())
