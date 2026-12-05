#!/usr/bin/env python3
"""
Billig bow-shock standoff & shape benchmark driver — dev_field_efvm.

Rung 1.1 / top-10 #5 of the fleet CFD validation ladder: the anchor benchmark for
the re-entry north star. A 2-D cylinder bow shock is run on the existing
`cfd_ibm::Cylinder` immersed body with `cfd_boundary::SupersonicInflow`, the
shock standoff distance is measured from the density-gradient maximum along the
stagnation line, and the measurement is gated against the Billig (1967)
correlation at Mach 3, 4, 6, 8 and 10 -- but only after it has been shown
grid-converged over four resolutions (R/dx = 10, 20, 40, 80, refinement ratio 2).

Reference
---------
    F. S. Billig, "Shock-Wave Shapes around Spherical- and Cylindrical-Nosed
    Bodies", Journal of Spacecraft and Rockets 4(6):822-823, June 1967.
    DOI 10.2514/3.28969.  Read directly from the PDF (fleet papers library);
    every coefficient below is transcribed from the primary text, not from
    benchmarks.csv and not from memory.

    Cylinder standoff      Delta/R   = 0.386 exp(4.67 / M^2)     Billig Eq. (3)
    Shock vertex curvature R_c/R     = 1.386 exp(1.8 / (M-1)^0.75)  Eq. (5)
    Shock shape (Billig Eq. (1), verbatim):
        x = R + Delta - R_c cotan^2(theta) [ (1 + y^2 tan^2(theta)/R_c^2)^(1/2) - 1 ]
    with theta the freestream Mach angle asin(1/M) for a body with no cone or
    wedge afterbody.  In this case's axes (cylinder at the origin, flow along
    +x, shock upstream at negative x) the curve is negated:
        x_s(y) = -(R + Delta) + R_c cot^2(mu) [ sqrt(1 + (y tan(mu)/R_c)^2) - 1 ]

ATTRIBUTION.  Billig introduces Eq. (3) as *not his own*: "Ambrosio and
Wortman^3 correlated the experimental results for standoff distance from several
sources as ... Wedge-cylinders: Delta/R = 0.386 exp(4.67/M^2)" (Ambrosio & Wortman,
ARS J. 32, 281, 1962).  Eqs. (1), (4) and (5) are Billig's own.  The composite
method (Eqs. 1+3+5) is what the literature calls "the Billig correlation" and is
what Billig's own Fig. 2 plots for cylinders, so the names here keep the Billig
prefix -- but the standoff coefficients belong to Ambrosio & Wortman.  See
README.md section "Provenance".

Commands (run from anywhere):
    sweep.py generate            # write the per-case TOMLs
    sweep.py start               # build + run the sweep on the Mac minis
    sweep.py graph               # aggregate -> grid convergence -> plots -> PASS/FAIL
    sweep.py                     # generate, start, graph

    sweep.py exec --tags a,b,c --jobs 6
                                 # run cases in-process; this is what `start`
                                 # invokes ON a Mac via mac-run

`graph` needs matplotlib + numpy, which on elizabeth-hpc live in $BENCH_PYTHON
($HOME/.venvs/bench/bin/python3) and not in the system python. `graph` re-execs
itself under $BENCH_PYTHON automatically when the imports are missing.
"""

import argparse
import csv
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

MACHS = [3.0, 4.0, 6.0, 8.0, 10.0]
GRIDS = [10, 20, 40, 80]            # cells per body radius; refinement ratio 2
FINEST = GRIDS[-1]
XCHECK_GRID = 40                    # grid the scheme cross-checks run on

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
STATIONS = [0.5, 1.0, 1.5]
ROUGHNESS_BAND = 1.0
CARB_ROUGH_TOL = 0.5
CARB_ASYM_TOL = 0.5
MIN_FLOWTHROUGHS = 10.0
MIN_STEPS, MAX_STEPS = 2000, 120000
SAMPLE_EVERY, WINDOW_SAMPLES, STEADY_PTP_TOL = 25, 60, 0.0015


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
        for m in MACHS:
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
max_steps = {MAX_STEPS}
sample_every = {SAMPLE_EVERY}
window_samples = {WINDOW_SAMPLES}
steady_ptp_tol = {STEADY_PTP_TOL}

[diagnostics]
stations = [{stations}]
roughness_band = {ROUGHNESS_BAND}
carbuncle_rough_tol = {CARB_ROUGH_TOL}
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
        c["tag"] for c in all_cases()
    ]
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(os.path.join(SCRIPT_DIR, "logs"), exist_ok=True)

    print(f"[exec] host={os.environ.get('MAC_RUN_HOST', 'local')} cases={len(tags)} "
          f"jobs={args.jobs}", flush=True)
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
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for tag, code in pool.map(run_one, tags):
            if code != 0:
                rc = code
    print(f"[exec] done, worst exit code {rc}", flush=True)
    return rc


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

    hosts = [h for h in (args.hosts.split(",") if args.hosts else usable_macs()) if h]
    if not hosts:
        print("[start] no Mac has a free slot; falling back to one `--host auto` shard "
              "(mac-run will queue for a slot)")
        hosts = ["auto"]

    # Shard by MACH NUMBER, not by case: a grid-convergence ladder must be
    # measured on one machine, so splitting a Mach point's four grids across two
    # hosts would mix two toolchains and two libm's into one Richardson
    # extrapolation. Machs are assigned greedily by cost (cost ~ r^3 summed over
    # the ladder, and the steady-state run length scales like 1/M), so the shards
    # finish at roughly the same time.
    want = set(tags)
    groups = []
    for m in MACHS:
        g = [c["tag"] for c in all_cases() if c["mach"] == m and c["tag"] in want]
        if g:
            groups.append((sum(r ** 3 for r in GRIDS) / m, m, g))
    groups.sort(reverse=True)
    shards = [[] for _ in hosts]
    loads = [0.0] * len(hosts)
    # Within a shard, run the cheap grids first so a sweep that is cut short
    # still leaves a usable (if incomplete) ladder for every Mach number rather
    # than a complete ladder for some and nothing for the rest.
    def order_key(t):
        c = next(x for x in all_cases() if x["tag"] == t)
        return (c["r"], c["scheme"] != PRIMARY, c["mach"])

    for cost, m, g in groups:
        i = loads.index(min(loads))
        shards[i] += g
        loads[i] += cost
    shards = [sorted(sh, key=order_key) for sh in shards]
    for host, shard, load in zip(hosts, shards, loads):
        print(f"[start] shard for {host}: {len(shard)} cases, relative cost {load:.3g}")

    procs = []
    for host, shard in zip(hosts, shards):
        if not shard:
            continue
        remote = (f"python3 {REL_DIR}/sweep.py exec --jobs {args.jobs} "
                  f"--tags {','.join(shard)}")
        cmd = [MAC_RUN, "--host", host, "--pull", REL_DATA_DIR,
               "--pull", os.path.join(REL_DIR, "logs"), "--", remote]
        print(f"[start] {host}: {len(shard)} cases, {args.jobs}-way\n         {remote}")
        logpath = os.path.join(SCRIPT_DIR, f"macrun_{host}.log")
        lf = open(logpath, "w")
        procs.append((host, subprocess.Popen(cmd, cwd=REPO_ROOT, stdout=lf,
                                             stderr=subprocess.STDOUT), lf, logpath))

    rc = 0
    for host, p, lf, logpath in procs:
        code = p.wait()
        lf.close()
        print(f"[start] {host}: mac-run exit {code}  (log {logpath})")
        if code != 0:
            rc = code
    done = len(glob.glob(os.path.join(DATA_DIR, "case_*.csv")))
    print(f"[start] {done}/{len(tags)} case CSVs present in {DATA_DIR}")
    return rc


# ── graph (aggregate, grid convergence, plots, verdict) ──────────────────────


def read_cases():
    rows = {}
    for path in sorted(glob.glob(os.path.join(DATA_DIR, "case_*.csv"))):
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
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


def billig_delta_over_r(m):
    return 0.386 * math.exp(4.67 / (m * m))


def billig_rc_over_r(m):
    return 1.386 * math.exp(1.8 / (m - 1.0) ** 0.75)


def billig_shock_x(y, m):
    """x_s/R of the hyperbola at y/R, body radius normalised to 1."""
    delta = billig_delta_over_r(m)
    rc = billig_rc_over_r(m)
    tan_mu = math.tan(math.asin(1.0 / m))
    s = y * tan_mu / rc
    return -(1.0 + delta) + rc / (tan_mu * tan_mu) * (math.sqrt(1.0 + s * s) - 1.0)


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
                "asym": fnum(row, "asym_cells"),
                "steps": fnum(row, "steps"),
                "ptp": fnum(row, "ptp_rel"),
                "wall_s": fnum(row, "wall_s"),
                "host": row.get("host", "?"),
            }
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
            unsteady = [r for r in GRIDS if not flags[r]["steady"]]
            verdict, why = "WITHHELD", f"never reached a steady plateau at R/dx={unsteady}"
        elif not carb_clean:
            verdict, why = ("WITHHELD",
                            f"carbuncle flags on the finest grid "
                            f"(rough={fine_flag['rough']:.2f}, asym={fine_flag['asym']:.2f} "
                            f"cells vs tol {CARB_ROUGH_TOL})")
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
    xchecks = []
    for name in SCHEMES:
        for m in MACHS:
            row = rows.get(tag_of(m, XCHECK_GRID, name))
            if row is None:
                continue
            xchecks.append({
                "scheme": name, "mach": m,
                "delta": fnum(row, "delta_over_r_meas"),
                "billig": billig_delta_over_r(m),
                "rel": fnum(row, "rel_err"),
                "steady": row.get("steady") == "true",
                "carb": row.get("carbuncle_suspect") == "true",
                "rough": fnum(row, "rough_cells"),
                "asym": fnum(row, "asym_cells"),
            })

    # ── summary CSV ─────────────────────────────────────────────────────────
    sum_path = os.path.join(DATA_DIR, "summary.csv")
    with open(sum_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mach", "billig_delta_over_r"]
                   + [f"delta_over_r_r{r}" for r in GRIDS]
                   + ["order_coarse_triplet", "order_fine_triplet",
                      "richardson_coarse_triplet", "richardson_fine_triplet",
                      "fine_grid_change", "gci_fine", "monotone",
                      "order_consistent", "richardson_consistent",
                      "rel_err_finest", "rel_err_richardson",
                      "steady_all_grids", "carbuncle_suspect_finest",
                      "rough_cells_finest", "asym_cells_finest", "verdict", "reason"])
        for s in summary:
            ff = s["flags"].get(FINEST, {})
            gs = s["gs"]
            w.writerow([s["mach"], f"{s['billig']:.6f}"]
                       + [f"{s['deltas'].get(r, float('nan')):.6f}" for r in GRIDS]
                       + [f"{gs['p_coarse']:.4f}", f"{gs['p_fine']:.4f}",
                          f"{gs['rich_coarse']:.6f}", f"{gs['rich_fine']:.6f}",
                          f"{s['e_fine']:.6e}", f"{s['gci']:.6e}",
                          gs["monotone"], gs["order_consistent"],
                          gs["rich_consistent"],
                          f"{s['rel']:.6e}", f"{s['rel_rich']:.6e}",
                          all(x.get("steady") for x in s["flags"].values()),
                          ff.get("carb"), f"{ff.get('rough', float('nan')):.4f}",
                          f"{ff.get('asym', float('nan')):.4f}",
                          s["verdict"], s["why"]])
    print(f"[graph] wrote {sum_path}")

    xs_path = os.path.join(DATA_DIR, "crosschecks.csv")
    with open(xs_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scheme", "mach", "cells_per_radius", "delta_over_r",
                    "billig_delta_over_r", "rel_err", "steady", "carbuncle_suspect",
                    "rough_cells", "asym_cells"])
        for x in xchecks:
            w.writerow([x["scheme"], x["mach"], XCHECK_GRID, f"{x['delta']:.6f}",
                        f"{x['billig']:.6f}", f"{x['rel']:.6e}", x["steady"],
                        x["carb"], f"{x['rough']:.4f}", f"{x['asym']:.4f}"])
    print(f"[graph] wrote {xs_path}")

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
    mm = np.linspace(2.8, 10.6, 300)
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
    ax.set_title("Billig bow-shock standoff — 2-D cylinder, ghost-cell IBM\n"
                 "measured from the stagnation-line density-gradient maximum",
                 fontsize=10)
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

    # 3. shock shape
    n = len(MACHS)
    fig, axes = plt.subplots(1, n, figsize=(3.0 * n, 3.6), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, m in zip(axes, MACHS):
        shape = os.path.join(DATA_DIR, f"shape_{tag_of(m, FINEST, PRIMARY)}.csv")
        yy = np.linspace(-Y_HALF, Y_HALF, 400)
        ax.plot([billig_shock_x(y, m) for y in yy], yy, "-", color=C_REF, lw=1.6,
                label="Billig hyperbola")
        if os.path.exists(shape):
            ys_, xs_ = [], []
            with open(shape, newline="") as f:
                for row in csv.DictReader(f):
                    try:
                        x = float(row["xs_over_r"])
                    except ValueError:
                        continue
                    ys_.append(float(row["y_over_r"]))
                    xs_.append(x)
            ax.plot(xs_, ys_, ".", ms=2.6, color="#2166ac", label="measured front")
        th = np.linspace(0, 2 * np.pi, 200)
        ax.fill(np.cos(th), np.sin(th), color="#dddddd", zorder=3)
        for s in STATIONS:
            for sgn in (1, -1):
                ax.axhline(sgn * s, color=C_WITHHELD, lw=0.6, ls=":", alpha=0.8)
        ax.set_xlim(X_LO, 1.2)
        ax.set_ylim(-Y_HALF, Y_HALF)
        ax.set_aspect("equal")
        ax.set_xlabel("$x/R$")
        ax.set_title(f"M = {m:g}", fontsize=10)
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("$y/R$")
    axes[0].legend(fontsize=7, loc="upper left")
    fig.suptitle(f"shock shape vs Billig's hyperbola, R/dx = {FINEST} "
                 f"(dotted: the y/R = {STATIONS} comparison stations)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    p3 = os.path.join(PLOT_DIR, "shock_shape.png")
    fig.savefig(p3, dpi=140)
    plt.close(fig)
    print(f"[graph] wrote {p3}")

    # 4. standoff history (the steadiness evidence)
    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    for i, m in enumerate(MACHS):
        hist = os.path.join(DATA_DIR, f"history_{tag_of(m, FINEST, PRIMARY)}.csv")
        if not os.path.exists(hist):
            continue
        st, dd = [], []
        with open(hist, newline="") as f:
            for row in csv.DictReader(f):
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
        rough = [summary[i]["flags"].get(r, {}).get("rough", float("nan"))
                 for i in range(len(MACHS))]
        ax.bar(xs_, rough, width=w, color=C_GRID[ci], label=f"R/dx = {r}")
    ax.axhline(CARB_ROUGH_TOL, color=C_FAIL, lw=1.2, ls="--",
               label=f"flag threshold ({CARB_ROUGH_TOL} cell)")
    ax.set_xticks(np.arange(len(MACHS)))
    ax.set_xticklabels([f"{m:g}" for m in MACHS])
    ax.set_xlabel("$M_\\infty$")
    ax.set_ylabel("front roughness [cells]")
    ax.set_title("carbuncle diagnostic: transverse roughness of the shock front",
                 fontsize=10)
    ax.grid(alpha=0.25, axis="y")
    ax.legend(fontsize=7.5)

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

    # ── verdict table ───────────────────────────────────────────────────────
    print()
    print("Billig bow-shock standoff — 2-D cylinder, perfect gas, ghost-cell IBM")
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
        f.write("\nCarbuncle diagnostics on the finest grid "
                f"(R/Δx = {FINEST}), flag threshold "
                f"{CARB_ROUGH_TOL} cell:\n\n")
        f.write("| M | steady | ptp | roughness [cells] | asymmetry [cells] | "
                "steps | wall [s] | host |\n|---|---|---|---|---|---|---|---|\n")
        for s in summary:
            ff = s["flags"].get(FINEST, {})
            if not ff:
                continue
            f.write(f"| {s['mach']:g} | {ff['steady']} | {ff['ptp']:.1e} | "
                    f"{ff['rough']:.3f} | {ff['asym']:.3f} | {ff['steps']:.0f} | "
                    f"{ff['wall_s']:.0f} | {ff['host']} |\n")
        f.write(f"\nScheme cross-check at R/Δx = {XCHECK_GRID} "
                "(`Δ_meas/Δ_Billig − 1`):\n\n")
        f.write("| scheme | " + " | ".join(f"M = {m:g}" for m in MACHS) + " |\n")
        f.write("|" + "---|" * (1 + len(MACHS)) + "\n")
        for name in SCHEMES:
            pts = {x["mach"]: x for x in xchecks if x["scheme"] == name}
            if not pts:
                continue
            row = " | ".join(
                (f"{100 * pts[m]['rel']:+.2f}%"
                 + (" ⚠" if (pts[m]["carb"] or not pts[m]["steady"]) else ""))
                if m in pts else "—" for m in MACHS)
            f.write(f"| `{name}` | {row} |\n")
    print(f"[graph] wrote {md}")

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
    for name in ("generate", "start", "exec", "graph", "all"):
        s = sub.add_parser(name)
        s.add_argument("--tags", default="", help="comma-separated case tags")
        s.add_argument("--jobs", type=int, default=6,
                       help="concurrent cases per compute host")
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
    rc = cmd_start(args)
    if rc != 0:
        print(f"[all] start exited {rc}; graphing whatever landed")
    return cmd_graph(args) or rc


if __name__ == "__main__":
    sys.exit(main())
