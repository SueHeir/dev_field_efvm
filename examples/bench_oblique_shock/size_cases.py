#!/usr/bin/env python3
"""Size every case of the Mach-theta matrix / grid ladder *before* anything runs.

This script invents no budget. It reads the ONE landed, gated measurement
(`results/onepoint_m3_t20_n64.json`, from `cfd-efvm-oblique-shock-one-point`,
PR #31) and propagates its two recorded facts to every new case:

  1. **steps-to-steady**, recorded there as `run.flow_throughs` = 20.5918
     streamwise flow-throughs (8000 RK3 steps at M=3, theta=20 deg, n_x=64,
     the budget over whose last quarter beta moved 1.49e-05 deg).  Every case
     here is given *the same physical settling time*, converted to its own step
     count through the solver's own dt rule.
  2. **cost per cell-step**, recorded there as `run.wall_secs` / (steps * cells)
     on Elizabeths-Mac-Mini.  That sets each case's hard wall-clock cap.

The dt rule is not guessed either: it is derived from the landed JSON and
*checked* against it to the step.  GRASS's acoustic CFL over a uniform mesh with
dx = dy = dz sums the per-axis wave speeds, so with the freestream state setting
the maximum,

    dt = CFL * dx / ( V1 (cos th + sin th) + 3 a1 )

and one streamwise flow-through is LX / (V1 cos th).  Hence

    steps(T_ft) = T_ft * (n_x / CFL) * (cos th + sin th + 3/M) / cos th .

At the landed point that predicts 8000.0 steps against the 8000 actually run
(assert below), and reproduces its `run.sim_time` to 5 significant figures.

Writes `cases.tsv`, which `run_matrix.sh` consumes.  Nothing downstream picks a
step count or a cap of its own.

Reference relations are Anderson2006 2nd ed. by equation number, as oblique.rs
has them; they appear here only to report theta/theta_max and to size the mesh,
never as a gated value (the binary recomputes its own).
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GAMMA = 1.4
R_GAS = 287.058
P_INF = 101325.0
RHO_INF = 1.225
LX = 1.0
CFL = 0.4


# ── Anderson2006 2nd ed. Eq. (2.16), theta(beta; M) ────────────────────────────
def theta_of_beta(mach, beta, gamma=GAMMA):
    num = 2.0 / math.tan(beta) * (mach**2 * math.sin(beta) ** 2 - 1.0)
    den = mach**2 * (gamma + math.cos(2.0 * beta)) + 2.0
    return math.atan2(num, den)


def detachment(mach, gamma=GAMMA):
    """(beta_detach, theta_max) by golden-section max of Eq. (2.16) over beta."""
    lo, hi = math.asin(1.0 / mach), math.pi / 2.0
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    c, d = b - gr * (b - a), a + gr * (b - a)
    for _ in range(300):
        if theta_of_beta(mach, c, gamma) > theta_of_beta(mach, d, gamma):
            b, d = d, c
            c = b - gr * (b - a)
        else:
            a, c = c, d
            d = a + gr * (b - a)
    beta_d = 0.5 * (a + b)
    return beta_d, theta_of_beta(mach, beta_d, gamma)


def beta_weak(mach, theta, gamma=GAMMA):
    """Weak root of Eq. (2.16) by bisection on [asin(1/M), beta_detach]."""
    beta_d, th_max = detachment(mach, gamma)
    if theta > th_max:
        return None
    lo, hi = math.asin(1.0 / mach), beta_d
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if theta_of_beta(mach, mid, gamma) < theta:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ── the two numbers inherited from the landed run ─────────────────────────────
landed_path = os.path.join(HERE, "results", "onepoint_m3_t20_n64.json")
with open(landed_path) as fh:
    landed = json.load(fh)

T_FT = landed["run"]["flow_throughs"]          # 20.5918 streamwise flow-throughs
LANDED_STEPS = landed["run"]["steps"]
LANDED_CELLS = landed["nx"] * landed["ny"]
SEC_PER_CELL_STEP = landed["run"]["wall_secs"] / (LANDED_STEPS * LANDED_CELLS)
A_INF = math.sqrt(GAMMA * P_INF / RHO_INF)


def predict_steps(mach, theta_deg, nx, t_ft=T_FT):
    th = math.radians(theta_deg)
    return t_ft * (nx / CFL) * (math.cos(th) + math.sin(th) + 3.0 / mach) / math.cos(th)


def predict_dt(mach, theta_deg, nx):
    th = math.radians(theta_deg)
    v1 = mach * A_INF
    return CFL * (LX / nx) / (v1 * (math.cos(th) + math.sin(th)) + 3.0 * A_INF)


def mesh_ny(mach, theta_deg, nx):
    """main.rs's own mesh rule, repeated here only to predict the cell count."""
    th = math.radians(theta_deg)
    beta = beta_weak(mach, th)
    slope = math.tan(beta - th)
    ly_target = min(max(1.30 * LX * slope, 0.30 * LX), 1.20 * LX)
    dx = LX / nx
    return max(int(round(ly_target / dx)), 24)


# ── self-check: the dt model must reproduce the landed run ────────────────────
pred = predict_steps(landed["mach"], landed["theta_deg"], landed["nx"])
assert abs(pred - LANDED_STEPS) < 1.0, f"dt model predicts {pred}, landed ran {LANDED_STEPS}"
pred_t = LANDED_STEPS * predict_dt(landed["mach"], landed["theta_deg"], landed["nx"])
assert abs(pred_t / landed["run"]["sim_time"] - 1.0) < 1e-4, (pred_t, landed["run"]["sim_time"])

# ── the declared case table ───────────────────────────────────────────────────
# group        label                 M     theta_deg  nx
CASES = []
for mach in (2.0, 3.0, 5.0):
    for th in (10.0, 20.0):
        CASES.append(("matrix", f"matrix_m{mach:g}_t{th:g}_n64", mach, th, 64))
for nx in (64, 96, 128, 192):
    CASES.append(("ladder", f"ladder_m3_t20_n{nx:03d}", 3.0, 20.0, nx))

# the ONE near-detachment point: M = 3 (same Mach as the gated point, so theta
# is the only thing that changed), at theta/theta_max = 0.98.  Rounded to 0.01
# deg so the number in the label is the number run.
_, th_max_3 = detachment(3.0)
TH_ND = round(math.degrees(th_max_3) * 0.98, 2)
CASES.append(("detach", f"detach_m3_t{TH_ND:g}_n64", 3.0, TH_ND, 64))

rows = []
for group, label, mach, th, nx in CASES:
    steps = int(math.ceil(predict_steps(mach, th, nx)))
    ny = mesh_ny(mach, th, nx)
    cells = nx * ny
    est = SEC_PER_CELL_STEP * steps * cells
    # Hard per-case wall-clock cap: 8x the predicted cost, floor 60 s.  Generous
    # because a cap that fires is a lost case, and the whole table is cheap; but
    # finite, so one pathological case cannot eat the budget.
    cap = max(60, int(math.ceil(est * 8.0 / 10.0) * 10))
    beta = beta_weak(mach, math.radians(th))
    _, thm = detachment(mach)
    rows.append(
        dict(
            group=group, label=label, mach=mach, theta_deg=th, nx=nx, ny=ny,
            cells=cells, steps=steps, est_secs=est, cap_secs=cap,
            beta_deg=math.degrees(beta), theta_over_theta_max=th / math.degrees(thm),
        )
    )

out = os.path.join(HERE, "cases.tsv")
with open(out, "w") as fh:
    fh.write("# generated by size_cases.py from results/onepoint_m3_t20_n64.json\n")
    fh.write(f"# T_ft = {T_FT:.6f} streamwise flow-throughs (the landed run's recorded settling budget)\n")
    fh.write(f"# cost model = {SEC_PER_CELL_STEP:.6e} s per cell-step (landed wall_secs on Elizabeths-Mac-Mini)\n")
    fh.write("group\tlabel\tmach\ttheta_deg\tnx\tsteps\tcap_secs\n")
    for r in rows:
        fh.write(f"{r['group']}\t{r['label']}\t{r['mach']:g}\t{r['theta_deg']:g}\t{r['nx']}\t{r['steps']}\t{r['cap_secs']}\n")

w = 0.0
print(f"T_ft = {T_FT:.6f} flow-throughs; cost = {SEC_PER_CELL_STEP:.4e} s/cell-step")
print(f"{'group':7} {'label':26} {'M':>4} {'theta':>7} {'nx':>4} {'ny':>4} {'cells':>6} "
      f"{'steps':>7} {'beta':>8} {'th/thmax':>8} {'est_s':>8} {'cap_s':>6}")
for r in rows:
    w += r["est_secs"]
    print(f"{r['group']:7} {r['label']:26} {r['mach']:4g} {r['theta_deg']:7g} {r['nx']:4d} "
          f"{r['ny']:4d} {r['cells']:6d} {r['steps']:7d} {r['beta_deg']:8.3f} "
          f"{r['theta_over_theta_max']:8.3f} {r['est_secs']:8.1f} {r['cap_secs']:6d}")
print(f"\n{len(rows)} cases, predicted total {w:.0f} s serial "
      f"({w/60:.1f} min) on Elizabeths-Mac-Mini-class hardware")
print(f"wrote {out}")
