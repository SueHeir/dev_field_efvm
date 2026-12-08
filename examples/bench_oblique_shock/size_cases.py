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
*checked* against it to the step.  GRASS's acoustic CFL (field_efvm_solver's
`inviscid_lambda`, Langseth & LeVeque Eq. (60)) *sums* the per-axis wave speeds,
so with the freestream state setting the maximum,

    lambda = (V1 cos th + a1)/dx + (V1 sin th + a1)/dy + a1/dz ,   dt = CFL / lambda

and one streamwise flow-through is LX / (V1 cos th).  On the square-cell meshes
of attempt 5 (dx = dy = dz) that collapses to

    dt = CFL * dx / ( V1 (cos th + sin th) + 3 a1 )
    steps(T_ft) = T_ft * (n_x / CFL) * (cos th + sin th + 3/M) / cos th

which predicts 8000.0 steps against the 8000 actually run at the landed point
(assert below), and reproduces its `run.sim_time` to 5 significant figures.  The
general form above is what is used now, because the `wave_scaled` mesh rule
(see `mesh_size`) makes dy < dx = dz and the collapsed form would then
over-predict dt by up to ~2x.

## The mesh rule, and why the M = 5 column is sized differently

Attempt 5's mesh rule clamped the wall-normal extent at `0.30*LX` with a 24-row
floor and tied `dy = dx`.  At M1 = 5 the wave is shallow enough that both matrix
cases landed on that floor, so the exact shock climbed only ~6.3 cell rows
across the beta fit window and the column detector's own spread (1.012 deg and
1.064 deg) came out 4x *larger* than band B1 (0.25 deg): the B1 verdict there
measured the instrument, not the solver.

`main.rs` now defaults to a `wave_scaled` rule that sizes `ly` from the exact
wave slope with no clamp and picks `ny` from a declared minimum row crossing
(32 rows; see README section 5.2), which the slope cancels out of.  Every case
already on record was run under the old rule, so this table pins
`--mesh-sizing legacy-clamped` on each of them -- their committed JSONs stay
reproducible to the bit by the code in the tree -- and `wave_scaled` on the two
M1 = 5 cases, which is the column this attempt re-runs.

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

# main.rs's two mesh rules, mirrored here only to predict cell counts and dt.
# Any change must be made in both places; `assert_mesh_matches_committed()`
# below checks the legacy branch against every committed JSON.
LY_FACTOR = 1.30
LEGACY_LY_LO, LEGACY_LY_HI, LEGACY_NY_FLOOR = 0.30, 1.20, 24
FIT_LO, FIT_HI = 0.25, 0.85
MIN_SHOCK_ROWS = 32.0     # the declared row crossing for `wave_scaled`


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


def mesh_size(mach, theta_deg, nx, sizing, min_shock_rows=MIN_SHOCK_ROWS):
    """main.rs's `size_mesh`, mirrored. Returns (ny, ly, dy, rows_crossed)."""
    th = math.radians(theta_deg)
    slope = math.tan(beta_weak(mach, th) - th)
    dx = LX / nx
    if sizing == "legacy_clamped":
        ly_target = min(max(LY_FACTOR * LX * slope, LEGACY_LY_LO * LX), LEGACY_LY_HI * LX)
        ny = max(int(round(ly_target / dx)), LEGACY_NY_FLOOR)
        ly, dy = ny * dx, dx
    elif sizing == "wave_scaled":
        ly = LY_FACTOR * LX * slope
        ny_rows = math.ceil(min_shock_rows * LY_FACTOR / (FIT_HI - FIT_LO))
        # ceil, not round: see the comment on main.rs's `size_mesh`.
        ny = max(ny_rows, math.ceil(ly / dx - 1e-9), LEGACY_NY_FLOOR)
        dy = ly / ny
    else:
        raise SystemExit(f"unknown sizing {sizing!r}")
    return ny, ly, dy, slope * (FIT_HI - FIT_LO) * LX / dy


def predict_dt(mach, theta_deg, nx, sizing):
    """field_efvm_solver's inviscid CFL, summed over axes, at the freestream state.

    dz = dx: the mesh is one cell deep with bounds_hi[2] = dx.
    """
    th = math.radians(theta_deg)
    v1 = mach * A_INF
    dx = LX / nx
    _ny, _ly, dy, _rows = mesh_size(mach, theta_deg, nx, sizing)
    lam = ((v1 * math.cos(th) + A_INF) / dx
           + (v1 * math.sin(th) + A_INF) / dy
           + A_INF / dx)
    return CFL / lam


def predict_steps(mach, theta_deg, nx, sizing, t_ft=T_FT):
    """Steps to give this case the same `t_ft` streamwise flow-throughs."""
    th = math.radians(theta_deg)
    t_flow_through = LX / (mach * A_INF * math.cos(th))
    return t_ft * t_flow_through / predict_dt(mach, theta_deg, nx, sizing)


# ── self-check: the dt model must reproduce the landed run ────────────────────
pred = predict_steps(landed["mach"], landed["theta_deg"], landed["nx"], "legacy_clamped")
assert abs(pred - LANDED_STEPS) < 1.0, f"dt model predicts {pred}, landed ran {LANDED_STEPS}"
pred_t = LANDED_STEPS * predict_dt(landed["mach"], landed["theta_deg"], landed["nx"],
                                   "legacy_clamped")
assert abs(pred_t / landed["run"]["sim_time"] - 1.0) < 1e-4, (pred_t, landed["run"]["sim_time"])

# The collapsed square-cell form of the same rule, kept as an independent check
# that generalising to dy != dx did not change the isotropic answer.
_th = math.radians(landed["theta_deg"])
_collapsed = (T_FT * (landed["nx"] / CFL)
              * (math.cos(_th) + math.sin(_th) + 3.0 / landed["mach"]) / math.cos(_th))
assert abs(_collapsed - pred) < 1e-6, (_collapsed, pred)


# ── self-check: the legacy mesh rule must reproduce every committed mesh ──────
def assert_mesh_matches_committed():
    """Every JSON in results/ was run under one of the two rules. Re-derive its
    (ny, ly, dy) here and insist on an exact match, so this script and main.rs
    cannot drift apart silently."""
    import glob
    n = 0
    for path in sorted(glob.glob(os.path.join(HERE, "results", "*.json"))):
        if os.path.basename(path) == "summary.json":
            continue
        with open(path) as fh:
            d = json.load(fh)
        sizing = d.get("mesh_sizing", "legacy_clamped")
        ny, ly, dy, _rows = mesh_size(d["mach"], d["theta_deg"], d["nx"], sizing)
        assert ny == d["ny"], f"{path}: ny {ny} != {d['ny']} ({sizing})"
        assert abs(ly / d["ly"] - 1.0) < 1e-9, f"{path}: ly {ly} != {d['ly']}"
        if "dy" in d:
            assert abs(dy / d["dy"] - 1.0) < 1e-9, f"{path}: dy {dy} != {d['dy']}"
        n += 1
    print(f"mesh rule reproduces {n} committed case mesh(es) exactly")


assert_mesh_matches_committed()

# ── the declared case table ───────────────────────────────────────────────────
# group        label                 M     theta_deg  nx
#
# `sizing` is per case, and deliberately not uniform.  `wave_scaled` is main.rs's
# default and the fixed rule; `legacy_clamped` is pinned on every case whose JSON
# is already committed, so that re-running it reproduces the committed numbers
# bit-for-bit rather than quietly replacing them with a different mesh.  Only the
# M1 = 5 column -- the column whose detector the floor starved -- moves to the
# fixed rule here.  Migrating the rest of the matrix and the ladder onto
# `wave_scaled` means re-running and re-reporting them, which is a goal of its
# own (see README section 6 weakness 4).
CASES = []
for mach in (2.0, 3.0, 5.0):
    for th in (10.0, 20.0):
        sizing = "wave_scaled" if mach == 5.0 else "legacy_clamped"
        CASES.append(("matrix", f"matrix_m{mach:g}_t{th:g}_n64", mach, th, 64, sizing))
for nx in (64, 96, 128, 192):
    CASES.append(("ladder", f"ladder_m3_t20_n{nx:03d}", 3.0, 20.0, nx, "legacy_clamped"))

# the ONE near-detachment point: M = 3 (same Mach as the gated point, so theta
# is the only thing that changed), at theta/theta_max = 0.98.  Rounded to 0.01
# deg so the number in the label is the number run.
_, th_max_3 = detachment(3.0)
TH_ND = round(math.degrees(th_max_3) * 0.98, 2)
CASES.append(("detach", f"detach_m3_t{TH_ND:g}_n64", 3.0, TH_ND, 64, "legacy_clamped"))

rows = []
for group, label, mach, th, nx, sizing in CASES:
    steps = int(math.ceil(predict_steps(mach, th, nx, sizing)))
    ny, _ly, _dy, rows_crossed = mesh_size(mach, th, nx, sizing)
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
            cells=cells, steps=steps, est_secs=est, cap_secs=cap, sizing=sizing,
            rows_crossed=rows_crossed,
            beta_deg=math.degrees(beta), theta_over_theta_max=th / math.degrees(thm),
        )
    )

out = os.path.join(HERE, "cases.tsv")
with open(out, "w") as fh:
    fh.write("# generated by size_cases.py from results/onepoint_m3_t20_n64.json\n")
    fh.write(f"# T_ft = {T_FT:.6f} streamwise flow-throughs (the landed run's recorded settling budget)\n")
    fh.write(f"# cost model = {SEC_PER_CELL_STEP:.6e} s per cell-step (landed wall_secs on Elizabeths-Mac-Mini)\n")
    fh.write(f"# sizing: wave_scaled = main.rs default, >= {MIN_SHOCK_ROWS:g} wall-normal rows "
             f"crossed; legacy_clamped = the rule the committed JSONs were run under\n")
    fh.write("group\tlabel\tmach\ttheta_deg\tnx\tsteps\tcap_secs\tsizing\n")
    for r in rows:
        fh.write(f"{r['group']}\t{r['label']}\t{r['mach']:g}\t{r['theta_deg']:g}\t{r['nx']}\t{r['steps']}\t{r['cap_secs']}\t{r['sizing']}\n")

w = 0.0
print(f"T_ft = {T_FT:.6f} flow-throughs; cost = {SEC_PER_CELL_STEP:.4e} s/cell-step")
print(f"{'group':7} {'label':26} {'M':>4} {'theta':>7} {'nx':>4} {'ny':>4} {'cells':>6} "
      f"{'steps':>7} {'beta':>8} {'th/thmax':>8} {'rows':>6} {'est_s':>8} {'cap_s':>6} sizing")
for r in rows:
    w += r["est_secs"]
    print(f"{r['group']:7} {r['label']:26} {r['mach']:4g} {r['theta_deg']:7g} {r['nx']:4d} "
          f"{r['ny']:4d} {r['cells']:6d} {r['steps']:7d} {r['beta_deg']:8.3f} "
          f"{r['theta_over_theta_max']:8.3f} {r['rows_crossed']:6.1f} {r['est_secs']:8.1f} "
          f"{r['cap_secs']:6d} {r['sizing']}")
print(f"\n{len(rows)} cases, predicted total {w:.0f} s serial "
      f"({w/60:.1f} min) on Elizabeths-Mac-Mini-class hardware")
print(f"wrote {out}")
