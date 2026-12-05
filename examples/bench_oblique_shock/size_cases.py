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
*checked* against it to the step.  GRASS's acoustic CFL (cfd_solver's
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

## The mesh rule, and the cell-aspect-ratio arm

Attempts 1-5's mesh rule clamped the wall-normal extent at `0.30*LX` with a
24-row floor and tied `dy = dx`.  At M1 = 5 the wave is shallow enough that both
matrix cases landed on that floor, so the exact shock climbed only ~6.3 cell rows
across the beta fit window and the column detector's own spread (1.012 deg and
1.064 deg) came out 4x *larger* than band B1 (0.25 deg): the B1 verdict there
measured the instrument, not the solver.

`main.rs` now has exactly ONE rule, `wave_scaled`: it sizes `ly` from the exact
wave slope with no clamp and picks `ny` from a declared minimum row crossing
(32 rows; see README section 5.2), which the slope cancels out of.  The clamped
rule is gone from the tree, so every case in this table is sized by the one rule
and `cases.tsv` no longer carries a per-case sizing column.

The `aspect` group is the one exception to "ny comes from the rule", and it is
not a different rule: it forces `ny` directly with `--ny`, which varies
`dx/dy = ny*dx/ly` at fixed (M1, theta, n_x) -- `ly` does not move -- so it is a
controlled sweep of cell aspect ratio.  It exists to test whether wall-normal
stretching is what drove the M1 = 5 density residual to 1.9e-14 where every
square-cell case floors on a ~1e-4 limit cycle (README section 6 weakness 3).
Its coarsest rungs are deliberately under-resolved for the beta detector; their
beta is withheld by the section 5.2 rule, and the residual is what they are for.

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

# main.rs's mesh rule, mirrored here only to predict cell counts and dt.
# Any change must be made in both places; `assert_mesh_matches_committed()`
# below checks this mirror against every committed JSON.
LY_FACTOR = 1.30
NY_FLOOR = 24
FIT_LO, FIT_HI = 0.25, 0.85
MIN_SHOCK_ROWS = 32.0     # the declared row crossing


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


def mesh_size(mach, theta_deg, nx, ny_override=None, min_shock_rows=MIN_SHOCK_ROWS):
    """main.rs's `size_mesh`, mirrored. Returns (ny, ly, dy, rows_crossed)."""
    th = math.radians(theta_deg)
    slope = math.tan(beta_weak(mach, th) - th)
    dx = LX / nx
    ly = LY_FACTOR * LX * slope
    if ny_override is not None:
        ny = ny_override
    else:
        ny_rows = math.ceil(min_shock_rows * LY_FACTOR / (FIT_HI - FIT_LO))
        # ceil, not round: see the comment on main.rs's `size_mesh`.
        ny = max(ny_rows, math.ceil(ly / dx - 1e-9), NY_FLOOR)
    dy = ly / ny
    return ny, ly, dy, slope * (FIT_HI - FIT_LO) * LX / dy


def predict_dt_for_dy(mach, theta_deg, nx, dy):
    """cfd_solver's inviscid CFL, summed over axes, at the freestream state.

    dz = dx: the mesh is one cell deep with bounds_hi[2] = dx.  Takes `dy`
    rather than a sizing rule so that the self-check below can be run against
    the landed JSON's own RECORDED mesh -- that run predates the rule in this
    tree and there is deliberately no code here that reproduces it.
    """
    th = math.radians(theta_deg)
    v1 = mach * A_INF
    dx = LX / nx
    lam = ((v1 * math.cos(th) + A_INF) / dx
           + (v1 * math.sin(th) + A_INF) / dy
           + A_INF / dx)
    return CFL / lam


def predict_dt(mach, theta_deg, nx, ny_override=None):
    _ny, _ly, dy, _rows = mesh_size(mach, theta_deg, nx, ny_override)
    return predict_dt_for_dy(mach, theta_deg, nx, dy)


def steps_for_dt(mach, theta_deg, dt, t_ft=T_FT):
    th = math.radians(theta_deg)
    t_flow_through = LX / (mach * A_INF * math.cos(th))
    return t_ft * t_flow_through / dt


def predict_steps(mach, theta_deg, nx, ny_override=None, t_ft=T_FT):
    """Steps to give this case the same `t_ft` streamwise flow-throughs."""
    return steps_for_dt(mach, theta_deg, predict_dt(mach, theta_deg, nx, ny_override), t_ft)


# ── self-check: the dt model must reproduce the landed run ────────────────────
# Fed the landed run's own recorded mesh (dy = ly/ny, square there), because the
# rule that produced it has been retired and nothing in this tree re-derives it.
LANDED_DY = landed["ly"] / landed["ny"]
_landed_dt = predict_dt_for_dy(landed["mach"], landed["theta_deg"], landed["nx"], LANDED_DY)
pred = steps_for_dt(landed["mach"], landed["theta_deg"], _landed_dt)
assert abs(pred - LANDED_STEPS) < 1.0, f"dt model predicts {pred}, landed ran {LANDED_STEPS}"
pred_t = LANDED_STEPS * _landed_dt
assert abs(pred_t / landed["run"]["sim_time"] - 1.0) < 1e-4, (pred_t, landed["run"]["sim_time"])

# The collapsed square-cell form of the same rule, kept as an independent check
# that generalising to dy != dx did not change the isotropic answer.
_th = math.radians(landed["theta_deg"])
_collapsed = (T_FT * (landed["nx"] / CFL)
              * (math.cos(_th) + math.sin(_th) + 3.0 / landed["mach"]) / math.cos(_th))
assert abs(LANDED_DY - LX / landed["nx"]) < 1e-15, "the landed mesh was square"
assert abs(_collapsed - pred) < 1e-6, (_collapsed, pred)


# ── self-check: the mesh rule must reproduce every committed mesh ────────────
# The ONE record it cannot is `onepoint_m3_t20_n64.json`, the landed PR #31 gate:
# it was produced under the superseded clamped rule, which this tree no longer
# contains, so it is skipped by label with that said out loud rather than
# silently tolerated.  Its two inherited numbers (T_ft and s/cell-step) do not
# depend on the mesh rule.
PRE_FIX_RECORDS = {"onepoint_m3_t20_n64"}


def assert_mesh_matches_committed():
    """Re-derive (ny, ly, dy) for every JSON in results/ and insist on an exact
    match, so this script and main.rs cannot drift apart silently."""
    import glob
    n = skipped = 0
    for path in sorted(glob.glob(os.path.join(HERE, "results", "*.json"))):
        label = os.path.basename(path)[:-5]
        if label == "summary":
            continue
        with open(path) as fh:
            d = json.load(fh)
        if label in PRE_FIX_RECORDS or d.get("mesh_sizing", "legacy_clamped") != "wave_scaled":
            skipped += 1
            continue
        over = d.get("ny_override") or None
        ny, ly, dy, _rows = mesh_size(d["mach"], d["theta_deg"], d["nx"], over)
        assert ny == d["ny"], f"{path}: ny {ny} != {d['ny']} (ny_override={over})"
        assert abs(ly / d["ly"] - 1.0) < 1e-9, f"{path}: ly {ly} != {d['ly']}"
        if "dy" in d:
            assert abs(dy / d["dy"] - 1.0) < 1e-9, f"{path}: dy {dy} != {d['dy']}"
        n += 1
    print(f"mesh rule reproduces {n} committed case mesh(es) exactly "
          f"({skipped} pre-fix record(s) skipped: {sorted(PRE_FIX_RECORDS)})")


assert_mesh_matches_committed()

# ── the declared case table ───────────────────────────────────────────────────
# group        label                 M     theta_deg  nx    ny_override
#
# There is one mesh rule, so there is no per-case sizing column any more.  The
# `aspect` group forces `ny` with `--ny` instead of taking it from the declared
# row count; that is a knob on the SAME rule (`ly` is unchanged), not a second
# rule, and it is the controlled cell-aspect-ratio sweep of README section 6
# weakness 3.
CASES = []
for mach in (2.0, 3.0, 5.0):
    for th in (10.0, 20.0):
        CASES.append(("matrix", f"matrix_m{mach:g}_t{th:g}_n64", mach, th, 64, None))
for nx in (64, 96, 128, 192):
    CASES.append(("ladder", f"ladder_m3_t20_n{nx:03d}", 3.0, 20.0, nx, None))

# the ONE near-detachment point: M = 3 (same Mach as the gated point, so theta
# is the only thing that changed), at theta/theta_max = 0.98.  Rounded to 0.01
# deg so the number in the label is the number run.
_, th_max_3 = detachment(3.0)
TH_ND = round(math.degrees(th_max_3) * 0.98, 2)
CASES.append(("detach", f"detach_m3_t{TH_ND:g}_n64", 3.0, TH_ND, 64, None))

# ── the cell-aspect-ratio arm ────────────────────────────────────────────────
# Fixed (M1 = 5, theta = 20 deg, n_x = 64) -- the cell whose residual fell to
# 1.9e-14 on the rule's own mesh -- with `ny` forced to six values spanning
# dx/dy = 1 (square, which is what every pre-fix case ran) to dx/dy = 10.  The
# rule's own choice (ny = 70, dx/dy = 4.87) is one of the six by construction,
# so the arm contains the observation it is testing.
ASPECT_M, ASPECT_TH, ASPECT_NX = 5.0, 20.0, 64
_, _ly_a, _, _ = mesh_size(ASPECT_M, ASPECT_TH, ASPECT_NX)
_ny_rule, _, _, _ = mesh_size(ASPECT_M, ASPECT_TH, ASPECT_NX)
# ny for a target dx/dy: dx/dy = ny*dx/ly  =>  ny = round(target * ly / dx).
ASPECT_NYS = sorted({max(8, int(round(t * _ly_a * ASPECT_NX / LX))) for t in (1.0, 2.0, 3.0, 7.0, 10.0)}
                    | {_ny_rule})
for ny_f in ASPECT_NYS:
    CASES.append(("aspect", f"aspect_m5_t20_n64_ny{ny_f:03d}", ASPECT_M, ASPECT_TH,
                  ASPECT_NX, ny_f))

rows = []
for group, label, mach, th, nx, ny_over in CASES:
    steps = int(math.ceil(predict_steps(mach, th, nx, ny_over)))
    ny, _ly, _dy, rows_crossed = mesh_size(mach, th, nx, ny_over)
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
            ny_override=ny_over, aspect=(LX / nx) / _dy,
            rows_crossed=rows_crossed,
            beta_deg=math.degrees(beta), theta_over_theta_max=th / math.degrees(thm),
        )
    )

out = os.path.join(HERE, "cases.tsv")
with open(out, "w") as fh:
    fh.write("# generated by size_cases.py from results/onepoint_m3_t20_n64.json\n")
    fh.write(f"# T_ft = {T_FT:.6f} streamwise flow-throughs (the landed run's recorded settling budget)\n")
    fh.write(f"# cost model = {SEC_PER_CELL_STEP:.6e} s per cell-step (landed wall_secs on Elizabeths-Mac-Mini)\n")
    fh.write(f"# one mesh rule: ly = {LY_FACTOR:g}*LX*tan(beta-theta), ny from the declared "
             f">= {MIN_SHOCK_ROWS:g} wall-normal rows crossed, dy = ly/ny <= dx\n")
    fh.write("# ny_override: '-' = ny from the rule; an integer = --ny N, the cell-aspect-ratio arm\n")
    fh.write("group\tlabel\tmach\ttheta_deg\tnx\tsteps\tcap_secs\tny_override\n")
    for r in rows:
        over = "-" if r["ny_override"] is None else str(r["ny_override"])
        fh.write(f"{r['group']}\t{r['label']}\t{r['mach']:g}\t{r['theta_deg']:g}\t{r['nx']}\t{r['steps']}\t{r['cap_secs']}\t{over}\n")

w = 0.0
print(f"T_ft = {T_FT:.6f} flow-throughs; cost = {SEC_PER_CELL_STEP:.4e} s/cell-step")
print(f"{'group':7} {'label':28} {'M':>4} {'theta':>7} {'nx':>4} {'ny':>4} {'cells':>6} "
      f"{'steps':>7} {'beta':>8} {'th/thmax':>8} {'rows':>6} {'dx/dy':>6} {'est_s':>8} "
      f"{'cap_s':>6} ny_override")
for r in rows:
    w += r["est_secs"]
    print(f"{r['group']:7} {r['label']:28} {r['mach']:4g} {r['theta_deg']:7g} {r['nx']:4d} "
          f"{r['ny']:4d} {r['cells']:6d} {r['steps']:7d} {r['beta_deg']:8.3f} "
          f"{r['theta_over_theta_max']:8.3f} {r['rows_crossed']:6.1f} {r['aspect']:6.3f} "
          f"{r['est_secs']:8.1f} {r['cap_secs']:6d} "
          f"{'-' if r['ny_override'] is None else r['ny_override']}")
print(f"\n{len(rows)} cases, predicted total {w:.0f} s serial "
      f"({w/60:.1f} min) on Elizabeths-Mac-Mini-class hardware")
print(f"wrote {out}")
