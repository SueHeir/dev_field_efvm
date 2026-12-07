#!/usr/bin/env python3
"""Generate the committed analytic reference tables for `bench_wall_heatflux`.

Three analytic references at increasing difficulty:
  1. Steady 1-D conduction across a quiescent channel with unequal wall
     temperatures T_0 = 300 K, T_1 = 400 K (Fourier's law, exact).
  2. Steady compressible Couette flow with viscous heating and unequal wall
     temperatures (White, *Viscous Fluid Flow*, 3rd ed., 2006, Sec. 3-2.1,
     Eqs. (3-11) & (3-12); Schlichting & Gersten, *Boundary-Layer Theory*,
     8th rev. ed., 2000, Ch. 6).
  3. Laminar flat-plate heat transfer: exact Blasius-Pohlhausen similarity
     solution at Pr = 0.71 over a decade of Re_x (Pohlhausen 1921, ZAMM 1,
     115-121; White, *Viscous Fluid Flow*, 3rd ed., 2006, Sec. 4-3.1 & 4-3.2).

Run:
    python3 examples/bench_wall_heatflux/generate_reference.py

Writes:
    examples/bench_wall_heatflux/reference_table.json
    examples/bench_wall_heatflux/reference_table.csv
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ── Shared gas constants (ideal air, constant-property) ──────────────────────
GAMMA = 1.4
R_GAS = 287.058  # J / (kg K)
CP = GAMMA * R_GAS / (GAMMA - 1.0)  # 1004.703 J / (kg K)
PR = 0.71  # laminar Prandtl number (goal requirement)
P0 = 101325.0  # Pa

# ── Case 1: Steady quiescent channel conduction ──────────────────────────────
COND_H = 1.0  # m
COND_T0 = 300.0  # K (y = 0)
COND_T1 = 400.0  # K (y = H)
COND_MU = 1.0  # Pa s (constant)
COND_K = COND_MU * CP / PR  # W / (m K)
COND_Q_EXACT = -COND_K * (COND_T1 - COND_T0) / COND_H  # W / m^2 (in +y)

# ── Case 2: Compressible Couette flow with viscous heating ───────────────────
COUETTE_H = 1.0  # m
COUETTE_T0 = 300.0  # K (y = 0, stationary)
COUETTE_T1 = 350.0  # K (y = H, moving at U)
COUETTE_U = 400.0  # m / s (M ~ 1.07 at T1, Br = 2.261 > 2 -> heat into both walls)
COUETTE_MU = 1.0  # Pa s (constant)
COUETTE_K = COUETTE_MU * CP / PR  # W / (m K)
COUETTE_BR = COUETTE_MU * COUETTE_U**2 / (COUETTE_K * (COUETTE_T1 - COUETTE_T0))
COUETTE_EC = COUETTE_U**2 / (CP * (COUETTE_T1 - COUETTE_T0))
COUETTE_Q_LO = -COUETTE_K * (COUETTE_T1 - COUETTE_T0) / COUETTE_H - 0.5 * COUETTE_MU * COUETTE_U**2 / COUETTE_H
COUETTE_Q_HI = -COUETTE_K * (COUETTE_T1 - COUETTE_T0) / COUETTE_H + 0.5 * COUETTE_MU * COUETTE_U**2 / COUETTE_H
COUETTE_TAU = COUETTE_MU * COUETTE_U / COUETTE_H
COUETTE_WORK = COUETTE_TAU * COUETTE_U  # == q_hi - q_lo

# ── Case 3: Blasius-Pohlhausen flat plate at Pr = 0.71 ───────────────────────
FP_L = 1.0  # plate length [m]
FP_T_INF = 300.0  # K
FP_T_WALL = 315.0  # K (Delta T = 15 K -> rho_w/rho_inf = 0.952, small property variation)
FP_M_INF = 0.15  # low-Mach compressible
FP_A_INF = math.sqrt(GAMMA * R_GAS * FP_T_INF)
FP_U_INF = FP_M_INF * FP_A_INF
FP_RHO_INF = P0 / (R_GAS * FP_T_INF)
FP_RE_L = 5.0e4  # Re_x in [4000, 40000] over x/L in [0.08, 0.80] (exact decade)
FP_MU = FP_RHO_INF * FP_U_INF * FP_L / FP_RE_L
FP_K = FP_MU * CP / PR


# ── Exact Blasius + Pohlhausen ODE solver (RK4 shooting + quadrature) ────────

def blasius_integrate(alpha: float, eta_max: float = 20.0, n_steps: int = 20000):
    """Integrate 2 f''' + f f'' = 0 from eta=0 to eta_max with f(0)=0, f'(0)=0, f''(0)=alpha."""
    h = eta_max / n_steps
    f, fp, fpp = 0.0, 0.0, alpha
    etas = [0.0]
    fs = [f]
    fps = [fp]
    fpps = [fpp]

    def rhs(y0, y1, y2):
        return y1, y2, -0.5 * y0 * y2

    for i in range(n_steps):
        k1 = rhs(f, fp, fpp)
        k2 = rhs(f + 0.5 * h * k1[0], fp + 0.5 * h * k1[1], fpp + 0.5 * h * k1[2])
        k3 = rhs(f + 0.5 * h * k2[0], fp + 0.5 * h * k2[1], fpp + 0.5 * h * k2[2])
        k4 = rhs(f + h * k3[0], fp + h * k3[1], fpp + h * k3[2])
        f += (h / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        fp += (h / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        fpp += (h / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
        etas.append((i + 1) * h)
        fs.append(f)
        fps.append(fp)
        fpps.append(fpp)
    return etas, fs, fps, fpps


def solve_blasius(eta_max: float = 20.0, n_steps: int = 20000):
    """Find f''(0) such that f'(eta_max) = 1.0 using secant/bisection."""
    lo, hi = 0.30, 0.36
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        _, _, fps, _ = blasius_integrate(mid, eta_max, n_steps)
        if fps[-1] < 1.0:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-15:
            break
    alpha = 0.5 * (lo + hi)
    etas, fs, fps, fpps = blasius_integrate(alpha, eta_max, n_steps)
    return alpha, etas, fs, fps, fpps


def pohlhausen_theta_prime_0(pr: float, alpha: float, etas, fpps) -> float:
    """Exact Pohlhausen quadrature: theta'(0) = 1 / int_0^inf [f''(eta)/f''(0)]^Pr d_eta.

    Uses composite Simpson's rule on the uniform eta grid.
    """
    n = len(etas) - 1
    assert n % 2 == 0
    h = etas[1] - etas[0]
    vals = [(max(fpp, 0.0) / alpha) ** pr for fpp in fpps]
    s = vals[0] + vals[-1] + 4.0 * sum(vals[1:-1:2]) + 2.0 * sum(vals[2:-2:2])
    integral = s * h / 3.0
    return 1.0 / integral


def pohlhausen_ode_crosscheck(pr: float, alpha: float, eta_max: float = 20.0, n_steps: int = 20000) -> float:
    """Independent cross-check: integrate the coupled Blasius + Pohlhausen ODE
    system (2 f''' + f f'' = 0, theta'' + 0.5*Pr*f*theta' = 0) simultaneously
    with RK4 from theta(0)=0, theta'(0)=1 and normalize by theta(eta_max)."""
    h = eta_max / n_steps
    f, fp, fpp, th, thp = 0.0, 0.0, alpha, 0.0, 1.0

    def rhs(y0, y1, y2, y3, y4):
        return y1, y2, -0.5 * y0 * y2, y4, -0.5 * pr * y0 * y4

    for _ in range(n_steps):
        k1 = rhs(f, fp, fpp, th, thp)
        k2 = rhs(
            f + 0.5 * h * k1[0],
            fp + 0.5 * h * k1[1],
            fpp + 0.5 * h * k1[2],
            th + 0.5 * h * k1[3],
            thp + 0.5 * h * k1[4],
        )
        k3 = rhs(
            f + 0.5 * h * k2[0],
            fp + 0.5 * h * k2[1],
            fpp + 0.5 * h * k2[2],
            th + 0.5 * h * k2[3],
            thp + 0.5 * h * k2[4],
        )
        k4 = rhs(
            f + h * k3[0],
            fp + h * k3[1],
            fpp + h * k3[2],
            th + h * k3[3],
            thp + h * k3[4],
        )
        f += (h / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        fp += (h / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        fpp += (h / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
        th += (h / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
        thp += (h / 6.0) * (k1[4] + 2.0 * k2[4] + 2.0 * k3[4] + k4[4])
    return 1.0 / th


def main() -> None:
    alpha, etas, fs, fps, fpps = solve_blasius(eta_max=20.0, n_steps=20000)
    tp0_quad = pohlhausen_theta_prime_0(PR, alpha, etas, fpps)
    tp0_ode = pohlhausen_ode_crosscheck(PR, alpha, eta_max=20.0, n_steps=20000)
    assert abs(tp0_quad - tp0_ode) < 1e-12, f"quad={tp0_quad} vs ode={tp0_ode}"

    # Recovery factor r(Pr) ~ sqrt(Pr) for laminar flat plate (Pohlhausen 1921)
    r_approx = math.sqrt(PR)
    t_aw = FP_T_INF * (1.0 + r_approx * 0.5 * (GAMMA - 1.0) * FP_M_INF**2)

    pr_table = []
    for pr_val in [0.6, 0.7, 0.71, 0.72, 1.0, 2.0, 5.0, 10.0]:
        tp_q = pohlhausen_theta_prime_0(pr_val, alpha, etas, fpps)
        tp_o = pohlhausen_ode_crosscheck(pr_val, alpha, eta_max=20.0, n_steps=20000)
        corr = 0.332 * (pr_val ** (1.0 / 3.0))
        pr_table.append(
            {
                "Pr": pr_val,
                "theta_prime_0_exact": tp_q,
                "theta_prime_0_ode": tp_o,
                "correlation_0p332_Pr_1_3": corr,
                "rel_diff_corr_vs_exact": (corr - tp_q) / tp_q,
            }
        )

    # Decade of Re_x in [4000, 40000] (21 log-spaced stations)
    re_stations = []
    for k in range(21):
        re_x = 0.08 * FP_RE_L * (10.0 ** (k / 20.0))
        x = re_x / FP_RE_L * FP_L
        nu_exact = tp0_quad * math.sqrt(re_x)
        st_exact = nu_exact / (re_x * PR)
        nu_corr = 0.332 * math.sqrt(re_x) * (PR ** (1.0 / 3.0))
        cf_exact = 2.0 * alpha / math.sqrt(re_x)
        re_stations.append(
            {
                "x": x,
                "Re_x": re_x,
                "Nu_x_exact": nu_exact,
                "St_x_exact": st_exact,
                "Nu_x_corr_0p332": nu_corr,
                "Cf_x_exact": cf_exact,
            }
        )

    ref = {
        "generator": "examples/bench_wall_heatflux/generate_reference.py",
        "sources": {
            "couette": "Frank M. White, Viscous Fluid Flow, 3rd ed. (McGraw-Hill, 2006), Sec. 3-2.1, Eqs. (3-11) & (3-12); Schlichting & Gersten, Boundary-Layer Theory, 8th rev. ed. (Springer, 2000), Ch. 6",
            "flat_plate": "E. Pohlhausen (1921), ZAMM 1, 115-121; Frank M. White, Viscous Fluid Flow, 3rd ed. (McGraw-Hill, 2006), Sec. 4-3.1 & 4-3.2 (Nu_x = theta'(0) Re_x^(1/2) ~ 0.332 Re_x^(1/2) Pr^(1/3))",
        },
        "gas": {"gamma": GAMMA, "R": R_GAS, "cp": CP, "Pr": PR, "p0": P0},
        "case1_conduction": {
            "H": COND_H,
            "T0": COND_T0,
            "T1": COND_T1,
            "mu": COND_MU,
            "k": COND_K,
            "q_y_exact": COND_Q_EXACT,
        },
        "case2_couette": {
            "H": COUETTE_H,
            "T0": COUETTE_T0,
            "T1": COUETTE_T1,
            "U": COUETTE_U,
            "mu": COUETTE_MU,
            "k": COUETTE_K,
            "Br": COUETTE_BR,
            "Ec": COUETTE_EC,
            "tau_exact": COUETTE_TAU,
            "work_rate_exact": COUETTE_WORK,
            "q_y_lo_exact": COUETTE_Q_LO,
            "q_y_hi_exact": COUETTE_Q_HI,
            "T_max_exact": COUETTE_T0
            + (COUETTE_T1 - COUETTE_T0) * (0.5 + 1.0 / COUETTE_BR)
            + 0.5 * COUETTE_MU * COUETTE_U**2 / COUETTE_K * (0.5 + 1.0 / COUETTE_BR) * (0.5 - 1.0 / COUETTE_BR),
        },
        "case3_flat_plate": {
            "L": FP_L,
            "T_inf": FP_T_INF,
            "T_wall": FP_T_WALL,
            "M_inf": FP_M_INF,
            "U_inf": FP_U_INF,
            "rho_inf": FP_RHO_INF,
            "Re_L": FP_RE_L,
            "mu": FP_MU,
            "k": FP_K,
            "T_aw_approx": t_aw,
            "blasius_fpp0": alpha,
            "pohlhausen_theta_prime_0_Pr0p71": tp0_quad,
            "pohlhausen_theta_prime_0_ode_check": tp0_ode,
            "correlation_0p332_Pr_1_3": 0.332 * (PR ** (1.0 / 3.0)),
            "pr_table": pr_table,
            "re_stations": re_stations,
        },
    }

    json_path = HERE / "reference_table.json"
    json_path.write_text(json.dumps(ref, indent=2) + "\n")

    csv_path = HERE / "reference_table.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["x", "Re_x", "Nu_x_exact", "St_x_exact", "Nu_x_corr_0p332", "Cf_x_exact"],
        )
        w.writeheader()
        w.writerows(re_stations)

    print(f"Wrote {json_path} and {csv_path}")
    print(f"  Blasius f''(0)                = {alpha:.12f}")
    print(f"  Pohlhausen theta'(0) Pr=0.71  = {tp0_quad:.12f} (ODE check: {tp0_ode:.12f})")
    print(f"  0.332 * Pr^(1/3)              = {0.332 * PR**(1/3):.12f}")
    print(f"  Case 1 q_y_exact              = {COND_Q_EXACT:.6f} W/m^2")
    print(f"  Case 2 Br                     = {COUETTE_BR:.6f}, q_lo = {COUETTE_Q_LO:.4f}, q_hi = {COUETTE_Q_HI:.4f} W/m^2")
    print(f"  Case 3 U_inf                  = {FP_U_INF:.4f} m/s, mu = {FP_MU:.6e} Pa s, T_aw = {t_aw:.4f} K")


if __name__ == "__main__":
    main()
