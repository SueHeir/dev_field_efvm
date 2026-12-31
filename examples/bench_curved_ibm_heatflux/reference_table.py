#!/usr/bin/env python3
"""Generate primary-source analytical reference tables for bench_curved_ibm_heatflux.

Primary sources (read as text extracted from the papers, never from a secondary list):
  1. K. Kitamura, E. Shima, Y. Nakamura, and P. L. Roe (2010),
     "Evaluation of Euler Fluxes for Hypersonic Heating Computations",
     AIAA Journal 48(4):763-776, DOI 10.2514/1.41605, Sec. IV (pp. 770-773):
       - Circular cylinder radius r = 20 mm (0.020 m)
       - Freestream: M_inf = 8.1, P_inf = 370.7 Pa, T_inf = 63.73 K,
         Re_r ~ 1.3e5 (exact from field_efvm_eos::sutherland_viscosity: 1.2547e5), gamma = 1.4, Pr = 0.72
       - Isothermal no-slip wall: T_w = 300 K (T_0 = 900.0 K, T_0/T_w = 3.0)
       - Pitot pressure ratio: P_10 / P_inf = 84.9 (exact Rayleigh-Pitot: 84.938)
       - Stagnation heat transfer: q_FR = 17.5 W/cm^2 (2-D Fay-Riddell C=0.57: 18.070 W/cm^2)
       - Wall cell Reynolds number criterion: Re_cell <= 3 (Klopfer & Yee 1988,
         AIAA Paper 88-0233, cited in Kitamura 2010 Sec. IV p. 772 [41];
         Kitamura baseline grid: Re_cell = 1.3, fine grid: Re_cell = 0.7).
  2. J. A. Fay and F. R. Riddell (1958),
     "Theory of Stagnation Point Heat Transfer in Dissociated Air",
     Journal of the Aeronautical Sciences 25(2):73-85, Eq. (63) & footnote:
       - Perfect-gas 2-D circular cylinder stagnation heat flux:
         q_0 = C_2D * Pr^(-0.6) * (rho_e * mu_e)^0.4 * (rho_w * mu_w)^0.1
               * sqrt(du_e/ds) * (h_0 - h_w), C_2D = 0.57,
         with Newtonian stagnation velocity gradient
         du_e/ds = (1/r) * sqrt(2 * (P_02 - P_inf) / rho_02).
  3. N. H. Kemp, P. H. Rose, and R. W. Detra (1959),
     "Laminar Heat Transfer Around Blunt Bodies in Dissociated Air",
     Journal of the Aeronautical Sciences 26(7):421-430 (and L. Lees 1956):
       - Laminar circumferential heating ratio q(theta)/q_0 on a 2-D cylinder
         using exact isentropic edge flow over modified Newtonian pressure
         p_e(theta)/p_0 = cos^2(theta) + (P_inf/p_0) * sin^2(theta).
  4. F. S. Billig (1967),
     "Shock-Wave Shapes Around Spherical- and Cylindrical-Nosed Bodies",
     Journal of Spacecraft and Rockets 4(6):822-823:
       - Circular cylinder bow-shock standoff: Delta/R = 0.386 * exp(4.67 / M_inf^2).
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent

GAMMA = 1.4
R_GAS = 287.058
PR = 0.72
CP = GAMMA * R_GAS / (GAMMA - 1.0)
R_CYL = 0.020  # 20 mm (Kitamura et al. 2010 Nomenclature & Sec. IV)


def mu_sutherland(T: float) -> float:
    """Sutherland viscosity for air matching field_efvm_eos::sutherland_viscosity."""
    mu_ref = 1.827e-5
    t_ref = 291.15
    s = 120.0
    return mu_ref * ((T / t_ref) ** 1.5) * (t_ref + s) / (T + s)


def rayleigh_pitot_ratio(M: float, gamma: float = GAMMA) -> float:
    t1 = ((gamma + 1.0) * M * M / 2.0) ** (gamma / (gamma - 1.0))
    t2 = ((gamma + 1.0) / (2.0 * gamma * M * M - (gamma - 1.0))) ** (1.0 / (gamma - 1.0))
    return t1 * t2


def billig_cylinder_standoff(M: float) -> float:
    return 0.386 * math.exp(4.67 / (M * M))


def build_arm_reference(
    arm_id: str,
    description: str,
    M_inf: float,
    P_inf: float,
    T_inf: float,
    T_w: float,
    r_cyl: float = R_CYL,
    paper_q_fr_wm2: float | None = None,
    paper_p0_over_pinf: float | None = None,
) -> dict:
    rho_inf = P_inf / (R_GAS * T_inf)
    a_inf = math.sqrt(GAMMA * R_GAS * T_inf)
    u_inf = M_inf * a_inf
    mu_inf = mu_sutherland(T_inf)
    mu_w = mu_sutherland(T_w)
    re_r = rho_inf * u_inf * r_cyl / mu_inf

    T0 = T_inf * (1.0 + 0.5 * (GAMMA - 1.0) * M_inf * M_inf)
    p02_ratio = rayleigh_pitot_ratio(M_inf)
    P02 = p02_ratio * P_inf
    rho02 = P02 / (R_GAS * T0)
    mu02 = mu_sutherland(T0)
    rho_w = P02 / (R_GAS * T_w)

    du_ds = (1.0 / r_cyl) * math.sqrt(2.0 * (P02 - P_inf) / rho02)
    q_fr_wm2 = (
        0.57
        * (PR ** -0.6)
        * ((rho02 * mu02) ** 0.4)
        * ((rho_w * mu_w) ** 0.1)
        * math.sqrt(du_ds)
        * CP
        * (T0 - T_w)
    )
    delta_r_billig = billig_cylinder_standoff(M_inf)

    # Exact isentropic Lees (1956) / Kemp-Rose-Detra (1959) q(theta)/q_0
    # and modified Newtonian p(theta)/p_0 for theta in [0, 75] deg (1 deg grid).
    due_dth0 = math.sqrt(2.0 * (P02 - P_inf) / rho02)
    n_sub = 10  # 0.1 deg quadrature substeps
    dth_deg = 1.0 / n_sub
    dth_rad = math.radians(dth_deg)
    integral = 0.0
    prev_integrand = 0.0
    profile = []
    for k in range(75 * n_sub + 1):
        th_deg = k * dth_deg
        th = math.radians(th_deg)
        p_ratio = math.cos(th) ** 2 + (P_inf / P02) * (math.sin(th) ** 2)
        Te = T0 * (p_ratio ** ((GAMMA - 1.0) / GAMMA))
        rho_e = (P02 * p_ratio) / (R_GAS * Te)
        mu_e = mu_sutherland(Te)
        ue = math.sqrt(max(0.0, 2.0 * CP * (T0 - Te)))
        integrand = (rho_e * mu_e) / (rho02 * mu02) * ue
        if k > 0:
            integral += 0.5 * (prev_integrand + integrand) * dth_rad
        prev_integrand = integrand
        if k % n_sub == 0:
            deg_int = k // n_sub
            q_ratio = 1.0 if deg_int == 0 else integrand / math.sqrt(2.0 * due_dth0 * integral)
            profile.append(
                {
                    "theta_deg": deg_int,
                    "p_over_p0_newtonian": round(p_ratio, 6),
                    "q_over_q0_lees_krd": round(q_ratio, 6),
                }
            )

    ladder = []
    for r_cells in (10, 20, 40, 80):
        dx = r_cyl / r_cells
        ladder.append(
            {
                "cells_per_radius": r_cells,
                "dx_m": dx,
                "re_cell_inf": re_r / r_cells,
                "re_cell_w": rho_inf * u_inf * dx / mu_w,
                "delta_stag_over_dx_est": (1.0 / math.sqrt(re_r)) * r_cells,
            }
        )

    return {
        "arm_id": arm_id,
        "description": description,
        "geometry": {"radius_m": r_cyl},
        "gas": {"gamma": GAMMA, "r_gas": R_GAS, "pr": PR, "cp": CP},
        "freestream": {
            "mach": M_inf,
            "p_inf_pa": P_inf,
            "t_inf_k": T_inf,
            "rho_inf_kgm3": rho_inf,
            "u_inf_ms": u_inf,
            "mu_inf_pas": mu_inf,
            "re_r": re_r,
        },
        "wall": {
            "t_wall_k": T_w,
            "t0_k": T0,
            "t0_over_tw": T0 / T_w,
            "linear_ghost_t_k": 2.0 * T_w - T0,
            "ghost_clamped_at_stag": (2.0 * T_w - T0) < 0.1 * T_w,
        },
        "analytical": {
            "p02_over_pinf_rp": p02_ratio,
            "p02_pa_rp": P02,
            "q0_fr_2d_wm2": q_fr_wm2,
            "paper_q0_fr_wm2": paper_q_fr_wm2,
            "paper_p0_over_pinf": paper_p0_over_pinf,
            "billig_standoff_over_r": delta_r_billig,
            "klopfer_yee_re_cell_max": 3.0,
            "staircase_area_ratio_limit": 4.0 / math.pi,
        },
        "grid_ladder": ladder,
        "profile_0_to_75_deg": profile,
    }


def main() -> None:
    # Arm A: Kitamura et al. (2010) Sec. IV exact conditions
    arm_a = build_arm_reference(
        arm_id="kitamura",
        description="Kitamura et al. (2010, AIAA J 48(4):763-776 Sec. IV) Mach 8.1 cold-wall cylinder",
        M_inf=8.1,
        P_inf=370.7,
        T_inf=63.73,
        T_w=300.0,
        r_cyl=R_CYL,
        paper_q_fr_wm2=175_000.0,  # 17.5 W/cm^2 (p. 773)
        paper_p0_over_pinf=84.9,  # P_10 / P_inf = 84.9 (p. 773)
    )

    # Arm B: Warm-wall Klopfer-Yee-resolved Mach 6.0 cylinder (Re_r = 240 -> Re_cell = 3.0 at R/dx = 80)
    a_inf_b = math.sqrt(GAMMA * R_GAS * 100.0)
    u_inf_b = 6.0 * a_inf_b
    mu_inf_b = mu_sutherland(100.0)
    rho_inf_b = 240.0 * mu_inf_b / (u_inf_b * R_CYL)
    p_inf_b = rho_inf_b * R_GAS * 100.0
    arm_b = build_arm_reference(
        arm_id="warm",
        description="Mach 6.0 warm-wall perfect-gas cylinder (T_0/T_w=1.491 unclamped, Re_r=240 -> Re_cell=3.0 at R/dx=80)",
        M_inf=6.0,
        P_inf=p_inf_b,
        T_inf=100.0,
        T_w=550.0,
        r_cyl=R_CYL,
    )

    data = {
        "sources": [
            "Kitamura, Shima, Nakamura & Roe (2010), AIAA Journal 48(4):763-776, DOI 10.2514/1.41605, Sec. IV",
            "Klopfer & Yee (1988), AIAA Paper 88-0233 (Re_cell <= 3 criterion, cited in Kitamura 2010 p. 772 [41])",
            "Fay & Riddell (1958), J. Aeronautical Sciences 25(2):73-85, Eq. (63) & footnote",
            "Kemp, Rose & Detra (1959), J. Aeronautical Sciences 26(7):421-430 (Lees 1956 laminar blunt-body q/q_0)",
            "Billig (1967), J. Spacecraft and Rockets 4(6):822-823",
        ],
        "arms": {"kitamura": arm_a, "warm": arm_b},
    }

    out_json = HERE / "reference_table.json"
    out_json.write_text(json.dumps(data, indent=2) + "\n")

    out_csv = HERE / "reference_table.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["arm", "theta_deg", "p_over_p0_newtonian", "q_over_q0_lees_krd"])
        for arm_id, arm in data["arms"].items():
            for row in arm["profile_0_to_75_deg"]:
                w.writerow(
                    [
                        arm_id,
                        row["theta_deg"],
                        f"{row['p_over_p0_newtonian']:.6f}",
                        f"{row['q_over_q0_lees_krd']:.6f}",
                    ]
                )

    print(f"Wrote {out_json} and {out_csv}")
    for arm_id, arm in data["arms"].items():
        print(
            f"  [{arm_id}] M={arm['freestream']['mach']}, Re_r={arm['freestream']['re_r']:.1f}, "
            f"T0={arm['wall']['t0_k']:.1f}K, Tw={arm['wall']['t_wall_k']:.1f}K, "
            f"P02={arm['analytical']['p02_pa_rp']:.2f}Pa, q_FR={arm['analytical']['q0_fr_2d_wm2']:.2f}W/m2"
        )


if __name__ == "__main__":
    main()
