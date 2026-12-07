#!/usr/bin/env python3
"""Generate primary-source reference tables for Wieting (1987), NASA TM-100484.

All experimental values are transcribed directly from NASA TM-100484 (May 1987,
NTRS 19870017721):
  - Table 10 (p. 204): Test conditions - LaRC 8' HTT (Runs 37, 38, 65)
  - Appendix E (p. 207): Run 37 surface pressure and heat transfer rate data
  - Appendix E (p. 208): Run 38 surface pressure and heat transfer rate data
  - Appendix C (p. 202, Eq. C1): 2-D Fay-Riddell stagnation heat flux formula

Note: TM-100484 Appendix E p. 223 prints identical data rows for Run 65 as
Run 38 (apparent typesetting duplication in the original NASA report); Run 37
is therefore the primary baseline and Run 38 is included for repeatability.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

# Exact SI conversion factors
PSI_TO_PA = 6894.757293168
LBM_FT3_TO_KGM3 = 16.018463374
FT_TO_M = 0.3048
INCH_TO_M = 0.0254
BTU_FT2S_TO_WM2 = 11356.526682227  # IT Btu / (ft^2 * s) -> W/m^2

# Cylinder geometry (TM-100484 Abstract & Ch. 3.3, p. 37)
CYLINDER_DIAMETER_IN = 3.0
CYLINDER_DIAMETER_M = CYLINDER_DIAMETER_IN * INCH_TO_M  # 0.0762 m
CYLINDER_RADIUS_M = 0.5 * CYLINDER_DIAMETER_M  # 0.0381 m

# Cold-wall correction temperature (TM-100484 Appendix E, p. 206)
T_WALL_COLD_R = 530.0
T_WALL_COLD_K = T_WALL_COLD_R * 5.0 / 9.0  # 294.4444 K

# Normalization factors for 8' HTT undisturbed runs (Appendix E, pp. 207-208)
Q0_BTU_FT2S = 59.0
Q0_WM2 = Q0_BTU_FT2S * BTU_FT2S_TO_WM2  # 670035.07 W/m^2
P0_PSIA = 5.5
P0_PA = P0_PSIA * PSI_TO_PA  # 37921.165 Pa

# Table 10 (p. 204): Test conditions - 8' HTT undisturbed runs
RUNS_TABLE10 = {
    "run37": {
        "run": 37,
        "mach": 6.47,
        "p_inf_psia": 0.0940,
        "rho_inf_lbm_ft3": 0.566e-3,
        "t_inf_r": 434.7,
        "u_inf_ft_s": 6674.0,
        "re_inf_per_ft": 0.400e6,
        "h_t_ft2_s2": 2.510e7,
        "t_t_r": 3341.0,
        "p_t_psia": 380.0,
    },
    "run38": {
        "run": 38,
        "mach": 6.46,
        "p_inf_psia": 0.0944,
        "rho_inf_lbm_ft3": 0.583e-3,
        "t_inf_r": 424.3,
        "u_inf_ft_s": 6578.0,
        "re_inf_per_ft": 0.414e6,
        "h_t_ft2_s2": 2.442e7,
        "t_t_r": 3276.0,
        "p_t_psia": 370.0,
    },
}

# Appendix E, p. 207: RUN 37 verbatim transcription (46 gauges)
# Columns: (gage, larc_desig, theta_deg, tw_r, q_q0_hw, q_q0_cw, p_p0)
RUN37_ROWS = [
    (1, 28, -100.0, 561.0, 0.08, 0.08, 0.052),
    (2, 27, -90.0, 580.0, 0.13, 0.13, 0.039),
    (3, 26, -80.0, 605.0, 0.19, 0.20, 0.087),
    (4, 25, -70.0, 639.0, 0.29, 0.30, 0.183),
    (5, 24, -60.0, 674.0, 0.39, 0.41, 0.290),
    (6, 23, -50.0, 721.0, 0.51, 0.55, 0.449),
    (7, 22, -45.0, 735.0, 0.56, 0.60, 0.443),
    (8, 21, -40.0, 761.0, 0.63, 0.69, 0.589),
    (9, 20, -35.0, 778.0, 0.69, 0.76, 0.433),
    (10, 19, -30.0, 797.0, 0.74, 0.82, None),
    (11, 41, -30.0, 806.0, 0.74, 0.83, 0.695),
    (12, 42, -30.0, 796.0, 0.73, 0.81, 0.701),
    (13, 18, -25.0, 818.0, 0.78, 0.88, 0.528),
    (14, 17, -20.0, None, None, None, 0.572),
    (15, 16, -19.0, 816.0, 0.79, 0.88, 0.887),
    (16, 15, -18.0, None, None, None, 0.913),
    (17, 14, -17.0, 843.0, 0.84, 0.95, 0.628),
    (18, 13, -16.0, 865.0, 0.88, 1.01, 0.630),
    (19, 12, -15.0, 845.0, 0.88, 1.00, 0.935),
    (20, 11, -14.0, 861.0, 0.94, 1.07, 0.936),
    (21, 10, -13.0, None, None, None, 0.951),
    (22, 9, -12.0, 845.0, 0.88, 1.00, 0.962),
    (23, 8, -11.0, None, None, None, 0.972),
    (24, 7, -10.0, None, None, None, 0.962),
    (25, 40, -10.0, None, None, None, 0.977),
    (26, 43, -10.0, 858.0, 0.81, 0.92, 0.888),
    (27, 44, -10.0, None, None, None, 0.968),
    (28, 45, -10.0, None, None, None, 0.969),
    (29, 46, -10.0, None, None, None, 0.751),
    (30, 6, -9.0, None, None, None, 0.963),
    (31, 5, -8.0, None, None, None, 0.983),
    (32, 4, -7.0, None, None, None, 0.972),
    (33, 3, -6.0, None, None, None, 0.984),
    (34, 2, -5.0, None, None, None, 0.989),
    (35, 1, 0.0, 849.0, 0.89, 1.01, 1.002),
    (36, 38, 0.0, 837.0, 0.84, 0.95, 0.896),
    (37, 39, 0.0, 858.0, 0.91, 1.04, 0.991),
    (38, 29, 5.0, 845.0, 0.88, 1.00, 0.929),
    (39, 30, 10.0, 839.0, 0.86, 0.97, 0.906),
    (40, 35, 10.0, 839.0, 0.86, 0.97, 0.955),
    (41, 36, 10.0, 833.0, 0.83, 0.94, 0.882),
    (42, 37, 10.0, None, None, None, 0.947),
    (43, 31, 30.0, 784.0, 0.71, 0.78, 0.715),
    (44, 32, 50.0, 716.0, 0.50, 0.53, 0.431),
    (45, 33, 70.0, 643.0, 0.29, 0.30, 0.184),
    (46, 34, 90.0, 586.0, 0.14, 0.14, 0.060),
]

# Appendix E, p. 208: RUN 38 verbatim transcription (46 gauges)
RUN38_ROWS = [
    (1, 28, -100.0, 584.0, 0.09, 0.09, 0.061),
    (2, 27, -90.0, 603.0, 0.14, 0.14, 0.047),
    (3, 26, -80.0, 627.0, 0.19, 0.19, 0.102),
    (4, 25, -70.0, 669.0, 0.30, 0.31, 0.200),
    (5, 24, -60.0, 710.0, 0.41, 0.44, 0.310),
    (6, 23, -50.0, 762.0, 0.53, 0.58, 0.466),
    (7, 22, -45.0, 779.0, 0.58, 0.64, 0.455),
    (8, 21, -40.0, 804.0, 0.64, 0.71, 0.608),
    (9, 20, -35.0, 827.0, 0.70, 0.78, 0.494),
    (10, 19, -30.0, 846.0, 0.74, 0.84, None),
    (11, 41, -30.0, 863.0, 0.75, 0.85, 0.741),
    (12, 42, -30.0, 850.0, 0.74, 0.84, 0.744),
    (13, 18, -25.0, 867.0, 0.80, 0.91, 0.603),
    (14, 17, -20.0, 915.0, 0.93, 1.08, 0.654),
    (15, 16, -19.0, 878.0, 0.82, 0.94, 0.912),
    (16, 15, -18.0, 906.0, 0.94, 1.09, 0.935),
    (17, 14, -17.0, 897.0, 0.90, 1.03, 0.716),
    (18, 13, -16.0, 932.0, 0.88, 1.03, 0.720),
    (19, 12, -15.0, 909.0, 0.94, 1.09, 0.948),
    (20, 11, -14.0, 928.0, 0.96, 1.12, 0.953),
    (21, 10, -13.0, None, None, None, 0.964),
    (22, 9, -12.0, None, None, None, 0.981),
    (23, 8, -11.0, None, None, None, 0.981),
    (24, 7, -10.0, None, None, None, 0.976),
    (25, 40, -10.0, None, None, None, 1.003),
    (26, 43, -10.0, None, None, None, 0.935),
    (27, 44, -10.0, None, None, None, 0.988),
    (28, 45, -10.0, None, None, None, 0.956),
    (29, 46, -10.0, None, None, None, 0.844),
    (30, 6, -9.0, None, None, None, 0.978),
    (31, 5, -8.0, None, None, None, 1.000),
    (32, 4, -7.0, None, None, None, 0.977),
    (33, 3, -6.0, 870.0, 0.80, 0.91, 0.998),
    (34, 2, -5.0, 856.0, 0.76, 0.86, 0.998),
    (35, 1, 0.0, 910.0, 0.92, 1.07, 1.015),
    (36, 38, 0.0, 898.0, 0.87, 1.01, 0.938),
    (37, 39, 0.0, 915.0, 0.93, 1.08, 1.018),
    (38, 29, 5.0, 903.0, 0.90, 1.04, 0.975),
    (39, 30, 10.0, 897.0, 0.88, 1.01, 0.944),
    (40, 35, 10.0, 896.0, 0.88, 1.01, 0.976),
    (41, 36, 10.0, 885.0, 0.84, 0.96, 0.922),
    (42, 37, 10.0, None, None, None, 0.985),
    (43, 31, 30.0, 834.0, 0.71, 0.80, 0.722),
    (44, 32, 50.0, 760.0, 0.52, 0.57, 0.442),
    (45, 33, 70.0, 676.0, 0.30, 0.32, 0.213),
    (46, 34, 90.0, 612.0, 0.15, 0.15, 0.083),
]

# Pressure taps exhibiting systematic low readings in BOTH Run 37 and Run 38
# (consistent with lagged/partially plugged transducer lines at z=0.1-2.9 in):
#   Gage 9 (LaRC 20, -35 deg): 0.433 (R37), 0.494 (R38) vs cos^2(35)=0.671
#   Gage 13 (LaRC 18, -25 deg): 0.528 (R37), 0.603 (R38) vs cos^2(25)=0.821
#   Gage 14 (LaRC 17, -20 deg): 0.572 (R37), 0.654 (R38) vs cos^2(20)=0.883
#   Gage 17 (LaRC 14, -17 deg): 0.628 (R37), 0.716 (R38) vs cos^2(17)=0.915
#   Gage 18 (LaRC 13, -16 deg): 0.630 (R37), 0.720 (R38) vs cos^2(16)=0.924
#   Gage 29 (LaRC 46, -10 deg, z=-10 in spanwise edge): 0.751 (R37), 0.844 (R38)
ANOMALOUS_PRESSURE_GAGES = {9, 13, 14, 17, 18, 29}


def sutherland_mu(T: float) -> float:
    return 1.827e-5 * (T / 291.15) ** 1.5 * (291.15 + 120.0) / (T + 120.0)


def rayleigh_pitot(M: float, gamma: float) -> float:
    term1 = ((gamma + 1.0) ** 2 * M**2 / (4.0 * gamma * M**2 - 2.0 * (gamma - 1.0))) ** (
        gamma / (gamma - 1.0)
    )
    term2 = (1.0 - gamma + 2.0 * gamma * M**2) / (gamma + 1.0)
    return term1 * term2


def main() -> None:
    here = Path(__file__).resolve().parent
    r37 = RUNS_TABLE10["run37"]
    M = r37["mach"]
    p_inf = r37["p_inf_psia"] * PSI_TO_PA
    t_inf = r37["t_inf_r"] * 5.0 / 9.0
    rho_inf_tab = r37["rho_inf_lbm_ft3"] * LBM_FT3_TO_KGM3
    u_inf_tab = r37["u_inf_ft_s"] * FT_TO_M
    re_inf_tab = r37["re_inf_per_ft"] / FT_TO_M

    # Calorically perfect air (dev_field_efvm IdealGas::air())
    gamma = 1.4
    r_air = 287.058
    pr = 0.72
    cp = gamma * r_air / (gamma - 1.0)
    a_inf = math.sqrt(gamma * r_air * t_inf)
    u_inf_air = M * a_inf
    rho_inf_air = p_inf / (r_air * t_inf)
    mu_inf = sutherland_mu(t_inf)
    re_inf_air = rho_inf_air * u_inf_air / mu_inf

    # Analytical references for calorically perfect air
    p_t2_rp = p_inf * rayleigh_pitot(M, gamma)
    t_t2_air = t_inf * (1.0 + 0.5 * (gamma - 1.0) * M**2)
    rho_t2_air = p_t2_rp / (r_air * t_t2_air)
    mu_t2 = sutherland_mu(t_t2_air)
    mu_w = sutherland_mu(T_WALL_COLD_K)
    rho_w = p_t2_rp / (r_air * T_WALL_COLD_K)
    du_dx = (1.0 / CYLINDER_RADIUS_M) * math.sqrt(2.0 * (p_t2_rp - p_inf) / rho_t2_air)
    q0_fay_riddell_2d = (
        0.567
        * pr ** (-0.6)
        * (rho_t2_air * mu_t2) ** 0.4
        * (rho_w * mu_w) ** 0.1
        * cp
        * (t_t2_air - T_WALL_COLD_K)
        * math.sqrt(du_dx)
    )
    billig_delta_r = 0.386 * math.exp(4.67 / (M**2))
    delta_stag_m = CYLINDER_RADIUS_M / math.sqrt(re_inf_air * CYLINDER_RADIUS_M)

    def fmt_rows(rows):
        out = []
        for g, ld, th, tw, qh, qc, pp in rows:
            out.append(
                {
                    "gage": g,
                    "larc_desig": ld,
                    "theta_deg": th,
                    "tw_r": tw,
                    "q_q0_hw": qh,
                    "q_q0_cw": qc,
                    "p_p0": pp,
                    "pressure_anomalous": g in ANOMALOUS_PRESSURE_GAGES,
                }
            )
        return out

    payload = {
        "source": "Wieting, A. R. (1987). Experimental Study of Shock Wave Interference Heating on a Cylindrical Leading Edge. NASA TM-100484 (NTRS 19870017721).",
        "geometry": {
            "diameter_in": CYLINDER_DIAMETER_IN,
            "diameter_m": CYLINDER_DIAMETER_M,
            "radius_m": CYLINDER_RADIUS_M,
        },
        "cold_wall": {
            "t_wall_r": T_WALL_COLD_R,
            "t_wall_k": T_WALL_COLD_K,
        },
        "normalization_tm": {
            "q0_btu_ft2s": Q0_BTU_FT2S,
            "q0_wm2": Q0_WM2,
            "p0_psia": P0_PSIA,
            "p0_pa": P0_PA,
        },
        "run37_si": {
            "mach": M,
            "p_inf_pa": p_inf,
            "t_inf_k": t_inf,
            "rho_inf_tab_kgm3": rho_inf_tab,
            "u_inf_tab_ms": u_inf_tab,
            "re_inf_tab_per_m": re_inf_tab,
            "re_d_tab": re_inf_tab * CYLINDER_DIAMETER_M,
            "t_total_k": r37["t_t_r"] * 5.0 / 9.0,
            "p_total_pa": r37["p_t_psia"] * PSI_TO_PA,
        },
        "calorically_perfect_air_ref": {
            "gamma": gamma,
            "r_gas": r_air,
            "prandtl": pr,
            "a_inf_ms": a_inf,
            "u_inf_ms": u_inf_air,
            "rho_inf_kgm3": rho_inf_air,
            "re_inf_per_m": re_inf_air,
            "re_d": re_inf_air * CYLINDER_DIAMETER_M,
            "p_t2_rayleigh_pitot_pa": p_t2_rp,
            "t_t2_k": t_t2_air,
            "q0_fay_riddell_2d_wm2": q0_fay_riddell_2d,
            "billig_delta_over_r": billig_delta_r,
            "est_stag_bl_thickness_m": delta_stag_m,
        },
        "run37_table": fmt_rows(RUN37_ROWS),
        "run38_table": fmt_rows(RUN38_ROWS),
    }

    (here / "reference_table.json").write_text(json.dumps(payload, indent=2) + "\n")

    with (here / "reference_table.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "run",
                "gage",
                "larc_desig",
                "theta_deg",
                "tw_r",
                "q_q0_hw",
                "q_q0_cw",
                "p_p0",
                "pressure_anomalous",
            ]
        )
        for run_id, rows in [(37, RUN37_ROWS), (38, RUN38_ROWS)]:
            for g, ld, th, tw, qh, qc, pp in rows:
                w.writerow(
                    [
                        run_id,
                        g,
                        ld,
                        f"{th:.1f}",
                        "" if tw is None else f"{tw:.1f}",
                        "" if qh is None else f"{qh:.2f}",
                        "" if qc is None else f"{qc:.2f}",
                        "" if pp is None else f"{pp:.3f}",
                        int(g in ANOMALOUS_PRESSURE_GAGES),
                    ]
                )

    print(
        f"Wrote reference_table.json & reference_table.csv "
        f"(Run 37: {len(RUN37_ROWS)} rows, Run 38: {len(RUN38_ROWS)} rows; "
        f"P_t2_RP={p_t2_rp:.1f} Pa, q0_FR_2D={q0_fay_riddell_2d/1e3:.2f} kW/m^2)"
    )


if __name__ == "__main__":
    main()
