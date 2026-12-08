# `bench_impinging_jet` — Machine-Generated Sweep Report

## 1. Inviscid Euler Arm — Run Summary & Positivity Record

| case_id | host | arch | grid (nx×ny) | steps | cross | avg | wall (s) | conv | min_rho | min_p (Pa) | bad_cells | p_stag/p0 | C_F | C_F_th | z_shock/D | Δ/D | bubble (rec only) |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `pr1.42_freejet_n16` | Elizabeths-Mac-Mini | aarch64 | 128×64 | 25950 | 10.00 | 1929 | 55.0 | max_x | 1.381e+00 | 5.08e+04 | 0 | — | — | 0.8958 | xM=0.684 | — | — |
| `pr1.42_z1.96_n16` | Elizabeths-Mac-Mini | aarch64 | 67×96 | 27948 | 10.00 | 1932 | 63.2 | max_x | 2.228e+00 | 1.12e+05 | 0 | 0.9488 | 1.0653 | 0.8958 | 1.459 | 0.501 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z1.96_n24` | Elizabeths-Mac-Mini | aarch64 | 99×144 | 44244 | 10.00 | 3076 | 208.0 | max_x | 1.785e+00 | 8.32e+04 | 0 | 0.9418 | 1.3203 | 0.8958 | 1.471 | 0.489 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z1.96_n8` | Elizabeths-Mac-Mini | aarch64 | 36×48 | 12600 | 9.28 | 848 | 7.0 | yes | 3.027e+00 | 1.91e+05 | 0 | 0.9430 | 0.4395 | 0.8958 | 1.506 | 0.454 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z10.00_n16` | Elizabeths-Mac-Mini | aarch64 | 196×128 | 21890 | 3.14 | 104 | 300.0 | !cap | 1.555e+00 | 7.52e+04 | 0 | 0.8007 | 3.1944 | 0.8958 | 8.910 | 1.090 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z5.00_n16` | Elizabeths-Mac-Mini | aarch64 | 116×96 | 41724 | 10.00 | 2934 | 123.8 | max_x | 1.796e+00 | 8.47e+04 | 0 | 0.9110 | 1.2849 | 0.8958 | 4.630 | 0.370 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z7.32_n16` | Elizabeths-Mac-Mini | aarch64 | 153×128 | 29694 | 5.03 | 1215 | 300.0 | !cap | 1.694e+00 | 7.87e+04 | 0 | 0.8732 | 1.3833 | 0.8958 | 6.920 | 0.400 | no (pmax/ps=1.000, inw=False) |
| `pr3.57_freejet_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 128×64 | 27000 | 4.40 | 1667 | 68.5 | yes | 2.753e-02 | 1.25e+04 | 0 | — | — | 1.1199 | xM=2.271 | — | — |
| `pr3.57_z1.96_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 67×96 | 32097 | 10.00 | 2252 | 61.1 | max_x | 6.685e-01 | 1.97e+04 | 0 | 0.4002 | 1.4119 | 1.1199 | 1.165 | 0.795 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z1.96_n24` | Elizabeths-Mac-Mini-2 | aarch64 | 99×144 | 49056 | 10.00 | 3436 | 215.9 | max_x | 4.730e-01 | 1.65e+04 | 0 | 0.3992 | 1.6460 | 1.1199 | 1.071 | 0.889 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z1.96_n8` | Elizabeths-Mac-Mini-2 | aarch64 | 36×48 | 15384 | 10.00 | 1074 | 7.6 | max_x | 9.189e-01 | 2.93e+04 | 0 | 0.4252 | 1.2218 | 1.1199 | 1.139 | 0.821 | YES (pmax/ps=1.047, inw=True) |
| `pr3.57_z10.00_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 196×128 | 26091 | 3.48 | 374 | 300.0 | !cap | 4.350e-01 | 8.38e+03 | 0 | 0.2653 | 0.4405 | 1.1199 | 3.972 | 6.028 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z5.00_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 116×96 | 45840 | 10.00 | 3214 | 146.0 | max_x | 3.593e-01 | 9.08e+03 | 0 | 0.3023 | 1.5568 | 1.1199 | 1.519 | 3.481 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z7.32_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 153×128 | 47250 | 7.31 | 2821 | 300.0 | !cap | 3.991e-01 | 9.01e+03 | 0 | 0.3093 | 1.4625 | 1.1199 | 7.219 | 0.101 | no (pmax/ps=1.000, inw=True) |

## 2. Inviscid Euler Arm — Gate Verdicts (Pre-Run Declared Bands)

| Gate | Station | Measured | Reference | Band | Verdict |
|---|---|---|---|---|---|
| G1_CF | `pr1.42_z1.96_n16` | 1.0653 (rel 18.9%) | 0.8958 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr1.42_z1.96_n16` | Δ/D=0.50 | zTP/zTM=2.87 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `pr1.42_z1.96_n16` | 0.9488 (|Δ|=0.0363) | 0.9125 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `pr1.42_z5.00_n16` | 1.2849 (rel 43.4%) | 0.8958 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr1.42_z5.00_n16` | Δ/D=0.37 | zTP/zTM=7.31 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `pr1.42_z5.00_n16` | 0.9110 (|Δ|=0.0240) | 0.9350 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `pr1.42_z7.32_n16` | 1.3833 (rel 54.4%) | 0.8958 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr1.42_z7.32_n16` | Δ/D=0.40 | zTP/zTM=10.71 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `pr1.42_z7.32_n16` | 0.8732 (|Δ|=0.0187) | 0.8545 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `pr1.42_z10.00_n16` | 3.1944 (rel 256.6%) | 0.8958 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr1.42_z10.00_n16` | Δ/D=1.09 | zTP/zTM=14.63 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `pr1.42_z10.00_n16` | 0.8007 (|Δ|=0.1056) | 0.6951 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `pr3.57_z1.96_n16` | 1.4119 (rel 26.1%) | 1.1199 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr3.57_z1.96_n16` | zTS/zTM=0.513, Δ/zTM=0.350 | 0.647 (LH80 Fig. 8, zTP/zTM=0.86) | |Δ(zTS/zTM)| <= 0.12 | **FAIL** |
| G3_Pstag | `pr3.57_z1.96_n16` | 0.4002 (|Δ|=0.0581) | 0.3421 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `pr3.57_z5.00_n16` | 1.5568 (rel 39.0%) | 1.1199 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr3.57_z5.00_n16` | zTS/zTM=0.669, Δ/zTM=1.533 | 0.950 (LH80 Fig. 8, zTP/zTM=2.20) | |Δ(zTS/zTM)| <= 0.12 | **FAIL** |
| G3_Pstag | `pr3.57_z5.00_n16` | 0.3023 (|Δ|=0.0410) | 0.2613 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `pr3.57_z7.32_n16` | 1.4625 (rel 30.6%) | 1.1199 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr3.57_z7.32_n16` | Δ/D=0.10 | zTP/zTM=3.22 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `pr3.57_z7.32_n16` | 0.3093 (|Δ|=0.1024) | 0.4117 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `pr3.57_z10.00_n16` | 0.4405 (rel 60.7%) | 1.1199 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `pr3.57_z10.00_n16` | Δ/D=6.03 | zTP/zTM=4.40 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `pr3.57_z10.00_n16` | 0.2653 (|Δ|=0.2335) | 0.4988 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **FAIL** |
| G4_Radial | `pr1.42_z1.96_n16` | RMS=0.0645 (11 pts) | DS71 Fig. 14(a) z/D=1.96 | RMS <= 0.15 | **PASS** |
| G4_Radial | `pr1.42_z7.32_n16` | RMS=0.1603 (8 pts) | DS71 Fig. 14(a) z/D=7.32 | RMS <= 0.15 | **FAIL** |
| G4_Radial | `pr3.57_z7.32_n16` | RMS=0.3053 (13 pts) | DS71 Fig. 13 z/D=7.32 | RMS <= 0.15 | **FAIL** |
| G5_GridConv | `pr1.42_z1.96 (16 vs 24)` | Δp_stag=0.75%, ΔC_F=19.32% | n=16 vs n=24 | <= 5% | **FAIL** |
| G5_GridConv | `pr3.57_z1.96 (16 vs 24)` | Δp_stag=0.23%, ΔC_F=14.22% | n=16 vs n=24 | <= 5% | **FAIL** |

**Totals:** 8 PASS, 15 FAIL, 6 N/A, 0 WITHHELD.

## 3. RANS SST-Pope Arm (`AxisymmetricMesh` + `AxisymViscousPlugin` + `SstPlugin`, `pope_round_jet = true`) — Run Summary & Turbulence Record

| case_id | host | arch | grid (nx×ny) | steps | cross | avg | wall (s) | conv | min_rho | min_p (Pa) | bad_cells | p_stag/p0 | C_F | C_F(r≤2D) | C_F_th | z_shock/D | Δ/D | max(μ_t/μ) | max(χ) | min(β2*/β2) | y+_max | bubble (rec only) |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `sst_pope_pr1.42_freejet_n16` | Elizabeths-Mac-Mini | aarch64 | 128×64 | 22700 | 8.48 | 1550 | 144.1 | yes | 2.705e+00 | 1.57e+05 | 0 | — | — | — | 0.8958 | xM=0.745 | — | 1301.4 | 8.434e-01 | 0.5000 | — | — |
| `sst_pope_pr1.42_z1.96_n16` | Elizabeths-Mac-Mini | aarch64 | 63×96 | 26400 | 9.32 | 1783 | 142.3 | yes | 2.363e+00 | 1.25e+05 | 0 | 0.9442 | 0.6859 | 0.7243 | 0.8958 | 1.497 | 0.463 | 462.9 | 9.597e+01 | 0.5000 | 230.9 | no (pmax/ps=1.000, inw=False) |
| `sst_pope_pr1.42_z1.96_n24` | Elizabeths-Mac-Mini | aarch64 | 95×144 | 36400 | 8.06 | 2264 | 542.9 | yes | 1.984e+00 | 9.65e+04 | 0 | 0.9353 | 0.7320 | 0.7813 | 0.8958 | 1.487 | 0.473 | 433.2 | 4.551e+01 | 0.5000 | 162.6 | no (pmax/ps=1.000, inw=False) |
| `sst_pope_pr1.42_z1.96_n8` | Elizabeths-Mac-Mini | aarch64 | 32×48 | 10400 | 7.61 | 627 | 13.2 | yes | 3.074e+00 | 1.94e+05 | 0 | 0.9372 | 0.4878 | 0.5844 | 0.8958 | 1.529 | 0.431 | 440.3 | 2.718e+02 | 0.5000 | 381.4 | no (pmax/ps=1.000, inw=False) |
| `sst_pope_pr1.42_z10.00_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 192×128 | 67900 | 8.60 | 4385 | 1956.8 | yes | 2.818e+00 | 1.66e+05 | 0 | 0.8069 | 0.8283 | 0.7728 | 0.8958 | 9.906 | 0.094 | 1130.9 | 9.921e+01 | 0.5000 | 143.5 | no (pmax/ps=1.000, inw=False) |
| `sst_pope_pr1.42_z5.00_n16` | Elizabeths-Mac-Mini | aarch64 | 112×96 | 34424 | 7.96 | 2153 | 600.0 | !cap | 2.136e+00 | 1.14e+05 | 0 | 0.9774 | 0.7712 | 0.7655 | 0.8958 | 4.535 | 0.465 | 779.2 | 1.307e+02 | 0.5000 | 214.1 | no (pmax/ps=1.000, inw=False) |
| `sst_pope_pr1.42_z7.32_n16` | Elizabeths-Mac-Mini | aarch64 | 149×128 | 63471 | 10.00 | 4453 | 1422.6 | max_x | 2.819e+00 | 1.66e+05 | 0 | 0.9711 | 0.7950 | 0.7704 | 0.8958 | 7.226 | 0.094 | 956.6 | 2.628e+02 | 0.5000 | 188.4 | no (pmax/ps=1.000, inw=False) |
| `sst_pope_pr3.57_freejet_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 128×64 | 18400 | 4.35 | 861 | 158.4 | yes | 4.390e-01 | 1.03e+04 | 0 | — | — | — | 1.1199 | xM=2.057 | — | 607.1 | 2.025e+01 | 0.5000 | — | — |
| `sst_pope_pr3.57_z1.96_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 63×96 | 31860 | 10.00 | 2235 | 197.7 | max_x | 7.433e-01 | 2.49e+04 | 0 | 0.3765 | 1.0444 | 1.0490 | 1.1199 | 1.226 | 0.734 | 226.6 | 4.284e+01 | 0.5000 | 121.9 | no (pmax/ps=1.009, inw=True) |
| `sst_pope_pr3.57_z1.96_n24` | Elizabeths-Mac-Mini-2 | aarch64 | 95×144 | 47803 | 8.39 | 3176 | 600.0 | !cap | 6.468e-01 | 2.31e+04 | 0 | 0.3753 | 1.2059 | 1.1241 | 1.1199 | 1.157 | 0.803 | 362.7 | 1.453e+01 | 0.5000 | 83.1 | no (pmax/ps=1.000, inw=True) |
| `sst_pope_pr3.57_z1.96_n8` | Elizabeths-Mac-Mini-2 | aarch64 | 32×48 | 15564 | 10.00 | 1089 | 23.9 | max_x | 9.158e-01 | 2.90e+04 | 0 | 0.3878 | 0.8227 | 0.9110 | 1.1199 | 1.172 | 0.788 | 174.9 | 2.119e+02 | 0.5000 | 225.2 | YES (pmax/ps=1.100, inw=True) |
| `sst_pope_pr3.57_z10.00_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 192×128 | 93411 | 10.00 | 6608 | 2639.1 | max_x | 5.086e-01 | 1.08e+04 | 0 | 0.5923 | 1.0751 | 0.9938 | 1.1199 | 9.517 | 0.483 | 742.3 | 1.019e+02 | 0.5000 | 126.9 | no (pmax/ps=1.000, inw=False) |
| `sst_pope_pr3.57_z5.00_n16` | Elizabeths-Mac-Mini | aarch64 | 112×96 | 49413 | 10.00 | 3417 | 399.3 | max_x | 4.137e-01 | 8.57e+03 | 0 | 0.3219 | 1.0738 | 1.0257 | 1.1199 | 3.852 | 1.148 | 1096.7 | 1.349e+02 | 0.5000 | 123.8 | YES (pmax/ps=1.208, inw=True) |
| `sst_pope_pr3.57_z7.32_n16` | Elizabeths-Mac-Mini | aarch64 | 149×128 | 72663 | 10.00 | 5146 | 1624.3 | max_x | 4.463e-01 | 1.01e+04 | 0 | 0.6053 | 1.0792 | 1.0114 | 1.1199 | 6.729 | 0.591 | 657.5 | 3.559e+02 | 0.5000 | 160.1 | YES (pmax/ps=1.024, inw=True) |

## 4. RANS SST-Pope Arm — Gate Verdicts (Same Pre-Run Declared Bands)

| Gate | Station | Measured | Reference | Band | Verdict |
|---|---|---|---|---|---|
| G1_CF | `sst_pope_pr1.42_z1.96_n16` | 0.6859 (rel 23.4%) | 0.8958 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `sst_pope_pr1.42_z1.96_n16` | Δ/D=0.46 | zTP/zTM=2.63 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `sst_pope_pr1.42_z1.96_n16` | 0.9442 (|Δ|=0.0317) | 0.9125 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `sst_pope_pr1.42_z5.00_n16` | 0.7712 (rel 13.9%) | 0.8958 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `sst_pope_pr1.42_z5.00_n16` | Δ/D=0.47 | zTP/zTM=6.71 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `sst_pope_pr1.42_z5.00_n16` | 0.9774 (|Δ|=0.0424) | 0.9350 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `sst_pope_pr1.42_z7.32_n16` | 0.7950 (rel 11.3%) | 0.8958 (LH80 Eq. 2) | <= 10% | **FAIL** |
| G2_Standoff | `sst_pope_pr1.42_z7.32_n16` | Δ/D=0.09 | zTP/zTM=9.82 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `sst_pope_pr1.42_z7.32_n16` | 0.9711 (|Δ|=0.1166) | 0.8545 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `sst_pope_pr1.42_z10.00_n16` | 0.8283 (rel 7.5%) | 0.8958 (LH80 Eq. 2) | <= 10% | **PASS** |
| G2_Standoff | `sst_pope_pr1.42_z10.00_n16` | Δ/D=0.09 | zTP/zTM=13.42 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `sst_pope_pr1.42_z10.00_n16` | 0.8069 (|Δ|=0.1118) | 0.6951 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `sst_pope_pr3.57_z1.96_n16` | 1.0444 (rel 6.7%) | 1.1199 (LH80 Eq. 2) | <= 10% | **PASS** |
| G2_Standoff | `sst_pope_pr3.57_z1.96_n16` | zTS/zTM=0.596, Δ/zTM=0.357 | 0.686 (LH80 Fig. 8, zTP/zTM=0.95) | |Δ(zTS/zTM)| <= 0.12 | **PASS** |
| G3_Pstag | `sst_pope_pr3.57_z1.96_n16` | 0.3765 (|Δ|=0.0344) | 0.3421 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `sst_pope_pr3.57_z5.00_n16` | 1.0738 (rel 4.1%) | 1.1199 (LH80 Eq. 2) | <= 10% | **PASS** |
| G2_Standoff | `sst_pope_pr3.57_z5.00_n16` | Δ/D=1.15 | zTP/zTM=2.43 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `sst_pope_pr3.57_z5.00_n16` | 0.3219 (|Δ|=0.0606) | 0.2613 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G1_CF | `sst_pope_pr3.57_z7.32_n16` | 1.0792 (rel 3.6%) | 1.1199 (LH80 Eq. 2) | <= 10% | **PASS** |
| G2_Standoff | `sst_pope_pr3.57_z7.32_n16` | Δ/D=0.59 | zTP/zTM=3.56 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `sst_pope_pr3.57_z7.32_n16` | 0.6053 (|Δ|=0.1936) | 0.4117 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **FAIL** |
| G1_CF | `sst_pope_pr3.57_z10.00_n16` | 1.0751 (rel 4.0%) | 1.1199 (LH80 Eq. 2) | <= 10% | **PASS** |
| G2_Standoff | `sst_pope_pr3.57_z10.00_n16` | Δ/D=0.48 | zTP/zTM=4.86 > 2.4 (past 1st cell) | |Δ(zTS/zTM)| <= 0.12 | **N/A** |
| G3_Pstag | `sst_pope_pr3.57_z10.00_n16` | 0.5923 (|Δ|=0.0935) | 0.4988 (DS71 Fig. 15) | |Δ(p/p0)| <= 0.12 | **PASS** |
| G4_Radial | `sst_pope_pr1.42_z1.96_n16` | RMS=0.0451 (11 pts) | DS71 Fig. 14(a) z/D=1.96 | RMS <= 0.15 | **PASS** |
| G4_Radial | `sst_pope_pr1.42_z7.32_n16` | RMS=0.0885 (8 pts) | DS71 Fig. 14(a) z/D=7.32 | RMS <= 0.15 | **PASS** |
| G4_Radial | `sst_pope_pr3.57_z7.32_n16` | RMS=0.3074 (13 pts) | DS71 Fig. 13 z/D=7.32 | RMS <= 0.15 | **FAIL** |
| G5_GridConv | `sst_pope_pr1.42_z1.96 (16 vs 24)` | Δp_stag=0.95%, ΔC_F=6.30% | n=16 vs n=24 | <= 5% | **FAIL** |
| G5_GridConv | `sst_pope_pr3.57_z1.96 (16 vs 24)` | Δp_stag=0.31%, ΔC_F=13.40% | n=16 vs n=24 | <= 5% | **FAIL** |

**Totals:** 15 PASS, 7 FAIL, 7 N/A, 0 WITHHELD.

