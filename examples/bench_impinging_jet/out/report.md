# `bench_impinging_jet` — Machine-Generated Sweep Report

## 1. Run Summary & Positivity Record

| case_id | host | arch | grid (nx×ny) | steps | cross | wall (s) | conv | min_rho | min_p (Pa) | bad_cells | p_stag/p0 | C_F | C_F_th | z_shock/D | Δ/D | bubble (rec only) |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `pr1.42_freejet_n16` | Elizabeths-Mac-Mini | aarch64 | 128×64 | 25950 | 10.00 | 55.0 | max_x | 1.381e+00 | 5.08e+04 | 0 | — | — | 0.8958 | xM=0.684 | — | — |
| `pr1.42_z1.96_n16` | Elizabeths-Mac-Mini | aarch64 | 67×96 | 27948 | 10.00 | 63.2 | max_x | 2.228e+00 | 1.12e+05 | 0 | 0.9488 | 1.0653 | 0.8958 | 1.459 | 0.501 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z1.96_n24` | Elizabeths-Mac-Mini | aarch64 | 99×144 | 44244 | 10.00 | 208.0 | max_x | 1.785e+00 | 8.32e+04 | 0 | 0.9418 | 1.3203 | 0.8958 | 1.471 | 0.489 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z1.96_n8` | Elizabeths-Mac-Mini | aarch64 | 36×48 | 12600 | 9.28 | 7.0 | yes | 3.027e+00 | 1.91e+05 | 0 | 0.9430 | 0.4395 | 0.8958 | 1.506 | 0.454 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z10.00_n16` | Elizabeths-Mac-Mini | aarch64 | 196×128 | 21890 | 3.14 | 300.0 | !cap | 1.555e+00 | 7.52e+04 | 0 | 0.8007 | 3.1944 | 0.8958 | 8.910 | 1.090 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z5.00_n16` | Elizabeths-Mac-Mini | aarch64 | 116×96 | 41724 | 10.00 | 123.8 | max_x | 1.796e+00 | 8.47e+04 | 0 | 0.9110 | 1.2849 | 0.8958 | 4.630 | 0.370 | no (pmax/ps=1.000, inw=False) |
| `pr1.42_z7.32_n16` | Elizabeths-Mac-Mini | aarch64 | 153×128 | 29694 | 5.03 | 300.0 | !cap | 1.694e+00 | 7.87e+04 | 0 | 0.8732 | 1.3833 | 0.8958 | 6.920 | 0.400 | no (pmax/ps=1.000, inw=False) |
| `pr3.57_freejet_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 128×64 | 27000 | 4.40 | 68.5 | yes | 2.753e-02 | 1.25e+04 | 0 | — | — | 1.1199 | xM=2.271 | — | — |
| `pr3.57_z1.96_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 67×96 | 32097 | 10.00 | 61.1 | max_x | 6.685e-01 | 1.97e+04 | 0 | 0.4002 | 1.4119 | 1.1199 | 1.165 | 0.795 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z1.96_n24` | Elizabeths-Mac-Mini-2 | aarch64 | 99×144 | 49056 | 10.00 | 215.9 | max_x | 4.730e-01 | 1.65e+04 | 0 | 0.3992 | 1.6460 | 1.1199 | 1.071 | 0.889 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z1.96_n8` | Elizabeths-Mac-Mini-2 | aarch64 | 36×48 | 15384 | 10.00 | 7.6 | max_x | 9.189e-01 | 2.93e+04 | 0 | 0.4252 | 1.2218 | 1.1199 | 1.139 | 0.821 | YES (pmax/ps=1.047, inw=True) |
| `pr3.57_z10.00_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 196×128 | 26091 | 3.48 | 300.0 | !cap | 4.350e-01 | 8.38e+03 | 0 | 0.2653 | 0.4405 | 1.1199 | 3.972 | 6.028 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z5.00_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 116×96 | 45840 | 10.00 | 146.0 | max_x | 3.593e-01 | 9.08e+03 | 0 | 0.3023 | 1.5568 | 1.1199 | 1.519 | 3.481 | no (pmax/ps=1.000, inw=True) |
| `pr3.57_z7.32_n16` | Elizabeths-Mac-Mini-2 | aarch64 | 153×128 | 47250 | 7.31 | 300.0 | !cap | 3.991e-01 | 9.01e+03 | 0 | 0.3093 | 1.4625 | 1.1199 | 7.219 | 0.101 | no (pmax/ps=1.000, inw=True) |

## 2. Gate Verdicts (Pre-Run Declared Bands)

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

