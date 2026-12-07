# `bench_rodrigues2024_mars_plate` — Machine-Generated Validation Report

Primary reference: Rodrigues, N. S., Tyrrell, O. K., Eberhart, C. J., McDougal, K. J., Korzun, A. M., & Danehy, P. M. (2024), 'Flow Visualization for Plume-Surface Interaction at Martian-relevant Lander Environments', NASA NTRS 20240007236.

Fig. 5 native raster (`xref=35`, 1377×462 px): axis residuals `0.00209` in `h/De`, `4.57 Pa` in pressure; combined uncertainty `±20.2 Pa`.

## 1. All Runs (6 Altitudes × 3 Grids)

| case_id | h/De | n | host | arch | steps | cross | wall [s] | bad | P(1.4) [Pa] | Fig.5 [Pa] | rel err | P_stag [Pa] | P_max [Pa] @ r/De | P_min [Pa] @ r/De | C_F / C_F,th |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| h10_n08 | 10 | 8 | Elizabeths-Mac-Mini-2 | aarch64 | 14985 | 10.00 | 18.9 | 0 | 1002.0 | 4788.8 | -79.1% | 39703.9 | 39703.9 @ 0.06 | 87.2 @ 3.06 | 0.846 |
| h10_n16 | 10 | 16 | Elizabeths-Mac-Mini-2 | aarch64 | 31647 | 10.00 | 156.0 | 0 | 907.6 | 4788.8 | -81.0% | 37326.4 | 37326.4 @ 0.03 | 51.1 @ 3.09 | 1.016 |
| h10_n24 | 10 | 24 | Elizabeths-Mac-Mini-2 | aarch64 | 48807 | 10.00 | 817.9 | 0 | 1023.9 | 4788.8 | -78.6% | 34507.7 | 34507.7 @ 0.02 | 69.2 @ 2.98 | 1.042 |
| h08_n08 | 8 | 8 | Elizabeths-Mac-Mini-2 | aarch64 | 13398 | 10.00 | 16.3 | 0 | 1471.9 | 1060.1 | +38.8% | 28195.9 | 28195.9 @ 0.06 | 90.1 @ 3.19 | 0.866 |
| h08_n16 | 8 | 16 | Elizabeths-Mac-Mini-2 | aarch64 | 28518 | 10.00 | 183.2 | 0 | 1806.7 | 1060.1 | +70.4% | 24884.1 | 24884.1 @ 0.03 | 115.1 @ 3.16 | 1.001 |
| h08_n24 | 8 | 24 | Elizabeths-Mac-Mini-2 | aarch64 | 44121 | 10.00 | 458.2 | 0 | 1832.8 | 1060.1 | +72.9% | 25414.4 | 25414.4 @ 0.02 | 129.0 @ 3.02 | 1.064 |
| h05_n08 | 5 | 8 | Elizabeths-Mac-Mini | aarch64 | 9951 | 10.00 | 4.7 | 0 | 1683.6 | 1738.9 | -3.2% | 12020.3 | 15017.9 @ 0.69 | 89.8 @ 3.19 | 0.860 |
| h05_n16 | 5 | 16 | Elizabeths-Mac-Mini | aarch64 | 20940 | 10.00 | 39.1 | 0 | 2248.9 | 1738.9 | +29.3% | 11377.3 | 15312.9 @ 0.78 | 47.6 @ 3.34 | 1.039 |
| h05_n24 | 5 | 24 | Elizabeths-Mac-Mini | aarch64 | 32040 | 10.00 | 146.3 | 0 | 2458.4 | 1738.9 | +41.4% | 11796.9 | 14945.6 @ 0.85 | 48.6 @ 3.15 | 1.101 |
| h04_n08 | 4 | 8 | Elizabeths-Mac-Mini | aarch64 | 9072 | 10.00 | 3.5 | 0 | 1397.9 | 2319.4 | -39.7% | 15065.9 | 17108.7 @ 0.69 | 71.0 @ 3.19 | 0.869 |
| h04_n16 | 4 | 16 | Elizabeths-Mac-Mini | aarch64 | 18810 | 10.00 | 28.4 | 0 | 1380.0 | 2319.4 | -40.5% | 15817.1 | 17015.0 @ 0.72 | 47.5 @ 3.16 | 1.049 |
| h04_n24 | 4 | 24 | Elizabeths-Mac-Mini | aarch64 | 28731 | 10.00 | 103.6 | 0 | 1399.7 | 2319.4 | -39.7% | 15965.2 | 17326.5 @ 0.77 | 39.3 @ 3.15 | 1.082 |
| h03_n08 | 3 | 8 | Elizabeths-Mac-Mini-2 | aarch64 | 8169 | 10.00 | 2.5 | 0 | 1177.3 | 3932.9 | -70.1% | 22190.4 | 22252.0 @ 0.19 | 57.1 @ 3.31 | 0.889 |
| h03_n16 | 3 | 16 | Elizabeths-Mac-Mini-2 | aarch64 | 17031 | 10.00 | 23.6 | 0 | 1059.9 | 3932.9 | -73.0% | 27965.4 | 27965.4 @ 0.03 | 38.7 @ 3.22 | 1.016 |
| h03_n24 | 3 | 24 | Elizabeths-Mac-Mini-2 | aarch64 | 26007 | 10.00 | 81.0 | 0 | 980.9 | 3932.9 | -75.1% | 28168.4 | 28168.4 @ 0.02 | 31.1 @ 3.31 | 1.036 |
| h02_n08 | 2 | 8 | Elizabeths-Mac-Mini-2 | aarch64 | 7281 | 10.00 | 1.5 | 0 | 952.3 | 6746.7 | -85.9% | 31542.7 | 32478.7 @ 0.19 | 43.0 @ 3.44 | 0.814 |
| h02_n16 | 2 | 16 | Elizabeths-Mac-Mini-2 | aarch64 | 15201 | 10.00 | 12.2 | 0 | 805.4 | 6746.7 | -88.1% | 42618.9 | 42618.9 @ 0.03 | 28.3 @ 3.41 | 0.978 |
| h02_n24 | 2 | 24 | Elizabeths-Mac-Mini-2 | aarch64 | 23058 | 10.00 | 41.0 | 0 | 725.4 | 6746.7 | -89.2% | 44747.0 | 44747.0 @ 0.02 | 25.9 @ 3.31 | 1.012 |

## 2. Gate Verdicts (Pre-Run Declared Bands)

| Gate | Description | Measured | Reference / Band | Verdict |
|---|---|---|---|---|
| G0 | Positivity & completeness (18 runs) | 18/18 alive | 18/18, worst_bad_cells=0 | **PASS** |
| G1 | Non-monotonic jump P(10) > P(8) at x'/De=1.4 (n=24) | 1023.9 vs 1832.8 Pa (ratio 0.56×) | exp 4789 vs 1060 Pa (4.52×); ratio > 1.20 | **FAIL** |
| G2 | Monotonic rise h/De = 8→5→4→3→2 (n=24) | 1833 < 2458 < 1400 < 981 < 725 Pa | strictly increasing | **FAIL** |
| G3-h10 | Plate pressure at x'/De=1.4, h/De=10 (n=24) | 1023.9 Pa (-78.6%) | 4788.8 ± 20.2 Pa (±30%) | **FAIL** |
| G3-h08 | Plate pressure at x'/De=1.4, h/De=8 (n=24) | 1832.8 Pa (+72.9%) | 1060.1 ± 20.2 Pa (±30%) | **FAIL** |
| G3-h05 | Plate pressure at x'/De=1.4, h/De=5 (n=24) | 2458.4 Pa (+41.4%) | 1738.9 ± 20.2 Pa (±30%) | **FAIL** |
| G3-h04 | Plate pressure at x'/De=1.4, h/De=4 (n=24) | 1399.7 Pa (-39.7%) | 2319.4 ± 20.2 Pa (±30%) | **FAIL** |
| G3-h03 | Plate pressure at x'/De=1.4, h/De=3 (n=24) | 980.9 Pa (-75.1%) | 3932.9 ± 20.2 Pa (±30%) | **FAIL** |
| G3-h02 | Plate pressure at x'/De=1.4, h/De=2 (n=24) | 725.4 Pa (-89.2%) | 6746.7 ± 20.2 Pa (±30%) | **FAIL** |
| G4-h10 | Grid convergence n=16 vs n=24, h/De=10 | 907.6 → 1023.9 Pa (11.4%) | ≤ 10% | **FAIL** |
| G4-h08 | Grid convergence n=16 vs n=24, h/De=8 | 1806.7 → 1832.8 Pa (1.4%) | ≤ 10% | **PASS** |
| G4-h05 | Grid convergence n=16 vs n=24, h/De=5 | 2248.9 → 2458.4 Pa (8.5%) | ≤ 10% | **PASS** |
| G4-h04 | Grid convergence n=16 vs n=24, h/De=4 | 1380.0 → 1399.7 Pa (1.4%) | ≤ 10% | **PASS** |
| G4-h03 | Grid convergence n=16 vs n=24, h/De=3 | 1059.9 → 980.9 Pa (8.1%) | ≤ 10% | **PASS** |
| G4-h02 | Grid convergence n=16 vs n=24, h/De=2 | 805.4 → 725.4 Pa (11.0%) | ≤ 10% | **FAIL** |
| G5 | Low-pressure suction region (p_min < 0.95 Pa, r/De≤5, n=24) | 6/6 altitudes | 6/6 (Rodrigues Fig. 4) | **PASS** |

**Summary:** `6 PASS`, `10 FAIL`, `0 WITHHELD`.
