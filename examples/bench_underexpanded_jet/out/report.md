# bench_underexpanded_jet -- re-derived results

All verdicts below are computed by sweep.py from the committed
out/json/*.json. The Rust binary writes no verdict.

## Runs

| case                     |       C | x_M/D_eff | D_eff/D* | M_peak |     cells |  conv |                   host |
|--------------------------|---------|-----------|----------|--------|-----------|-------|------------------------|
| pr15_n8_uniform          |  0.7352 |     2.847 |    1.017 |   4.04 |     14336 |     F |          macos-arm64-a |
| pr15_n12_uniform         |  0.6977 |     2.702 |    0.995 |   4.11 |     46080 |     F |          macos-arm64-a |
| pr15_n16_uniform         |  0.6840 |     2.649 |    1.017 |   4.20 |    106496 |     F |          macos-arm64-a |
| pr15_n16_amr             |  0.6895 |     2.670 |    1.017 |   4.23 |    103927 |     F |           linux-x86_64 |
| pr100_n6_uniform         |  0.6961 |     6.961 |    1.064 |   6.17 |     41472 |     F |          macos-arm64-a |
| pr100_n8_uniform         |  0.6780 |     6.780 |    1.017 |   6.31 |     90112 |     F |          macos-arm64-a |
| pr100_n12_uniform        |  0.6426 |     6.426 |    0.995 |   6.46 |    217600 |     F |          macos-arm64-a |
| pr100_n12_amr            |  0.6455 |     6.455 |    0.995 |   6.46 |    179226 |     F |           linux-x86_64 |
| pr1000_n3_uniform        |  0.6922 |    21.888 |    0.752 |   8.31 |     98304 |     F |          macos-arm64-a |
| pr1000_n4_uniform        |  0.6319 |    19.981 |    0.977 |   9.48 |    294912 |     F |          macos-arm64-a |
| pr1000_n6_uniform        |  0.6011 |    19.007 |    1.064 |  10.16 |    753664 |     F |          macos-arm64-b |
| pr1000_n6_amr            |  0.6201 |    19.609 |    1.064 |  10.29 |    254767 |     F |           linux-x86_64 |
| pr5000_n2_uniform        |  0.5832 |    41.241 |    1.128 |  11.27 |    313344 |     F |          macos-arm64-b |
| pr5000_n3_uniform        |  0.6215 |    43.949 |    0.752 |  11.61 |   1036800 |     F |          macos-arm64-b |
| pr5000_n4_uniform        |  0.5417 |    38.306 |    0.977 |  12.86 |   2433024 | F!cap |          macos-arm64-b |
| pr5000_n4_amr            |  0.5733 |    40.542 |    0.977 |  13.19 |    692474 | F!cap |           linux-x86_64 |

## Positivity record

What the positivity-admissible slope guard did, and -- separately --
whether the cell averages themselves ever left the admissible set.
`min rho` and `min p` are over every local cell and every RK
substage, not just the final field. `bad cells` > 0 or `first bad`
>= 0 is a dead run and disqualifies it from every gate.

| case                     | axes limited | to 1st order | min theta |    min rho |      min p | bad cells | first bad |
|--------------------------|--------------|--------------|-----------|------------|------------|-----------|-----------|
| pr15_n8_uniform          |         2126 |            0 |     0.645 |  2.039e-01 |  2.996e+03 |         0 |        -1 |
| pr15_n12_uniform         |         3777 |            0 |     0.593 |  1.932e-01 |  2.923e+03 |         0 |        -1 |
| pr15_n16_uniform         |        13692 |            0 |     0.543 |  1.880e-01 |  2.402e+03 |         0 |        -1 |
| pr15_n16_amr             |        11418 |            0 |     0.509 |  1.826e-01 |  2.510e+03 |         0 |        -1 |
| pr100_n6_uniform         |       129853 |            0 |     0.343 |  2.569e-02 |  1.056e+02 |         0 |        -1 |
| pr100_n8_uniform         |       261354 |            0 |     0.249 |  1.289e-02 |  1.422e+02 |         0 |        -1 |
| pr100_n12_uniform        |       946621 |            0 |     0.295 |  2.302e-02 |  1.461e+02 |         0 |        -1 |
| pr100_n12_amr            |       981574 |            0 |     0.280 |  2.409e-02 |  1.401e+02 |         0 |        -1 |
| pr1000_n3_uniform        |       715653 |            0 |     0.195 |  1.933e-03 |  5.092e+00 |         0 |        -1 |
| pr1000_n4_uniform        |      2932331 |            0 |     0.145 |  1.178e-03 |  4.859e+00 |         0 |        -1 |
| pr1000_n6_uniform        |      7065189 |            0 |     0.151 |  2.080e-03 |  5.123e+00 |         0 |        -1 |
| pr1000_n6_amr            |      6211528 |            0 |     0.112 |  2.000e-03 |  2.999e+00 |         0 |        -1 |
| pr5000_n2_uniform        |      4040241 |            0 |     0.145 |  3.775e-04 |  6.861e-01 |         0 |        -1 |
| pr5000_n3_uniform        |      6623499 |            0 |     0.121 |  3.462e-04 |  4.701e-01 |         0 |        -1 |
| pr5000_n4_uniform        |      5411762 |            0 |     0.114 |  4.469e-04 |  5.940e-01 |         0 |        -1 |
| pr5000_n4_amr            |      5842571 |            0 |     0.085 |  4.459e-04 |  5.817e-01 |         0 |        -1 |

## Gates

* **p0/pa =   15  standoff         PASS    ** C = 0.7352@n8, 0.6977@n12, 0.6840@n16; band [0.5809, 0.7370]
* **p0/pa =   15  self-convergence PASS    ** |dC|/C between the two finest = 2.00 % (band <= 8 %)
* **p0/pa =   15  mach-decay       N/A     ** only 0 centreline samples lie in [6 D, 0.75 x_M]; Ashkenas & Sherman Table 1 gives x_min_2T = 6 D at gamma = 1.4, and at this pressure ratio the inviscid expansion region is shorter than that, so Eq. (1) does not apply here at all
* **p0/pa =   15  amr-vs-uniform   PASS    ** C_amr 0.6895 vs C_uniform 0.6840 -> 0.80 % (band <= 5 %); cells 103927 vs 106496 uniform-equivalent = 1.02x saving
* **p0/pa =  100  standoff         PASS    ** C = 0.6961@n6, 0.6780@n8, 0.6426@n12; band [0.5809, 0.7370]
* **p0/pa =  100  self-convergence PASS    ** |dC|/C between the two finest = 5.51 % (band <= 8 %)
* **p0/pa =  100  mach-decay       N/A     ** only 0 centreline samples lie in [6 D, 0.75 x_M]; Ashkenas & Sherman Table 1 gives x_min_2T = 6 D at gamma = 1.4, and at this pressure ratio the inviscid expansion region is shorter than that, so Eq. (1) does not apply here at all
* **p0/pa =  100  amr-vs-uniform   PASS    ** C_amr 0.6455 vs C_uniform 0.6426 -> 0.45 % (band <= 5 %); cells 179226 vs 217600 uniform-equivalent = 1.21x saving
* **p0/pa = 1000  standoff         PASS    ** C = 0.6922@n3, 0.6319@n4, 0.6011@n6; band [0.5809, 0.7370]
* **p0/pa = 1000  self-convergence PASS    ** |dC|/C between the two finest = 5.12 % (band <= 8 %)
* **p0/pa = 1000  mach-decay       PASS    ** n = 53, mean -13.8 %, rms 13.9 % at n6 (band rms <= 15 %)
* **p0/pa = 1000  amr-vs-uniform   PASS    ** C_amr 0.6201 vs C_uniform 0.6011 -> 3.16 % (band <= 5 %); cells 254767 vs 753664 uniform-equivalent = 2.96x saving
* **p0/pa = 5000  standoff         FAIL    ** C = 0.5832@n2, 0.6215@n3, 0.5417@n4; band [0.5809, 0.7370]; outside: n4
* **p0/pa = 5000  self-convergence FAIL    ** |dC|/C between the two finest = 14.73 % (band <= 8 %)
* **p0/pa = 5000  mach-decay       FAIL    ** n = 89, mean -19.7 %, rms 19.8 % at n4 (band rms <= 15 %)
* **p0/pa = 5000  amr-vs-uniform   FAIL    ** C_amr 0.5733 vs C_uniform 0.5417 -> 5.84 % (band <= 5 %); cells 692474 vs 2433024 uniform-equivalent = 3.51x saving

**10 PASS, 4 FAIL, 2 N/A or WITHHELD**
