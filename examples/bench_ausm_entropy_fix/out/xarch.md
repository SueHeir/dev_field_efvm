# Cross-architecture check: aarch64-macos against x86_64-linux

Regenerate with `python3 examples/bench_ausm_entropy_fix/xarch.py > out/xarch.md`
(reads the two committed record trees only -- no solver, no Mac, no network).

* `out/json/`            -- 22 cases, **aarch64-macos**, macos-arm64-a + macos-arm64-b, release,
  2026-12-05, dispatched by `sweep.py --run`. Release builds on both hosts
  returned rc=0 (`out/log/build_macos-arm64-a.log`, `out/log/build_macos-arm64-b.log`).
* `out/json-linux-x86_64/` -- the same 22 cases, **x86_64-linux** on
  linux-x86_64 through the qsub build queue, from the earlier run made when
  both Macs were unavailable (`out/log/mac-run-build*.log`).

Every gated metric on both architectures is **bit-identical**, and every one of
the 22 verdicts agrees. Two consequences worth stating:

1. No verdict in this benchmark depends on the host or the architecture.
2. The arm-3 control agreement is now **cross-host as well**: the unmodified
   `bench_carbuncle_quirk` binary ran on macos-arm64-b and this bench's replicate on
   macos-arm64-a, and the two still agree on `Dmax` to all 13 printed digits. The
   earlier run could only claim that same-host.

Only `wall_seconds`, `host` and `target` differ between the trees. The Macs are
substantially faster on the duct (229.5 s on x86_64-linux against 27.9 s on an
M6, ~8.2x), which is a timing observation on two different machines and is not
a benchmark result.

```text
case                        | metric   | linux x86_64       | mac aarch64        | agreement    
----------------------------+----------+--------------------+--------------------+--------------
inverse_eq28_n100           | err_max  | 0.6173079295489    | 0.6173079295489    | BIT-IDENTICAL
inverse_eq28_n100           | jump_max | 1                  | 1                  | BIT-IDENTICAL
inverse_eq28_n100           | l1_rho   | 0.04948381704784   | 0.04948381704784   | BIT-IDENTICAL
inverse_eq28_n100           | verdict  | FAIL               | FAIL               | same         
inverse_eq28_n200           | err_max  | 0.6256412628822    | 0.6256412628822    | BIT-IDENTICAL
inverse_eq28_n200           | jump_max | 1                  | 1                  | BIT-IDENTICAL
inverse_eq28_n200           | l1_rho   | 0.04948393579279   | 0.04948393579279   | BIT-IDENTICAL
inverse_eq28_n200           | verdict  | FAIL               | FAIL               | same         
inverse_eq28_n400           | err_max  | 0.6298079295489    | 0.6298079295489    | BIT-IDENTICAL
inverse_eq28_n400           | jump_max | 1                  | 1                  | BIT-IDENTICAL
inverse_eq28_n400           | l1_rho   | 0.04949046646126   | 0.04949046646126   | BIT-IDENTICAL
inverse_eq28_n400           | verdict  | FAIL               | FAIL               | same         
inverse_eq30_n100           | err_max  | 0.08068184207899   | 0.08068184207899   | BIT-IDENTICAL
inverse_eq30_n100           | jump_max | 0.1669860554727    | 0.1669860554727    | BIT-IDENTICAL
inverse_eq30_n100           | l1_rho   | 0.01066045314389   | 0.01066045314389   | BIT-IDENTICAL
inverse_eq30_n100           | verdict  | PASS               | PASS               | same         
inverse_eq30_n200           | err_max  | 0.0642936725863    | 0.0642936725863    | BIT-IDENTICAL
inverse_eq30_n200           | jump_max | 0.09373897950497   | 0.09373897950497   | BIT-IDENTICAL
inverse_eq30_n200           | l1_rho   | 0.00715430562141   | 0.00715430562141   | BIT-IDENTICAL
inverse_eq30_n200           | verdict  | PASS               | PASS               | same         
inverse_eq30_n400           | err_max  | 0.05328878536739   | 0.05328878536739   | BIT-IDENTICAL
inverse_eq30_n400           | jump_max | 0.04936662408971   | 0.04936662408971   | BIT-IDENTICAL
inverse_eq30_n400           | l1_rho   | 0.004621563470903  | 0.004621563470903  | BIT-IDENTICAL
inverse_eq30_n400           | verdict  | PASS               | PASS               | same         
inverse_mean_n100           | err_max  | 0.07911851996016   | 0.07911851996016   | BIT-IDENTICAL
inverse_mean_n100           | jump_max | 0.1748978333517    | 0.1748978333517    | BIT-IDENTICAL
inverse_mean_n100           | l1_rho   | 0.01103162263518   | 0.01103162263518   | BIT-IDENTICAL
inverse_mean_n100           | verdict  | PASS               | PASS               | same         
inverse_mean_n200           | err_max  | 0.06688025543392   | 0.06688025543392   | BIT-IDENTICAL
inverse_mean_n200           | jump_max | 0.09985684980231   | 0.09985684980231   | BIT-IDENTICAL
inverse_mean_n200           | l1_rho   | 0.007446046575524  | 0.007446046575524  | BIT-IDENTICAL
inverse_mean_n200           | verdict  | PASS               | PASS               | same         
inverse_mean_n400           | err_max  | 0.0561723802246    | 0.0561723802246    | BIT-IDENTICAL
inverse_mean_n400           | jump_max | 0.05440536638722   | 0.05440536638722   | BIT-IDENTICAL
inverse_mean_n400           | l1_rho   | 0.004845074663855  | 0.004845074663855  | BIT-IDENTICAL
inverse_mean_n400           | verdict  | PASS               | PASS               | same         
quirk_carbuncle_binary_ausm | dmax     | 0.2450994013801    | 0.2450994013801    | BIT-IDENTICAL
quirk_carbuncle_binary_ausm | verdict  | FAIL               | FAIL               | same         
quirk_eq28                  | dmax     | 0.3492671756586    | 0.3492671756586    | BIT-IDENTICAL
quirk_eq28                  | verdict  | FAIL               | FAIL               | same         
quirk_eq30                  | dmax     | 0.3492671762992    | 0.3492671762992    | BIT-IDENTICAL
quirk_eq30                  | verdict  | FAIL               | FAIL               | same         
quirk_mean                  | dmax     | 0.2450994013801    | 0.2450994013801    | BIT-IDENTICAL
quirk_mean                  | verdict  | FAIL               | FAIL               | same         
stationary_eq28_n100        | err_max  | 2.368475785867e-16 | 2.368475785867e-16 | BIT-IDENTICAL
stationary_eq28_n100        | jump_max | 1                  | 1                  | BIT-IDENTICAL
stationary_eq28_n100        | l1_rho   | 2.775557561563e-17 | 2.775557561563e-17 | BIT-IDENTICAL
stationary_eq28_n100        | verdict  | PASS               | PASS               | same         
stationary_eq28_n200        | err_max  | 2.368475785867e-16 | 2.368475785867e-16 | BIT-IDENTICAL
stationary_eq28_n200        | jump_max | 1                  | 1                  | BIT-IDENTICAL
stationary_eq28_n200        | l1_rho   | 2.775557561563e-17 | 2.775557561563e-17 | BIT-IDENTICAL
stationary_eq28_n200        | verdict  | PASS               | PASS               | same         
stationary_eq28_n40         | err_max  | 2.368475785867e-16 | 2.368475785867e-16 | BIT-IDENTICAL
stationary_eq28_n40         | jump_max | 1                  | 1                  | BIT-IDENTICAL
stationary_eq28_n40         | l1_rho   | 2.775557561563e-17 | 2.775557561563e-17 | BIT-IDENTICAL
stationary_eq28_n40         | verdict  | PASS               | PASS               | same         
stationary_eq30_n100        | err_max  | 2.368475785867e-16 | 2.368475785867e-16 | BIT-IDENTICAL
stationary_eq30_n100        | jump_max | 1                  | 1                  | BIT-IDENTICAL
stationary_eq30_n100        | l1_rho   | 2.775557561563e-17 | 2.775557561563e-17 | BIT-IDENTICAL
stationary_eq30_n100        | verdict  | PASS               | PASS               | same         
stationary_eq30_n200        | err_max  | 2.368475785867e-16 | 2.368475785867e-16 | BIT-IDENTICAL
stationary_eq30_n200        | jump_max | 1                  | 1                  | BIT-IDENTICAL
stationary_eq30_n200        | l1_rho   | 2.775557561563e-17 | 2.775557561563e-17 | BIT-IDENTICAL
stationary_eq30_n200        | verdict  | PASS               | PASS               | same         
stationary_eq30_n40         | err_max  | 2.368475785867e-16 | 2.368475785867e-16 | BIT-IDENTICAL
stationary_eq30_n40         | jump_max | 1                  | 1                  | BIT-IDENTICAL
stationary_eq30_n40         | l1_rho   | 2.775557561563e-17 | 2.775557561563e-17 | BIT-IDENTICAL
stationary_eq30_n40         | verdict  | PASS               | PASS               | same         
stationary_mean_n100        | err_max  | 0.2373009357074    | 0.2373009357074    | BIT-IDENTICAL
stationary_mean_n100        | jump_max | 0.8082077037716    | 0.8082077037716    | BIT-IDENTICAL
stationary_mean_n100        | l1_rho   | 0.001313316245578  | 0.001313316245578  | BIT-IDENTICAL
stationary_mean_n100        | verdict  | FAIL               | FAIL               | same         
stationary_mean_n200        | err_max  | 0.2372911913701    | 0.2372911913701    | BIT-IDENTICAL
stationary_mean_n200        | jump_max | 0.8082098603069    | 0.8082098603069    | BIT-IDENTICAL
stationary_mean_n200        | l1_rho   | 0.000657737013722  | 0.000657737013722  | BIT-IDENTICAL
stationary_mean_n200        | verdict  | FAIL               | FAIL               | same         
stationary_mean_n40         | err_max  | 0.2372991849524    | 0.2372991849524    | BIT-IDENTICAL
stationary_mean_n40         | jump_max | 0.8082080728348    | 0.8082080728348    | BIT-IDENTICAL
stationary_mean_n40         | l1_rho   | 0.003283294730832  | 0.003283294730832  | BIT-IDENTICAL
stationary_mean_n40         | verdict  | FAIL               | FAIL               | same         

numeric metrics compared: 58; bit-identical: 58
verdicts: 22/22 identical
```
