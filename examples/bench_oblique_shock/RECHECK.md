# bench_oblique_shock — RECHECK, 2026-12-05

**Generated** by `recheck.py` (the command under each table reproduces it). It
answers one question and nothing else: *does the tree still produce the results
committed in `results/`?*

The committed set was produced on the main at `f6f0253`. `main` then moved to
`961035e`, adding `cfd_eos/gasdynamics.rs`, `cfd_riemann/{exact,rotated}.rs`,
`cfd_solver/diagnostics.rs` and a new `cfd_verify` crate, and touching
`cfd_boundary`, `cfd_riemann/lib.rs`, `cfd_solver` and `Cargo.toml`. So the
whole table was re-run **again**, on that merged tree, and every case has now
been produced on **both** Macs.

`recheck.py` compares two directories of per-case JSONs **leaf by leaf** — every
band, every error, every one of the residual- and β-history samples — and names
the exact keys that moved. Two keys are expected to move on any honest re-run
and are counted separately rather than ignored: `run.wall_secs` (a property of
the machine and its load) and `host` (which Mac ran it). **Anything else moving
is a real change**, and `recheck.py` exits non-zero when it finds one.

A **third** round was then run on that same merged tree, by a later session of
the same goal, as an independent reproduction rather than a re-check of a moved
`main`: unit tests 17/17 on mini-2, then all 17 cases again with the split
reversed once more — the four M₁ = 2 / M₁ = 3 matrix cells, the four ladder
rungs and the near-detachment probe on **mini-2**, the six arm rungs and the
M₁ = 5 column on **mini-1**, two `mac-run` jobs at once, one process and one
JSON per case, each under its own `cases.tsv` cap. 9/9 and 8/8 exit 0;
`fixed_step_budget` on 17 of 17.

Across the six re-runs below — 41 case-runs, 79 534 leaf values — there are
**zero** real differences. 79 471 values are identical; the 63 that moved are
all `run.wall_secs` or `host`. The field dumps are not compared here because
they need no comparison: all 17 are byte-identical, which `git status` reports
directly.

## matrix + probe, mini-1

```
python3 -I examples/bench_oblique_shock/recheck.py --md --subset \
    examples/bench_oblique_shock/results <dir>
```

| case | leaves | differing | host A → B | wall (s) A → B |
|---|---|---|---|---|
| `detach_m3_t33.39_n64` | 1747 | `run.wall_secs` | same | 30.5 → 33.2 |
| `matrix_m2_t10_n64` | 1525 | `run.wall_secs` | same | 26.5 → 26.5 |
| `matrix_m2_t20_n64` | 1597 | `run.wall_secs` | same | 27.8 → 28.0 |
| `matrix_m3_t10_n64` | 1534 | `run.wall_secs` | same | 26.7 → 36.5 |
| `matrix_m3_t20_n64` | 1768 | `run.wall_secs` | same | 30.8 → 43.9 |
| `matrix_m5_t10_n64` | 1657 | `run.wall_secs` | same | 29.0 → 34.9 |
| `matrix_m5_t20_n64` | 2044 | `run.wall_secs` | same | 36.2 → 39.7 |

**11865 of 11872** leaf values identical over 7 cases; **0** real differences and 7 in the two machine-dependent keys (host, run.wall_secs).


## matrix + probe, mini-2

```
python3 -I examples/bench_oblique_shock/recheck.py --md --subset \
    examples/bench_oblique_shock/results <dir>
```

| case | leaves | differing | host A → B | wall (s) A → B |
|---|---|---|---|---|
| `detach_m3_t33.39_n64` | 1747 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 30.5 → 38.7 |
| `matrix_m2_t10_n64` | 1525 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 26.5 → 35.5 |
| `matrix_m2_t20_n64` | 1597 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 27.8 → 35.7 |
| `matrix_m3_t10_n64` | 1534 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 26.7 → 33.7 |
| `matrix_m3_t20_n64` | 1768 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 30.8 → 39.3 |
| `matrix_m5_t10_n64` | 1657 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 29.0 → 38.3 |
| `matrix_m5_t20_n64` | 2044 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 36.2 → 50.3 |

**11858 of 11872** leaf values identical over 7 cases; **0** real differences and 14 in the two machine-dependent keys (host, run.wall_secs).


## ladder, mini-1

```
python3 -I examples/bench_oblique_shock/recheck.py --md --subset \
    examples/bench_oblique_shock/results <dir>
```

| case | leaves | differing | host A → B | wall (s) A → B |
|---|---|---|---|---|
| `ladder_m3_t20_n064` | 1768 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 35.9 → 33.0 |
| `ladder_m3_t20_n096` | 2177 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 64.2 → 62.0 |
| `ladder_m3_t20_n128` | 2587 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 101.6 → 100.0 |
| `ladder_m3_t20_n192` | 3527 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 274.8 → 255.3 |

**10051 of 10059** leaf values identical over 4 cases; **0** real differences and 8 in the two machine-dependent keys (host, run.wall_secs).


## cell-aspect-ratio arm, mini-2

```
python3 -I examples/bench_oblique_shock/recheck.py --md --subset \
    examples/bench_oblique_shock/results <dir>
```

| case | leaves | differing | host A → B | wall (s) A → B |
|---|---|---|---|---|
| `aspect_m5_t20_n64_ny014` | 1037 | `run.wall_secs` | same | 3.8 → 4.5 |
| `aspect_m5_t20_n64_ny029` | 1325 | `run.wall_secs` | same | 10.1 → 11.5 |
| `aspect_m5_t20_n64_ny043` | 1573 | `run.wall_secs` | same | 18.1 → 18.8 |
| `aspect_m5_t20_n64_ny070` | 2044 | `run.wall_secs` | same | 38.5 → 41.9 |
| `aspect_m5_t20_n64_ny101` | 2587 | `run.wall_secs` | same | 71.6 → 111.9 |
| `aspect_m5_t20_n64_ny144` | 3334 | `run.wall_secs` | same | 134.4 → 174.0 |

**11894 of 11900** leaf values identical over 6 cases; **0** real differences and 6 in the two machine-dependent keys (host, run.wall_secs).


## third round: M₁=2/M₁=3 matrix + ladder + probe, mini-2

```
python3 -I examples/bench_oblique_shock/recheck.py --md --subset \
    examples/bench_oblique_shock/results <dir>
```

| case | leaves | differing | host A → B | wall (s) A → B |
|---|---|---|---|---|
| `detach_m3_t33.39_n64` | 1747 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 30.5 → 24.9 |
| `ladder_m3_t20_n064` | 1768 | `run.wall_secs` | same | 35.9 → 26.9 |
| `ladder_m3_t20_n096` | 2177 | `run.wall_secs` | same | 64.2 → 48.2 |
| `ladder_m3_t20_n128` | 2587 | `run.wall_secs` | same | 101.6 → 76.6 |
| `ladder_m3_t20_n192` | 3527 | `run.wall_secs` | same | 274.8 → 193.5 |
| `matrix_m2_t10_n64` | 1525 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 26.5 → 23.8 |
| `matrix_m2_t20_n64` | 1597 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 27.8 → 23.1 |
| `matrix_m3_t10_n64` | 1534 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 26.7 → 24.5 |
| `matrix_m3_t20_n64` | 1768 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini → Elizabeths-Mac-Mini-2 | 30.8 → 32.0 |

**18216 of 18230** leaf values identical over 9 cases; **0** real differences and 14 in the two machine-dependent keys (host, run.wall_secs).

## third round: cell-aspect-ratio arm + M₁=5 column, mini-1

```
python3 -I examples/bench_oblique_shock/recheck.py --md --subset \
    examples/bench_oblique_shock/results <dir>
```

| case | leaves | differing | host A → B | wall (s) A → B |
|---|---|---|---|---|
| `aspect_m5_t20_n64_ny014` | 1037 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 3.8 → 3.5 |
| `aspect_m5_t20_n64_ny029` | 1325 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 10.1 → 9.7 |
| `aspect_m5_t20_n64_ny043` | 1573 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 18.1 → 16.5 |
| `aspect_m5_t20_n64_ny070` | 2044 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 38.5 → 33.6 |
| `aspect_m5_t20_n64_ny101` | 2587 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 71.6 → 59.1 |
| `aspect_m5_t20_n64_ny144` | 3334 | `host`, `run.wall_secs` | Elizabeths-Mac-Mini-2 → Elizabeths-Mac-Mini | 134.4 → 112.9 |
| `matrix_m5_t10_n64` | 1657 | `run.wall_secs` | same | 29.0 → 25.8 |
| `matrix_m5_t20_n64` | 2044 | `run.wall_secs` | same | 36.2 → 30.6 |

**15587 of 15601** leaf values identical over 8 cases; **0** real differences and 14 in the two machine-dependent keys (host, run.wall_secs).

## What this does not check

`recheck.py` compares records; it does not judge them. The bands are applied by
`sweep.py`, which is run separately and whose verdict (GATE PASS, 10/10 gated
cases, 8/8 bands each) is in [RESULTS.md](RESULTS.md). Nor does a byte-identical
re-run say the solver is *right* — only that it is unchanged, and that the
committed numbers are the tree's own output rather than a historical artefact.
Being reproducible is the weaker of the two claims a validation record has to
make; this file makes only that one.
