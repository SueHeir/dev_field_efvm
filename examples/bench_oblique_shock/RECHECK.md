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

Across the four re-runs below — 24 case-runs, 45 703 leaf values — there are
**zero** real differences. 45 668 values are identical; the 35 that moved are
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


## What this does not check

`recheck.py` compares records; it does not judge them. The bands are applied by
`sweep.py`, which is run separately and whose verdict (GATE PASS, 10/10 gated
cases, 8/8 bands each) is in [RESULTS.md](RESULTS.md). Nor does a byte-identical
re-run say the solver is *right* — only that it is unchanged, and that the
committed numbers are the tree's own output rather than a historical artefact.
Being reproducible is the weaker of the two claims a validation record has to
make; this file makes only that one.
