# Reproduction evidence for the viscous-path correction

Three independent fresh runs of `ns-hllc1` at `--levels 16,32` on **mini-1**
against the committed tree:

| file | run |
|---|---|
| `ns-hllc1.repa.csv` | repeat A, default thread count |
| `ns-hllc1.repb.csv` | repeat B, default thread count |
| `ns-hllc1.rep1t.csv` | repeat C, `RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1` |

All three are **bit-identical to each other** and to the full-ladder re-run now
committed in `../ns-hllc1.csv`, and all three disagree with the `ns-hllc1.csv`
that was committed before (worst relative error difference 5.1e-01; `t_final` at
N = 16 is `2.05822657415057189e-4` here against `2.05837912508375693e-4` then).

That rules out nondeterminism, thread count and host variation as the
explanation, and was the basis for withdrawing the former `ns-hllc1` PASS.

**These CSVs are kept as the record of that diagnosis, and are NOT the current
result.** They were produced with the *old, incorrect* viscous source. The
source has since been re-derived against the full Newtonian stress tensor and
the ladders re-run, so `../ns-hllc1.csv` now differs from these three as well —
it PASSes at an interior order of 0.984-1.000. The
two *inviscid* ladders re-ran **bit-identically** to their committed CSVs, so
only the viscous paths were affected. The cause is in the README: the
manufactured source is derived against `μ∇²u` while the solver implements the
full Newtonian stress tensor.

Regenerate with:

    cargo run --release -p dev_field_efvm --bin bench_mms_order -- \
        --path ns-hllc1 --levels 16,32 \
        --bands examples/bench_mms_order/bands.toml --out-dir <dir>

## Cross-host confirmation of the corrected result (2026-12-05)

The concern that forced the withdrawal above was that committed viscous CSVs did
not reproduce against the committed tree. That is now checked directly, and for
the *corrected* source it holds:

| path | re-run host | vs committed `results/*.csv` |
|---|---|---|
| `ns-hllc1` | **mini-2** | **bit-identical** (`cmp` clean), verdict PASS |
| `ns-muscl2` | **mini-2** | **bit-identical** (`cmp` clean), verdict FAIL |

Both full five-level ladders were re-run from scratch on **mini-2**, a different
machine from the **mini-1** that produced the committed files, and both CSVs came
back byte-for-byte equal. The earlier non-reproduction was therefore specific to
the superseded source term, not a property of this harness, and the four
periodic uniform-mesh ladders in `results/` are now all confirmed reproducible
(the two inviscid ones were already bit-identical).

The re-run CSVs are **not committed**, because being bit-identical they would be
exact duplicates. Reproduce with:

    cargo run --release -p dev_field_efvm --bin bench_mms_order -- \
        --path ns-hllc1 --out-dir examples/bench_mms_order/results/rerun
    cmp examples/bench_mms_order/results/ns-hllc1.csv \
        examples/bench_mms_order/results/rerun/ns-hllc1.csv

Alongside this, `cargo test --release --bin bench_mms_order` passes all 5
source-term derivation tests on mini-1, including the rewritten
`navier_stokes_source_matches_divergence_minus_viscous`, which differences the
full analytic stress tensor rather than a Laplacian.

## The p4est + MPI forest leg also reproduces (2026-12-05)

Re-run independently on **elizabeth-hpc** (the Macs have no p4est), built with
`P4EST_PREFIX=/home/suehr/.local/p4est-validation` and
`--features mpi_backend`, at all three rank counts:

| path | vs committed `results/*.csv` |
|---|---|
| `euler-muscl2-forest.np1` | **bit-identical** (`cmp` clean) |
| `euler-muscl2-forest.np2` | **bit-identical** (`cmp` clean) |
| `euler-muscl2-forest.np4` | **bit-identical** (`cmp` clean) |

So **all seven** committed result sets — four periodic uniform-mesh ladders and
three forest rank counts — now reproduce byte-for-byte against this tree.

The same run also re-confirms the MPI-coverage table in the README from the
driver's own per-level counters, summed over the five-level ladder at np = 4:
halo cells received `141 + 281 + 561 + 1121 + 2241 = 4345`, and cross-rank
coarse/fine faces `32 + 64 + 128 + 256 + 512 = 992`. Both match the README
exactly, so the claim that only np = 4 exercises MPI *across the jump* rests on
counters that have been reproduced rather than quoted once.

Reproduce with:

    export P4EST_PREFIX=/home/suehr/.local/p4est-validation
    cargo build --release -p dev_field_efvm --bin bench_mms_order_forest \
        --features mpi_backend
    for np in 1 2 4; do mpirun -np $np target/release/bench_mms_order_forest \
        --out-dir examples/bench_mms_order/results/frerun; done
    for np in 1 2 4; do cmp examples/bench_mms_order/results/euler-muscl2-forest.np$np.csv \
        examples/bench_mms_order/results/frerun/euler-muscl2-forest.np$np.csv; done

## Re-verified after the rebase onto main @ 3e393b6 (2026-12-05)

This branch was rebased onto a `main` that had advanced by six commits, two of
them touching solver code that auto-merged into `cfd_solver`
(`cfd-efvm-local-time-stepping-steady`, `cfd-efvm-stokes-noise-floor-regate`).
A `main`-side change has silently moved these numbers once before — the CFL
rework behind the withdrawal above — so the whole gate was re-run on the rebased
tree rather than assumed stable:

| leg | host | vs committed `results/*.csv` |
|---|---|---|
| `euler-hllc1`, `euler-muscl2` | mini-1 | **bit-identical** |
| `ns-hllc1`, `ns-muscl2` | mini-2 | **bit-identical** |
| `euler-muscl2-forest` np = 1/2/4 | elizabeth-hpc (p4est + MPI) | **bit-identical** |

Seven of seven, byte-for-byte, with unchanged PASS/FAIL verdicts (driver exit
codes 1/1/0/1 for the four uniform paths). `cargo test --release --workspace` on
mini-2 is **144 passed, 0 failed**, real exit code 0, and that total includes all
five `mms::tests` source-term derivation tests.

## Re-verified after the rebase onto main @ 7666d5a (2026-12-05)

The branch was rebased again, onto a `main` that had grown the per-bench
validation registry (`tools/registry.py`). Unlike the previous rebase, this one
is provably inert with respect to every number here:

```bash
git diff d642334..7666d5a -- crates/ Cargo.toml Cargo.lock   # EMPTY
```

`main` took **zero** crate-code and zero dependency changes between the old
merge base and the new one, so the solver the ladders exercise is byte-identical
to the one that produced the committed CSVs. That is an argument, not a
measurement, so the ladders were re-run anyway.

### Viscous ladders, mini-2 (same architecture as the committed files)

| leg | driver exit | vs committed `results/*.csv` |
|---|---|---|
| `ns-hllc1` | 0 (PASS) | **bit-identical** (`cmp` clean) |
| `ns-muscl2` | 1 (FAIL) | **bit-identical** (`cmp` clean) |

Host `Elizabeths-Mac-Mini-2.local`, `arm64`, macOS 27.2.1, release, 822 s wall.
Both verdicts are unchanged, and the FAIL is the declared one.

`cargo test --release --workspace` on the same host and the same tree:
**160 passed, 0 failed**, real exit code 0 (captured as `WORKSPACE_TEST_RC=0`,
not read off a pipe). That total includes the five `mms::tests` source-term
derivation tests — among them the newly added direct finite-difference check on
`Primitive::dxy` — and the two `cfd_solver` `VolumetricSource` tests that pin
the source hook to `dt · S(x_c)` exactly, in one step and accumulated over many.

### Cross-architecture reproduction, elizabeth-hpc (`x86_64`)

New evidence rather than a repeat: the four uniform-mesh ladders were produced
on Apple silicon, so nothing until now showed those numbers are not an ARM
artefact.

**The headline is that "bit-identical" does not survive a change of
architecture, and never claimed to.** Every earlier bit-identity statement in
this file is a *within*-architecture claim — mini-1 against mini-2, both
`arm64`. Across `arm64` → `x86_64` the uniform ladders differ in their last
bits, which is what differing `libm` and differing FMA contraction produce, and
is **not** a disagreement:

| ladder | worst relative difference, any field, any of 120 rows | `cmp` |
|---|---|---|
| `euler-hllc1` | **3.6e-14** | differs |
| `euler-muscl2` | **1.6e-10** | differs |

`euler-muscl2` is the looser of the two because it marches 3301 steps at
N = 256 through a limiter, so round-off accumulates further.

`steps` and `n_cells` agree **exactly**, to all 18 digits, in every row of both
files. **`t_final` does not, and an earlier revision of this page wrongly said it
did** ("`steps`, `n_cells` and `t_final` agree exactly, to all 18 digits, in
every row"). Re-measured on a fresh `x86_64` repeat of both ladders:

| ladder | levels where `t_final` differs | worst difference |
|---|---|---|
| `euler-hllc1` | n = 64, 128 (of 16/32/64/128/256) | 1.73e-16 relative, **0.78 ulp** |
| `euler-muscl2` | n = 32, 64, 128, 256 | 3.47e-16 relative, **1.56 ulp** |

That is one or two units in the last place of an f64 — the end time is reached by
summing CFL-limited steps, and that sum re-associates differently under a
different `libm` and different FMA contraction, exactly like the error norms do.
It does not weaken anything on this page: `t_final` is not a gated quantity, the
step *counts* are identical, and the gated orders move by at most 2.4e-10. It is
corrected here because "agree exactly, to all 18 digits" was a precise claim and
it was false.

What actually matters is whether the *gated* quantity moves, and it does not.
Recomputing the finest-pair observed order (Roy Eq. 14) from the `x86_64` CSVs
and differencing it against the committed `arm64` ones, over all 24 gated checks
of the two ladders:

    max |p(arm64) - p(x86_64)| = 2.4e-10

against orders quoted to three decimal places and declared bands no narrower
than 0.55. So **every verdict is identical**, which the drivers also reported
from their own side: `PATH 'euler-hllc1': FAIL` and `PATH 'euler-muscl2': FAIL`,
exit 1 each, exactly as committed.

`cargo test --release --bin bench_mms_order` on `x86_64`: **5 passed, 0 failed**
— all five source-term derivation tests, including the direct finite-difference
check on `Primitive::dxy`.

### The forest ladders, by contrast, ARE bit-identical on `x86_64`

| path | driver exit | vs committed |
|---|---|---|
| `euler-muscl2-forest.np1` | 1 (FAIL) | **bit-identical** |
| `euler-muscl2-forest.np2` | 1 (FAIL) | **bit-identical** |
| `euler-muscl2-forest.np4` | 1 (FAIL) | **bit-identical** |

Which is exactly what should be expected and is worth stating, because it is the
control on the paragraph above: the committed forest CSVs were *themselves*
produced on elizabeth-hpc, so this is a same-architecture repeat and it comes
back bitwise. The uniform ladders came from the Macs and do not. Architecture is
therefore the whole explanation for the difference, and the rebase is not.

The same run re-confirms the MPI-coverage counters the README quotes, from the
driver's own per-level totals:

| ranks | cross-rank halo cells received | cross-rank coarse/fine faces |
|---|---|---|
| 1 | 0 | 0 |
| 2 | 1240 | **0** |
| 4 | 4345 | **992** |

so the claim that **only np = 4 exercises MPI across the refinement jump** rests
on reproduced counters, not on a single reading.

## Re-verified again after the rebase onto main @ 10ed87a (2026-12-05)

`main` moved another 23 commits, and this time it **broke the build**: it
deleted the dead `muscl: bool` field from `SolverConfig` and added
`deny_unknown_fields`. Both drivers and one `cfd_solver` test set that field, so
they no longer compiled. They already selected spatial order through
`MusclPlugin` vs `FluxPlugin`, which is the surviving mechanism, so only the
dead field was dropped and no behaviour changed.

Why the numbers cannot have moved, at source level: every other `crates/` change
`main` took is clippy-driven (`&*x` → `&x`, `#[allow(clippy::too_many_arguments)]`)
or purely additive (the new `time_target` module). The one semantic change is the
removal of a field that was **read nowhere** — which is exactly why `main`
deleted it.

Measured anyway:

| check | host | result |
|---|---|---|
| `bench_mms_order` builds | elizabeth-hpc `x86_64` | **RC=0** |
| `bench_mms_order_forest` builds (`mpi_backend`, p4est) | elizabeth-hpc | **RC=0** |
| source-term derivation tests | elizabeth-hpc | **5 passed, 0 failed** |
| `cargo test --release --workspace` | mini-2 `arm64` | **177 passed, 0 failed**, exit 0 |
| `volumetric_source_adds_exactly_dt_times_s_in_one_step` | mini-2 | ok |
| `volumetric_source_accumulates_exactly_every_step` | mini-2 | ok |
| `muscl_is_a_plugin_choice_not_a_config_field` (main's) | mini-2 | ok |
| `solver_config_rejects_an_unknown_key` (main's) | mini-2 | ok |
| `euler-muscl2-forest` np=1 / 2 / 4 | elizabeth-hpc + MPI | **bit-identical**, exit 1 each |
| `ns-muscl2` | mini-2 | **bit-identical**, exit 1 |
| `euler-hllc1` / `euler-muscl2` / `ns-hllc1` | mini-2 | verdicts reproduce: exit 1 / 1 / 0 |

The last two of `main`'s tests matter beyond themselves: `main` and this work
both appended test blocks to the *same* point in `crates/cfd_solver/src/tests.rs`,
so the rebase conflict had to be resolved by hand. Those two tests passing is the
check that the merge kept both sides intact.

### What is NOT established here, and why

The `cmp` for `euler-hllc1`, `euler-muscl2` and `ns-hllc1` was **not** completed
post-rebase on `arm64`. Their **verdicts** were reproduced (exit 1 / 1 / 0,
matching), and `ns-muscl2` and all three forest ladders came back bitwise, but
the byte comparison for those three is outstanding. Two causes, both recorded
rather than hidden:

1. **A contaminated run, caused by this work.** `mac-run` uses one remote
   directory per worktree, and a second job was launched into it while the first
   was still running, so the rsync landed mid-flight. That run reported
   `DRIVER_EXIT ns-muscl2 = 101` (a panic, not a band FAIL) and four meaningless
   `DIFFERS`. It is not evidence of anything about the solver and is discarded.
   Lesson: never run two `mac-run` jobs against the same worktree at once.
2. **Four separate `mac-run` interruptions.** Long jobs on this host were
   SIGINT-ed (`exit 130`, "interrupted; stopping remote job") four times, twice
   taking the final ladder with them. Cause not diagnosed; it is not this
   benchmark's code, since the same binary completes when it is not interrupted.

To finish it:

    python3 examples/bench_mms_order/sweep.py --mac     # or, per path:
    cargo run --release -p dev_field_efvm --bin bench_mms_order -- \
        --path euler-hllc1 --out-dir examples/bench_mms_order/results/clean
    cmp examples/bench_mms_order/results/euler-hllc1.csv \
        examples/bench_mms_order/results/clean/euler-hllc1.csv

Note that `cmp` only means anything **on `arm64`** for these three: see the
cross-architecture section above, and weakness 11 in the README.


## Re-verified after the MERGE with main @ b135a0e (2026-12-05)

`main` moved **65 commits** while this branch was parked, and this time the
integration was a *merge*, not a rebase. The three shared registry files
(`examples/VALIDATION.md`, `validation/manifest.toml`, `validation/run.sh`) all
conflicted; nothing under `examples/bench_mms_order/` did, and
`crates/cfd_solver/src/lib.rs` auto-merged.

**Why the numbers were not expected to move, at source level.** Everything
`main` added to `crates/` in those 65 commits is *additive*: a new
`cfd_riemann::AusmPlusUp` module behind two new `FluxPlugin`/`MusclPlugin`
constructors, a new `cfd_diag::convergence` module, and tests. Nothing this
benchmark's paths traverse — HLLC, MUSCL reconstruction, the viscous face flux,
the conservative update, the source hook — was touched. Verified by reading
`git diff <merge-base> origin/main -- crates/`, not assumed.

**Measured anyway, on elizabeth-hpc `x86_64`, at the merge commit.**

| check | result |
|---|---|
| `cargo build --release` of both drivers (one with `mpi_backend` + p4est) | **RC=0** |
| `cargo test --release -p cfd_solver` + the bench's own tests | **49 passed, 0 failed, 1 ignored** |
| `volumetric_source_adds_exactly_dt_times_s_in_one_step` | ok |
| `volumetric_source_accumulates_exactly_every_step` | ok |
| the 5 MMS source-derivation tests (FD check of every analytic derivative, Euler source vs flux divergence, NS source vs divergence-minus-viscous, realizability, convection/diffusion balance) | **5 passed, 0 failed** |
| `clippy` at the pinned CI toolchain 1.96.1, `-D warnings`, for `cfd_solver` and `bench_mms_order` | **clean** |
| `sweep.py --no-run` re-gate from the committed CSVs | every verdict reproduces; README and `results/gate.json` rewrite **byte-identically** |
| `euler-muscl2-forest` np=1 / np=2 / np=4 vs committed | **BIT-IDENTICAL** (`cmp`), np=4 exits 1 as declared |
| `euler-hllc1` vs committed | worst relative difference **3.603e-14**, 0 non-numeric mismatches |

The forest ladders are bitwise because they were produced on `x86_64` in the
first place; the uniform ladders were produced on `arm64` (the Mac minis), so
for those the right comparison is observed order and verdict, not `cmp` — see
weakness 11 in the README.

**Recomputed orders and verdicts, committed vs this x86_64 re-run:**

| | |
|---|---|
| checks compared | **108 of the 132** gated checks |
| worst \|Δ observed order\| | **2.372e-10** (`euler-muscl2`, interior, `rho_v`, L∞) |
| **verdict mismatches** | **0** |

That 2.372e-10 independently reproduces the figure weakness 11 already quotes
("every gated observed order moves by at most 2.4e-10"), measured here against
bands no narrower than 0.55. `ns-hllc1` re-ran to **PASS**, at 0.984–1.000 with
\|Δp\| ≤ 0.015 — the same numbers the headline quotes.

### What this re-run does NOT cover

`ns-muscl2` (24 of the 132 checks) is **NOT re-run here**: it is the most
expensive ladder in the set (3894 steps on 65 536 cells, MUSCL + SSP-RK3 with
the viscous flux). Its four coarser levels re-ran and matched the committed
`steps`, `t_final` and `residual_ratio` exactly (N = 16/32/64/128), but the
queue job ended while the N = 256 level was still running — the captured log
stops after N = 128 and no `ns-muscl2.csv` was written, so the ladder is
incomplete and contributes no comparable check. The box was carrying a load
average of ~12-20 from other agents throughout. This is recorded as
outstanding rather than quietly dropped. Its pre-merge
reproduction is the `main @ 10ed87a` section above, where it came back
**bit-identical**. To finish it:

    cargo run --release -p dev_field_efvm --bin bench_mms_order -- \
        --path ns-muscl2 --out-dir examples/bench_mms_order/results/repro

then compare observed orders, not bytes (it was produced on `arm64`).

The `repro/` CSVs themselves are not committed: they are reproducible by the
command above, and the claim this section makes is the *comparison*, which is
stated here in full.
