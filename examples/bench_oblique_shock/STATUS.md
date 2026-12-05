# bench_oblique_shock — STATUS

Written **before the first build of this attempt** (2026-12-05), and updated in place as
each stage lands, so that a silent death leaves the state of the attempt on disk rather
than nothing. Three previous attempts at this gate
(`cfd-efvm-oblique-shock-wedge`, `-retry`, `-retry2`) ended with no status line.

## What this attempt is

Goal `cfd-efvm-oblique-shock-one-point`: the fourth and **deliberately smallest**
decomposition. Exactly **one** gated case, one coarse grid, one fixed step budget:

| | |
|---|---|
| case | `onepoint_m3_t20_n64` |
| M₁ | 3 |
| θ (wedge half-angle) | 20° |
| grid | n_x = 64 (one coarse resolution, unrefined) |
| step budget | **fixed, 8000 RK3 steps** — no residual-target search, no bisection |
| gated quantities | β from the density gradient; p₂/p₁, ρ₂/ρ₁, M₂ behind the shock |
| reference | exact θ–β–M + post-shock relations from Anderson, *Hypersonic and High-Temperature Gas Dynamics*, **2nd ed.**, AIAA, **2006** (DOI 10.2514/4.861956), §2.2, by equation number — Eqs. (2.16), (2.1), (2.3), (2.6)/(2.8); see README §3 |
| evidence tier | Analytical |

Explicitly **out of scope** for this attempt, and deliberately deleted from the
code inherited from `-retry2`: the Mach–θ matrix, the grid ladder, the
near-detachment point, the residual-convergence stopping test, and the
wall-clock cap.

If the fixed budget does not reach a steady shock, the residual history, the
measured β drift and "not converged in N steps" **is** the deliverable.

## Stage log

Checked only once the stage has actually happened. Anything still unchecked when
this file is read is, by construction, what did not happen.

- [x] **S0** STATUS.md written, before any build of this attempt.
- [x] **S1** inherited `-retry2` code fast-forwarded onto this branch (commit `3d5769c`).
- [x] **S2** reduced to one case; matrix / ladder / residual-search machinery deleted.
- [x] **S3** bands and relations fixed in README.md §3 and §5, with Anderson2006
      equation numbers, and committed (`0808878`) **before** the run.
- [x] **S4** release build + 12 unit tests on mini-1 / mini-2 via `mac-run`.
- [x] **S5** the one case run on mini-1; per-case JSON written the moment the run ended.
- [x] **S6** `sweep.py` regenerated `plots/validation.png` and `RESULTS.md`: 8/8 bands PASS.
- [x] **S7** committed and pushed.

## Outcome

**PASS — 8/8 bands, one gated case.** M₁ = 3, θ = 20°, n_x = 64, 8000 fixed RK3
steps, 7.9 s wall on mini-1.

| | measured | exact (Anderson2006) | error |
|---|---|---|---|
| β | 37.7864° | 37.7636° (Eq. 2.16) | **+0.0228°** |
| p₂/p₁ | 3.77150 | 3.77126 (Eq. 2.1) | +0.006 % |
| ρ₂/ρ₁ | 2.41898 | 2.41807 (Eq. 2.3) | +0.038 % |
| M₂ | 1.99470 | 1.99413 (Eqs. 2.6/2.8) | +0.029 % |

**The shock did steady inside the fixed budget**, so the "not converged in N
steps" branch of the goal did not fire. β moved by 1.49e-05° over the last
quarter of the run — four orders below the 0.175° spread of the extraction
itself. The density residual separately floored at 2.633e-04 of its first-step
value at step 1836 and never reached a 1e-4 drop, which is reported and
deliberately not gated: the run had no residual target.

Two things worth carrying forward:

* **The honest bar on β is 0.175°, not 0.0228°** — the detector's own spread
  over its settings exceeds the error being quoted. Said in RESULTS.md and
  README §6.3, and it is why band B1 was sized to the detector.
* **Δβ = +0.0228° reproduces `-retry2`'s `grid_n64` to four decimals** (+0.0228°),
  and the residual floor reproduces to 2.633e-04 at step 1836, on a different
  stopping rule and a 19× shorter run. The third attempt's numbers were real;
  only its report was missing.

See [RESULTS.md](RESULTS.md) for the full table and [README.md](README.md) §6
for what this does **not** show — above all that one unrefined grid supports no
grid-convergence claim whatsoever.

## S8 — independent re-check of the landed result (2026-12-05)

The run above landed before its attempt reported. Everything in it was then
re-checked from scratch rather than taken on trust:

* **The case was re-run end to end on mini-1** (`mac-run`, release) into a
  scratch directory and compared field-by-field with the committed JSON:
  **1241 of 1242 values are bit-identical**; the only difference is
  `run.wall_secs` (7.938 s vs 7.911 s). The march is deterministic and the
  committed numbers are the ones the binary produces.
* **Unit tests: 12 passed, 0 failed** on mini-1 (`cargo test --release --example
  bench_oblique_shock`), including the independent conservation-law solve and
  the two-route M₂ agreement — and 12 passed, 0 failed again on
  elizabeth-hpc (Linux x86_64), so none of the tolerances is aarch64-specific.
* **The six exact values were recomputed independently** (a separate
  implementation of Eq. (2.16) plus the normal-shock relations, outside this
  repo) and agree with `exact` in the JSON to all ten published digits:
  β 37.7636341484°, M_{n,1} 1.8372162474, p₂/p₁ 3.7712574631,
  ρ₂/ρ₁ 2.4180659314, T₂/T₁ 1.5596173016, M₂ 1.9941316656, θ_max 34.073440°.
* **The Eq. (2.8) cot-versus-cos reading was checked against the local text**
  of `scidb_10.2514_4.861956.pdf`: the extracted layer does render Eq. (2.8)
  with `cos b`, and the very next line, Eq. (2.9), which is Eq. (2.8)'s own
  large-M₁ reduction, renders `cot b`. Eqs. (2.1), (2.3), (2.6) and (2.16) and
  the unnumbered T₂/T₁ line in the (2.5) group all read as README §3 states.
* **`sweep.py` was re-run from the committed JSON**: it regenerated an
  identical `RESULTS.md` and a byte-identical `plots/validation.png`, and
  exited 0 with 8/8 bands.

One correction was made in the process: the reference row of the table above
named the wrong Anderson book (*Modern Compressible Flow* / *Fundamentals of
Aerodynamics*). The gate always used *Hypersonic and High-Temperature Gas
Dynamics*, 2nd ed., 2006, as README §3, the manifest and `oblique.rs` say; only
this one line was wrong, and it is now fixed.

## S9 — merged onto the main that moved under us, and re-checked there (2026-12-05)

`origin/main` advanced six commits while this attempt ran (`cfd-efvm-stokes-first-problem`
and `cfd-efvm-mpi-comm-test-thread-safety`), and `bench_stokes_first` appends to the
same two shared registry files this gate does. Rather than leave two registry
conflicts for the merge, `origin/main` was merged into this branch here and both
conflicts resolved by **keeping both entries**, the one already on main first:

* `examples/VALIDATION.md` — `bench_stokes_first` row, then `bench_oblique_shock` row.
* `validation/manifest.toml` — the `[[validation]]` header above the conflict belongs
  to `stokes_first`; `bench_oblique_shock` gets its own new header after it. The
  merged manifest parses, with 17 `[[validation]]` blocks and both ids present.

No other benchmark's text was reordered, reformatted or edited.

The whole result was then re-verified **on the merged tree**, not on the
pre-merge one:

* **The one case was re-run end to end on mini-1** (`mac-run`, release, merged
  tree) into `results_recheck/` and compared field by field with the committed
  JSON: **1241 of 1242 leaf values are identical**; the only difference is
  `run.wall_secs` (7.938 s committed vs 9.549 s on the re-run, a busy Mac). The
  physics output is unchanged by the merge.
* **`cargo build --release --workspace` succeeds on the merged tree** (mini-1),
  including main's new `cfd_test_harness` crate; the only warnings are two
  pre-existing unused-dependency warnings in `crates/test_cfd/Cargo.toml` that
  came in with main.
* **Unit tests: 12 passed, 0 failed** on mini-1 against the merged tree
  (`cargo test --release --example bench_oblique_shock`).
* **`sweep.py` re-run from the committed JSON** regenerated a byte-identical
  `RESULTS.md` and exited 0 with **8/8 bands PASS**.

One inconsistency was found in main and deliberately **not** fixed here, because
it is another benchmark's entry: `examples/make_validation_plots.py` regenerates
the whole `examples/VALIDATION.md` index from a hard-coded row list, and
`bench_stokes_first` added its row to `VALIDATION.md` only, not to the generator.
Running the generator on today's main therefore drops that row. Reported as a
FOLLOWUP rather than edited, per the shared-file rule.

### S9a — and again, twenty minutes later

`origin/main` advanced a second time during S9 (`cfd-efvm-freestream-conservation-mpi-verification`,
eight commits) and was merged again. That merge was **clean**: the new benchmark
appends to the `[[verification]]` section of `validation/manifest.toml` and to
`examples/VERIFICATION.md`, neither of which this gate touches, so there was
nothing to resolve. The merged manifest still parses with 17 `[[validation]]`
blocks and `bench_oblique_shock` last; `sweep.py` still exits 0 at 8/8 bands.
The merge changed no crate code and no dependency — only `Cargo.toml` gained
another `[[bin]]` — so the mini-1 workspace build and the 12/12 unit tests
recorded above still cover the tree as it stands.

`main` is merged on roughly a twenty-minute cadence by the other agents in this
track, so this branch will be behind again by the time it is reviewed. That is
expected; what matters is that the two registry files it edits were reconciled
by hand once, and that both reconciliations keep every other benchmark's entry
byte-identical.
