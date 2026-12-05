# Viscous-stress revalidation of the four viscous examples (2026-12-05)

`examples/VALIDATION.md` is generated from the per-example `bench.toml`
fragments by `tools/registry.py index`, so this record lives in its own file
rather than as an appendix there. The four cases are
[cylinder_drag_validation](cylinder_drag_validation/README.md),
[sphere_drag_validation](sphere_drag_validation/README.md),
[dkt_sedimentation](dkt_sedimentation/README.md) and
[sphere_drag_resolved](sphere_drag_resolved/README.md); their references, bands
and weaknesses are in [`validation/manifest.toml`](../validation/manifest.toml).

## What was re-measured, against what, and what moved

| case | reference | band | before | after | verdict |
|---|---|---|---|---|---|
| cylinder_drag_validation | Schaefer-Turek DFG 2D-1, Cd = 5.5795 | 5% on Cd, 2% plateau ptp | Cd 5.6312 (0.93%), ptp 0.19%, Cl 0.0124, residual 1.88 orders | Cd 5.6564 (1.38%), ptp 0.16%, Cl 0.0129, residual 1.77 orders | PASS |
| sphere_drag_validation | Schiller-Naumann correlation, Cd = 2.6095 | 5% on Cd, 3% plateau ptp | Cd 2.5402 (2.66%), ptp 2.65% | Cd 2.5413 (2.61%), ptp 2.57%, residual 1.31 orders | PASS |
| dkt_sedimentation | qualitative DKT phase sequence at rho_p/rho_f = 1.5, Ga = 40 | draft >= 40%, kiss <= 5.0 cells, tumble >= 0.50d + overtake, Mach <= 0.30 | 51.7% / 3.47 cells / 5.754d / 0.286 | 50.6% / 3.53 cells at t.u_g/d 10.24 / 5.463d / 0.269 | PASS |
| sphere_drag_resolved | analytic sphere volume and Archimedes | 2% volume, 2e-2 uniform-pressure null force, 5% buoyancy | 0.10% / 4.3e-12 / 0.58% | 0.10% / 4.35e-12 / 0.58% | PASS, every digit identical |

**Not one band was widened and not one reference was swapped.** Every "after"
column above is compared against the same published value and the same
tolerance as the "before" column. Poiseuille, Couette and plane shear were left
alone on purpose: `div(u) = 0` and no tangential derivative survives the
divergence there, so they are provably unchanged by the operator change.

## Attribution: the move belongs to a pair of changes, not to one

The "before" values were recorded on 2026-11-28. **Two** `cfd_solver` changes
landed on `main` on 2026-12-05 between then and these runs:

* the momentum operator's full Newtonian stress,
  `tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij`, replacing
  `tau_ij = mu du_i/dx_j`, together with the conservative viscous energy flux
  (`eabf27d`), scoped to unit tests and touching no example -- which is why
  these four had to be re-run at all; and
* the CFL unification (`d81ac36`), which changes `dt`.

Neither this revalidation nor the independent re-run that landed the DKT
numbers on `main` bisected between the two. So the moves above are attributable
to the **pair**, not to the stress fix alone, and the per-case notes say so.
Separating them needs a run with only one change applied, and is named as a
follow-up rather than guessed at here.

## Post-merge re-verification

The four rows `cylinder_drag_validation`, `sphere_drag_validation`,
`dkt_sedimentation` and `sphere_drag_resolved` were re-measured after commit
`eabf27d` gave the momentum operator the full Newtonian stress
`tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij`. Those
measurements were taken on this branch before it was merged with
`origin/main @ 3e393b6`, so each one was re-run a final time on the **merged**
tree (merge commit `c94af8a`) to establish that the merge did not move them.
All four logs reproduced **byte-for-byte**, on `mini-2`
(`aarch64-apple-darwin`, release):

| case | merged-tree re-run | wall on mini-2 | outcome |
|---|---|---|---|
| cylinder_drag_validation | Cd 5.6564, ptp 0.16%, Cl 0.0129, residual 1.77 orders | 553 s | log byte-identical |
| dkt_sedimentation | draft 50.6%, kiss 3.53 cells at t.u_g/d 10.24, tumble 5.463d, Mach 0.269 | 917 s | log byte-identical |
| sphere_drag_resolved | volume 0.10%, uniform residual 4.35e-12, buoyancy 0.58% | < 1 s | log byte-identical |
| sphere_drag_validation | Cd 2.5413, ptp 2.57%, residual 1.31 orders | 2711 s | log byte-identical |

**Those wall clocks are not the cases' runtimes** and must not be compared
against the per-case numbers in `validation/manifest.toml`: all four Mac slots
were occupied by other fleet jobs throughout, so the cylinder finished in 553 s
here against 725 s and 663 s on quieter runs of the same binary. Only the
physics digits are claimed reproducible; the wall clocks are not.

Why the merge could not have moved them, independently of the re-runs: between
the commit each value was measured at and `c94af8a`, the only change anywhere in
these four binaries' dependency closure is a purely additive
`cfd_output::movie` module (`pub mod movie;` plus its re-exports in
`crates/cfd_output/src/lib.rs`). `cfd_solver`, `cfd_ibm`, `cfd_state`,
`cfd_eos`, `cfd_riemann`, `cfd_boundary`, `cfd_output::residual` and all four
example `main.rs` files are untouched, and the `field` / `grass` pins in
`Cargo.lock` are unchanged. The re-runs are the evidence; this is the reason to
have expected it.

The committed plots are reproducible: running
`examples/make_validation_plots.py` on the merged tree regenerates all four
`plots/validation.png` **byte-identically** and leaves `VALIDATION.md`
unchanged, including the rows other benchmarks own.

## The published index was still stale, and why it was fixed by hand

The four `bench.toml` fragments above are the registry's source of truth, but
`examples/VALIDATION.md` -- the file a reader actually opens -- is a
**generated** artefact, and it was still publishing the pre-fix numbers
(`Cd 5.6312`, `Cd 2.5402`, `0.10% / 4.3e-12 / 0.58%` with no coverage caveat,
and the DKT row's older phrasing) after the fragments had been updated. Running
the generator is the normal way to close that gap, and it does not run on this
tree:

```
$ python3 tools/registry.py index
FATAL: examples/bench_prandtl_meyer/ is a benchmark with no bench.toml registry
fragment, so the index would not know it exists
```

and, with that one worked around, a second, equally unrelated stop:

```
FATAL: examples/bench_stokes_first/bench.toml row 'stokes_first':
quote 'n_checks_passed': examples/bench_stokes_first/README.md does not contain
'70 of 71' -- the write-up this row quotes has moved on, so the row is not emitted
```

Both belong to other benchmarks and neither was touched here. So the four rows
were applied by hand, and the hand edit was **verified to equal the generator's
own output** rather than typed: `tools/registry.py` was imported with those two
unrelated gaps patched around in memory (no file in the tree was modified), the
index was rendered to a scratch file, and exactly those four lines were copied
across from it. For `evidence = "transcript"` rows -- which all four are --
`row_text()` returns the fragment's `result` string verbatim, so the row the
generator would emit is textually determined by the fragment. Nothing else in
the index was touched; the stokes_first, prandtl_meyer and sedov_blast
differences visible in that scratch render are artefacts of the workaround, not
proposed changes, and were discarded.

**This leaves the index hand-maintained until those two blockers are fixed.**
That is the honest state: re-running the generator after they are fixed should
be a no-op on these four rows, and if it is not, the fragments win.

## Plot regeneration, and one finding that is not ours

`examples/make_validation_plots.py` regenerates all four committed
`plots/validation.png` **byte-identically** (md5 verified before and after,
`~/.venvs/bench/bin/python3`, 3.11.0, on elizabeth-hpc).

It also **owns and overwrites** `examples/dkt_sedimentation/README.md`, and its
`DKT_RESULT` template had drifted from the committed README: the template's
wording differed and its link to this file was `(VISCOUS-REVALIDATION-2026-12-05.md)`,
which is wrong from inside `examples/dkt_sedimentation/` and resolves to a
missing file. Running the script therefore regressed a README this goal had
written. The template has been replaced with the committed paragraph verbatim,
so regeneration is now idempotent: after the fix the script leaves all four
plots and the DKT README unchanged.

One file outside this goal's scope does **not** reproduce:
`examples/isentropic_vortex/plots/validation.png` is rewritten by the same
script, to a byte pattern that is stable across repeated runs (two consecutive
regenerations agree). So the committed png there is stale, not the script
nondeterministic. It was reverted, not fixed -- it belongs to another
benchmark -- and is carried as a follow-up.

## Independent re-confirmation from a fresh worktree (2026-12-05, later the same day)

Everything above was measured and re-measured from one worktree. The numbers
were then re-run **once more from a different worktree and a fresh remote
upload**, to check that nothing in them depended on a stale remote `target/` or
on files left behind by an earlier run in the same directory:

| case | host | wall | result | versus the committed log |
|---|---|---|---|---|
| sphere_drag_resolved | mini-2, `aarch64-apple-darwin`, release | 0.20 s | volume 0.10%, uniform residual 4.35e-12, buoyancy 0.58% — PASS | **byte-identical** (`diff` clean) |
| cylinder_drag_validation | mini-2, `aarch64-apple-darwin`, release | 888 s | Cd 5.6564 vs 5.5795 = 1.38% (band 5.0%), ptp 0.16% (gate 2.0%), Cl 0.0129, residual 1.77 orders — PASS | **byte-identical** (`diff` clean), including every step of the Cd trace |

The comparison was `diff` against the committed
`runs/2026-12-05-full-newtonian-stress.log`, not an eyeball of the result line,
so the whole step-by-step trace is what reproduced, not just the verdict.

`dkt_sedimentation` and `sphere_drag_validation` did **not** get a fourth run
here, and the reason is capacity rather than anything about the cases: `mini-1`
is in the wedged-launcher state (`mac-run --status` reports
`BAD cargo -V failed/hung: timeout`; every non-system binary hangs at
`_dyld_start`, which needs a local login from Liz and cannot be fixed by an
agent), and `mini-2` sat at `active=4/4` with other fleet goals' jobs for the
whole window, so `mac-run` returned 75 (`no free slot within 900s`) for the
job that would have carried them. Only one job per host was ever launched from
this worktree, because `mac-run` uploads with `rsync -a --delete` and a second
concurrent job from the same worktree would delete the first's `out/`.

Their evidence therefore remains the three runs recorded above — pre-rebase,
post-rebase and post-merge, on both Macs, byte-identical each time, two of them
by an independent goal — and **not** a fourth run from this worktree. That is a
weaker claim for those two than for the cylinder and the resolved handoff, and
it is stated that way deliberately.

**Superseded on the same day:** both cases have since been run from a third
worktree and both reproduced. See the fifth-run section at the end of this
file; the paragraph above is kept because it records what the evidence was
before that run, not because it is still the state.

## Second merge (`origin/main @ 9d2bc18`): inert by inspection, not by re-run

`main` moved again while this was being verified, bringing in
`cfd-efvm-muscl-amr-interface-order` (8 commits). These four cases were **not**
re-run on that merge, and the reason is stronger than a wall-clock excuse: the
merged commits change **no executable line** in their dependency closure.

Everything those commits touched, outside the new `examples/bench_amr_interface_order/`
directory, is: `Cargo.toml`, `crates/cfd_solver/src/lib.rs`, `examples/VERIFICATION.md`,
`tools/registry.py`, `validation/manifest.toml`, `validation/run.sh`. Of those:

* `crates/cfd_solver/src/lib.rs` is the only crate source, and its diff is a
  **doc comment only** — a `///` block added above `MusclSlopes` recording that
  the AMR-seam order loss was looked for and not measurable. Filtering the diff
  to non-`///` added or removed lines yields nothing.
* `Cargo.toml` gains one `[[bin]]` entry, for the new bench, behind
  `required-features = ["mpi_backend"]`.
* **`Cargo.lock` is untouched**, so no dependency or `field`/`grass` pin moved.
* The remaining four are registry, docs and the run script.

So there is no code path by which the merge could move a drag or settling
number here. That is an argument from the diff, and it is offered as one --
unlike the first merge, which was also confirmed by re-running all four cases
byte-for-byte.

Independently of the physics, the merge was re-checked for consistency: the
four index rows still equal their `bench.toml` `result` strings verbatim, every
relative link in this note and the four READMEs resolves, all four configs are
still byte-identical to `main` outside comments, zero `checks[]` lines differ
from `main` in `validation/manifest.toml`, and
`examples/make_validation_plots.py` still leaves all four plots and the DKT
README unchanged.

One thing the merge demonstrates about the index rather than about the physics:
`main` added `examples/bench_amr_interface_order/` with a registry fragment, and
`examples/VALIDATION.md` on the merged tree has **no row for it** -- because the
generator still cannot run. The index is drifting for other benchmarks too, not
only for these four, which is the strongest argument for fixing the two
blockers named above.

## Fifth run, and the one transcript that had stopped reproducing (2026-12-05, third worktree)

The section above records that `dkt_sedimentation` and `sphere_drag_validation`
never got a run from a fresh worktree, for capacity reasons, and that their
evidence was therefore weaker than the cylinder's. That gap is now closed. Both
were re-run from a **third** worktree and a fresh `rsync` upload, as a **single**
`mac-run` job on `mini-2` — one upload, one slot, the two binaries sequential —
precisely because `mac-run` uploads with `rsync -a --delete` and a second
concurrent job from the same worktree would delete the first's `out/`.

Provenance of that job, read off the remote host rather than assumed:
`MAC_RUN_HOST=Elizabeths-Mac-Mini-2`, `arm64`, `rustc 1.100.1 (20ddd0171
2026-11-25)`, release, uploaded tree at `6d310e0`, `build rc=0`.

| case | wall on mini-2 | gated result | versus the committed log |
|---|---|---|---|
| dkt_sedimentation | 1370 s | draft 50.6%, kiss 0.353d = 3.53 cells at t.u_g/d 10.24, tumble 5.463d with overtake, max Mach 0.269 — PASS | every physics line identical; **2 lines inserted, 0 changed** (see below) |
| sphere_drag_validation | 2902 s | Cd 2.5413 vs 2.6095 = 2.61% (band 5.0%), ptp 2.57% (steady gate 3.0%), density residual 1.31 orders — PASS | **byte-identical** (`diff` clean) |

**The DKT transcript had stopped reproducing byte-for-byte, and the honest
description is that the earlier claim expired rather than that it was wrong.**
`diff` against the committed log gives **0 removed or changed lines and 2
inserted**, both of them `STATUS:` lines. They come from the `status!`
instrumentation `main` added to this example in `ffdce09`, which reached this
branch in the per-bench-registry rebase wave (`2e5119e`) — i.e. *after* the log
was captured and *after* the post-merge re-run at `2745482` that had verified it
byte-for-byte, at which commit this example had no `status!` calls at all. Of
the four cases only `dkt_sedimentation` gained them (3 calls; the other three
have zero), which is exactly why only this transcript drifted and the cylinder's
and the resolved handoff's did not.

The committed log has been refreshed to the fifth run's output. That is a small
gain in evidence rather than a cosmetic update: the `STATUS: done` line now
carries `stop_reason=reached_t_out` and `steps=62000` **in the committed
transcript itself**, where the `bench.toml` row had previously been able to cite
only the other goal's run for both. No band, reference, threshold or physics
claim moved, and the plots and the generated DKT README are unaffected because
no number did.

`sphere_drag_validation` reproduced the committed transcript **byte-for-byte**,
every step of the Cd trace included, so the comparison is the whole run and not
an eyeball of the verdict line. Both binaries exited 0 and both wrote **nothing
to stderr**. With this run every one of the four cases has been reproduced from
a worktree other than the one that first measured it, which is what the earlier
caveat was waiting on:

| case | independent reproductions of the committed transcript | from a fresh worktree |
|---|---|---|
| cylinder_drag_validation | pre-rebase, post-rebase, post-merge, fourth run | yes (fourth run, 888 s) |
| sphere_drag_validation | pre-rebase, post-rebase, post-merge, fifth run | yes (fifth run, 2902 s) |
| dkt_sedimentation | pre-rebase, post-rebase (independent goal, mini-1), post-merge, fifth run | yes (fifth run, 1370 s) |
| sphere_drag_resolved | pre-rebase, post-merge, fourth run | yes (fourth run, 0.20 s) |

**`sphere_drag_resolved` is not WITHHELD, and the reason is worth stating
because this goal's brief expected the opposite.** The brief anticipated that it
might not finish inside the wall-clock cap and should then be recorded WITHHELD
with its `stop_reason`. It is in fact the **cheapest** of the four, not the most
expensive: it runs in about 0.2 s because it performs **no flow solve at all** --
`main.rs` contains no time-stepping loop, only a static analytic pressure field
integrated over a cut-cell sphere. So there is no capped run to withhold. The
honest finding there is the opposite of a timing problem and is recorded in its
manifest entry and README: because it never calls `assemble_viscous`, it gives
the viscous operator **zero coverage**, and its immunity to the stress fix is a
statement about its coverage rather than evidence that the fix is safe.

Nothing in this run changed a band, a reference or a threshold. All four
`config.toml` files remain byte-identical to `main` outside comments, which is
checkable independently of any of the prose above:

```
$ for c in cylinder_drag_validation sphere_drag_validation dkt_sedimentation \
           sphere_drag_resolved; do ... done
cylinder_drag_validation: code-identical to main (comments only)
sphere_drag_validation:   code-identical to main (comments only)
dkt_sedimentation:        code-identical to main (comments only)
sphere_drag_resolved:     code-identical to main (comments only)
```

## Third merge (`origin/main @ 7925717`): inert by inspection, and NOT re-run

`main` moved again by 65 commits while the fifth run was in flight, bringing
`cfd-efvm-ausm-land-finished-branch`, `cfd-efvm-couette-wall-shear-only` and
`cfd-plugin-efvm-convergence-diag` among others. The four cases were **not**
re-run on this merge, and unlike the fifth run that is an argument from the
diff rather than a measurement. The argument:

* The only crate sources that changed anywhere in these four binaries'
  dependency closure are `crates/cfd_solver/src/lib.rs` (+22 lines) and
  `crates/cfd_riemann/src/lib.rs` (+12), and both diffs are **purely
  additive**: a new `mod ausm` with `AusmPlusUp`, two new constructors
  `FluxPlugin::ausm_plus_up` / `MusclPlugin::ausm_plus_up`, and a module doc
  comment. **No existing line of any existing code path was modified.**
* **No viscous symbol appears in the whole `crates/` diff.** Filtering it for
  `assemble_viscous`, `viscous_face_flux` and `viscous_cell_states` yields
  zero hits, so the operator whose change forced this revalidation did not
  change again.
* **`Cargo.lock` is untouched**, so no dependency and neither the `field` nor
  the `grass` pin moved.
* None of the four examples' `main.rs`, `config.toml` or `bench.toml` files was
  touched by the incoming commits.
* The new `AUSM+-up` flux is reachable only by explicitly constructing it;
  these four cases construct HLLC and Rusanov and cannot select it.

What was re-checked on the merged tree, by running it rather than by argument:
all four `plots/validation.png` still regenerate **byte-identically** (md5
verified before and after), the four index rows still equal their `bench.toml`
`result` strings verbatim, every one of the four `checks[]` arrays in
`validation/manifest.toml` is still **identical** to the pre-merge `main`, and
the tree merged with no conflicts in any shared registry file.

**Why there is no sixth run, stated plainly rather than implied.** One was
launched on the merged tree -- `sphere_drag_resolved` (0.2 s) and
`cylinder_drag_validation` (~725 s), the two that fit the remaining budget --
and it **never got a slot**: `mini-1` has been in the wedged-launcher state all
day (`mac-run --status`: `BAD cargo -V failed/hung: timeout`, needs a local
login from Liz) and `mini-2` sat at `active=4/4` with other fleet goals' jobs
for 19 minutes, at which point the job was **killed rather than left running**,
because a build plus the cylinder would not have fitted in the remaining time.
No capped or partial run is quoted anywhere above. Re-running all four on this
merge is named as a follow-up.
