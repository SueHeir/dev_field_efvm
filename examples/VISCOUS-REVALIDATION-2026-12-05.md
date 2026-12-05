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
