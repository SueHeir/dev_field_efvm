# Proof that the `cfd_riemann` / `cfd_eos` harvest moved no number

Goal `cfd-plugin-efvm-riemann-reference-and-rotated-flux`, 2026-12-05. The
harvest removed four near-duplicate implementations and changed **no band and no
physics**. The obligation was to show that, old against new, for every gate it
touches — and to report any number that moved as a finding rather than
re-baselining it.

## How to re-run it

```sh
docs/promote-proof/run_gates.sh docs/promote-proof/out    # ARM=a | ARM=b | all
docs/promote-proof/compare.sh   docs/promote-proof/old-a docs/promote-proof/new-a
```

`run_gates.sh` captures each gate's exit code **directly**, never through a
pipe, into `<gate>.rc` beside `<gate>.log`. `compare.sh` diffs an old/new pair
after scrubbing only the three things that are not results: the output path the
run was told to write to, wall-clock/per-step timings, and the host name. It
skips `build.log`, because the code changing is the point. It exits non-zero on
any other difference.

The two arms exist so both Macs work at once:

* **`ARM=a`** — the exact-Riemann-reference consumers: the `cfd_solver` Sod L1
  gate (3 tests, including the wrong-γ negative control), the full 40-case Toro
  suite matrix plus its gate, the `sod_shock_tube` demo, and the harvested
  crates' own unit tests.
* **`ARM=b`** — the `RotatedFlux` and `gasdynamics` consumers: all five Quirk
  duct cases (the three gated fluxes plus the two committed diagnostics,
  `hllc_textbook` and the `ε = 0` control), and two of the twelve gated
  hypersonic-cylinder points.

## What was run

Base commit `8b1269a` (branch point) against this branch's tip.

| arm | host | old | new |
|---|---|---|---|
| a | `Elizabeths-Mac-Mini` (mini-1) / `Elizabeths-Mac-Mini-2` (mini-2) | `old-a/` | `new-a/` |
| b | `Elizabeths-Mac-Mini-2` (mini-2) | `old-b/` | `new-b/` |

rustc 1.100.1 (20ddd0171 2026-11-25) on all four runs. Arm b is an exact
same-host pair. Arm a is **not**: the fleet had both Macs at 4/4 slots when the
new run was launched, so the old run landed on mini-1 and the new one on mini-2.
That makes arm a's agreement a slightly different and slightly stronger claim —
same numbers across the change *and* across two hosts — and it is called out
rather than glossed, because it is not the comparison that was planned.

## Result

Every exit code is unchanged. Every gated number is unchanged.

### `ARM=b` — `RotatedFlux` and `gasdynamics`: byte-identical

All seven logs and all seven result JSONs are **byte-for-byte identical** after
scrubbing the output path, including every gated quantity:

| case | `Dmax` (old = new) | band | verdict (old = new) |
|---|---|---|---|
| `quirk_rusanov` | `1.544716391371e-7` | `1e-2` | **PASS** |
| `quirk_hllc` | `4.861305903093e-1` | `1e-2` | **FAIL** |
| `quirk_muscl_hllc` | `3.756956979346e-1` | `1e-2` | **FAIL** |
| `quirk_hllc_textbook` *(diagnostic)* | `4.685180688848e-1` | `1e-2` | FAIL |
| `quirk_hllc_eps0` *(control)* | `1.066120000662e-4` | `1e-2` | PASS |

| case | `P` [cells] | `N` | pitot `pₜ₂/p∞` | verdict |
|---|---|---|---|---|
| `cyl_rusanov_m10_n20` | `-1.936416185e-1` | `0.0` | `1.292169684e2` | **PASS** |
| `cyl_hllc_m10_n20` | `6.880677126e-1` | `0.0` | `1.292169684e2` | **PASS** |

These are the numbers the committed `examples/bench_carbuncle/README.md` records
(`1.544716e-07`, `4.861306e-01`, `3.756957e-01`), so the harvest also reproduces
the benchmark's own published table.

Byte-identity here is not luck. `RotatedFlux`, `frame`, `rotate_into` and
`rotate_out` were moved **verbatim**; the post-shock state construction became
`MovingShock::into_still_gas`, which evaluates `normal_shock_rho_ratio` and
`normal_shock_p_ratio` in the same grouping as the inline expressions it
replaced; and `pitot_over_pinf` / `normal_shock_p_ratio` in the cylinder arm are
character-identical to the private copies deleted from it.

### `ARM=a` — the exact Riemann reference

**The 40-case Toro suite matrix (`riemann_matrix.log`): identical.**

**The Toro suite gate (`riemann_suite_gate.log`): 254 lines, one line differs**,
and it is the timing/host line:

```
-  [ -- ] 40 cases, 8.11 s of CPU in total, on host(s) {"Elizabeths-Mac-Mini"}
+  [ -- ] 40 cases, 8.09 s of CPU in total, on host(s) {"Elizabeths-Mac-Mini-2"}
```

Every star state, every wave position, every `Dr`, every vacuum margin, every L1
error, every band and the final verdict are unchanged. The recorded verdict is
still `FAIL — 15 declared band(s) broken`, with the same 15 cases and the same
`eps` values — i.e. the suite's **pre-existing, declared band defect is
preserved exactly**, which is the right outcome: this harvest had no business
fixing or hiding it.

**The `cfd_solver` Sod L1 gate (`sod_exact_convergence.log`): every number
identical**, across both the HLLC and AUSM+-up arms and both negative controls:

```
exact star state: p* = 30313.0 Pa, u* = 293.29 m/s; rarefaction head x = 0.276, shock x = 0.832
   N  |         HLLC |     AUSM+-up |    AUSM/HLLC | band
   100 |  1.729423e-2 |  2.467885e-2 |       1.4270 | 2.500000e-2
   200 |  1.094240e-2 |  1.587972e-2 |       1.4512 | 1.767767e-2
   400 |  6.782194e-3 |  1.005054e-2 |       1.4819 | 1.250000e-2
total mass: air = 5.62500000e-5, γ=1.67 = 5.62500000e-5
```

`3 passed; 0 failed` before and after. The two surviving differences in that log
are the compile preamble and the libtest duration (`1.31 s` → `1.38 s`).

That is worth one sentence of explanation, because the two implementations were
not textually identical. The inline `star_state` this file used stopped Newton at
a relative step of `1e-12` and clamped at `1e-9`; `cfd_riemann::exact` uses
`1e-14` and `1e-12`. Newton here converges quadratically, so the extra iteration
applies a correction of order `(1e-12)² = 1e-24` relative — far below `f64`
epsilon — and both land on the same `f64`. The L1 numbers confirm it to all
seven printed digits.

**The `sod_shock_tube` demo: the numerical columns are identical; the exact
columns are new.** This is the one *intended* output change in the harvest and
it is in a file whose own header says it is a demo with no PASS/FAIL gate. The
demo now prints the exact `(ρ, u, p)` beside the numerical ones and the exact
wave positions, which is how it becomes a consumer of the harvested module. The
four numerical columns and the whole `cfd_diag` locator section diff clean.

## The one thing that moved, reported rather than re-baselined

Nothing in any gate. One **documentation claim** was wrong before the harvest and
is now corrected:

> `examples/bench_carbuncle/quirk_duct.rs` said of `RotatedFlux`: *"For an
> exactly axis-aligned normal this reduces to the inner scheme's own
> direction-indexed `flux`, bit-for-bit."*

Unqualified, that is false. `frame([1,0,0])` is `(x̂, ẑ, −ŷ)`, so the
kinetic-energy sum inside `cons_to_prim` is evaluated as `u² + w² + v²` rather
than `u² + v² + w²`; IEEE addition is commutative but not associative, so for a
state with all three velocity components non-zero the two can differ in the last
bits. `cfd_riemann::rotated`'s unit tests now pin both halves of the truth: bit-
for-bit on every axis and both signs when the third velocity component is zero,
and within 4 ulp otherwise. `quirk_duct` is 2-D with `w = 0`, so it is in the
bit-exact case — which is *why* arm b came out byte-identical, and the claim
would have been load-bearing the moment a 3-D consumer appeared.

## Finding: the "single source for the Python side" was NOT done, deliberately

The goal asked for *"a single-source rule for the Python side (expose a small
binary or JSON dump the sweep calls, rather than keeping a second
implementation)"*, naming `examples/sod_shock_tube/sweep.py` as where the Python
copy lives. Two things about that:

1. **There is no `examples/sod_shock_tube/sweep.py`.** That directory holds only
   `README.md`, `bench.toml`, `config.toml` and `main.rs`, and `main.rs` had no
   exact solver at all. The Python exact solver is in
   `examples/bench_riemann_suite/sweep.py`.
2. **That Python copy is a validation check, and replacing it would weaken the
   gate.** `sweep.py`'s declared order of operations is to *"recompute every
   error, band, shock position and exact solution again, here, in independent
   Python, and refuse to write the README if the two disagree"*, and its
   `star_p_bisect` docstring spells out why it is deliberately not a refactor:
   *"The two therefore share no code path and no initial-guess logic: a
   transcription slip or a Newton convergence failure in one shows up as a
   disagreement, which `write_readme` refuses to write past."* Making the sweep
   call a Rust JSON dump instead would turn that cross-check into Rust compared
   against itself for everything except `p*`.

Weakening a check to satisfy a refactor is an automatic rejection under this
fleet's rules, so the Python was left alone and no unused dump binary was added
(dead code in a crate is its own cost). The duplication the goal was aiming at —
**two Rust copies**, which genuinely could diverge silently — is gone. If Liz
wants the Python side single-sourced anyway, the honest version of that goal is
"replace the Python recomputation with a Rust dump **and** replace the
cross-check it provided with something else", and the something else has to be
named first.

## Final verification, exit codes captured directly

Never through a pipe: each script writes `$?` straight into `<check>.rc` beside
`<check>.log`. Three scripts, because three different hosts are required and
saying so is part of the result.

### `final_verify.sh`, default features — two hosts

On **mini-1** (`Elizabeths-Mac-Mini`, rustc 1.100.1), which is the Mac-mini
verification the goal asks for — transcript in `verify/mac-run-transcript.log`:

| check | rc |
|---|---|
| `cargo build --release --all-targets` | **0** |
| `cargo test --release --workspace` | **0** |

That transcript is from the run *before* the script was split, so only the
`mac-run` transcript survives rather than the per-check logs; the note appended
to it says exactly what it is and what the tree was. A re-run was launched
against the tip but the fleet held both Macs at 4/4 slots for the rest of the
budget, so it is reported as not completed rather than quietly dropped.

Repeated on **elizabeth-hpc** (rustc 1.96.1) at the tip → `verify-hpc/`:

| check | rc |
|---|---|
| `cargo build --release --all-targets` | **0** |
| `cargo test --release --workspace` | **0** — 55 suites, every one `ok`, 0 failed |

The only difference between the two trees is one test-only constant
(`0.7853981633974483` → `std::f64::consts::FRAC_PI_4`).

### `final_verify_mpi.sh` — elizabeth-hpc, rustc 1.96.1, `--features mpi_backend` → `verify-mpi/`

| check | rc |
|---|---|
| `cargo build --release --features mpi_backend --all-targets` | **0** |
| `cargo test --release --workspace --features mpi_backend` | **0** — 64 suites, every one `ok`, 0 failed |

`mpi_backend` runs on elizabeth-hpc rather than a Mac for the reason the
`mac-fleet` skill gives: it pulls `field_p4est` and there is no p4est on the
Macs. The build script also needs `P4EST_PREFIX` pointed at
`~/.local/p4est-validation`, which is what `validation/run.sh` probes for; the
script sets it, so this is re-runnable.

### `final_verify_ci.sh` — elizabeth-hpc → `verify-ci/`

| check | rc | |
|---|---|---|
| CI's exact pinned clippy (`cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings` + CI's four `-A`) | 101 | **pre-existing, not this branch** |
| the same clippy, scoped to `cfd_riemann`, `cfd_eos`, `cfd_solver` `--all-targets` | **0** | |
| the same clippy, scoped to the four binaries this branch changed | **0** | |
| `python3 tools/registry.py check --require-json` | 2 | **pre-existing, not this branch** |

Both pre-existing failures are in files this branch never opens, and both are
reported rather than patched (scope discipline — they belong to whoever owns
those benchmarks):

* **clippy**: two `clippy::unnecessary_cast` in
  `examples/bench_oblique_shock/main.rs`, lines 1172 and 1191
  (`(theta_deg as f64).to_radians()` where `theta_deg` is already `f64`). clippy
  stops at the first failing crate, which is why the two scoped passes exist:
  everything this branch changed is clean under the identical invocation.
* **registry**: `FATAL: examples/bench_prandtl_meyer/ is a benchmark with no
  bench.toml registry fragment`. Re-run at the base commit `8b1269a` (extracted
  with `git archive`, no build needed, since `registry.py` is pure Python) it
  prints the *same* message, so it is not a consequence of this change. It also
  means `examples/VALIDATION.md` could not be regenerated here; this branch adds
  no benchmark and no registry row, so there is nothing of its own to regenerate.

clippy and the registry check are deliberately **not** in `final_verify.sh`:
stable 1.100 on the Macs raises 1.100-only lints in untouched code, and the
Macs' `python3` has no `tomllib` (needs ≥ 3.11).
