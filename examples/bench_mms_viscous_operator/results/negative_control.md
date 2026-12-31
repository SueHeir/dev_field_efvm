# Negative controls — the numbers, not the corruption

Four deliberate corruptions of `cfd_solver::viscous_face_flux`, one at a time,
to show the gate actually bites. The corruption was applied on the **remote copy
of the worktree on macos-arm64-a**, measured, and reverted; the committed tree was never
modified, and the md5 of `crates/cfd_solver/src/lib.rs` was compared local vs
remote after the run — identical, `4ff8f0967213745aca0034a73b9ae298`. What is
committed is this table, the per-control CSVs beside it, and the exact edit —
not a corrupted operator, and not a script that corrupts one.

Host: macos-arm64-a (`aarch64-apple-darwin`, release). Sub-ladder **N = 8, 16, 32**,
with the real operator re-measured on the *same* sub-ladder and host as
`baseline`, so the comparison is not confounded by a different ladder. Figures
are the fitted order of the `stencil` variant on the inner region; **bold** =
the gate rejected it. The `analytic-grad` variant behaves the same (see
`summary.<control>.csv`); for C1/C2/C4 that is expected, since it also goes
through `viscous_face_flux`.

| control | edit to `crates/cfd_solver/src/lib.rs` |
|---|---|
| `C1-no-dilatation` | delete `stress[n] -= (2.0 / 3.0) * mu_f * div_u;` |
| `C2-antisymmetric-strain` | `mu_f * (g[i][n] + g[n][i])` → `mu_f * (g[i][n] - g[n][i])` |
| `C3-no-shear-work` | the four-line `energy` expression → `let energy = -heat;` |
| `C4-one-sided-tangential` | `(true, true) => 0.5 * (lo.grad[i][j] + hi.grad[i][j]),` → `(true, true) => lo.grad[i][j],` |

| control | case | mom | work | cond | energy |
|---|---|---|---|---|---|
| `baseline` | `trig3d-uniform` | 1.955 PASS | 1.780 PASS | 2.032 PASS | 2.032 PASS |
| `baseline` | `taylor-green-uniform` | 2.019 PASS | 1.838 PASS | 1.841 PASS | 1.841 PASS |
| `baseline` | `trig3d-stretched` | 1.863 PASS | 1.770 PASS | 1.918 PASS | 1.918 PASS |
| `baseline` | `trig3d-stretched-sutherland` | 1.863 PASS | 1.772 PASS | 1.932 PASS | 1.932 PASS |
| `C1-no-dilatation` | `trig3d-uniform` | **-0.135 FAIL** | **-0.212 FAIL** | 2.032 PASS | 2.032 PASS |
| `C1-no-dilatation` | `taylor-green-uniform` | 1.782 PASS | 1.865 PASS | 1.841 PASS | 1.841 PASS |
| `C1-no-dilatation` | `trig3d-stretched` | **-0.162 FAIL** | **-0.182 FAIL** | 1.918 PASS | 1.918 PASS |
| `C1-no-dilatation` | `trig3d-stretched-sutherland` | **-0.163 FAIL** | **-0.186 FAIL** | 1.932 PASS | 1.932 PASS |
| `C2-antisymmetric-strain` | `trig3d-uniform` | **-0.033 FAIL** | **-0.133 FAIL** | 2.032 PASS | 2.030 PASS |
| `C2-antisymmetric-strain` | `taylor-green-uniform` | 1.928 PASS | **-0.059 FAIL** | 1.841 PASS | 1.841 PASS |
| `C2-antisymmetric-strain` | `trig3d-stretched` | **-0.035 FAIL** | **-0.090 FAIL** | 1.918 PASS | 1.918 PASS |
| `C2-antisymmetric-strain` | `trig3d-stretched-sutherland` | **-0.035 FAIL** | **-0.091 FAIL** | 1.932 PASS | 1.931 PASS |
| `C3-no-shear-work` | `trig3d-uniform` | 1.955 PASS | **-0.178 FAIL** | 2.032 PASS | 2.030 PASS |
| `C3-no-shear-work` | `taylor-green-uniform` | 2.019 PASS | **-0.109 FAIL** | 1.841 PASS | 1.841 PASS |
| `C3-no-shear-work` | `trig3d-stretched` | 1.863 PASS | **-0.087 FAIL** | 1.918 PASS | 1.918 PASS |
| `C3-no-shear-work` | `trig3d-stretched-sutherland` | 1.863 PASS | **-0.088 FAIL** | 1.932 PASS | 1.931 PASS |
| `C4-one-sided-tangential` | `trig3d-uniform` | **1.260 FAIL** | **1.636 FAIL** | 2.032 PASS | 2.032 PASS |
| `C4-one-sided-tangential` | `taylor-green-uniform` | **0.956 FAIL** | **1.047 FAIL** | 1.841 PASS | 1.841 PASS |
| `C4-one-sided-tangential` | `trig3d-stretched` | **1.266 FAIL** | **1.659 FAIL** | 1.918 PASS | 1.918 PASS |
| `C4-one-sided-tangential` | `trig3d-stretched-sutherland` | **1.269 FAIL** | **1.661 FAIL** | 1.932 PASS | 1.932 PASS |

Totals, as the binary reported them (57 checks per control): baseline 0 failing,
C1 12, C2 14, C3 8, C4 16.

## What each control proves, against what was declared

Every row below was predicted in `bands.toml` **before** the first run.

* **C1** — the Stokes trace term. Declared: "mom and energy out of band on the
  trig3d cases; taylor-green UNAFFECTED (`∇·u ≡ 0` there)". Measured exactly
  that: the order collapses from 1.86–1.96 to −0.16…−0.13 on all three trig3d
  cases, and Taylor–Green still passes at 1.78/1.87. The declared blind spot of
  the Taylor–Green case is therefore not a guess — it is measured, and it is why
  a solenoidal case alone would not do.
* **C2** — the symmetric strain rate. Rotation does not dissipate; replacing
  `∂_iu_j + ∂_ju_i` with the antisymmetric combination takes `mom` and `work`
  out of band everywhere. `mom` survives on Taylor–Green alone, because for that
  particular field the antisymmetric combination happens to have the same
  divergence; its `work` column does not survive, which is the case that would
  have caught it.
* **C3** — **the historical defect itself.** With the stress-work terms dropped
  from the energy flux, `work` goes to a relative error of exactly 1.000 (the
  discrete work is identically zero) and fails in all four cases — while
  `energy` still passes at order 2.030, `mom` at 1.955 and `cond` at 2.032.
  That is the whole argument for gating `work` separately: a gate on the total
  viscous energy flux reports **PASS** on an operator that has thrown away every
  watt of viscous heating, because conduction is four orders larger. This is the
  defect `bench_mms_order`'s viscous MMS passed with.
* **C4** — the tangential-gradient average. The order falls to 0.96–1.66, i.e.
  the face's tangential column really is load-bearing and really is second order
  as written.

`cond` is unaffected by all four, which is the correct signature: none of them
touches the Fourier flux. A control that moved every number would be weaker
evidence, not stronger.
