# bench_cfl_diffusive_limit — the diffusive time step, with the Fourier term in it

**Status:** VERIFICATION (cheap gate, 4 checks) + a reported measurement (the
max-stable-CFL bisection)
**Evidence tier:** gate = self-consistency against a closed form derived from
cited primary sources; bisection = direct measurement, no external reference
**Mode:** the gate is `smoke` — its own binary, default features, 2 ms, run on
every CI push. The bisection is `full` — 56 solver runs, ~153 s on an M6.

| | binary | needs | wall clock | result file |
|---|---|---|---|---|
| **gate** — `1/Pr` scaling, conduction-off reduction, both CFL paths, sign | `bench_cfl_diffusive_gate` | nothing beyond the default features | 2 ms | `results_gate.json` |
| **bisection** — max stable configured `cfl`, before and after, at two `Pr` | `bench_cfl_diffusive_limit` | nothing beyond the default features | ~153 s | `results.json` |

The gate body is `diffusive_gate.rs`, included by `#[path]` from **both**
binaries, so its four bands have exactly one definition and the full binary
cannot disagree with the cheap one about them.

![the cheap gate](plots/gate.png)

![bisected maximum stable CFL](plots/bisection.png)

## 1. The defect

`cfd_solver::cfl_system` estimated the diffusive part of the step with the
kinematic viscosity and nothing else:

```text
  lambda_diff = 2 nu (1/dx^2 + 1/dy^2 + 1/dz^2),      nu = mu / rho
```

That was already an approximation when it was written, and the comment above it
said so for the `4/3`. It became wrong in the **unsafe** direction when the
viscous operator was rewritten to assemble the full Newtonian stress *and* the
Fourier heat flux `-div(k grad T)` with `k = cp mu / Pr`. Two things in that
operator diffuse faster than `nu`:

```text
  normal-component momentum :  (lambda_v + 2 mu)/rho = (4/3) nu      = 1.333 nu
  conserved total energy    :  k / (rho cv) = gamma nu / Pr          = 1.944 nu   (air)
```

At air's `gamma = 1.4`, `Pr = 0.72` the binding one is **conduction**, at
`1.944 nu`. Too small in `lambda` is too **large** in `dt = cfl / lambda`, so
the estimate was optimistic by that factor — and by `gamma/Pr` in general, which
is 28x at `Pr = 0.05`. Nothing caught it because the default `cfl = 0.4`
absorbed 1.944x at air's `Pr`, and no gate in this repo runs another `Pr`.

Section 5 below measures exactly how much of the margin that ate.

## 2. The corrected estimate and where it comes from

One formula, `cfd_solver::diffusive_lambda`, called by `cfl_system`,
`cfl_generic_system` and `cfd_steady::lambda_cell`:

```text
                            /   1       1       1   \            mu       /  4   gamma \
  lambda_diff(cell) = 2 D  |  ----- + ----- + -----  |,     D =  ---  max |  --- , ----- |
                            \  h_x^2   h_y^2   h_z^2 /            rho      \  3     Pr  /
```

added to `inviscid_lambda` to make the single `lambda` of `dt = cfl / lambda`,
exactly as the pre-existing one-formula `dt` did. The full derivation, with page
and equation numbers, is the doc comment on `diffusive_lambda`; it is not
repeated here. In outline:

**The `2 D sum_i 1/h_i^2` bound.** Forward Euler on `q_t = D q_xx` with the
central second difference is stable iff the diffusion number `D dt / h^2 <= 1/2`;
summing the three per-axis symbols gives `2 D dt sum_i 1/h_i^2 <= 1`. Primary
source, by equation number: **Zhang, Boyd & Ling, arXiv:2311.08510v1,
page 21, Eq. (59)**, which defines `D_n = nu_n dt/(dx)^2` for an explicitly
integrated diffusion flux, and whose next sentence is

> "and `D_n < 1/2, 1/4, and 1/6` for diffusion equations in 1D, 2D, and 3D,
> respectively."

`1/2, 1/4, 1/6` is `1/(2d)`, which is what the sum returns on an isotropic grid.
The sum form is the anisotropic generalisation, and is the one the code
evaluates because the meshes here are not isotropic. The per-axis `h^2/nu` shape
is stated independently as **Chamarthi, Bokor & Frankel, arXiv:2204.00393v1,
page 3, Eq. (11)**: `dt_viscous = min_{j,i}((1/alpha) dx_j^2/nu, (1/alpha) dy_i^2/nu)`,
with the note that "the viscous time step restriction is important for stable
computations".

**Why `D` is a `max` of two diffusivities.** `4/3`: under Stokes' hypothesis
`tau_xx = (4/3) mu u_x - (2/3) mu (v_y + w_z)`, so the normal velocity component
diffuses at `(4/3) nu`. Source: **arXiv:2204.00393v1, p. 2, Eq. (6)**
(`tau_xx = (2/3) mu (2 u_x - v_y)`), whose 1-D reduction is written out as
`tau = (4/3) mu u_x` in **Eq. (13), p. 3** of the same note. `gamma/Pr`: the
conduction flux is `q = -k grad T`, `k = cp mu / Pr` (**Eq. (7), p. 2**, "heat
conductivity given by `kappa = Cp mu / Pr`"); the conserved variable marched here
is the **total energy density**, so at frozen density and velocity
`T_t = (k/(rho cv)) T_xx` and, with `cv = cp/gamma`,

```text
  k / (rho cv) = gamma k / (rho cp) = gamma nu / Pr.
```

The `gamma` is not optional: `k/(rho cp) = nu/Pr` is the thermal diffusivity of
the constant-pressure entropy mode, a different (smaller by `gamma`) number from
the diffusivity of the conserved-energy equation the scheme marches. Both PDFs
were read directly (arXiv), not paraphrased from a textbook, and every equation
number above was checked against the extracted page.

`max(4/3, gamma/Pr)` crosses over at `Pr = 3 gamma/4 = 1.05`, so every gas this
solver runs is conduction-limited and the limit is linear in `1/Pr`.

## 3. What is gated (four checks, one band each)

All four are in `diffusive_gate.rs`, run by both binaries, written to
`results_gate.json`. Measured on `macos-arm64-a` (aarch64-apple-darwin, release), 2 ms wall against a 30 s cap.

| | claim | band | measured | verdict |
|---|---|---|---|---|
| **G1** `pr_scaling` | `lambda_diff * Pr` is the same number at `Pr = 0.72, 0.2, 0.05` (i.e. the limit is linear in `1/Pr`) | rel. spread <= 1e-14 | 1.859e-16 | PASS |
| **G2** `conduction_off` | with conduction off (`Pr = +inf`), `lambda_diff` is exactly `4/3` x the pre-2026-12-05 closed form `2 nu sum_i 1/h_i^2` | rel. err <= 1e-15 | 0.0 (factor 1.333333333333333) | PASS |
| **G3** `both_paths` | `cfl_system`, `cfl_generic_system` and a hand-assembled `cfl/lambda` return the same `dt` on the same mesh and state, at all three `Pr` | rel. spread <= 1e-13 | 0.0 | PASS |
| **G4** `unsafe_direction` | the new `lambda_diff` exceeds the legacy one by exactly `max(4/3, gamma/Pr)`, and the new `dt` is strictly smaller | rel. err <= 1e-13 on the factor; the `dt` inequality is a direction, not a tolerance | factor 1.944444444444 vs 1.944444444444, rel 1.142e-16; `dt` 7.142e-6 -> 4.273e-6 s | PASS |

The `1/Pr` wording of the goal is read here as "the diffusive **limit** is
linear in `1/Pr`", which is what G1 asserts. The step itself goes the other way:
`dt_diffusive = cfl / lambda_diff` is proportional to `Pr`, and the committed
numbers say so — 4.273e-6, 1.356e-6, 3.536e-7 s at `Pr = 0.72, 0.2, 0.05`.

**The probe.** A 13x11x7 `UniformMesh` on non-dyadic extents, filled with a
smooth field whose three velocity components, density and temperature all vary,
at `mu = 20 Pa s`. That `mu` is unphysically large on purpose and is not a claim
about any gas: at a physical air `mu` the acoustic term on this mesh is four
orders larger than the diffusive one and G3 would be comparing two acoustic
limits with the term under test invisible inside them. The non-dyadic extents
are there for the same reason `bench_cfl_consistency` uses them — with
power-of-two spacings `V/S_i` is exact in binary and the generic-path comparison
is vacuous.

**`sweep.py` re-derives all of it** in plain Python from the probe's own
constants: `lambda_diff` recomputed from `(mu, rho, h, gamma, Pr)` (worst 2.974e-16
relative against the Rust), the `1/Pr` fit as a log-log slope (-1.000000000000),
the conduction-off factor, the three-way `dt` agreement, and the sign. A bug in
the Rust reduction cannot pass the gate by also writing a wrong verdict.

## 4. Reported, not gated: the max stable CFL, before and after

**Why there is no band.** The repo has no independent reference for the maximum
stable CFL of *this* discretisation (HLLC + MUSCL-free first order + TVD-RK3 +
this viscous operator). A band would have to be fitted to the measurement, which
is what this benchmark exists not to do. So the bisection reports a number with
its bracket, and the only hard requirement is that every arm finish
(`stop_reason == "complete"`; a wall-clock-capped arm exits 3 and is never
reported as a pass).

**The case.** `examples/bench_stokes_first`'s configuration, reused unchanged
through its own `common.rs` (impulsively started no-slip wall under quiescent
air, `mu = 1 Pa s`, `nu = 1 m^2/s`, HLLC, TVD-RK3, slip top and `z`), at
`ny = 512` instead of that benchmark's ladder values, because the diffusive term
has to be the **binding** one for a bisection of it to mean anything: the
diffusive/inviscid `lambda` ratio is 5.690 at `ny = 512` and 0.676 at `ny = 64`.
Both ratios are printed, so the choice is checkable. `bench_stokes_first` itself
is not edited and none of its committed numbers move — it passes its own `dt` as
`fixed_dt`, computed by its own `dt_cfl`, which still replicates the
pre-2026-12-05 formula deliberately.

**The probe.** 3000 steps per probe (a mode amplifying by 1.005 grows 10^6 over
that), blow-up declared at `|u| > 100 U_wall` or any non-finite state, 12
geometric bisections of `cfl` on `[1/64, 4]` resolving it to 1.4e-3 relative.
14 probes per arm, 4 arms, 153 s on macos-arm64-a (aarch64-apple-darwin, release) and
159 s on macos-arm64-b — and **every bisected digit is identical on the two hosts**
(`runs/2026-12-05-macos-arm64-a-gate-and-bisection.log` and
`runs/2026-12-05-macos-arm64-b-gate-and-bisection-rerun.log`; only `wall_secs` and the
host name differ in `results.json`). Same architecture and same toolchain, so
that is a reproducibility statement about the machine and the run, not about
cross-platform floating point, which is untested here.

| arm | `lambda_inv` | `lambda_diff` | max stable `cfl` | first unstable `cfl` | → max stable `dt` |
|---|---|---|---|---|---|
| `Pr = 0.72`, legacy `nu` | 1.7917e5 | 5.2431e5 | **0.82288** | 0.82399 | 1.169732e-6 s |
| `Pr = 0.72`, corrected | 1.7917e5 | 1.0195e6 | **1.40087** | 1.40277 | 1.168705e-6 s |
| `Pr = 0.05`, legacy `nu` | 1.7917e5 | 5.2431e5 | **0.06018** | 0.06026 | 8.553985e-8 s |
| `Pr = 0.05`, corrected | 1.7917e5 | 1.4681e7 | **1.27077** | 1.27249 | 8.551736e-8 s |

Three things to read out of that table.

1. **The two arms at the same `Pr` bisect to the same physical `dt`** — 0.09 %
   apart at `Pr = 0.72` and 0.03 % at `Pr = 0.05`, against a bisection that
   resolves `cfl` to 0.14 %. That is the internal consistency check the
   experiment needs: both arms march the *same* operator with the same `mu` and
   the same `Pr`, so the largest `dt` they survive is a property of the
   discretisation and must not depend on which formula was used to label it.
   `sweep.py` asserts that agreement at 5 % and refuses to plot otherwise. All
   of the difference in the reported `cfl` is the formula.
2. **At `Pr = 0.72` the default `cfl = 0.4` was safe, which is exactly why no
   gate saw this.** The legacy estimate put the default at `dt = 5.686e-7 s`
   against a measured limit of `1.170e-6 s` — **0.486x** the limit, i.e. 2.06x
   of margin. The correction moves the default to 3.337e-7 s, 3.50x of margin.
3. **At `Pr = 0.05` the default `cfl = 0.4` was unstable.** The legacy estimate
   is `Pr`-blind, so it still put the default at `dt = 5.686e-7 s` — against a
   measured limit of **8.554e-8 s**. That is **6.647x over the limit**. With the
   corrected formula the same configured `cfl = 0.4` gives 2.692e-8 s, 0.31x of
   the limit. This is the whole claim of the goal, measured: the error was in
   the unsafe direction, and the default `cfl` was the only thing hiding it.

The corrected formula leaves the measured maximum at `cfl = 1.40` (`Pr = 0.72`)
and `1.27` (`Pr = 0.05`) rather than at exactly 1. That is expected and is
**not** evidence the bound is wrong: TVD-RK3 has a longer real-axis stability
interval than forward Euler, which the Euler-based bound does not claim, and
`lambda_inv + lambda_diff` is a conservative sum of two separately-derived
rates. The bound is sufficient, not sharp, and the benchmark measures the gap
instead of asserting it away.

## 5. Effect on existing gates — reported, nothing re-baselined

Every case with `SolverConfig::viscous = true` and no `fixed_dt` now takes a
smaller step at the same configured `cfl`, so its step count rises and anything
measured at a fixed step budget moves. Nothing below was re-banded, and no
`measured` line in `validation/manifest.toml` belonging to another benchmark was
edited by this change — the moves are recorded here as findings.

| gate | committed | re-run here | band | moved? |
|---|---|---|---|---|
| `poiseuille_channel` (smoke, `cargo test`) | rel. L2 7.610e-4 | **7.611e-4** | < 0.005 | +0.01 %, still PASS by 6.6x. The case marches to a fixed `T_FINAL`, so the correction buys it more (smaller) steps and a marginally better-converged profile. The wrong-`mu` negative control is unchanged at 3.661e-1. |
| `cylinder_drag_re20` (full) | Cd **5.6564** (1.38 %), ptp 0.16 %, Cl 0.0129, residual 1.77 orders | Cd **5.6564** (1.38 %), ptp **0.28 %**, Cl **0.0127**, residual **1.74** orders | 5 % / 2 % | PASS, same reference, nothing re-banded. The case runs a **fixed 44000 RK substeps**, so a smaller `dt` covers less physical time — and the plateau statistic moved most: ptp 0.16 % → 0.28 %, still 7x inside its 2 % gate. The averaged Cd reproduces to all four committed digits, which is the useful statement: the drag plateau is a property of the converged solution, not of the step size. |
| `bench_stokes_first` | — | not re-run, and cannot move | — | passes its own `fixed_dt` from its own `dt_cfl`, which still replicates the pre-change formula deliberately; untouched |
| `bench_mms_viscous_operator` | — | not re-run, and cannot move | — | pure operator arithmetic, no time integration |
| `local_time_stepping_equivalence` | — | covered by `cargo test -p cfd_steady` | — | `lambda_cell` now calls `diffusive_lambda` itself, so `dt_global == min_cells dt_c` stays exact by construction rather than by two copies of a term list agreeing |
| `sphere_drag_re20`, `dkt_sedimentation` | — | **not re-run** (≈50 min of Mac wall clock each) | — | both are viscous, both are CFL-stepped, so both will move the same way the cylinder did. Recorded as WITHHELD here and as FOLLOWUP 1 below rather than guessed at. |

**Remark, 2026-12-31.** The "committed" 7.610e-4 of `poiseuille_channel` was already
out of date when this table was made: `eabf27de`, which put the shear work and the
Fourier flux in one viscous energy flux, had raised it to 7.613e-4. This
change (`995ab9be`) lowered it from there to 7.611e-4, so its own effect is
-0.03 %, not +0.01 %. Measured again at the old commits.

Whole-suite evidence, all on this branch:

- `cargo test --release --workspace`: **rc 0**, 29 s, macos-arm64-b (aarch64-apple-darwin).
- `validation/run.sh smoke` (the every-push set): **ALL VALIDATIONS PASSED**,
  151 s, macos-arm64-b — and it runs `bench_cfl_diffusive_gate`, which is how the new
  gate is known to be in that set rather than merely declared to be.
- `tools/registry.py check` and `ci/assert-no-duplicate-rows.py`: rc 0,
  linux-x86_64.
- Clippy at CI's pinned 1.96.1 with CI's exact allow list: rc 0 over
  `cfd_solver`, `cfd_eos`, `cfd_steady` (`--all-targets`) and over both binaries
  of this benchmark. The **whole-workspace** clippy command CI runs is red on
  this branch for two reasons that are not this change and are byte-identical to
  `origin/main` here — `crates/cfd_boundary/src/lib.rs:685` imports `FvMesh`
  unused in a test, and `examples/bench_oblique_shock/main.rs:1173,1192` cast
  `f64` to `f64`. Both are reported as findings and neither is touched here.

**Re-verified after rebasing onto `main` @ 16c9302** (the AUSM arm-D / AMR-
interface base; the earlier evidence above was taken on 961035e). Nothing in
`crates/` differs between the two bases, so the solver change itself did not
move — what had to be re-proved is that the numbers still reproduce and that the
shared-registry merge is consistent. Full log:
`runs/2026-12-05-rebase-onto-16c9302-reverification.log`.

- `cargo test --release --workspace`: **rc 0, 284 passed, 0 failed**, 28 s,
  macos-arm64-a.
- `validation/run.sh smoke`: **ALL VALIDATIONS PASSED**, 120 s, macos-arm64-b; all four
  gates PASS with every band figure unchanged to the digits in §3.
- The bisection re-run on the new base (macos-arm64-b, 144 s): diffed field-by-field
  against the committed `results.json`, **50 leaf fields, 46 bit-identical, and
  the only 4 that differ are `wall_secs`**. That makes three runs of these four
  arms (macos-arm64-a 153 s, macos-arm64-b 159 s, macos-arm64-b 144 s) agreeing on every bisected
  digit.
- `sweep.py`: rc 0 PASS, and it regenerates **both committed plots
  byte-identically**.
- The `examples/VALIDATION.md` rebase conflict — `main` had rewritten the
  `bench_amr_interface_order` row — was resolved by keeping `main`'s row verbatim
  and appending this benchmark's after it. That is not a judgement call:
  `examples/VALIDATION.md` is *generated* from `examples/<case>/bench.toml`, and
  `tools/registry.py index` regenerates the resolved file **byte-identically**,
  which is the proof the hand-merge matched the generator. `registry.py check`
  and `ci/assert-no-duplicate-rows.py`: rc 0.

## 6. Honest weakness

- **The gate is algebra and wiring, not stability.** G1–G4 prove the three CFL
  call sites evaluate one formula and that the formula has the derived `Pr`
  dependence. They do not prove the resulting `dt` is stable; only Section 4
  measures that, and only for one case.
- **One case, one discretisation, one mesh family.** The bisection is a 1-D
  wall-driven diffusion problem on a uniform structured mesh, at low Mach, with
  HLLC and TVD-RK3. It says nothing about a shock-dominated case, about a
  stretched or cut cell, or about another integrator. The `cfl = 1.40` headroom
  it measures must not be read as a licence to raise the default `cfl`.
- **There is no sharp joint bound.** `lambda_inv + lambda_diff` is the standard
  conservative combination of two separately-derived rates, not a von Neumann
  analysis of the coupled advection–diffusion discretisation. The measured
  1.27–1.40 is the size of that conservatism on this case.
- **The generic-path branch is dead today.** `cfl_generic_system` now carries the
  diffusive limit, and G3 proves it computes the same number as the structured
  path — but there is no generic (forest) *viscous operator* yet, so no
  production forest app sets `config.viscous`. The branch is written and gated
  now so that the diffusive limit cannot be the thing that is missing when one
  lands. This closes FOLLOWUP 3 of `bench_cfl_consistency/README.md`.
- **`Pr` is constant and laminar.** `Prandtl` is one scalar resource; there is no
  turbulent `Pr_t`, no mixture rule and no `Pr(T)`. For a real-gas or reacting
  re-entry case the conduction diffusivity needs rederiving, not just this
  resource setting.
- **The probe `mu = 20 Pa s` is a numerical device**, chosen so the diffusive
  term binds on a small mesh. The gate is a statement about the formula, not
  about any gas.
- **Bisection resolution is 0.14 % in `cfl`, measured once, on one host.** The
  arms were not repeated, and no cross-architecture reproduction of the
  bisection was run (the gate half is host-independent arithmetic; the bisection
  half is a stability threshold and could in principle shift in the last
  digits).

## 7. Reproducing

The gate needs nothing — default features, serial, no p4est, no MPI, 2 ms. It is
in the `smoke` set, so `validation/run.sh` with no argument runs it.

```sh
cargo run --release -p dev_field_efvm \
  --example bench_cfl_diffusive_gate -- examples/bench_cfl_diffusive_limit/results_gate.json
```

The full benchmark adds the bisection (~153 s on an M6):

```sh
cargo run --release -p dev_field_efvm --example bench_cfl_diffusive_limit -- \
  --out examples/bench_cfl_diffusive_limit/results.json --max-secs 1500
```

Exit status for both: **0** PASS/complete, **1** FAIL (ran, outside a band),
**3** INCOMPLETE (a wall-clock cap was hit; never reported as PASS).

Plots and the independent re-check, from the committed JSON alone, with no
solver and no Mac:

```sh
$BENCH_PYTHON -I examples/bench_cfl_diffusive_limit/sweep.py
```

## 8. FOLLOWUPs

None of these is in scope here; each is a separate goal.

1. **Re-run the rest of the viscous gate set and record the moves.**
   `poiseuille_channel` now measures 7.611e-4 where its manifest line said
   7.610e-4 (corrected 2026-12-31, with the run committed), and `cylinder_drag_re20`'s ptp is 0.28 % where its line says
   0.16 %; `sphere_drag_re20` and `dkt_sedimentation` are viscous, CFL-stepped
   and were **not** re-run here (≈50 min of Mac wall clock each). Editing
   another benchmark's recorded number is deliberately out of scope for this
   change — it would read as re-baselining the thing under test — so the whole
   set is one goal: re-run, record each move beside its cause, touch no band.
2. **Three benchmarks still carry a private copy of the pre-change formula.**
   `bench_stokes_first/main.rs:127`, `bench_viscous_analytic/couette.rs:244`
   and `bench_viscous_periodic_shear/main.rs:281` each compute their own
   `fixed_dt` from `2 nu sum_i 1/h_i^2`, and the last says in a comment that it
   is "the same estimate `cfl_system` uses", which stopped being true on
   2026-12-05. All three run at `CFL = 0.3`, so at the measured headroom
   (maximum stable configured `cfl` 1.17-1.40 on a comparable case) they are
   stable — they are running at an effective `cfl` of up to 0.58 against the
   corrected estimate, not past it. Each file belongs to another benchmark and
   none is edited here. Pointing them at `cfd_solver::diffusive_lambda` is the
   goal, and it will move their step counts.
3. **The viscous CFL is still untested on a forest cell.** G3 proves
   `cfl_generic_system` reduces to `cfl_system` on a box. A hanging-node seam,
   and a cut cell where `h_i = V/S_i` stops being an identity, are untested.
4. **No bisection on a shock-dominated case.** This closes FOLLOWUP 1 of
   `bench_cfl_consistency` only for a smooth viscous case; the strong-shock
   maximum stable CFL is still unmeasured.
5. **The joint advection–diffusion bound is conservative by 27–40 % here and is
   not characterised.** A von Neumann analysis of the coupled operator, or a
   measured surface over `(lambda_diff/lambda_inv, Pr)`, would say how much of
   the default `cfl`'s margin is real.

The implementation and this harness were produced with AI assistance; the
primary-source citations (checked against the PDFs by page and equation number),
the independent sweep-side recomputation, the before/after bisection and review
are the available checks, not a claim of broad solver verification.
