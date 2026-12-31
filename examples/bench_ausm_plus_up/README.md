# `bench_ausm_plus_up` — AUSM⁺-up (Liou 2006) as a flux plugin, gated against HLLC

> **What is new here is a flux, not a benchmark.** The scheme lives in
> `crates/cfd_riemann/src/ausm.rs`; this directory is the evidence that it works.
> Three of the four gates below are **existing** gates re-run with the new flux —
> their pass bands are byte-identical to the ones HLLC was held to, because a
> band derived from an exact solution and a grid is not a property of the scheme
> being tested. The fourth (the low-Mach vortex) is new, and its bands were
> fixed in `sweep.py` and in the driver's header **before the first production
> run**.
>
> A FAIL recorded here is a result, not a failure of the work.

**Changed 2026-12-27:** the cylinder cases (arms B and C) were run again with a free-slip wall.
They used a no-slip wall before, which has no meaning in inviscid flow. AUSM⁺-up still passes
all four points. [§5](#old-and-new-cylinder-results) lists old and new. The old x86_64 runs are
in `out/json_no_slip/`; the aarch64 runs (`out/json_arm64/`, `out/results_arm64.md`) still have
the no-slip wall, and `xarch.py` compares the two no-slip sets.

Evidence tier: **analytical** for the Sod/Toro and low-Mach-vortex arms (exact
solutions of the Euler equations, computed independently of the code under
test), **analytical + qualitative-structure** for the carbuncle arm (inherited
from [`bench_carbuncle`](../bench_carbuncle/README.md)), and **empirical
correlation, reported not gated** for the Billig standoff.

---

## 1. Why this flux, and why now

The repo shipped two fluxes: Rusanov and HLLC. The merged carbuncle gate
([`bench_carbuncle`](../bench_carbuncle/README.md), run 2026-12-05) recorded
HLLC **failing** Quirk's odd–even duct by nearly two orders of magnitude
(`Dmax = 4.86e-1` against a band of `1e-2`) and growing a carbuncle on the
hypersonic cylinder at 40 cells/D at both `M∞ = 10` and `20`. Rusanov passes
those, and is far too dissipative to use for anything quantitative. So the repo
has no flux that is both accurate and shock-stable, and every downstream rung —
plume–surface interaction, entry — sits on one.

Two findings in the Chief of Staff's review of the 2026-12-05 paper drop
(`cfd_literature/REVIEW_2026-12-05.md`) point at the AUSM family specifically.
Both were checked against the primary text in `nas_txt/`:

- **Hypersonic wall heating.** Kitamura, Shima, Nakamura & Roe, *Evaluation of
  Euler Fluxes for Hypersonic Heating Computations*, AIAA J **48**(4):763–776
  (2010), `doi:10.2514/1.41605`, on their viscous Mach-8.1 cylinder
  (`r = 20 mm`, 160×160 cells, `γ = 1.4`, `Pr = 0.72`), state verbatim:

  > AUSM, which gave the most accurate surface heating (Fig. 9d), showed the
  > steepest temperature gradient, followed by Roe (e-fix), Hänel [13], and
  > finally, HLLE, which gave the lowest surface heating (Fig. 9c).

  Their §"Group 4 (total enthalpy-preserving fluxes)" lists `AUSM-up` (their
  ref. [29], i.e. Liou 2006) as a "variant of AUSM that is extended for use in
  low-speed flows", in the same group as the AUSM they measured as best. Note
  carefully: the paper measures **AUSM⁺**, and places AUSM⁺-up in the same
  property group — it does **not** measure AUSM⁺-up's heating. That is why the
  motivation is cited as a group property and not as a number about this
  scheme.

- **Low-Mach scaling under a landing plume.** The subsonic stagnation region
  beneath an impinging plume is exactly where a Godunov flux's acoustic-scaled
  dissipation swamps the physics; AUSM⁺-up's `f_a` rescaling is the published
  cure. That is what arm (A) measures.

## 2. What is in this directory

| file | what it is |
|---|---|
| `low_mach_vortex.rs` | the new driver: a **stationary** low-Mach isentropic vortex (the goal's stated fallback — this repo has no Gresho bench) |
| `standoff_subcell.rs` | arm (C)'s re-measurement: `cfd_diag`'s sub-cell front locator on the **already-committed** cylinder profiles, with the locator's own error bar. Re-runs no physics |
| `sweep.py` | `--plan / --build / --run / --standoff / --plot`, one process + one JSON per case, split across both Macs. `--tag <t>` redirects a whole invocation to `out/json_<t>`, `out/log_<t>`, `plots/<t>` and `out/results_<t>.md`, which is how the aarch64 re-measurement lands *beside* the x86_64 evidence instead of deleting it |
| `xarch.py` | regenerates `XARCH-x86-vs-aarch64.md`: every verdict and every scalar result on x86_64 against `out/json_arm64`. The x86_64 cylinders come from `out/json_no_slip`, which has the same no-slip wall as the aarch64 runs. Decides nothing itself — the verdicts it prints come from `sweep.py`'s own table builders and from each case's JSON |
| `XARCH-x86-vs-aarch64.md` | the generated cross-architecture comparison, with a no-slip cylinder wall on both sides. **112 verdicts, 0 differ** |
| `out/json/*.json` | one record per case, written by the case itself. **x86_64-linux, the primary evidence this README's §5 block is generated from** |
| `out/json_no_slip/*.json` | the eight x86_64 cylinder cases with the old no-slip wall, and arm (C)'s records derived from them. Each has `"wall_velocity": "no-slip"` |
| `out/json_arm64/*.json` | the same 67 cases measured on `aarch64-apple-darwin`, the cylinders with a no-slip wall, plus arm (C)'s eight sub-cell records derived from them |
| `out/results_arm64.md` | the §5 block as it comes out of the aarch64 run — generated, never hand-edited, and never substituted for the x86_64 block |
| `out/log/*`, `out/log_arm64/*` | per-case stdout and the `mac-run` driver logs |
| `plots/*.png` | regenerated by `sweep.py --plot` from `out/json` alone; `plots/arm64/` is the same two figures from the aarch64 run |
| `bench.toml` | the registry fragment `tools/registry.py` reads to generate this bench's row in [`../VALIDATION.md`](../VALIDATION.md). It declares, per number, which committed JSON the row is read out of, so the index cannot drift from the evidence |

The flux itself, its unit tests, and the full provenance of every constant are in
[`crates/cfd_riemann/src/ausm.rs`](../../crates/cfd_riemann/src/ausm.rs). The
Sod/Toro arm is in
[`crates/cfd_solver/tests/sod_exact_convergence.rs`](../../crates/cfd_solver/tests/sod_exact_convergence.rs)
(two new tests alongside the existing HLLC gate, same file, same band).

## 3. The four arms

### 3.1 Unit tests — the three properties the goal names

`cargo test -p cfd_riemann` (17 tests, 9 of them new):

| test | property | why it is sharp |
|---|---|---|
| `consistency_uniform_state_is_physical_flux` | `F(U,U) = F(U)` | `M_p` and `p_u` vanish with the jump, `M⁺+M⁻ = M` ([M1]) and `P⁺+P⁻ = 1` ([P1]), so the collapse onto the physical flux is to **round-off**, not to the dissipation scale. Checked at `M ∈ {0, 1e-3, 0.2, 0.99, 1, 1.01, 5, 20}`, all three directions, nonzero tangential velocity, both `m_co` settings, through both the `dyn` and the cached entry points. |
| `supersonic_upwinding_is_exact` | exact one-sided upwinding | With both states supersonic, `M̄² ≥ 1` kills `M_p` and `P⁺(M_L)P⁻(M_R) = 0` kills `p_u`, so the flux must be *exactly* the upwind state's physical flux. The two states differ by 5× in density and 5× in pressure, so any leak from the downwind side is immediately visible. Checked right-running, left-running, and in all three directions. |
| `mirror_symmetry` | `F(mirror U_R, mirror U_L)` is the reflected flux | The discrete consequence of [M4]/[P4], and the property whose violation Quirk §2.4 identifies as the carbuncle's seed. Checked on four state pairs (subsonic contact, Sod jump, hypersonic, deep low-Mach) × three directions × two `m_co`. |
| `split_mach_properties`, `split_pressure_properties` | [M1]–[M6], [P1]–[P6] from Liou's TM-106524 Propositions 2.1/2.2 | Swept over `M ∈ [−3, 3]` and `f_a ∈ [0, 1]`, including monotonicity. These are the hypotheses the paper's monotonicity and positivity proofs rest on. |
| `ausm_alpha_reduces_to_ausm_plus` | `α(f_a=1) = 3/16` | The numerical cross-check between the primary (Liou 2006 Eq. (76)) and Liou's own earlier TM-106524, which the split polynomials come from — see §6. |
| `cutoff_mach_zero_is_rejected` | `m_co ∈ (0,1]` | `M_p` carries `1/f_a`; `m_co = 0` is a division by zero on a quiescent interface, so it is rejected rather than silently floored. |

### 3.2 Arm: Sod/Toro exact-Riemann gate (the existing gate, unchanged band)

`cargo test --release -p cfd_solver --test sod_exact_convergence`.

`sod_exact_convergence.rs` was parameterised over the flux; the HLLC test is
untouched and two tests were added. The band is the incumbent's:

```text
PASS iff  L1 density error < 0.25/√N  at N = 100, 200, 400
     and  finest-pair L1 order >= 0.5
     and  the γ = 1.67 negative control FAILS the same band at every N
          and does not converge away under refinement
```

Both schemes' errors are printed side by side on the same three grids, so the
"report each against HLLC" comparison is in the test output, not just here.
Measured (release, linux-x86_64, `x86_64-linux`, 2026-12-05 — this table is
the test's own stderr, transcribed):

| N | HLLC L1 | AUSM⁺-up L1 | AUSM/HLLC | band `0.25/√N` | AUSM⁺-up verdict |
|---|---|---|---|---|---|
| 100 | `1.729423e-2` | `2.467885e-2` | 1.4270 | `2.500000e-2` | **PASS** |
| 200 | `1.094240e-2` | `1.587972e-2` | 1.4512 | `1.767767e-2` | **PASS** |
| 400 | `6.782194e-3` | `1.005054e-2` | 1.4819 | `1.250000e-2` | **PASS** |

AUSM⁺-up L1 orders `0.636 / 0.660` (floor 0.5). Negative control (γ = 1.67):
wrong-γ L1 `2.647831e-2` at N = 400 against the `1.250000e-2` band, and it does
not shrink under refinement — **the control correctly FAILs**, so the gate is
testing the analytic profile and not the mesh. `cargo test --release
-p cfd_riemann` passes all 17 unit tests. The margin at N = 100 is 1.3 %
(`2.468e-2` against `2.500e-2`): AUSM⁺-up clears the incumbent's band, but
barely, on the coarsest grid. That is reported, not tuned away — the band was
not touched.

**These numbers MOVED between the first pass and this one, and the band did
not.** The earlier table read `1.733831e-2 / 1.070826e-2 / 6.782218e-3` for
HLLC and `2.471329e-2 / 1.574049e-2 / 1.005175e-2` for AUSM⁺-up, with orders
`0.651 / 0.647`. The cause is on `main`, not here: the TimeTarget harvest
landed while this branch was parked, so the gate now stops at `t_final` to
round-off instead of overshooting it by up to one CFL `dt` — and `dt` shrinks
with `N`, so every rung of the ladder used to be scored at a *different*
physical time. The three HLLC grids moved by −0.25 %, +2.19 % and −3.5e-6
relative, in different directions, which is the signature of a per-grid time
offset and not of a change in the discretization; `validation/manifest.toml`
records the same move for the HLLC-only arm, independently of this benchmark.
Both fluxes moved together, the AUSM/HLLC ratio moved from 1.425–1.482 to
1.427–1.482, and every verdict in the table is unchanged. The AUSM⁺-up L1
order fell from `0.651 / 0.647` to `0.636 / 0.660` — still over the 0.5 floor
at both pairs.

### 3.3 Arm: the merged carbuncle gate (the existing gate, unchanged bands)

`bench_carbuncle`'s own two drivers now accept `--flux ausm`, so AUSM⁺-up is
graded by the same two diagnostics that recorded HLLC's failure — Quirk's
transverse pressure deviation `Dmax` in the duct (band `1e-2`) and the
Quirk-§2.4 nose protrusion `P` plus stagnation-line non-monotonicity `N` on the
cylinder (bands `1.0` cell and `0.02`) — with the Kitamura 2/1/0 grade mapped
the same way. Nothing in `bench_carbuncle`'s bands, diagnostics or committed
evidence was changed; this bench runs those binaries and writes its JSON here.

HLLC is re-run in the **same build on the same hosts** rather than compared
against `bench_carbuncle`'s committed numbers, so "on the same grids" is
literal.

### 3.4 Arm: stationary low-Mach vortex (new; bands fixed before running)

Full derivation in the driver's module header. In brief: zero the mean flow of
the Shu isentropic vortex and it becomes an exact **steady** solution, so every
deviation at `t_final` is numerical. A Godunov flux dissipates momentum with a
coefficient `≈ ½ a Δx` instead of `≈ ½|u|Δx`, which over a fixed fraction of a
**turnover** gives a normalised velocity error

```text
e_v = L1|v − v_exact| / v_max  ∝  (a/v_max)(Δx/L)  ∝  1/M
```

so an acoustically-scaled flux's `e_v` must grow by `≈ 10×` across the decade
`M = 0.1 → 0.01` at fixed grid, and a low-Mach-consistent one must keep it
roughly flat. Each run is held at `0.1` of a turnover — a *convective* time, not
an acoustic one, because at fixed acoustic time the `1/M` factor cancels out of
the normalised error and the test says nothing.

Matrix: flux ∈ {rusanov, hllc, **ausm**} × `M_max` ∈ {0.1, 0.03, 0.01} × grid ∈
{40², 80², 160²} = 27 cases. Domain `10 × 10`, core radius 1, `γ = 1.4`,
nondimensional `ρ∞ = p∞ = T∞ = 1`, SSP-RK3, `CFL = 0.3`, zero-gradient lateral
faces. AUSM⁺-up runs with `m_co = M_max` (Liou's "cut-off = the case's reference
Mach number"); HLLC here carries this repo's Thornber low-Mach correction and
Rusanov is the known-bad reference, so all three are informative.

### 3.5 Arm: Billig standoff, sub-cell (reported, never gated)

The cylinder driver evaluates the Billig (1967) correlation
`Δ/R = 0.386 exp(4.67/M²)` for every case, and arm (B)'s eight cylinder JSONs
carry it for both fluxes on both grids at both Mach numbers.

**This arm was re-measured on 2026-12-05 and its reading changed.** The first
version of it reported the driver's own `standoff` field. That field is
`cfd_diag::FrontRule::HalfJumpCrossing` in all but name — *the first cell from
the inflow whose pressure exceeds `p∞ + ½(p₂ − p∞)`*, reported at the **cell
centre**. That rule is right for the carbuncle diagnostics it was written for
(monotone, never invents a position, and its band is in cells so the
quantisation cancels) and wrong for a standoff, in two scheme-dependent ways at
once:

* it is quantised to `Δx`, which is 10 % of the standoff itself at 20 cells/D;
* it fires on the first cell that has felt the shock *at all*, so it is biased
  upstream by roughly half the captured front's width — and therefore reports a
  **larger** standoff for a scheme that smears the front over more cells.

Those two biases cannot be separated from a displaced shock, so the old arm
could not support the comparison it was being used for.
[`standoff_subcell.rs`](standoff_subcell.rs) separates them, and re-runs **no
physics**: the stagnation-line profile a front locator needs (`stagline` = `x`,
`p/p∞`, `ρ/ρ∞`) is already in every committed cylinder JSON. On that profile it

1. reproduces the driver's rule, and **asserts** that it recovers the committed
   `standoff` bit for bit — all eight cases do, so the two locators below are
   being compared on one dataset rather than on two runs;
2. locates the front with `cfd_diag::FrontRule::GradientMax` on **density**,
   with parabolic sub-cell refinement, inside
   `SearchWindow::billig_blunt_body` and above the floor `g_min = 0.1 ρ∞/Δx` —
   `bench_billig_standoff`'s declared recipe, reused verbatim rather than
   re-chosen here;
3. measures the captured front's **width** as the width of the linear ramp with
   the measured peak gradient and the exact Rankine–Hugoniot density jump,
   `w = (ρ₂/ρ∞ − 1)/(g_peak Δx)` cells;
4. puts an **error bar on itself** at that width, with
   `cfd_diag::measure_subcell_noise` on a ramp probe of width `w` translated
   across one cell in 16 phases. This is not decoration: it is what shows that
   the two HLLC cases at 40 cells/D — whose carbuncle widens the captured front
   to 4.2 and 4.5 cells — carry a locator uncertainty of `±0.56` and `±0.69`
   cell against `±0.085` on the AUSM⁺-up rows, because past about four cells a ramp
   has no single gradient peak left to refine.

It stays **reported, not gated**, for reasons that are now sharper than
"resolution": every case of **both** fluxes is 20–40 % above the correlation
(§5, reading 4), so what this arm is dominated by is not the flux. The ±5 % band
in the table is `bench_billig_standoff`'s own, borrowed for scale — that bench
is not on `main`, and the two grids here are arm (B)'s carbuncle grids, not a
convergence ladder.

### 3.6 Arm (D): CFL stability map (diagnostic, added after arm (A) ran)

Arm (A) at `CFL = 0.3` recorded AUSM⁺-up diverging at `M ≤ 0.03`. Arm (D) exists
to say *why*, and its band was derived and written into `sweep.py` when the arm
was added, not fitted to the table: `M_p` carries `K_p/f_a`, so the mass flux's
pressure-diffusion coefficient grows like `1/f_a` while the CFL condition stays
acoustic. Treating that term as a density diffusion with coefficient
`D ≈ (K_p/f_a)·a·Δx/γ` and requiring `Δt < Δx²/(2D)` against `Δt = CFL·Δx/a`
gives

```text
CFL_max  ≈  γ f_a / (2 K_p)  =  2.8 f_a
```

— `0.53` at `M = 0.1`, `0.165` at `0.03`, `0.056` at `0.01`. Arm (D) tests that
on a 40² grid at `CFL ∈ {0.3, 0.1, 0.05, 0.02}` for AUSM⁺-up and HLLC, plus
80² and 160² rows at `CFL = 0.05` so the L2 refinement property is *measurable*
at the Mach numbers where arm (A) had already diverged.

The 160² rung was deferred in the first pass, measured at two of three Mach
numbers in the second, and **is now complete at all three.** The first pass
stopped the ladder at 40 → 80 on an estimate of "~8600 s" taken from the step
count alone. Measured against the arm's own committed 80² rows (173 s at
`M = 0.01`), the `N²·steps` scaling puts a 160² case near 1400 s, so a 2400 s
cap was set. **That cap held at `M = 0.1` and `M = 0.03` and did not hold at
`M = 0.01`**: the measured cost came in **1.6–2.3× over the scaling** at every
Mach number (AUSM⁺-up/HLLC 480/515 s against 298/272 predicted at `M = 0.1`,
1224/1383 s against 586/611 at `M = 0.03`, and ≈2940/3320 s extrapolated from
the step counts reached against 1383/1706 at `M = 0.01`), because
these cases ran eight-way concurrent on a box already carrying other fleet
agents, whereas the 80² rows were measured under a lighter load.

**The third sitting re-ran exactly those two cases at `CAP_CFL160_LOWMACH =
4800 s` and two-way concurrency, and both reached their output time** — 3105 s
for AUSM⁺-up and 3576 s for HLLC on linux-x86_64, i.e. the extrapolation that
sized the budget was right to within 8 %. The cap change is a **budget**, the
same kind as `CAP_VORTEX_N160` before it: no pass band in this benchmark moved
and arm (D) is reported-only in the first place. Both numbers are recorded,
because the difference between them is the point:

| case | at the 2400 s cap | completed, 4800 s cap |
|---|---|---|
| `cfl160_ausm_m0.01_c0.05` | `5.0590e-03` at `t/t_target = 0.82` — INCOMPLETE | `6.1334e-03` at `t/t_target = 1.00`, 3105 s |
| `cfl160_hllc_m0.01_c0.05` | `1.4682e-03` at `t/t_target = 0.72` — INCOMPLETE | `2.0034e-03` at `t/t_target = 1.00`, 3576 s |

Note the **direction**: both INCOMPLETE values are *smaller* than the completed
ones, by 18 % and 27 %, because a run cut short has had less time to accumulate
error. Had they been entered in the ladder they would have read as accuracy and
lifted both fitted orders — which is exactly the failure `sweep.py`'s `usable()`
rule exists to prevent, now **confirmed against the completed rung** rather
than argued from first principles. INCOMPLETE is not a number, and this is the
measurement that shows why.

The two 160² arm-(A) vortex cases that came back INCOMPLETE at a 900 s cap
(`vtx_hllc_m0.01_n160`, `vtx_rusanov_m0.01_n160`) were re-run at the same 2400 s
cap, and **both reached their output time** (758 s and 547 s), so arm (A)'s
160² row is now complete for all three fluxes. **Every cap here is a harness
budget, not a band**: no pass band in this benchmark moved, and arm (A)'s L2
verdict is still read off arm (A)'s own `CFL = 0.3` runs.

**Arm (D) does not replace arm (A)'s verdict**: arm (A) is still reported from its own `CFL = 0.3` runs and it
still FAILs. See weakness 6 — this bound is a scaling argument, not a von
Neumann analysis, and nothing in the repo enforces it.

## 4. Pass bands

**Fixed before the first production run. Never widened.**

| gate | band | source of the band |
|---|---|---|
| unit: consistency | round-off, `1e-12` relative | measured worst case `1.1e-13`; the band is ~10× that, and the property is exact in exact arithmetic |
| unit: supersonic upwinding | `1e-12` relative | same |
| unit: mirror symmetry | `1e-12` relative | same |
| Sod/Toro | `L1 < 0.25/√N`, order ≥ 0.5, control must fail | **verbatim** from the HLLC gate in the same file |
| carbuncle duct | `Dmax ≤ 1e-2` | **verbatim** from `bench_carbuncle` §3 |
| carbuncle cylinder | `N ≤ 0.02`, `P ≤ 1.0` cell, grade 2 | **verbatim** from `bench_carbuncle` §3 |
| **L1** low-Mach asymptotic consistency | `e_v(M=0.01)/e_v(M=0.1) ≤ 2.0`, every grid | the `1/M` argument predicts `≈10` for an acoustically-scaled flux; `2.0` sits a factor 5 below that and a factor 2 above the ideal `1.0` |
| **L2** low-Mach convergence | `e_v` falls monotonically over 40 → 80 → 160, every Mach | consistency: a convergent scheme's error must decrease under refinement |
| **L3** robustness | `ρ > 0` and `p > 0` throughout | positivity is not negotiable |

The Billig standoff arm has **no band of its own** and is not in the table
above, because it is not gated. The ±5 % on `Δ/R` that §5's arm (C) table checks
against is `bench_billig_standoff`'s, borrowed only so the numbers have a scale
to be read against; that bench justifies it by bracketing the only two figures
Billig attaches to the word "close" (0.9–1.5 % consistency with theory, a 9.1 %
excursion he calls "relatively unimportant"). Every case of both fluxes is
outside it. See §3.5 for why that is a statement about the immersed-boundary
cylinder rather than about either flux.

L1–L3 are gated for AUSM⁺-up. HLLC and Rusanov run the identical matrix and are
**reported** — the purpose of printing all three is to place the new flux
between them, not to declare a winner against a scheme that already carries its
own low-Mach correction.

Verdict vocabulary is `bench_carbuncle`'s, for the same reasons: **PASS**
(inside the band *and* the budget completed), **FAIL** (outside the band),
**INCOMPLETE** (inside the band but cut short by the wall clock — *not* a pass),
**NO_RESULT** (no JSON; a harness fault, recorded rather than hidden).

## 5. Results

**Where these numbers were produced, and why not on the Macs** — read with the
third sitting below, which re-measured the whole matrix on the Macs and found
every verdict unchanged. `mac-run` was
tried first, as the mac-fleet rule requires: a `--build` was launched on both
minis and sat at `all slots busy on macos-arm64-{a,b} (max 4 each); waiting...` for
~15 minutes while other fleet agents held all 8 slots. Rather than burn the
budget waiting, the whole matrix was run on **linux-x86_64**
(`x86_64-linux`, release, through the `qsub` build queue) — the documented
fallback. Every JSON records its host; the vortex driver's records say
`unknown` because it read `MAC_RUN_HOST`, which a local run does not set (now
fixed to fall back to the hostname, so a re-run records `linux-x86_64`).
**No number here is a timing or a throughput**, so the host affects only
last-bit floating point; nothing below sits near a tolerance edge. That is now
measured rather than argued for the two arms it was cheap to measure it on: the
unit tests and the Sod/Toro arm were re-run on macos-arm64-b (Apple M6,
`aarch64-apple-darwin`) and reproduce the x86_64-linux numbers in every printed
digit — see weakness 9. The Quirk
duct wall times (199 s vs 184 s) are *not* comparable to `bench_carbuncle`'s
committed Mac times.

**The second sitting (2026-12-05, this branch's landing pass) added eight case
records and changed no band.** Six are arm (D)'s third refinement rung
(`cfl160_{ausm,hllc}_m{0.1,0.03,0.01}_c0.05`), which the first pass declared
and deferred; two are re-runs of the arm (A) 160² cases at `M = 0.01` that the
first pass recorded INCOMPLETE at a 900 s cap (`vtx_hllc_m0.01_n160`,
`vtx_rusanov_m0.01_n160`), re-run at 2400 s. All eight ran on **linux-x86_64**
again, for two reasons: `macos-arm64-a` was `BAD` and `macos-arm64-b` was 4/4 the whole time
(a `mac-run --wait 300` build exited **75**,
`out/log/mac-run-build-attempt.log`), *and* the ladder's 40² and 80² rungs are
linux-x86_64 numbers, so putting its third rung on a different architecture
would place a platform step inside one fitted order. Four of the eight reached
their output time; **the two 160² `M = 0.01` arm-(D) cases hit the 2400 s cap**
and are recorded INCOMPLETE rather than entered as numbers — see §3.6 and
reading 2. The cap was sized from this benchmark's own 80² rows at the ×8
`N²·steps` scaling (≈1400 s); the measured cost came in 1.6–2.3× over that at
every Mach number, because these eight ran eight-way concurrent on a box
already carrying other fleet agents, whereas the 80² rows were measured under a
lighter load. That is a throughput statement about the host, not about either
flux, and it was the only reason anything here was INCOMPLETE. **The third
sitting, below, re-ran those two cases at 4800 s and they completed, so nothing
in this benchmark is INCOMPLETE any more** — the paragraph above is kept as the
record of what was measured when, not as a current statement.

**The third sitting (2026-12-05) closed the last two measurement holes and
changed nothing else.** Both were pure run-and-record; no band, no physics, no
verdict text and no case definition moved.

*Hole 1 — arm (D)'s 160² rung at `M = 0.01`.* Re-run at `CAP_CFL160_LOWMACH =
4800 s`, two-way concurrent on **linux-x86_64** (not the Macs: the ladder's
40² and 80² rungs are linux-x86_64 numbers, so its third rung has to be too or
there is a platform step inside one fitted order). Both fluxes completed; see
§3.6 for both numbers and reading 2 for what they do to the fitted order.

*Hole 2 — the whole matrix on aarch64.* All 67 cases were re-measured on the two
Mac minis (**Apple M6, `aarch64-apple-darwin`**, release, four-way per host)
with `sweep.py --tag arm64 --build --run --plot`, into `out/json_arm64/`. The
`--tag` mechanism is what makes this possible at all: `run_one()` deletes a
case's JSON before launching it, so an untagged aarch64 sweep would have
destroyed the x86_64 evidence it was supposed to be compared against. Arm (C)'s
eight sub-cell records were regenerated from the aarch64 cylinder JSONs by
`--tag arm64 --standoff`, which re-runs no physics and runs on linux-x86_64 in
both columns, so the arm-(C) comparison is the aarch64 *flow solution* through
an identical locator.

**Every verdict agrees. 112 verdicts compared, 0 differ** —
[`XARCH-x86-vs-aarch64.md`](XARCH-x86-vs-aarch64.md), regenerated by `xarch.py`.
That covers arm (A)'s L1/L2/L3 (including the reported-only Rusanov and HLLC L2
rows), each arm-(B) case's own `verdict` and Kitamura `grade`, arm (C)'s
within-5 % reading, all six arm-(D) fitted orders, and the `stop_reason` of
every one of the 67 cases. Beneath the verdicts, **1118 scalar results** were
compared field by field: **866 are bit-identical and the largest disagreement is
`3.37e-08` relative**, in `e_rho` — a ~1e-7 density error where cancellation
exposes the last bits. The seven cases that go non-physical go non-physical on
**both** architectures, at the same seven case ids, and their post-divergence
state is deliberately not compared.

Two honest notes on that run. (1) Six of the 67 cases produced no JSON on their
first attempt: four `mac-run` processes bound for `macos-arm64-b` were killed by a
trapped signal (`rc=130`, "interrupted; stopping remote job") about 74 s in, and
two more were `SIGTERM`ed while still queued for a `macos-arm64-b` slot (`rc=-15`).
Every one was re-run — four across both minis, the last two on `macos-arm64-a` alone —
and all 67 records in `out/json_arm64/` are real results with **no `NO_RESULT`
stub left**. Nothing bound for `macos-arm64-a` was ever touched. The cause was not
diagnosed; it is a harness/host statement, not a statement about either flux,
and nothing was quoted from an interrupted attempt. The stubs and the driver
output are kept verbatim in
[`out/log_arm64/interrupted-first-attempts.md`](out/log_arm64/interrupted-first-attempts.md),
against this directory's "no committed logs" convention and for the reason that
convention already names: a README claim rests on it and it cannot be
re-measured. (2) The minis are much faster at this workload — 3057 s of total case
wall clock over the 67 cases against 14858 s for the same 67 on linux-x86_64
(4.9x), and `cfl160_hllc_m0.01_c0.05` specifically in **846 s on `macos-arm64-a`
against 3576 s on linux-x86_64**. That is a
*throughput* number and nothing more: the linux-x86_64 figures were measured
under heavy fleet concurrency, so it is not a per-core comparison, and no
accuracy claim anywhere in this README rests on a wall clock.

**Checked against a second rebase, not assumed.** After the sweep finished,
`main` moved another 24 commits (Shu-Osher, the Sedov locator rework, the
n=800 rung) and this branch was rebased onto it. On that tree:
`cargo build --release --workspace`, `cargo test --release -p cfd_riemann
-p cfd_solver -p cfd_diag` (88 tests, 0 failed), CI's pinned
`cargo +1.96.1 clippy --locked --workspace --all-targets -D warnings` and the
GRASS/FIELD single-copy invariant all pass; the Sod/Toro gate reprints
`1.729423e-2 / 1.094240e-2 / 6.782194e-3` and
`2.467885e-2 / 1.587972e-2 / 1.005054e-2` with orders
`0.6360893455224218, 0.659912371530628` — **unchanged in every digit**; and
re-running `sweep.py --plot && sweep.py --standoff` leaves the working tree
**byte-identical**, so the block below and both plots are reproducible from
`out/json` alone on this commit.

**And against a third rebase, after the aarch64 sitting.** `main` moved again
while that sweep ran; this branch was rebased onto it (one conflict, in
`examples/VALIDATION.md`, where `main` had added a `bench_viscous_analytic` row
beside the one this bench owns — resolved by keeping `main`'s row and
re-applying the one-string `col3` edit to this bench's row only). On the
rebased tree, through `mac-run` on **macos-arm64-b (`aarch64-apple-darwin`, release)**:
`cargo build --release --workspace` plus `cargo test --release -p cfd_riemann`
(43 passed, 0 failed), `-p cfd_solver --test sod_exact_convergence` (3 passed,
0 failed) and `-p cfd_diag` (57 passed, 0 failed over its four test binaries)
— `exit=0`, 0 failed anywhere. And re-running
`sweep.py --plot`, `sweep.py --tag arm64 --plot` and `sweep.py --tag arm64
--standoff` leaves the tree byte-identical, so **both** results blocks, both
plot directories and arm (C) on both architectures regenerate from the
committed JSON alone. `xarch.py` is reproducible the same way: re-running it
reproduces `XARCH-x86-vs-aarch64.md` byte for byte.

### Reading of the results (hand-written; the block below is generated)

**The headline: AUSM⁺-up is the first flux in this repo that is carbuncle-free
on the hypersonic cylinder.** It takes grade 2 on all four gated points. HLLC,
in the same build on the same grids, fails all four: grade 0 at 40 cells/D at both
`M∞ = 10` and `20` — `P = 3.36` and `3.98` cells of nose protrusion against a
band of 1.0, with a 25–27 % pitot-pressure deficit at the wall — and grade 1 at 20
cells/D, where `N` is just over its band. That reproduces
`bench_carbuncle`'s committed finding and answers the question it left open:
the repo now has a flux that is both shock-stable and not Rusanov.

Four things qualify that, and none of them are small:

1. **Quirk's odd–even duct still FAILs.** `Dmax = 2.45e-1` against a band of
   `1e-2` — better than HLLC's `4.86e-1` by almost exactly a factor of two, and
   still 24× outside the band. The AUSM family is not entropy-satisfying in
   Quirk's sense; Kitamura, Roe & Ismail 2009 treat the 1-D and the
   multidimensional instabilities as *distinct*, and this is a clean
   measurement of a flux that cures one and not the other. Only Rusanov passes
   the duct.
2. **The low-Mach arm FAILs as declared, and the reason is a time-step
   constraint rather than a flux defect.** At `CFL = 0.3`, AUSM⁺-up with
   `m_co = M_max` goes non-physical within ~12–41 steps at `M ≤ 0.03` on every
   grid, so L1, L2 (at `M ≤ 0.03`) and L3 all FAIL. Arm (D) explains it with a
   bound written down before the arm ran: `M_p` carries `K_p/f_a`, so the mass
   flux's pressure-diffusion coefficient grows like `1/f_a` while the CFL
   condition is still acoustic, giving `CFL_max ≈ γ f_a / (2K_p) = 2.8 f_a` —
   `0.53` at `M = 0.1`, `0.165` at `0.03`, `0.056` at `0.01`. The measured
   thresholds **bracket that prediction at both testable Mach numbers**: stable
   at CFL 0.1 but not 0.3 for `M = 0.03` (bound 0.165), and stable at 0.05 but
   not 0.1 for `M = 0.01` (bound 0.056). Inside the bound the scheme is
   asymptotically consistent — `e_v` is `2.50e-2 / 2.25e-2 / 2.17e-2` across
   the decade, a ratio of **0.87**. So the scheme does what Liou says; the
   explicit SSP-RK3 driver needs a Mach-scaled CFL to use it, and this repo's
   generic CFL does not know that.

   **The refinement ladder's third rung changes one claim here, and not in
   AUSM⁺-up's favour.** The first pass had two rungs (40 → 80) and read off a
   single error ratio of `0.54`, i.e. "order ≈ 0.88". With 160² measured, the
   fit over three rungs is `0.890` at `M = 0.1` and `0.908` at `M = 0.03`
   (ratios `0.550 / 0.530` and `0.543 / 0.523`), and HLLC on the *same* rungs
   fits `1.013` and `1.044` (ratios `0.490 / 0.501` and `0.480 / 0.490`). So on
   a smooth problem at a stable CFL **AUSM⁺-up converges slightly below first
   order where HLLC sits at first order** — a difference of ~0.12 in the fitted
   rate, visible only once the ladder had three rungs. Two rungs could not have
   separated `0.89` from `1.01`; three can, and it is reported rather than
   averaged away.

   **`M = 0.01` is now measured too, and it does not rescue AUSM⁺-up.** That
   rung was INCOMPLETE at the 2400 s cap for both fluxes, which left this
   reading's central claim unmeasured at the lowest Mach number — the one the
   `1/f_a` argument is really about. Re-run at 4800 s (§3.6) the three-rung fit
   is `0.911` for AUSM⁺-up against `1.044` for HLLC, a gap of **`0.133`, very
   slightly wider than the `0.123` at `M = 0.1`, not narrower**. The full set,
   all six fits over 40 → 80 → 160 at `CFL = 0.05`:

   | flux | `M = 0.1` | `M = 0.03` | `M = 0.01` |
   |---|---|---|---|
   | AUSM⁺-up | `0.890` | `0.908` | `0.911` |
   | HLLC | `1.013` | `1.044` | `1.044` |

   So the order deficit is not an artefact of one Mach number and it does not
   close at the low-Mach end: on this problem AUSM⁺-up is below first order at
   every Mach number tested and HLLC is at or above it at every Mach number
   tested. `sweep.py` still excludes a wall-clocked rung from the fit rather
   than entering a number measured at the wrong physical time, and §3.6 records
   what the two INCOMPLETE values would have done to these fits had it not.
3. **HLLC is more accurate than AUSM⁺-up wherever HLLC is stable, and the
   three-rung ladder makes the gap wider, not narrower.** On Sod, AUSM⁺-up's L1
   density error is `1.427–1.482×` HLLC's on all three grids (it still clears
   the `0.25/√N` band on each). On the low-Mach vortex at a stable CFL
   (`CFL = 0.05`, `M = 0.1`) it is `2.86×` HLLC's `e_v` at 40², `3.21×` at 80²
   and `3.40×` at 160² — the ratio **grows under refinement**, which is the same
   fact as the 0.89-vs-1.01 fitted order in reading 2 seen from the other side.
   HLLC's own `e_v(0.01)/e_v(0.1)` is `0.933` at 160², as flat as AUSM⁺-up's
   `0.87`. None of that is a surprise and none of it is a reason to prefer HLLC:
   this repo's HLLC carries the Thornber low-Mach correction, so the vortex arm
   is AUSM⁺-up against an already-corrected scheme, and HLLC buys that accuracy
   at the price of a grade-0 carbuncle. The honest summary is **AUSM⁺-up trades
   ~1.5× Sod dissipation, and a fitted order ~0.12 lower on a smooth problem,
   for shock stability** — which is the trade the entry and plume rungs need,
   stated with the price on it.

   One row moved in Rusanov's favour and one against it, and both are
   *reported*, not gated. With 160² complete at `M = 0.01`, Rusanov's
   `e_v(0.01)/e_v(0.1)` is `1.407 / 2.120 / 3.203` at 40² / 80² / 160² — it
   **degrades toward low Mach and the degradation worsens under refinement**,
   which is exactly what the `1/M` argument predicts of a flux with no low-Mach
   correction, and is the clearest evidence in this benchmark that the arm-(A)
   metric measures what it claims to. Against that, Rusanov's L2 at `M = 0.01`
   now FAILs: `1.4501e-1 → 1.5216e-1 → 1.4292e-1` is not monotone. Rusanov is
   the known-bad reference here and is not gated, so neither row changes a
   verdict; the second is listed because a non-monotone reference column is a
   caution about the 80² rung, not a result about Rusanov.
4. **The Billig standoff does *not* clearly separate the two fluxes.** With the sub-cell
   density-gradient locator (§3.5), free-slip wall:

   | above the correlation | AUSM⁺-up | HLLC |
   |---|---|---|
   | 20 cells/D, M∞ = 10 / 20 | +40.0 % / +39.9 % | +30.0 % / +32.0 % |
   | 40 cells/D, M∞ = 10 / 20 | +19.6 % / +20.4 % | +24.7 % / +26.2 % |

   At 40 cells/D the fluxes differ by `0.42` and `0.45` cell, inside the locator's
   uncertainty of `±0.56` and `±0.69` cell on the HLLC rows, whose carbuncle widens the
   captured front to 4.2 and 4.5 cells. That is **not a resolved difference**.

   *The excess is now smaller and shrinks with refinement.* With the no-slip wall it was
   35–88 %. Much of it came from that wall, which this reading used to blame on the
   staircased cylinder. What remains is common to both fluxes.

### Old and new cylinder results

| flux | M | cells/D | verdict, no slip | verdict, free slip | `N` | `P` | `p_wall` error | grad-max standoff error |
|---|---|---|---|---|---|---|---|---|
| ausm | 10 | 20 | PASS | PASS | 0 → 0 | −0.39 → 0.54 | −11.7 → −14.0 % | +84.8 → +40.0 % |
| ausm | 10 | 40 | PASS | PASS | 0.0003 → 0 | 0.38 → 0.59 | −7.4 → −8.4 % | +54.9 → +19.6 % |
| ausm | 20 | 20 | PASS | PASS | 0 → 0 | −0.19 → −0.17 | −13.9 → −15.0 % | +87.7 → +39.9 % |
| ausm | 20 | 40 | PASS | PASS | 0.0004 → 0 | 0.45 → 0.41 | −10.4 → −10.4 % | +58.4 → +20.4 % |
| hllc | 10 | 20 | PASS | **FAIL** | 0 → 0.0245 | 0.69 → 0.81 | +2.5 → −19.2 % | +38.5 → +30.0 % |
| hllc | 10 | 40 | FAIL | FAIL | 0.0458 → 0.0502 | 3.24 → 3.36 | −25.2 → −25.1 % | +49.6 → +24.7 % |
| hllc | 20 | 20 | PASS | **FAIL** | 0 → 0.0271 | −0.39 → 0.81 | +2.7 → −21.7 % | +35.5 → +32.0 % |
| hllc | 20 | 40 | FAIL | FAIL | 0.0518 → 0.0547 | 4.02 → 3.98 | −27.5 → −27.1 % | +52.1 → +26.2 % |

<!-- RESULTS:BEGIN -->
Generated by `sweep.py --plot` from `out/json/*.json` — one JSON per case, written by the case itself the moment it finished. Release build on x86_64. Cylinder wall: slip. Regenerate with `sweep.py --build && sweep.py --run && sweep.py --plot`.

### (A) Stationary low-Mach vortex — normalised L1 velocity error `e_v`, 0.1 of one turnover

`e_v = L1|v − v_exact| / v_max`. The exact solution is *stationary*, so every value here is numerical error. `ratio` is `e_v(M=0.01)/e_v(M=0.1)` on that grid — band `<= 2.0` for AUSM+-up (an acoustically-scaled flux is predicted to give ~10).

| flux | grid | M=0.1 | M=0.03 | M=0.01 | ratio 0.01/0.1 | band | verdict |
|---|---|---|---|---|---|---|---|
| rusanov | 40x40 | `1.0308e-01` | `1.4796e-01` | `1.4501e-01` | `1.407` | `2.0` | *reported* |
| rusanov | 80x80 | `7.1786e-02` | `1.2709e-01` | `1.5216e-01` | `2.120` | `2.0` | *reported* |
| rusanov | 160x160 | `4.4622e-02` | `9.5080e-02` | `1.4292e-01` | `3.203` | `2.0` | *reported* |
| hllc | 40x40 | `8.7638e-03` | `8.5291e-03` | `8.5213e-03` | `0.972` | `2.0` | *reported* |
| hllc | 80x80 | `4.2926e-03` | `4.0908e-03` | `4.0872e-03` | `0.952` | `2.0` | *reported* |
| hllc | 160x160 | `2.1481e-03` | `2.0053e-03` | `2.0036e-03` | `0.933` | `2.0` | *reported* |
| ausm | 40x40 | `2.5074e-02` | **DIVERGED** (39 steps) | **DIVERGED** (12 steps) | — | `2.0` | **FAIL** |
| ausm | 80x80 | `1.3792e-02` | **DIVERGED** (41 steps) | **DIVERGED** (12 steps) | — | `2.0` | **FAIL** |
| ausm | 160x160 | `7.3010e-03` | **DIVERGED** (41 steps) | **DIVERGED** (13 steps) | — | `2.0` | **FAIL** |

L2 (e_v falls monotonically under refinement, 40 -> 80 -> 160):

| flux | M=0.1 | M=0.03 | M=0.01 |
|---|---|---|---|
| rusanov | PASS | PASS | FAIL |
| hllc | PASS | PASS | PASS |
| ausm | PASS | FAIL | FAIL |

L3 (density and pressure positive throughout, gated AUSM+-up cases): **FAIL (vtx_ausm_m0.01_n160, vtx_ausm_m0.01_n40, vtx_ausm_m0.01_n80, vtx_ausm_m0.03_n160, vtx_ausm_m0.03_n40, vtx_ausm_m0.03_n80)**

### (D) CFL stability map — why arm (A)'s AUSM+-up cases diverge (diagnostic, 40x40 grid)

`e_v` where the run completed; `DIVERGED` where it went non-physical. `CFL_max ~ 2.8 f_a` is the stiffness bound on AUSM+-up's `M_p` term derived in `sweep.py` — a *prediction*, written down with this arm, not fitted to the table.

| flux | M | `f_a` | predicted `CFL_max` | CFL 0.3 | CFL 0.1 | CFL 0.05 | CFL 0.02 |
|---|---|---|---|---|---|---|---|
| ausm | 0.1 | `0.1900` | `0.532` | `2.5074e-02` | `2.5049e-02` | `2.5049e-02` | `2.5049e-02` |
| ausm | 0.03 | `0.0591` | `0.165` | **DIVERGED** (39 steps) | `2.2515e-02` | `2.2515e-02` | `2.2513e-02` |
| ausm | 0.01 | `0.0199` | `0.056` | **DIVERGED** (12 steps) | **DIVERGED** (41 steps) | `2.1696e-02` | `2.1696e-02` |
| hllc | 0.1 | `0.1900` | `0.532` | `8.7638e-03` | `8.7548e-03` | `8.7503e-03` | `8.7494e-03` |
| hllc | 0.03 | `0.0591` | `0.165` | `8.5291e-03` | `8.5231e-03` | `8.5217e-03` | `8.5208e-03` |
| hllc | 0.01 | `0.0199` | `0.056` | `8.5213e-03` | `8.5203e-03` | `8.5203e-03` | `8.5203e-03` |

Refinement at CFL 0.05, inside the bound at every Mach number above — the L2 property (does `e_v` fall under refinement?) measured where arm (A)'s CFL-0.3 runs had already diverged. Three rungs: 40 -> 80 -> 160. `order` is the least-squares slope of `log e_v` against `log N` over whichever rungs REACHED THEIR OUTPUT TIME — first order would be 1.0. A rung cut off by its wall clock is marked INCOMPLETE and is excluded from the ratios and from the fit, because its `e_v` was measured at a different physical time from the rungs it would be compared against. This table is a **diagnostic**: arm (A)'s L2 verdict is still read off arm (A)'s own CFL-0.3 runs and still FAILs.

| flux | M | 40x40 | 80x80 | 160x160 | ratios | order | falls? |
|---|---|---|---|---|---|---|---|
| ausm | 0.1 | `2.5049e-02` | `1.3780e-02` | `7.2967e-03` | `0.550` / `0.530` | `0.890` | yes |
| ausm | 0.03 | `2.2515e-02` | `1.2232e-02` | `6.3930e-03` | `0.543` / `0.523` | `0.908` | yes |
| ausm | 0.01 | `2.1696e-02` | `1.1752e-02` | `6.1334e-03` | `0.542` / `0.522` | `0.911` | yes |
| hllc | 0.1 | `8.7503e-03` | `4.2890e-03` | `2.1471e-03` | `0.490` / `0.501` | `1.013` | yes |
| hllc | 0.03 | `8.5217e-03` | `4.0905e-03` | `2.0052e-03` | `0.480` / `0.490` | `1.044` | yes |
| hllc | 0.01 | `8.5203e-03` | `4.0872e-03` | `2.0034e-03` | `0.480` / `0.490` | `1.044` | yes |

### (B) Merged carbuncle gate, AUSM+-up vs HLLC in the same build

Quirk odd–even duct, 20 x 800 unit cells, Ms = 6, centre-line ±1e-6, 2000 steps. Band and diagnostic are `bench_carbuncle`'s own, unchanged.

| flux | `Dmax` | band | steps | stop_reason | wall [s] | verdict |
|---|---|---|---|---|---|---|
| ausm | `2.450994e-01` | `0.01` | 2000/2000 | steps_complete | 199 | **FAIL** |
| hllc | `4.861306e-01` | `0.01` | 2000/2000 | steps_complete | 184 | **FAIL** |

Hypersonic cylinder bow shock. `N` = stagnation-line non-monotonicity (band `0.02`); `P` = nose protrusion in cells (band `1.0`); grade = Kitamura 2/1/0.

| flux | M | cells/D | `N` | `P` | grade | resid [orders] | `p_wall/p_t2 − 1` | steps | wall [s] | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| ausm | 10 | 20 | `0.00000` | `0.541` | 2 | 10.90 | -14.0% | 6000/6000 | 7 | **PASS** |
| ausm | 10 | 40 | `0.00000` | `0.587` | 2 | 11.73 | -8.4% | 12000/12000 | 55 | **PASS** |
| ausm | 20 | 20 | `0.00000` | `-0.173` | 2 | 12.02 | -15.0% | 6000/6000 | 8 | **PASS** |
| ausm | 20 | 40 | `0.00000` | `0.412` | 2 | 11.38 | -10.4% | 12000/12000 | 60 | **PASS** |
| hllc | 10 | 20 | `0.02447` | `0.806` | 1 | 9.57 | -19.2% | 6000/6000 | 8 | **FAIL** |
| hllc | 10 | 40 | `0.05023` | `3.358` | 0 | 9.50 | -25.1% | 12000/12000 | 59 | **FAIL** |
| hllc | 20 | 20 | `0.02711` | `0.810` | 1 | 9.61 | -21.7% | 6000/6000 | 8 | **FAIL** |
| hllc | 20 | 40 | `0.05470` | `3.982` | 0 | 12.46 | -27.1% | 12000/12000 | 64 | **FAIL** |

### (C) Billig (1967) standoff, sub-cell, on the same grids

`Delta/R = 0.386 exp(4.67/M^2)`. Two locators on the **same committed** stagnation-line profiles, so the difference between the columns is the locator and nothing else:

* **half-jump** is the cylinder driver's own rule (first cell whose pressure exceeds `p_inf + (p2-p_inf)/2`, reported at the cell centre) -- quantised to `dx` and biased upstream by half the captured shock's width, so a more dissipative scheme reports a larger standoff *because* it is more dissipative;
* **grad-max** is `field_efvm_diag`'s `GradientMax` on density with parabolic sub-cell refinement, floor `0.1 rho_inf/dx`, inside `SearchWindow::billig_blunt_body` -- `bench_billig_standoff`'s declared recipe, reused verbatim.

`front` is the captured shock's width in cells, from the measured peak gradient and the exact Rankine-Hugoniot jump. `bias` is the locator's own systematic error at that width, measured by `field_efvm_diag::measure_subcell_noise` on a ramp probe of that width over 16 sub-cell phases, and `|err|` is that probe's worst case -- NOT subtracted from the measurement, reported beside it. `|err|` is the number to read before believing a flux-to-flux difference: it jumps by 5x once the captured front passes ~4 cells, which is the width at which `GradientMax`'s parabolic refinement stops having a single peak to refine. Band `{100.0 * BAND_STANDOFF_REL:.0f}%` on `Delta/R` is `bench_billig_standoff`'s, borrowed for reporting; this arm is **not gated** (see README section 3.5).

| flux | M | cells/D | Billig `Delta` | half-jump `Delta` | rel err | grad-max `Delta` | rel err | `front` [cells] | `bias` [cells] | `|err|` [cells] | within 5%? |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ausm | 10 | 20 | `0.20223` | `0.27500` | +36.0% | `0.28317` | +40.0% | 2.38 | +0.000 | 0.085 | **no** |
| ausm | 10 | 40 | `0.20223` | `0.23750` | +17.4% | `0.24177` | +19.6% | 2.26 | +0.000 | 0.085 | **no** |
| ausm | 20 | 20 | `0.19527` | `0.22500` | +15.2% | `0.27312` | +39.9% | 2.42 | +0.000 | 0.085 | **no** |
| ausm | 20 | 40 | `0.19527` | `0.21250` | +8.8% | `0.23508` | +20.4% | 2.35 | +0.000 | 0.085 | **no** |
| hllc | 10 | 20 | `0.20223` | `0.22500` | +11.3% | `0.26299` | +30.0% | 3.31 | +0.000 | 0.141 | **no** |
| hllc | 10 | 40 | `0.20223` | `0.23750` | +17.4% | `0.25222` | +24.7% | 4.18 | -0.031 | 0.562 | **no** |
| hllc | 20 | 20 | `0.19527` | `0.22500` | +15.2% | `0.25779` | +32.0% | 3.75 | +0.000 | 0.367 | **no** |
| hllc | 20 | 40 | `0.19527` | `0.23750` | +21.6% | `0.24645` | +26.2% | 4.45 | -0.156 | 0.688 | **no** |

Every half-jump column above was checked against the `standoff` field the driver committed and is identical to it: the two locators are being compared on the same data, not on two different runs.
<!-- RESULTS:END -->

## 6. Weaknesses, stated plainly

1. **Provenance is now the primary, and the one disagreement is settled in the
   primary's favour.** On the first pass the JCP paper was not in the fleet's
   drop and this file was assembled from two secondary restatements, with `σ`
   recorded as an unresolved disagreement between them. The primary was then
   obtained, extracted and committed to the drop:

   > M.-S. Liou, *A sequel to AUSM, Part II: AUSM⁺-up for all speeds*,
   > J. Comput. Phys. **214**(1):137–170 (2006),
   > `doi:10.1016/j.jcp.2005.09.020`, §3.3 "Algorithm: AUSM⁺-up for all
   > speeds", Eqs. (69)–(77)
   > (`cfd_literature/nas_txt/liou2006_jcp214_ausm_plus_up.txt`)

   and [`ausm.rs`](../../crates/cfd_riemann/src/ausm.rs)' module header is now a
   term-by-term diff against that section **by equation number**. **Nothing
   changed numerically**: every coefficient already in the file was the
   primary's. So this is a provenance change, not a results change, and none of
   the numbers in §5 moved because of it.

   What the primary settles, and what it settles each against:

   | was inferred or disputed | §3.3 of the primary says |
   |---|---|
   | `σ = 1.0` vs Houim & Oran's `0.75` | "In all calculations, we set `K_p = 0.25`, `K_u = 0.75` and `σ = 1.0`", verbatim, in §3.3's closing sentence. `0.75` is **their** modification at `G = 2`, not a correction to this file |
   | which `f_a` | Eq. (72)'s simple `f_a = M_0(2 − M_0)`, not Eq. (11)'s preconditioner form |
   | `α`'s admissible range | Eq. (76): `α = 3/16(−4 + 5f_a²) ∈ [−3/4, 3/16]` |
   | where `f_a` scales | "only in the pressure flux is the numerical speed of sound used, which is scaled by the factor `f_a`, but nowhere else" (§3.3, closing paragraph) — i.e. `f_a·a_½` in `p_u`, and `M_p`'s `1/f_a` |
   | the `1/f_a` exponent | Eq. (47) inserts `M_*^{−m}`; the derivation runs at `m = n = 1` (Appendix A, "For the case of `m = n = 1`"), and `f_a` replaces `M_*`. So `M_p ∝ 1/f_a` is the paper's, which is what arm (D)'s `CFL ≲ 2.8 f_a` bound rests on |

   The split-Mach and split-pressure polynomials and the `[M1]`–`[M6]` /
   `[P1]`–`[P6]` properties the unit tests assert are from Liou's **own** earlier
   NASA TM-106524 (March 1994, NTRS 19940020698), Propositions 2.1/2.2 and
   Lemma 2.4; the primary's Eq. (76) reduces to TM-106524's `α = 3/16` at
   `f_a = 1`, which `ausm_alpha_reduces_to_ausm_plus` asserts as the numerical
   cross-check between the two. **Nothing is taken from the coordinator's
   `benchmarks.csv`.**

   **What is still not checked against the primary**, and it is not small: §§4–5,
   i.e. none of Liou's own 2-D/3-D results are reproduced here. This gate shows
   the *formulation* matches the paper. It says nothing about matching the
   paper's figures.

2. **The interface sound speed is a choice, not a derivation.** `a_½ = ½(a_L +
   a_R)`. The secondary source states Liou permits the arithmetic or the
   geometric mean; AUSM⁺ (TM-106524 §2.3) derives a *numerical* sound speed that
   gives exact capture of a single stationary shock, and that refinement is
   **not** implemented. A scheme using it could place a stationary normal shock
   better than this one does. Recorded as a follow-up.
3. **`m_co` is a free parameter and the results depend on it.** Every number
   below is at the `m_co` stated for that case. The carbuncle and Sod arms run
   `m_co = 1` (the AUSM⁺ limit: `M_0²` clips at 1, so for `M∞ ≥ 1` this *is*
   Liou's prescription); the vortex arm runs `m_co = M_max`. A case that picks a
   different `m_co` is running a different scheme, and the gate here says
   nothing about it.
4. **No viscous wall-heating measurement.** The Kitamura 2010 result that
   motivates this flux is a *heating* result on a viscous isothermal-wall
   cylinder with `Re_cell ≈ 1.3`. Nothing here measures heating: all four arms
   are inviscid. The motivation is therefore a reason to have the flux, not
   evidence that it reproduces their heating ranking. That measurement needs
   viscous isothermal walls and is a separate goal.
5. **The low-Mach vortex has reflecting-ish boundaries.** Zero-gradient lateral
   faces partially reflect the acoustic transient the initial discretisation
   error launches, and at `M = 0.01` the run spans several acoustic crossings of
   the box. The perturbation itself is `≈ 6e-6` of peak at the wall, and all
   three fluxes see identical boundaries, so the *comparison* is sound; the
   absolute `e_v` is not a clean infinite-domain number. A periodic or
   characteristic far-field would fix this.
6. **The low-Mach arm's gate is failed by a divergence, and the gate is right
   to fail it.** Arm (D) explains the divergence and shows the scheme is sound
   inside `CFL ≲ 2.8 f_a`, but arm (A)'s declared band was at `CFL = 0.3` and
   arm (A) FAILs. The `2.8 f_a` bound is a scaling argument of mine, confirmed
   only to the extent that it brackets two measured thresholds; it is **not**
   from Liou, who uses implicit time integration for low-Mach cases. Treating
   it as a production CFL rule needs a proper von Neumann analysis of the
   `M_p` term, which this bench does not do. Nothing in the repo currently
   enforces it: `cfl_generic_system` computes `Δt` from `|v| + a` and knows
   nothing about `f_a`, so **a user who selects `ausm_plus_up` with a small
   `m_co` and the default CFL will get a divergence**, exactly as measured
   here. That is a real usability hazard and it is a follow-up, not something
   this PR silently papers over by clamping the CFL inside the flux.
7. **`0.1` of a turnover is a short time.** It is enough to expose the `1/M`
   scaling (which is linear in time) and it is what fits the budget; it is not a
   long-time stability statement about the vortex.
8. **One limiter, one integrator, first order in space.** Every arm here is
   first-order (no MUSCL) except where `bench_carbuncle` runs its own MUSCL row.
   `MusclPlugin::ausm_plus_up` exists and is **not** gated by this bench. The
   Chief of Staff's review flags minmod as the repo's worst accuracy choice
   (Druguet, Candler & Nompelis 2005, Table 2); pairing AUSM⁺-up with a better
   limiter is a separate goal.
9. **The sweep is from linux-x86_64, not the Macs; the unit and Sod/Toro arms
   are confirmed on both.** `macos-arm64-a` has been `BAD` (`cargo -V failed/hung`,
   the wedged-launcher mode the mac-fleet skill describes) for the whole of both
   sittings, and `macos-arm64-b` was at 4/4 slots held by other fleet agents for the
   whole window of the production sweep — a `mac-run --wait 300 -- cargo build
   --release` launched at the start of this sitting exited **75**, logged in
   `out/log/mac-run-build-attempt.log`. So arms (A), (B) and (D) ran on
   `x86_64-linux` through `qsub`, the documented `mac-run` fallback.

   There is a second reason that happens to point the same way, and it is the
   stronger one for arm (D): the ladder's 40² and 80² rungs were measured on
   linux-x86_64, so running its new 160² rung on a different architecture
   would put a platform step inside one fitted order. Same host is the right
   choice there regardless of slot availability.

   The cross-architecture check **was** re-run at the current `main`, once a
   `macos-arm64-b` slot freed: `cargo test --release -p cfd_riemann` and the Sod/Toro
   gate on **macos-arm64-b (Apple M6, `aarch64-apple-darwin`, release)**, logged in
   `out/log/mac-run-crossarch.log`. **Every printed digit is identical to the
   x86_64-linux run of the same commit**: 17/17 `cfd_riemann` tests pass; the
   Sod table is `1.729423e-2 / 1.094240e-2 / 6.782194e-3` for HLLC and
   `2.467885e-2 / 1.587972e-2 / 1.005054e-2` for AUSM⁺-up with ratios
   `1.4270 / 1.4512 / 1.4819`; the two AUSM⁺-up L1 orders agree to all 16
   printed digits (`0.6360893455224218`, `0.659912371530628`); and all four
   negative controls report the same `2.934852e-2`, `2.551618e-2`,
   `2.647831e-2` and `2.432698e-2`.

   Note what that check is **not**: the predecessor's version of this weakness
   quoted a macos-arm64-b run against the *pre-TimeTarget* Sod numbers
   (`1.733831e-2 …`), which `main` has since moved. That older agreement is
   superseded, not evidence for the table above; the agreement quoted here is
   measured at this commit.

   **That open half is now closed.** The whole 67-case matrix — arms (A), (B),
   (D) and arm (C)'s re-measurement — was re-run on both minis with
   `sweep.py --tag arm64`, and **all 112 verdicts agree**
   ([`XARCH-x86-vs-aarch64.md`](XARCH-x86-vs-aarch64.md)); 866 of 1118 scalar
   results are bit-identical and the worst disagreement is `3.37e-08` relative.
   So the host no longer has to be argued about for any arm of this benchmark.

   What this check still does **not** cover, stated so it is not over-read:

   * It is two architectures, not an arbitrary one. Both are IEEE-754 double
     with the same LLVM backend family and the same Rust release profile; it
     would not catch an issue that needs a third ABI, a different `libm`, or
     `-ffast-math`-style reassociation.
   * Arm (C) runs its locator on linux-x86_64 in both columns by design, so
     what agrees there is the aarch64 *flow solution* through an identical
     locator, not the locator arithmetic itself.
   * The seven non-physical cases agree on *being* non-physical and on nothing
     after that, which is the only agreement a divergence can honestly claim.
   * Arm (D)'s 160² rung at `M = 0.01` is the one case where the x86_64 column
     deliberately came from linux-x86_64 in the third sitting too, for the
     platform-step reason above — so for that rung the architectures are
     compared, but the x86_64 number is not independent of the host that
     produced the rungs below it.

10. **The Billig standoff is not a scheme comparison.** Both fluxes are 20–40 % above the
   correlation, and the difference between them at 40 cells/D (`0.42–0.45` cell) is inside the
   locator's uncertainty on the HLLC rows (`±0.56–0.69` cell). Do not quote any standoff number
   here as an accuracy statement about either scheme. A grid ladder on a body-fitted or
   cut-cell cylinder would settle it.

11. **Nothing in this arm re-ran any physics, by design — and that cuts both
   ways.** Measuring from the committed `stagline` arrays is why the re-
   measurement cost no compute and why the half-jump cross-check is exact. It
   also means the sub-cell numbers inherit every property of those runs,
   including that they came from linux-x86_64 (weakness 9) and that the
   stagnation row is the single `y = 0` row rather than a pair average: the
   cylinder mesh here has odd `ny`, so there *is* a row on the axis and
   `cfd_diag::stagnation_pair_average` is not needed, but a front that is
   asymmetric about the axis — which a carbuncled HLLC front at 40 cells/D is —
   is sampled on one row rather than averaged over two.

## 7. How to re-run

```bash
cd examples/bench_ausm_plus_up
python3 sweep.py --plan                       # 67 cases, no compute
python3 sweep.py --build                      # one release build per Mac
python3 sweep.py --run                        # both Macs, 2 cases each at a time
python3 sweep.py --standoff                   # arm (C) sub-cell, from the committed JSON (no physics)
python3 sweep.py --plot                       # rewrites §5 and plots/ from out/json

# the unit + Sod/Toro arms
~/projects/fleet/bin/mac-run -- 'cargo test --release -p cfd_riemann && \
    cargo test --release -p cfd_solver --test sod_exact_convergence'
```

`sweep.py --local` falls back to linux-x86_64 if `mac-run` reports no usable
Mac (exit 75) — which is how every case in `out/json` was actually produced, in
all three sittings. To re-run only part of the matrix, `--only` takes a
comma-separated list of case ids from `--plan`, and `--per-host N` sets the
concurrency; this is how the eight cases of the second sitting were run:

```bash
bash -lc 'source ~/projects/.build-env && python3 sweep.py --run --local --per-host 8 \
    --only cfl160_ausm_m0.1_c0.05,cfl160_ausm_m0.03_c0.05,cfl160_ausm_m0.01_c0.05,\
cfl160_hllc_m0.1_c0.05,cfl160_hllc_m0.03_c0.05,cfl160_hllc_m0.01_c0.05,\
vtx_hllc_m0.01_n160,vtx_rusanov_m0.01_n160'
```

…and this is the third sitting, both halves of it. Arm (D)'s two 160²
`M = 0.01` cases at the 4800 s budget and **two**-way concurrency, writing into
the primary `out/json/` because they *replace* two INCOMPLETE records there:

```bash
bash -lc 'source ~/projects/.build-env && python3 sweep.py --run --local --per-host 2 \
    --only cfl160_ausm_m0.01_c0.05,cfl160_hllc_m0.01_c0.05'
```

The aarch64 re-measurement of the whole matrix. **`--tag` is not optional
here**: without it `run_one()` would delete each x86_64 JSON before launching
its aarch64 replacement, and the comparison would have nothing left to compare
against:

```bash
python3 sweep.py --tag arm64 --build --hosts macos-arm64-a,macos-arm64-b
python3 sweep.py --tag arm64 --run   --hosts macos-arm64-a,macos-arm64-b --per-host 4
python3 sweep.py --tag arm64 --standoff      # arm (C) from the aarch64 cylinder JSONs
python3 sweep.py --tag arm64 --plot          # out/results_arm64.md + plots/arm64/
python3 xarch.py > XARCH-x86-vs-aarch64.md   # every verdict, both ways
```

`xarch.py` exits 0 whether or not verdicts differ — a difference is a finding to
record, not a harness failure. It exits 2 if one of the JSON sets is missing, or if a
cylinder record is missing from `out/json_no_slip/`.

**A new per-case JSON must be force-added**, because the repo-root `.gitignore`
excludes `examples/*/out/` and git does not descend into an excluded directory:

```bash
git add -f examples/bench_ausm_plus_up/out/json/*.json
git add -f examples/bench_ausm_plus_up/out/json_arm64/*.json \
           examples/bench_ausm_plus_up/out/results_arm64.md
```

`out/json/.gitignore` says the same thing at more length. Skipping it leaves
`--plot` reading a table a reviewer's clone cannot reproduce; that has already
happened once in this benchmark's history.

`--standoff` shells out to `cargo run`, so on linux-x86_64 it needs the build
environment that `mpi-sys`' bindgen step wants:

```bash
bash -lc 'source ~/projects/.build-env && python3 examples/bench_ausm_plus_up/sweep.py --standoff'
```

Without it the build script fails with `'stddef.h' file not found` and every
case reports `rc=101`.
