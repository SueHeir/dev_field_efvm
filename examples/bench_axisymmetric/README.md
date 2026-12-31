# `bench_axisymmetric` — the axisymmetric (r–z) formulation

Almost every plume–surface-interaction and atmospheric-entry benchmark in the
literature is axisymmetric: the Crist (1966) and Addy (1981) Mach-disk
correlations, the Lamont & Hunt (1980) and Rodrigues et al. (2024) impinging
jets, Billig spheres, the Mach-8 double cone, Fire II, arc-jet hemispheres.
Before this directory, `dev_field_efvm` could only run them as 3-D quarter
domains, which costs roughly the transverse cell count more than an r–z run of
the same resolution — so the fine grids the correlations need were out of reach.

The formulation lives in `crates/cfd_axisym`, as plugins. **No FIELD change was
needed**: the whole cylindrical metric is expressible from outside the substrate
as a wrapper type that implements `FvMesh + StructuredMesh + CartesianMesh` by
delegating topology to `UniformMesh` and re-measuring volumes and face areas.

| piece | crate / module | tier |
|---|---|---|
| cylindrical cell volumes, face areas, physical face normals | `cfd_axisym::mesh` | mesh metric (generic; see *Promotion* below) |
| hoop-pressure source `+p/r` on the radial momentum | `cfd_axisym::source` | CFD physics |
| axis boundary condition at `r = 0` | `cfd_axisym::axis_bc` | CFD physics |
| slip wall with a non-grid-aligned normal | `cfd_axisym::axis_bc` | CFD physics |
| face-area-based axisymmetric CFL | `cfd_axisym::source` | CFD physics |
| rotated-frame Riemann flux wrapper | `cfd_axisym::rotated` | CFD numerics |

## Why the metrics are exact, and why that matters

`r` is a linear function of position, so the integral of `r` over a
straight-sided cell or face is its **centroid** value times the measure:

```
V = π (r_hi² − r_lo²) Δz = 2π · r_centroid · ΔA          (exact, not midpoint)
A = 2π · r_face-centroid · L_face                        (exact, any orientation)
```

Pair that with a `p/r_c` source and the discrete source becomes `2π p ΔA`,
**independent of `r_c`** — which is exactly what the discrete face sum leaves
over for a uniform pressure field, *including* on the cell that touches the
axis, where the inner face area is identically zero. The two cancel in exact
arithmetic, cell by cell. That is why gate 1 below is a round-off gate rather
than an `O(Δr²)` tolerance gate, and it is the single thing axisymmetric solvers
most often get wrong.

## Gate 1 — free-stream and quiescent preservation, including the axis row

`bench_axisym_freestream`. Evidence tier: **verification** (an exact property of
the equations; no external reference).

Sixteen combinations: two states (supersonic free stream along the axis;
quiescent gas) × two schemes (HLLC 1st order; MUSCL-HLLC with the
monotonized-central limiter, which reconstructs *through* the axis ghost and so
also exercises the axis BC) × two grids (plain r–z, and the sheared cone grid at
`20°`, whose face normals are not grid axes) × two resolutions
(`32×24`, `64×48`).

**Pass band, fixed before running.** `E = max over owned cells and over the five
conserved components of |U(t_N) − U(0)| / S`, with `S` the component's own scale
(`ρ`; `ρ·max(|u_z|, a)` per momentum component; `ρe`). After `N = 200` SSP-RK3
steps at CFL 0.5: **PASS if `E ≤ 1e-12` and `E_axis ≤ 1e-12`**, on *both*
resolutions. A non-finite or non-positive state anywhere is an automatic FAIL.

Running both resolutions is what makes the gate meaningful: round-off is
grid-insensitive, whereas a mis-quadratured hoop term leaves a residual scaling
like `p·Δr/r` that *grows* as the axis row is refined.

**A normalisation that was changed, recorded rather than hidden.** The first
version normalised momentum by `ρ·(1 m/s)`. For the free-stream case that is the
same thing (`|u_z| = 900 m/s > a`), but for a gas at rest it is not a relative
error at all — the only momentum scale in a still gas is the acoustic one,
`ρa ≈ 343 kg/(m²s)`. Under the wrong floor the two quiescent sheared cases read
`1.8e-12` and `1.3e-12` and would have been recorded FAIL. The floor is now
`ρ·max(|u_z|, a)`, and the raw absolute drift `D_abs` is printed in every row so
a reviewer can apply either normalisation without re-running anything.

**Honest weakness.** This gate says a uniform state is preserved exactly. It
says nothing about whether the hoop term has the right *magnitude* — the
cancellation would also be near-exact for a source `λp/r` with `λ` merely close
to 1. Gate 2 is what pins the coefficient.

**Result (2026-12-05, release): PASS, all 16 cases.** Read off the committed
`out/freestream.json`: worst relative drift `E = 5.24e-14`
(quiescent, HLLC, sheared 20°, 32×24) against the `1e-12`
band; worst axis-row value `E_axis = 4.52e-14`; the eight free-stream cases
sit at `3.19e-15`–`2.28e-14`. `E` does **not** grow from 32×24 to 64×48, which is
the signature of round-off rather than of an `O(Δr)` source error. Full table in
`out/freestream.log` / `out/freestream.json`.

> **Correction, made by this pass.** Earlier versions of this file, of
> `validation/manifest.toml` and of `examples/VALIDATION.md` quoted
> `E = 2.74e-14` / `E_axis = 2.36e-14` and attributed them to an
> `linux-x86_64`, `x86_64-linux` run. Those numbers are not the ones in the
> committed `out/freestream.json`, and that run's artifact is not in the repo, so
> they were not checkable; the artifact that *is* committed does not record its
> host either. The quoted figures are therefore replaced by the committed
> artifact's own, and the host claim is dropped rather than guessed. Both the old
> and the new worst-case values pass the `1e-12` band by more than four orders of
> magnitude, so the verdict is unchanged — only its traceability is.
>
> One positive piece of evidence on provenance: re-running
> `bench_axisym_freestream` on macos-arm64-b against this branch merged onto `main`
> reproduces the committed `out/freestream.json` **digit-for-digit in all 16
> cases**, which is what an `aarch64` artifact would do and is not what the
> dropped `x86_64-linux` attribution would predict.

## Gate 2 — Taylor–Maccoll cone

`bench_axisym_cone`. Evidence tier: **validation**, against the Taylor–Maccoll
ODE integrated independently of the solver in `taylor_maccoll.rs`.

Reference: G. I. Taylor and J. W. Maccoll, *The Air Pressure on a Cone Moving at
High Speeds*, Proc. Roy. Soc. London A **139**(838):278–311 (1933),
`doi:10.1098/rspa.1933.0017`. Procedure (shock-angle iteration, isentropic
surface-pressure recovery) per J. D. Anderson, *Modern Compressible Flow*, 3rd
ed., §10.4; oblique-shock relations §4.3–4.4.

Why a cone is the right gate here: at the same half-angle and Mach number a cone
has a weaker shock and a lower surface pressure than a 2-D wedge, and the whole
difference is the `cot θ` term of the Taylor–Maccoll equation — whose
finite-volume image is precisely the cylindrical face area plus the `p/r` source.
`--no-hoop` runs the same grid and scheme with the source switched off, as a
control.

**The reference is checked before it is used** (`--self-check`, logged to
`out/tm_self_check.log`): RK4 step-size convergence to `1e-7` relative in both
`β` and `p_w/p₁`; the `θ_c → 0` Mach-angle limit; and the cone-below-wedge
inequality at all nine `(M, θ_c)` pairs. The last of these is the check that
would catch a sign error in the `cot θ` term. At `M = 2, θ_c = 30°` the *wedge*
shock detaches while the cone shock does not, which is the relieving effect
stated as plainly as it can be.

**Why the cone is a body-fitted wall and not an immersed boundary.** A Cartesian
r–z grid can align with the axis or with the cone surface, not both. Staircasing
the cone into a ghost-cell IBM would cap the observed order at ~1 no matter how
good the r–z operator is, and the r–z operator is what is under test. So the grid
is sheared (`shear = tan θ_c`): the logical line `y = 0` *is* the cone surface,
the wall is a slip wall with an oriented normal, and the axis is simply outside
the fluid domain — which, for a cone, it genuinely is. Gate 1 exercises the axis
row; gate 2 exercises the non-grid-aligned face normals.

**Set-up.** `γ = 1.4`, inviscid, apex at the origin, `z ∈ [0, 1]`. The outer
boundary is the ray `r = H + z tan θ_c` with `H = 1.5 · (tan β_ref − tan θ_c)`,
which places the *entire* outer boundary upstream of the shock, so it is a clean
free-stream supersonic inflow with no shock crossing it. Free stream
non-dimensionalised to `a∞ = 1`. MUSCL-HLLC with the monotonized-central
limiter. Marched 6 free-stream flow-throughs of the domain length, CFL 0.4.

**Measurements**, in the self-similar band `z/L ∈ [0.5, 0.9]`:

* **Surface pressure at matched `θ`.** The first interior row sits a half-cell
  off the wall, where the exact pressure is *not* the wall value (conical flow
  has a radial pressure gradient), so each cell is compared against the ODE at
  its own polar angle: `E_p = mean(p_num/p_exact(θ_cell) − 1)`. The wall value
  `p_exact(θ_c)` is reported as well, but the gate is on the matched-`θ` ratio,
  which carries no half-cell offset bias.
* **Shock angle.** For each axial column, the radial density profile goes through
  `cfd_diag::detect_features` — the repo's shared sub-cell locator, so this
  benchmark does not invent its own detection rule. The outermost feature is the
  shock at radius `r_s`; `β_i = atan(r_s/z_i)`; the reported `β` is the mean over
  columns and the column-to-column spread is reported as its uncertainty.
* **Field error and observed order.** `L1 = mean|p_num − p_exact(θ)|/p∞` over
  band cells with `θ_c ≤ θ ≤ β`, and `L1_smooth`, the same with cells within 3
  cell-widths of the captured shock excluded.

**Pass band, fixed before running**, at the finest grid of each `(M, θ_c)`:

| id | quantity | band |
|---|---|---|
| P1 | surface pressure at matched `θ`, `|E_p|` | `≤ 0.02` (2 %) |
| P2 | shock angle, `|β_num − β_ref|` | `≤ 0.5°` |
| P3 | observed order on `L1_smooth` | reported; weakly gated `≥ 0.8` |

`P3` is deliberately weak. A shock-capturing scheme on a grid the shock is not
aligned with converges at first order in the shock's own neighbourhood, and that
error pollutes the smooth region downstream of it; demanding 2 would be demanding
something the method does not claim. A run stopped by the wall-clock cap is never
a PASS — it reports `stop_reason = wall_clock` and is WITHHELD.

**Result: the ladder, run on the Mac minis.** Every case below is MUSCL-HLLC with
the monotonized-central limiter, 6 free-stream flow-throughs at CFL 0.4, run as
one `mac-run` job per case on **macos-arm64-a / macos-arm64-b (Apple M6, `aarch64-apple-darwin`,
release)** with a per-case wall-clock cap (600 s at `nr = 40`, 1200–1800 s at
`nr = 80`, 2400–3900 s at `nr = 160`), plus a **second pass** that re-ran the
`nr = 160` rungs the first pass had not finished, on **macos-arm64-b only**, with a
5200 s (`M = 4`) / 5600 s (`M = 8`) cap — see *Where the runs ran* below for why
macos-arm64-a could not be used for it. No band and no physics was changed from
the declaration above; this was a run-and-record pass. `ord(·)` is
`log₂(e(h)/e(h/2))` against the previous rung of the same `(M, θ_c)` column.

| M | `θ_c` | `nr` | cells | `E_p` | `β_num` | `β_ref` | `Δβ` | locator spread | `L1_smooth` | ord(`L1_s`) | ord(`\|Δβ\|`) | wall s | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 10° | 40 | 2480 | -0.01387 | 30.3956° | 31.2061° | -0.8105° | 0.2185° | 1.5019e-03 | — | — | 5 | **FAIL** |
| 2 | 10° | 80 | 9920 | -0.00778 | 30.9237° | 31.2061° | -0.2824° | 0.0765° | 4.5615e-04 | 1.72 | 1.52 | 50 | PASS |
| 2 | 10° | 160 | 39680 | -0.00416 | 31.1097° | 31.2061° | -0.0964° | 0.0267° | 1.6836e-04 | 1.44 | 1.55 | 453 | PASS |
| 2 | 20° | 40 | 2600 | -0.01337 | 37.7015° | 37.7959° | -0.0945° | 0.0637° | 1.2425e-02 | — | — | 6 | PASS |
| 2 | 20° | 80 | 10400 | -0.00649 | 37.7912° | 37.7959° | -0.0047° | 0.0139° | 6.3735e-03 | 0.96 | 4.33 | 60 | PASS |
| 2 | 20° | 160 | 41440 | -0.00344 | 37.8008° | 37.7959° | +0.0049° | 0.0060° | 2.8235e-03 | 1.17 | -0.05 | 514 | PASS |
| 2 | 30° | 40 | 2000 | -0.01080 | 48.0682° | 48.0791° | -0.0109° | 0.0437° | 2.1933e-02 | — | — | 3 | PASS |
| 2 | 30° | 80 | 7920 | -0.00597 | 48.0779° | 48.0791° | -0.0012° | 0.0209° | 9.1481e-03 | 1.26 | 3.23 | 29 | PASS |
| 2 | 30° | 160 | 31840 | -0.00335 | 48.0801° | 48.0791° | +0.0010° | 0.0094° | 4.8421e-03 | 0.92 | 0.19 | 280 | PASS |
| 4 | 10° | 40 | 7440 | -0.01150 | 17.6483° | 17.7148° | -0.0666° | 0.0262° | 1.2196e-02 | — | — | 38 | PASS |
| 4 | 10° | 80 | 29840 | -0.00591 | 17.7079° | 17.7148° | -0.0069° | 0.0106° | 1.0292e-02 | 0.24 | 3.26 | 397 | PASS |
| 4 | 10° | 160 | 119200 | -0.00298 | 17.7191° | 17.7148° | +0.0043° | 0.0038° | 6.0536e-03 | 0.77 | 0.70 | 2207 | PASS |
| 4 | 20° | 40 | 7960 | -0.00815 | 26.4975° | 26.4851° | +0.0124° | 0.0194° | 1.1145e-01 | — | — | 49 | PASS |
| 4 | 20° | 80 | 31760 | -0.00363 | 26.4969° | 26.4851° | +0.0118° | 0.0096° | 7.3234e-02 | 0.61 | 0.07 | 516 | PASS |
| 4 | 20° | 160 | 127040 | -0.00210 | 26.4913° | 26.4851° | +0.0062° | 0.0046° | 4.6019e-02 | 0.67 | 0.92 | 2791 | PASS |
| 4 | 30° | 40 | 6120 | -0.00728 | 36.9536° | 36.9373° | +0.0162° | 0.0241° | 2.2426e-01 | — | — | 30 | PASS |
| 4 | 30° | 80 | 24480 | -0.00345 | 36.9496° | 36.9373° | +0.0123° | 0.0117° | 1.5025e-01 | 0.58 | 0.40 | 285 | PASS |
| 4 | 30° | 160 | 97760 | -0.00139 | 36.9427° | 36.9373° | +0.0054° | 0.0059° | 9.7036e-02 | 0.63 | 1.20 | 2250 | PASS |
| 8 | 10° | 40 | 19640 | -0.00518 | 12.9959° | 12.9855° | +0.0104° | 0.0089° | 5.7304e-02 | — | — | 282 | PASS |
| 8 | 10° | 80 | 78640 | -0.00580 | 12.9919° | 12.9855° | +0.0064° | 0.0043° | 4.5502e-02 | 0.33 | 0.70 | 1421 | PASS |
| 8 | 10° | 160 | — | — | — | — | — | — | — | — | — | — | **WITHHELD(not run)** |
| 8 | 20° | 40 | 16640 | -0.00604 | 23.1885° | 23.1727° | +0.0158° | 0.0138° | 4.0657e-01 | — | — | 215 | PASS |
| 8 | 20° | 80 | 66560 | -0.00320 | 23.1811° | 23.1727° | +0.0084° | 0.0070° | 2.4300e-01 | 0.74 | 0.91 | 1306 | PASS |
| 8 | 20° | 160 | 266400 | (-0.00071) | (23.1769°) | 23.1727° | (+0.0042°) | (0.0034°) | (1.5632e-01) | — | — | 7200 | **WITHHELD(wall_clock)** |
| 8 | 30° | 40 | 10600 | -0.00497 | 34.1594° | 34.1378° | +0.0216° | 0.0257° | 8.6918e-01 | — | — | 92 | PASS |
| 8 | 30° | 80 | 42400 | -0.00284 | 34.1454° | 34.1378° | +0.0076° | 0.0101° | 6.3942e-01 | 0.44 | 1.51 | 867 | PASS |
| 8 | 30° | 160 | 169600 | -0.00092 | 34.1420° | 34.1378° | +0.0042° | 0.0044° | 4.5261e-01 | 0.50 | 0.86 | 4084 | PASS |

**The `M = 2`, `θ_c = 10°` shock-angle FAIL is a resolution effect, and is
recorded as a PASS at `nr = 160`.** That was the one question this goal existed
to settle, and the column settles it without touching the `0.5°` band and without
swapping the locator:

| `nr` | cells | `Δβ` | locator spread | `|Δβ|` halving ratio | P2 |
|---|---|---|---|---|---|
| 40 | 2 480 | **−0.8105°** | 0.2185° | — | **FAIL** |
| 80 | 9 920 | −0.2824° | 0.0765° | 2.87× | PASS |
| 160 | 39 680 | −0.0964° | 0.0267° | 2.93× | PASS |

Three things make this a resolution effect rather than a model error:

1. `|Δβ|` falls by a clean, *constant* factor per refinement — 2.87× then 2.93×,
   i.e. an observed order of **1.52 and 1.55**. A discretisation error converges;
   a wrong equation, a wrong hoop coefficient or a biased locator does not.
2. The `cfd_diag` locator's own column-to-column spread falls at the **same**
   rate (2.86×, 2.87×). At `nr = 40` the spread was 0.2185° and the error was
   0.81° — 3.7 spreads, so the FAIL was never locator noise; it was a real
   under-resolution of the weakest shock in the matrix (`p₂/p₁ = 1.29`). By
   `nr = 160` both have shrunk together.
3. The surface pressure in the same column converges independently and
   monotonically: `E_p = −0.01387 → −0.00778 → −0.00416`, ratios 1.78 and 1.87,
   an observed order of ≈ 0.9. Two independent measurements converging to the
   same reference is what rules out a coefficient error.

The `nr = 40` FAIL is **kept in the table**, not deleted: at that resolution the
gate genuinely fails, and that is the useful statement for anyone choosing a grid
for an `M ≈ 2`, slender-cone r–z run. The pass band is unchanged at `0.5°`.

**The `--no-hoop` control, at three `(M, θ_c)` pairs.** Same grid, same scheme,
`p/r` removed. This is the only direct check that the hoop source has the right
*magnitude* — gate 1's cancellation is near-exact for any `λ` close to 1 — so it
is run at three pairs rather than one, each against the hoop-on run on the
identical grid, so the two differ in nothing but the source term.

| `M` | `θ_c` | `nr` | hoop | `p_surf/p∞` | `E_p` | `β_num` | locator spread | density-residual reduction |
|---|---|---|---|---|---|---|---|---|
| 2 | 20° | 40 | on | 1.88533 | -0.01337 | 37.7015° | 0.0637° | +3.67 orders |
| 2 | 20° | 40 | **off** | **7.11460** | **+2.72322** | 50.0662° | 3.0068° | -0.32 orders |
| 2 | 20° | 160 | on | 1.90491 | -0.00344 | 37.8008° | 0.0060° | +3.56 orders |
| 2 | 20° | 160 | **off** | **7.09892** | **+2.71383** | 50.8663° | 2.9509° | -0.12 orders |
| 4 | 20° | 40 | on | 3.97304 | -0.00815 | 26.4975° | 0.0194° | +1.98 orders |
| 4 | 20° | 40 | **off** | **6.63956** | **+0.65754** | 29.2646° | 2.6132° | +1.66 orders |
| 8 | 30° | 40 | on | 24.67668 | -0.00497 | 34.1594° | 0.0257° | +1.42 orders |
| 8 | 30° | 40 | **off** | **29.78247** | **+0.20091** | 35.2409° | 0.0278° | +1.72 orders |

Reference values, all from `out/tm_self_check.log`:

| `M` | `θ_c` | cone `p_w/p₁` | 2-D wedge `p/p₁` | relieving ratio cone/wedge | no-hoop `p_surf/p∞` | × cone | × wedge |
|---|---|---|---|---|---|---|---|
| 2 | 20° | 1.91153 | 2.84286 | 0.672 | 7.11460 | 3.722× | **2.5026×** |
| 4 | 20° | 4.00618 | 5.21157 | 0.769 | 6.63956 | 1.657× | **1.2740×** |
| 8 | 30° | 24.80126 | 29.71273 | 0.835 | 29.78247 | 1.201× | **1.0023×** |

**Direction: toward the wedge and past it, but how far past depends on the pair.**
A finite-volume assembly over cylindrical faces computes

```text
(1/r) ∂(r(ρu_r² + p))/∂r  =  (1/r) ∂(r ρu_r²)/∂r  +  ∂p/∂r  +  p/r
```

while the radial momentum equation only contains the first two terms. So the
un-sourced discretisation is the correct equation **plus a spurious inward body
force `p/r`**; it is *not* the 2-D wedge system, which would be the cylindrical
divergence replaced by a Cartesian one. Removing the source squeezes the flow
onto the cone and raises the surface pressure — and the measured overshoot above
the wedge value collapses as the relieving effect itself collapses:
**2.50×** the wedge at `M = 2`, `θ_c = 20°` (relieving ratio 0.672),
**1.27×** at `M = 4`, `θ_c = 20°` (0.769), and
**1.0023×** at `M = 8`, `θ_c = 30°` (0.835) — that is, at the
strongest-shock pair the control lands on the 2-D wedge value to **0.2 %**.

That bears on an earlier claim in this file — twice. The *first* version of
this README predicted the control would move the surface pressure "toward the
2-D wedge value". A later version, with only the `M = 2`, `θ_c = 20°` pair
measured, recorded that prediction as **wrong** — it overshoots the wedge by
2.5×. With three pairs measured, the honest statement is narrower than either:
the prediction's *reasoning* was wrong (removing the source is not the same as
removing the relieving effect, and the algebra above is what decides it), but its
*number* is nearly exact at `M = 8`, `θ_c = 30°` and badly wrong at
`M = 2`, `θ_c = 20°`. A one-pair control could have been read as confirming
either story. Both earlier statements are left visible here rather than
overwritten, because the lesson is about the control, not about the wording.

**What the control pins.** Switching `λ` from 1 to 0 moves `E_p` by `dE_p/dλ`,
measured as the difference of the two runs:

| `M` | `θ_c` | `dE_p/dλ` (at `nr = 40`) | finest completed `\|E_p\|` | bound on `\|λ − 1\|` |
|---|---|---|---|---|
| 2 | 20° | 2.7366 | 0.00344 (`nr = 160`) | **1.3e-03** |
| 4 | 20° | 0.6657 | 0.00210 (`nr = 160`) | **3.2e-03** |
| 8 | 30° | 0.2059 | 0.00092 (`nr = 160`) | **4.5e-03** |

The sensitivity is **grid-insensitive**, which is what licenses pairing an
`nr = 40` sensitivity with a finest-grid `|E_p|`: at `M = 2`, `θ_c = 20°` it is
2.7366 at `nr = 40` and 2.7173 at `nr = 160`, 0.7 % apart.

It is **not** pair-insensitive: it falls by a factor
13 from `M = 2`, `θ_c = 20°` to `M = 8`, `θ_c = 30°`, because the hoop
term's leverage on surface pressure is largest exactly where the
three-dimensional relieving effect is largest. So the tightest bound this gate
gives is the slender, low-Mach one — `|λ − 1| ≲ 1.3e-03`, about
0.13 % — and the `M = 8`, `θ_c = 30°` pair bounds it to
`4.5e-03` (at `nr = 160`). All three are consistent with `λ = 1`, and the reported figure
for the hoop coefficient is the sharpest of them, with the other two recorded as
the check that its sign and order of magnitude hold across the matrix.

**A second signature, and it is not universal.** At `M = 2`, `θ_c = 20°` the
no-hoop run never reaches a steady state: its density residual *grows*
(-0.32 and -0.12 orders, against +3.6 with the source) and its
shock-locator spread is 3.0° rather than 0.006°. At `M = 4`, `θ_c = 20°` the
residual still reduces (+1.66 orders, against +1.98 with the source) with a
2.6° spread. At `M = 8`, `θ_c = 30°` the no-hoop run converges **as well as** the
sourced one (+1.72 orders against +1.42) with a locator spread of
0.0278° — a clean, steady, *wrong* answer, 20 % high in surface
pressure and +1.10° off in shock angle. So "the control also fails to
converge" is a property of the weak-shock pair and not of the control; the
quantitative `E_p` shift is the part of this check that is load-bearing at every
pair, and a reviewer should not rely on non-convergence as the tell.

**P1 surface pressure: PASS in all 25 completed cone cases, and converging in 8 of 9 columns.** `E_p`
is negative in every completed cone case of the record (not in the 80-cell repeats of 2026-12-31, see below) — the direction a captured shock's
smearing pushes it — ranging from 1.39 % (`M = 2`, `θ_c = 10°`,
`nr = 40`) down to 0.09 % at the finest grids, against the 2 % band.
In 8 of the 9 columns its size falls at every refinement, at an observed order of 0.8 to 1.6. The exception is `M = 8`,
`θ_c = 10°`: it grows from 0.52 % at `nr = 40` to 0.58 % at `nr = 80`, and there is no `nr = 160` case to show more.

**P2 shock angle: PASS in 24 of 25 completed cases**, the only exception being
the `M = 2`, `θ_c = 10°`, `nr = 40` rung discussed above. 21 of the 25 are inside
`0.07°` of the reference.

**P3 observed order on `L1_smooth`: reported, and it FAILS the weak `≥ 0.8` gate
on 6 of the 9 columns with a measurable order.**
Passing: `M = 2`, `θ_c = 10°` (1.44, 3-rung), `M = 2`, `θ_c = 20°` (1.17, 3-rung), `M = 2`, `θ_c = 30°` (0.92, 3-rung).
Failing: `M = 4`, `θ_c = 10°` (0.77, 3-rung), `M = 4`, `θ_c = 20°` (0.67, 3-rung), `M = 4`, `θ_c = 30°` (0.63, 3-rung), `M = 8`, `θ_c = 10°` (0.33, 2-rung), `M = 8`, `θ_c = 20°` (0.74, 2-rung), `M = 8`, `θ_c = 30°` (0.50, 3-rung). This is recorded as a FAIL of the declared weak gate, not
explained away, with two qualifications a reviewer should weigh:

* The `M = 8`, `θ_c = 10°` and `M = 8`, `θ_c = 20°` columns each give a single two-rung ratio (`nr = 40 → 80`), because their `nr = 160` rungs are WITHHELD (see below). A single ratio cannot be shown to be in the asymptotic range, so those are weak measurements of a weakly-gated quantity. The `M = 2`, `M = 4`, and `M = 8, θ_c = 30°` columns are three-rung, so their orders are not.

* `L1_smooth` is normalised by `p∞`, not by the local pressure, so at `M = 8`,
  `θ_c = 30°` (where `p_w/p∞ = 24.8`) an `L1_smooth` of 0.6 is a ~2.6 %
  *relative* field error — and the relative error does converge at about first
  order, as `E_p` in the same column shows. The low `ord(L1_smooth)` at high Mach
  is partly this normalisation interacting with the shock-position error, which
  is the pollution `P3` was deliberately weakened for. It is still below the band
  that was declared, so it is still a FAIL, and the `L1_smooth` definition is
  left exactly as declared.

**Where the runs ran, and one host that was not usable.** The `nr = 40` and
`nr = 80` rungs, and the `nr = 160` rungs of the `M = 2` column and of
`M = 4`, `θ_c = 30°`, were measured on macos-arm64-a and macos-arm64-b in the first pass. For
the second pass **macos-arm64-a was not usable**: `mac-run`'s health probe reported
`cargo -V failed/hung`, and a direct check showed this is not load — the box was
idle at load 1.6 — but the failure `mac-run`'s probe exists to catch. Every
*newly placed* user binary there hangs at `exec` with 0 % CPU and never emits a
line (a trivial `nr = 16` case sat for 60 s at `0.00s user` and wrote nothing),
while binaries already resident from earlier runs still ran. That is the wedged
code-signing-daemon state, and it needs a reboot of that machine, which is not
something this goal does. So every second-pass number is a **macos-arm64-b** number,
and wall-clock times are not comparable between the two passes to better than
the contention each saw on a shared host.

**The records predate the current scheme (note of 2026-12-31).** Second-order slopes are now limited so that face
states stay positive. Six `M = 8` cases were repeated with solver `43f9dd18` on `linux-x86_64`, on a machine that was
also doing other work, with a 7200 s limit for every case. The table above and the committed files are unchanged.

| `θ_c` | `nr` | record: wall s, verdict | repeat: wall s, verdict | README limit, s | repeat inside it? |
|---|---|---|---|---|---|
| 20° | 40 | 215, PASS | 705, PASS | 600 | no |
| 30° | 40 | 92, PASS | 241, PASS | 600 | **yes** |
| 20° | 80 | 1306, PASS | 4821, PASS | 1200–1800 | no |
| 30° | 80 | 867, PASS | 2003, PASS | 1200–1800 | no |
| 20° | 160 | 7200, WITHHELD | 7200, stopped, no verdict | 7200 | no |
| 30° | 160 | 4084, PASS | 7200, stopped, no verdict | 5600 | no |

- The four 40- and 80-cell cases pass both gates, with shock angles within 0.003° of the record. Only 30° at 40 cells
  finished inside the limit stated above.
- The surface-pressure error `E_p` changes sign at 80 cells: −0.32 % becomes **+0.29 %** at 20°, and −0.28 % becomes
  **+0.04 %** at 30° (band 2 %). At 40 cells it stays negative: −0.60 % becomes −0.83 %, and −0.50 % becomes −0.59 %.
- Both 160-cell cases were stopped at 7200 s and have no verdict, including 30°, which is recorded as PASS.
- **So of the five recorded PASS cases repeated here, only 30° at 40 cells is confirmed on the current scheme at the
  stated limits.** The other cases in the table above were not repeated.
- **With a limit of 28 800 s**, far outside the README limits and on the same shared machine, the 30° case at 160 cells
  finished and passes: `E_p` = −0.10 %, 29 359 steps as in the record, 26 878 s. The 20° case was stopped at 49 % of the
  march and has no verdict. The record and its verdicts stay as they are.
- The step counts of the four cases that finished within 7200 s are the same as in the record: the extra time is
  the machine's speed, not more steps.

**WITHHELD, with the reason.** Of the 27 ladder cases, 25 completed inside their
cap (24 PASS, 1 FAIL). The 2 that did not are listed individually, with how far
each got (`sweep.py` reports the same breakdown: `24 PASS, 1 FAIL, 2 WITHHELD (1 wall_clock, 1 not run)`):

* `M = 8`, `θ_c = 20°`, `nr = 160` — **stopped by its 7200 s cap** on macos-arm64-b (`aarch64-apple-darwin`, release) at `t = 0.6446` of `0.7500` (86 % of the declared march, 34 817 steps, 266 400 cells). Its partial numbers are in `out/cone_m8_t20_n160.json` with `stop_reason = wall_clock`; per the declared protocol a capped run is never a PASS, so it is WITHHELD and **not** counted above, and shown in parentheses in the table. At the measured rate (`1.29e6` cell-steps/s on Apple M6) the full march requires ~8 380 s (~2.33 CPU-hours serial).
* `M = 8`, `θ_c = 10°`, `nr = 160` — **not run.** See the cost arithmetic below.

The arithmetic that decides this is worth writing down, because it is the reason
and not an excuse. The work in a case is `cells × steps`, and on this grid
`cells = nr²·L/H` while `steps ≈ t_end/Δt ∝ nr/(M·H)`, so a case costs
`∝ nr³/(M·H²)` with `H = 1.5(tan β_ref − tan θ_c)` the outer-boundary offset.
`H` collapses as `M` rises (0.645 at `M = 2`, `θ_c = 10°`; 0.0814 at `M = 8`,
`θ_c = 10°`), because the shock lies down against the cone — so the sheared
domain needs 1 965 axial cells at `M = 8`, `θ_c = 10°`, `nr = 160`.
Measured on these Macs, the solver sustains roughly `7e5`–`2.5e6` cell-steps/s
per core depending on how many cases share the box; `M = 8`, `θ_c = 10°`,
`nr = 160` is `3.1e5 cells × 6.1e4 steps ≈ 1.9e10` cell-steps, i.e. **2–7
CPU-hours in a single serial case**. That does not fit a 3-hour goal no matter
how many Macs are used, because a case does not parallelise. `M = 8`, `θ_c = 10°`, `nr = 160` was therefore not started rather than left to burn a core to no result,
and a follow-up goal carries both remaining `M = 8`, `nr = 160` cases.

**Cross-platform repeatability, for free.** The `M = 2` and `M = 4` `nr = 40`
cases were re-run here on `aarch64-apple-darwin` having previously been measured
on `x86_64-linux` (linux-x86_64). `M = 2`, `θ_c = 10°`, `nr = 40` reproduces
`E_p = −0.01387`, `Δβ = −0.8105°`, spread `0.2185°`, `L1_smooth = 1.5019e-3` —
identical to the committed Linux figures in every digit printed. So the FAIL
being investigated is not a platform artefact, and nothing in this gate is
sensitive to FMA contraction or libm differences at the precision reported.

**Honest weaknesses.**

* **The reference is self-checked only.** It is an ODE this repository
  integrates, from Taylor & Maccoll (1933) in the form and with the integration
  constants of J. D. Anderson, *Modern Compressible Flow*, 3rd ed.: the
  conical-flow equation and the shock-angle iteration from §10.4, the post-shock
  initial condition from the oblique-shock relations §4.3 (eq. 4.9 for `p₂/p₁`,
  eq. 4.10 for `ρ₂/ρ₁`, eq. 4.11 for `M_{n2}`) and the θ–β–M relation §4.4
  (eq. 4.17); the hoop term's provenance is §6.3 and Toro, *Riemann Solvers*,
  3rd ed., §17.1. It is validated against *its own* analytic limits and two
  textbook inequalities (`--self-check`: RK4 step-size convergence to `1e-7`
  relative, the `θ_c → 1°` Mach-angle limit, cone-below-wedge at all nine
  pairs) — and **not** against an independent tabulation. The tabulation that
  would settle it is Sims, *Tables for Supersonic Flow around Right Circular
  Cones at Zero Angle of Attack*, NASA SP-3004 (1964), and **that document was
  not read**; it is known here only as a reference in other papers. So the chain
  "solver → ODE → textbook" is closed, but the link
  "ODE → independently tabulated numbers" is not, and a sign or constant error
  shared between this integration and the two inequalities it is checked against
  would survive. This is the single biggest weakness of gate 2 and a follow-up
  goal carries the table cross-check.
  * One thing *was* checked: Anderson, *Hypersonic and High-Temperature Gas
    Dynamics*, 2nd ed. (AIAA, `doi:10.2514/4.861956`), of which only the sections
    cited here were read. Its **§14.8 "Equilibrium Conical Flow"** states the same
    five-step shock-angle iteration used here (assume `β`; oblique-shock the free
    stream; RK-march in `Δθ` *from the shock*; check `V_θ = 0` at `θ_c`; iterate)
    and points to Chapter 10 of *Modern Compressible Flow* for the
    calorically-perfect Taylor–Maccoll equation. It also gives the equations
    themselves, which `taylor_maccoll.rs` now cites by number: **Eq. (14.59)**
    `V_θ = dV_r/dθ` and **Eq. (14.64)**, which the book states for an
    equilibrium gas and itself calls "the high-temperature analog of the classic
    Taylor–Maccoll equation for the conical flow of a calorically perfect gas",
    pointing to Chapter 10 of *Modern Compressible Flow* for that special case —
    the one integrated here. (14.64) is identical to the code's `rhs` up to
    negating numerator and denominator together; plus oblique-shock
    **Eqs. (2.1)/(2.3)/(2.5)** and the exact θ–β–M relation **Eq. (2.16)**. That corroborates the **procedure and the equations** against
    a second primary source, and it is the one whose cited pages were read here.
  * It still corroborates no **number**. The cone results in that book are
    plotted, not tabulated (**Figs. 14.20–14.22**, `p_c/p₁`, `ρ_c/ρ₁`, `T_c/T₁`
    against `M₁ sin θ_c`), so no digit can be read off them. What the book *does*
    supply is the provenance of the missing tables: Sims, NASA SP-3004 (1964) is
    its reference **[18]**, cited in the Chapter 5 waverider discussion
    (Fig. 5.61, p. 255) as the tabulation of exactly this flowfield, alongside
    Kopal (1947) as **[17]**. So the citation chain *to* the tables is verified;
    the numbers in them are not.
  * A third source was checked for a usable number and has none either:
    Wright et al., *Numerical and Experimental Investigation of Double-Cone
    Shock Interactions*, AIAA J. 38(12):2268–2276 (2000), `doi:10.2514/2.918`,
    computes its inviscid first-cone surface pressure "by numerical integration
    of the Taylor–Maccoll equation" and uses it as its own theoretical
    reference — but shows it only as a curve in its Figs. 3, 6 and 13, for
    nitrogen at the LENS conditions of its Table 1, so not as digits and not at
    `γ = 1.4`. That corroborates that this ODE is the standard reference
    solution for exactly this measurement, and again supplies no number.
  * **Correction to an earlier version of this README**, which cited "§14.6" and
    "Figs. 4.9, 4.10". Both were wrong: the section is §14.8 and the cone figures
    are 14.20–14.22. Corrected here against the pages themselves rather than
    left to stand.
* **`M = 8`, `θ_c = 10°` and `M = 8`, `θ_c = 20°` are two-rung ladders**, so their
  observed orders are single ratios of unproven asymptoticity. See WITHHELD
  above.
* The sheared grid is uniform in `(x, y)`, so cells near the apex are the same
  size as cells at the outflow while the flow structure there is `L/z` times
  finer. The apex is a genuine singularity of conical flow and is never resolved;
  that is why every measurement is restricted to `z/L ∈ [0.5, 0.9]`.
* Inviscid. A real cone's boundary layer raises the surface pressure slightly
  through displacement. The comparison is with the inviscid ODE, so it is
  self-consistent, but it is not a comparison with experiment.
* Serial only (see `cfd_axisym::mesh` on scope). The r–z cost is the point, so
  this has not usually been the binding constraint — but it *is* what keeps the
  last 2 `nr = 160` cases out of reach, since a single case cannot be
  split across cores, so "serial only" has cost this gate something concrete.
* The `--no-hoop` control is now at three `(M, θ_c)` pairs, not one, but its
  sharpness is strongly pair-dependent: `dE_p/dλ` falls by more than a factor
  ten from `M = 2`, `θ_c = 20°` to `M = 8`, `θ_c = 30°`, so the quoted ~0.13 %
  bound on `λ` comes from one pair and the high-Mach pairs bound it only to the
  0.32–0.45 % level. All three are at `θ_c ∈ {20°, 30°}` and only one of them has an
  `nr = 160` partner, so the control is not a grid-converged measurement at the
  two new pairs.

## Gate 3 — under-expanded jet Mach-disk standoff, r–z vs 3-D quarter domain

**WITHHELD.** Not run. The r–z and 3-D-quarter-domain cross-check of Mach-disk
standoff at a shared pressure ratio and resolution was scoped for this directory
and is not here: it needs a *position-dependent* inflow patch (a nozzle exit
occupying part of one boundary), which `cfd_boundary::BoundaryCondition` cannot
express — its contract is `ghost(interior, side, eos)`, with no face position —
so it needs either a new positional-BC seam or an example-local `Boundary`-phase
system. That is a design decision about a shared trait, not something to decide
under a time cap, and the 3-D half of the comparison is the expensive half.
Recorded as a follow-up goal rather than rushed. Nothing in this directory claims
or implies that cross-check has been made.

## Reproducing

```sh
cargo build --release --example bench_axisym_freestream --example bench_axisym_cone
python3 examples/bench_axisymmetric/sweep.py            # runs everything, writes plots/
```

`sweep.py` regenerates `out/*.json`, `out/*.log` and the committed plots, and
prints the PASS/FAIL table. Individual cases:

```sh
./target/release/examples/bench_axisym_freestream
./target/release/examples/bench_axisym_cone --self-check
./target/release/examples/bench_axisym_cone --mach 4 --theta-deg 20 --nr 80 \
    --flux muscl_hllc --json out/cone_m4_t20_n80.json
./target/release/examples/bench_axisym_cone --mach 4 --theta-deg 20 --nr 80 --no-hoop   # control
```

`examples/bench_axisymmetric/run_cases.sh <jobs> <mach:theta:nr> ...` runs a
subset in parallel on one host; the ladder is embarrassingly parallel across
cases.

## Promotion

`cfd_axisym::mesh::AxisymmetricMesh`'s cylindrical volumes and face areas are
generic mesh metrics, not CFD. Under the FIELD rule ("useful for me, and useful
for someone else") they belong in `field_core`: a conduction / material-response
tier solving `ρc ∂T/∂t = (1/r)∂(r k ∂T/∂r)/∂r + ∂(k ∂T/∂z)/∂z` on a heat-shield
cross-section needs the identical `2π r̄` volumes and areas, and so would an
axisymmetric FEM tier — that is the named second consumer. They are implemented
here instead because it turned out **no FIELD change was needed at all**, and a
benchmark PR that also moves a cross-repo pinned dependency is two changes rather
than one. The move is a follow-up.
