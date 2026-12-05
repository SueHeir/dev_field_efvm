# bench_shu_osher — Mach 3 shock into a sinusoidally perturbed density field

Shu & Osher (1989), Example 8: the "shock / entropy-wave interaction" problem.
A Mach 3 shock runs rightwards into a gas whose density carries a sine wave.
The shock processes the wave into two families of post-shock structure, and the
test is whether a scheme can carry fine smooth structure through a strong shock
without smearing it away.

**Result on the four-rung ladder: 32 of 38 checks PASS.** The amplitude gate
that the first, single-resolution landing recorded a FAIL against now **passes
at every rung** — against an *independent* third-order ENO reference, not
against a fine grid of the solver under test — and the loss it measures is a
clean power law in the mesh. The six checks that do not pass are three
genuinely new findings, each recorded rather than banded away:

* **G5 (phase) FAILs at N = 200, 800 and 1600** and passes only at N = 400, the
  resolution the single-resolution landing gated. The phase error is roughly
  constant in *radians* (0.09–0.15 rad over the three finest rungs) and the band
  was declared in *cells*, so refining the mesh tightens the band faster than it
  reduces the error. §7.3.
* **G2 (pre-shock stationarity) FAILs at N = 200.** The window's left margin is
  declared in physical units (0.25), which is 5 cells at N = 200, and the shock
  is captured over a measured 4.75 cells there, so the window's left edge sits
  inside the front's foot. The error decays 25× per cell away from that edge.
  Not a solver defect; a resolution-dependent defect in the *window*. §7.4.
* **G13/G14 (the loss-mechanism separation) FAIL as declared** — because the
  ageing control held at the single age `t_reference` destroys **3.1×** more of
  the wave than the shock problem loses in total. The wave train the gate fits
  is not all one age: its ages run from 0.135 to 1.691. The **age-matched**
  decomposition, reported and not gated, settles the question the gate was built
  for: ageing accounts for **f_age = 1.18 / 1.08 / 0.99 / 0.98** of the whole
  log-loss at N = 200/400/800/1600, i.e. essentially all of it, and shock
  transit for nothing measurable. §10.

| | |
|---|---|
| Evidence tier | **T1** — G4/G5 against an independent third-order ENO reference; G1/G2/G3/G12 analytic |
| Ladder | N = 200, 400, 800, 1600 on x ∈ [−5, 5], all gated, PASS/FAIL per rung |
| Independent reference | third-order ENO + Roe + characteristic-wise reconstruction, N = 6400, `eno3_reference.rs` — links **none** of the crates under test (§9.1) |
| Scheme under test | MUSCL + minmod + HLLC + SSP-RK3, CFL 0.4 |
| Amplitude retention | 0.0161 / 0.1088 / 0.4154 / 0.7881 — monotone, and both fine rungs beat the 0.109 baseline |
| Measured loss exponent | L(N) ∝ N^−**1.369**, fit rms 0.171 in ln L over three octaves (G8) |
| Reference's own order | **2.998** on a smooth entropy wave (G11); amplitude converged to 0.18 % between N = 3200 and 6400 (G10) |
| Overall | **FAIL** (6 of 38; see the three findings above) |
| Hosts | elizabeth-hpc, x86_64-linux (whole ladder in 32 s; ENO N = 6400 in 37 s). Whole ladder **regenerated** on both Mac minis, aarch64-apple-darwin: all 38 verdicts and every printed digit hold, one round-off line of 71 moves — §9.2, §9.3 |

![density at t = 1.8](plots/shu_osher_density.png)

---

## 1. Running it

```
# the whole ladder on the Macs concurrently, then reduce and re-check
# (11 independent jobs: 4 rungs, 2 extra capture-width arms, 6 ageing controls
#  in one job, the ENO reference at 6400 plus its 3200/1600 convergence runs,
#  and the ENO order test)
$BENCH_PYTHON examples/bench_shu_osher/sweep.py --run

# re-derive every verdict and the plot from committed data, no Mac, no solver
$BENCH_PYTHON examples/bench_shu_osher/sweep.py

# the Rust gate, independently
cargo run --release --bin bench_shu_osher -- \
    examples/bench_shu_osher/config.toml --gate
```

`sweep.py` with no flags needs only what is committed in `reference/`, so the
figure and the PASS/FAIL table rebuild on any box. `--gate-log` refreshes
`data/gate.log`, the verbatim stdout of the Rust gate: that file is not a
convenience copy, it is the evidence `bench.toml` reads this benchmark's row in
[`../VALIDATION.md`](../VALIDATION.md) out of, each number beside the band
printed on the same line, so the index cannot quote a value the gate did not
produce. The verdict table needs
nothing but the standard library; only the **plot** needs `matplotlib`, and if
it is missing the script says so and still prints every verdict. On
elizabeth-hpc the interpreter that has it is `$BENCH_PYTHON`
(`~/.venvs/bench/bin/python3`, set by `~/projects/.build-env`); the system
`python3` does not, so `python3 sweep.py` re-checks but silently skips the
figure.

Both cases are dispatched as `mac-run --host auto`, not pinned to a named Mac,
so the sweep still completes when one mini is down — which it was for this
commit's run: mini-1 was answering ssh but hanging every binary at
`_dyld_start`, the known wedged-launcher state, so both cases ran on mini-2.

`main.rs` is clean under the repo's pinned clippy gate
(`cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings`, plus
CI's four named `-A`s). It was not when this branch was first written: the gate
landed on `main` in `94edd62` while the branch was parked, and it caught two
lints here, a `needless_range_loop` in the wave fit's Gauss–Jordan elimination
and a `print_literal` in the verdict table's header. Both are fixed rather than
allowed. The first is *not* fixed the way clippy suggested — its `iter_mut()`
form cannot express an elimination that reads one row while writing another —
so the pivot row is copied out instead, and the gate was re-run afterwards to
show that all nine verdicts and every reported number are unchanged to the last
printed digit. Re-run again on mini-2 after merging `main` @ `9d2bc18` into
this branch, over the whole workspace and all targets: **exit 0**.

The gate arithmetic exists **twice**, once in `main.rs` and once in `sweep.py`,
as two independent implementations. The Rust binary writes raw per-cell numbers
and **no verdict**; the Python writes verdicts. A bug in one reduction cannot
pass a gate by also writing its own pass. They currently agree digit for digit.

Every case carries a wall-clock cap (`--max-secs`). A run that hits it stops
where it is, records `stop_reason = "wall_clock_cap"`, and exits 3; gate **G7**
then reports **INCOMPLETE**, which is not a PASS. A truncated run can never be
read as a success.

This path is **exercised, not just asserted**. Forcing a truncation on mini-2,
by asking for N = 6400 and allowing it three seconds (verbatim transcript, re-run
on this commit against `main` @ `9d2bc18`):

```
$ ./target/release/bench_shu_osher config.toml --case muscl_rk3:6400 \
      --out-dir examples/bench_shu_osher/trunc_out --max-secs 3.0
case N=6400: steps=541 t_final=0.070815 stop=wall_clock_cap wall=3.0s \
    min_rho=8.0000e-1 min_p=1.0000e0 host=Elizabeths-Mac-Mini-2.local
INCOMPLETE: stop_reason = wall_clock_cap (not a PASS); wrote no \
    muscl_rk3_N6400.csv and no muscl_rk3_N6400.json
$ echo $?
3
$ ls -A examples/bench_shu_osher/trunc_out/
$                                      # empty: nothing was written
```

`t_final = 0.0708` of the required 1.8 — the run is 4% done — and it exits 3.
This is the one number in this README that is *not* expected to reproduce
exactly: a wall-clock cap stops at whatever step the clock falls on, so
`steps` and `t_final` move with how loaded the Mac is (538 / 0.070419 on an
earlier run of the identical command, 541 / 0.070815 here). The exit code, the
`stop_reason` and the empty output directory do not move, and they are what the
guarantee rests on.

Two independent things stop that being read as a pass. First, **it writes no
`.csv` and no `.json` at all**, so a capped run cannot become reference data by
accident; feeding `--reduce` that directory fails loudly rather than quietly
reducing a 4%-complete field:

```
$ ./target/release/bench_shu_osher config.toml --reduce \
      --out-dir examples/bench_shu_osher/trunc_out --ref-dir /tmp/so_r
thread 'main' panicked at examples/bench_shu_osher/main.rs:432:29:
cannot read .../trunc_out/muscl_rk3_N12800.csv: No such file or directory
$ echo $?
101
```

Second, belt and braces: even if a `stop_reason` other than `reached_t_final`
did reach the gate in a JSON, **G7** reads it and reports **INCOMPLETE**, which
counts as a failed check in `OVERALL`.

## 2. Where the numbers come from — and one discrepancy in the source

Every number in `[problem]` is from the primary source, not from the fleet's
`benchmarks.csv` (row V04):

> Shu, C.-W. and Osher, S., *Efficient Implementation of Essentially
> Non-Oscillatory Shock Capturing Schemes, II*, ICASE Report No. 88-24 /
> NASA CR-181656 / NAS 1.26:181656, April 1988. NTRS ID 19880014833.
> Published as *J. Comput. Phys.* **83**(1):32–78 (1989),
> DOI 10.1016/0021-9991(89)90222-2.

| quantity | value | where in the source |
|---|---|---|
| initial condition (5.11) | ρ,u,p = 3.857143, 2.629369, 10.33333 for x < −4; ρ = 1 + ε sin 5x, u = 0, p = 1 for x ≥ −4 | eq. (5.11), **printed p. 22** |
| shock Mach number | 3 | "a moving Mach = 3 shock interacting with sine waves in density", **printed p. 22** |
| γ | 1.4 | Example 6, eq. (5.8a,b), **printed p. 20**; Example 8's figures are captioned "(5.8a,b)–(5.11)" |
| output time | t = 1.8 | captions of Figures 46–52, **printed p. 31** |
| domain | x ∈ [−5, 5] | x axis of Figures 46–52, **printed pp. 54–57** |
| ε | **0.2** | **Figure 46, printed p. 54** — *not* the text; see below |

**A caveat the reviewer should know about.** The JCP article itself is paywalled
and is **not** in the fleet's `nas_pdfs`/`nas_txt` mirror, although
`acquisition_status.md` lists it as saved; the path it names
(`complete/papers/scidb_10.1016_0021-9991_89_90222-2.pdf`) is not present on
either NAS mount. What was read instead is the authors' own ICASE/NASA
technical-report version of the same work, which NTRS serves free. Page numbers
above are that report's printed page numbers. A follow-on goal should confirm
them against the JCP pagination (pp. 32–78) if the article is ever obtained.

**How the printed page numbers were checked.** The report's printed number is
centred at the top of each page as `-NN-`, and the scanned PDF carries four
front-matter pages, so printed = (0-based PDF index) − 4. That offset is
verified at five independent points rather than assumed; the table of what is
actually on each of them is in **§9, "Provenance of the paper citations"**,
and it was re-checked against a freshly downloaded PDF for this commit.

An earlier revision of this README cited eq. (5.11) as printed p. 23. That was
off by one: printed p. 23 (PDF index 27) is where Example 9's equations begin.
Corrected here, in `config.toml`, `main.rs`, the digitizer and the
`VALIDATION.md` row. Reproduce the check with:

```
uv run --quiet --with pypdf python -I -c "
import pypdf; r = pypdf.PdfReader('ntrs_19880014833.pdf')
print(r.pages[26].extract_text()[:400])"
```

**The source contradicts itself about ε.** Equation (5.11) writes
ρ = 1 + ε sin 5x, and the sentence immediately under it says *"We take
ε = 0.1."* The figure that same sentence points at — Figure 46, "the results are
in Figures 46–52" — plots a pre-shock wave of amplitude 0.2.

Rather than pick by authority, `reference/digitize_fig46.py` measures the
figure: it renders the scanned page, finds the plot frame from its own axis
lines, traces the centre line of the pre-shock wave over x ∈ [2.9, 4.9] (clear
of the shock at x ≈ 2.39), and least-squares fits ρ = c₀ + A cos kx + B sin kx:

```
k fixed at 5 :  mean 0.9844   amplitude 0.1873   (A 0.0091, B 0.1871)  rms 0.0336
k free       :  mean 0.9830   amplitude 0.1874   k 5.140               rms 0.0321
```

The mean is 1 to within 1.6%, the wavenumber is 5 to within 2.8%, the cosine
coefficient is ≈ 0 and the sine coefficient carries the whole amplitude — the
figure is ρ = 1 + 0.2 sin 5x. ε = 0.1 is excluded by a factor of two. **This
benchmark uses ε = 0.2**, on the authority of the paper's own figure, which also
happens to be what the subsequent literature uses. The discrepancy is recorded
rather than quietly resolved.

## 3. The bands were fixed before the first run

Every band lives in `config.toml` and was committed by the branch's first
commit, *"declare the problem and every pass band before running anything"*,
*before* any case had been run. No band has been touched since. In particular
the band that fails has not been widened, and the gated resolution has not been
moved to one that passes.

`config.toml` has had exactly one edit after that commit: the `p. 23` → `p. 22`
page-citation fix in its header **comments** (§2). No key, value or band
changed. **Check it mechanically** rather than taking this paragraph's word for
it — this prints every non-comment line that has changed in `config.toml` since
the bands were declared, and prints nothing:

```sh
git diff $(git log --format=%H \
      --grep='declare the problem and every pass band' \
      -- examples/bench_shu_osher/config.toml) \
    -- examples/bench_shu_osher/config.toml \
  | grep -E '^[+-]' | grep -vE '^[+-]#|^(\+\+\+|---)'
```

The commit is looked up by its *subject*, not by a SHA, because this branch is
rebased onto `main` before it lands and every SHA in it changes when it is. An
earlier revision of this README cited a SHA and was stale within a day.

## 4. Set-up, and why the boundaries are harmless

One-dimensional tube, one cell thick, `ng = 2`, cubic cells, slip walls on the
transverse faces (the state is y/z-uniform, so nothing crosses them).

* **x = −5**: supersonic inflow holding the paper's left state. It really is
  supersonic — u₂/a₂ = 2.6294/1.9367 = 1.358 — so prescribing all five variables
  is well posed.
* **x = +5**: zero-gradient. The pre-shock gas is at rest, so this is not
  literally supersonic outflow. What makes it harmless is a timing argument: the
  fastest leftward acoustic signal that the boundary can launch travels at
  a = √(γp/(1−ε)) = 1.3229, the shock travels at s = 3.5496, and they meet at
  t = (5 − (−4))/(s + a) = **1.847 > 1.8**. The boundary cannot reach the shock
  before the output time. `main.rs` asserts this at run time rather than
  trusting this paragraph, so changing the domain or ε re-checks it.

This is very likely why Shu & Osher chose [−5, 5] and t = 1.8.

## 5. The exact references

Everything gated against a closed form is derived in `Exact` (and again,
independently, in `sweep.py`). Nothing in it is measured or fitted.

**Jump relations.** For a shock of Mach number M running rightwards into
(ρ₁, 0, p₁), with a₁ = √(γp₁/ρ₁) and s = M a₁:

    ρ₂ = ρ₁ (γ+1)M² / ((γ−1)M² + 2)
    p₂ = p₁ (2γM² − (γ−1)) / (γ+1)
    u₂ = s (1 − ρ₁/ρ₂)                     [mass conservation in the shock frame]

At M = 3, γ = 1.4 this gives ρ₂ = 3.857142857, u₂ = 2.629368792,
p₂ = 10.333333333, s = 3.549647870 — which is **gate G1**: the paper's printed
(5.11) left state reproduces these to 3.2 × 10⁻⁷, i.e. to its own 7-figure
rounding.

**Shock trajectory (G3).** Two exact-RH models bracket it.
*Planar*: x = −4 + s t = 2.389366, which ignores the perturbation.
*Frozen-Mach*: the shock pressure ratio p₂/p₁ fixes M — the relation above does
not involve ρ — so a shock driven by a fixed left state keeps M = 3 while its
*speed* M√(γp₁/ρ_up(x)) tracks the upstream density it is eating. Integrating
dx/dt = 3√(γ·1/(1 + 0.2 sin 5x)) from x = −4 by RK4 gives **x = 2.415076**.

The frozen-Mach model *assumes* the shock pressure ratio stays at its initial
value, which post-shock waves perturb; it is a model, not a theorem, and the
band says so. The band is

    |x_measured − x_frozen|  ≤  |x_frozen − x_planar| + 3·dx
                             =  0.02571 + 0.075 = 0.10071

— the honest spread between the two exact-RH models, plus three coarse cells of
shock-capturing smear. Measured: 2.40281, i.e. 0.0123 off, and it sits *between*
the two models, which is what it should do.

**Pre-shock stationarity (G2).** Ahead of the shock the exact solution for all
time is the initial condition, unchanged. With u ≡ 0 and p ≡ 1 uniform,
ρ_t = −(ρu)_x = 0 and the momentum and energy residuals vanish identically, so
the non-uniform density simply sits there. The band is therefore a *round-off*
band (10⁻¹⁰), not an accuracy band. Measured: 1.1 × 10⁻¹³ in ρ, 7.3 × 10⁻¹⁴ in
u, 1.4 × 10⁻¹³ in p. This is the strongest independent check in the set: it
would catch a flux function that leaks mass across a contact, a reconstruction
that is not free-stream preserving, or a BC that radiates into the domain.

## 6. Two wave families, not one

This is the part that is easy to get wrong, and the first version of this gate
did get it wrong.

The shock does not leave *one* wave train behind it. As it swallows the upstream
sine wave it continuously emits, at the same temporal period T = λ_up/s:

* an **entropy** train, advecting with the fluid at c = u₂ = 2.6294;
* a **backward-running acoustic** train, at c = u₂ − a₂ = 0.6927.

(The forward acoustic family, at u₂ + a₂ = 4.566, moves faster than the shock
and so cannot persist behind it — it is absorbed at the front.)

A train emitted by a source moving at s and travelling at c has wavelength
|c − s|·T, so

    k = k_up · s/(s − c)

With c = u₂ this is k_up·ρ₂/ρ₁ = **19.2857** (λ = 0.3258): the entropy wave is
compressed by exactly the density ratio, which is the Lagrangian compression
across the shock and a useful consistency check on the formula. With c = u₂ − a₂
it is **6.2123** (λ = 1.0114).

Both families occupy the gate window simultaneously: the entropy train spans
[−4 + u₂t, −4 + st] = [0.733, 2.389], and the acoustic train spans
[−4 + (u₂−a₂)t, −4 + st] = [−2.753, 2.389]. You can see both in the figure: the
long saw-tooth waves that fill the whole post-shock region are acoustic, and the
tight spikes crowded against the shock are entropy waves riding on top of them.

**Fitting one mode does not measure the entropy wave.** A four-parameter fit at
k = 19.2857 alone leaves an rms residual of 0.144 against a claimed amplitude of
0.633 — the "measurement" is mostly unmodelled acoustic signal. The gate
therefore fits both families at once,

    ρ ≈ c₀ + c₁(x−x̄) + Aₑcos(kₑx) + Bₑsin(kₑx) + Aₐcos(kₐx) + Bₐsin(kₐx)

which drops the residual to 0.054. **Both wavenumbers come from the jump
relations; neither is fitted**, and the window is computed from exact-RH
quantities only — from the contact at −4 + u₂t plus a margin, to the frozen-Mach
shock position minus a margin — so the gated run and the reference are fitted
over the identical interval, never over a window derived from their own data.

For the record, the correction did **not** move the verdict (amplitude ratio
0.1075 one-mode, 0.1089 two-mode). It was made because the one-mode number was
meaningless, not because it was inconvenient.

The acoustic amplitude (gated 0.193, reference 0.221 — a ratio of 0.87) is
reported but **not gated**: no band for it was declared before the run, so
gating it now would be fitting a band to a result.

## 7. What the ladder measured, and what failed

### 7.1 The amplitude gate now passes, at every rung

```
   N    ppw  retention   L_tot  band on retention            verdict
 200   6.52     0.0161  4.1316  [0.0000, 0.1090]             PASS
 400  13.03     0.1088  2.2182  [0.0119, 0.3302]             PASS
 800  26.06     0.4154  0.8786  [0.1090, 0.8706]             PASS
1600  52.13     0.7881  0.2381  [0.3302, 0.9828]             PASS
G8   p = 1.3687   in [1.00, 3.00]        measured loss exponent
G8   rms = 0.1711 <= 0.35                single power law over three octaves
G9   0.0161 < 0.1088 < 0.4154 < 0.7881   retention rises with N everywhere
G9   N800 = 0.4154, N1600 = 0.7881       both beat the 0.109 baseline
```

`ppw` is points per *post-shock* wavelength: λ₂ = 2π/k₂ = 0.325795 over the
rung's dx. `L_tot = −ln(retention)` is the log-decrement the band is declared as
a rate in (§3, `config.toml`).

Two things in that table matter more than the four PASSes.

**The denominator change moved nothing.** The single-resolution landing measured
retention **0.1089** at N = 400 against a fine grid of the solver under test
(MUSCL at N = 12800, block-averaged ×32). Against the *independent* third-order
ENO reference at N = 6400 the same rung measures **0.1088**. The two references
disagree about the converged entropy amplitude by 0.1 % (0.63423 vs 0.63500 over
the identical window), so the self-reference was not flattering the solver — it
simply could not have *failed* to flatter it, which is why it had to go.

**The loss is a power law, with a measured exponent.** `config.toml` declared,
before any rung ran, that p must lie in [1, 3]: p = 3 if the limiter never
activates (a formally second-order upwind scheme damps a mode by O((k dx)⁴) per
step over O(1/dx) steps), p = 1 if minmod clips at every crest (first order at
an extremum, O((k dx)²) per step). The measurement is **p = 1.369**, with an rms
residual of 0.171 in ln L across three octaves — so minmod is clipping most but
not all of the time, and a single power law describes all four rungs. That is
the number the first landing could not produce and the one that makes the band
a rate instead of an assertion.

### 7.2 The band is wide at the rungs far from the anchor, and that is honest

The G4 band at N = 1600 is [0.330, 0.983] — a factor of three. It has to be:
it is one calibration point (0.109 at N = 400) propagated three octaves under a
bounded exponent, times a factor-of-two tolerance each way. Part of that
tolerance is now doing a job it was declared for in the abstract and needed in
the concrete: the anchor was measured against the *superseded* self-reference,
so the band has to absorb a change of denominator. (It turned out to absorb
0.1 %.) The **tight** gate on the shape of the curve is G8, which the wide
per-rung envelope cannot substitute for. §8 records the looseness as a weakness.

### 7.3 FINDING: the phase band cannot be declared in cells

```
   N   phase error        band             verdict
 200   1.0887 cells (1.04984 rad)   <= 0.50 cells   FAIL
 400   0.1165 cells (0.05615 rad)   <= 0.50 cells   PASS
 800   0.6227 cells (0.15011 rad)   <= 0.50 cells   FAIL
1600   0.7575 cells (0.09131 rad)   <= 0.50 cells   FAIL
```

The single-resolution landing measured 0.11 cells at N = 400 and this goal
re-declared the band in cells — "the wave train must sit in the right place to
within half a cell" — on the reasoning that a band in cells applies unchanged at
every rung. It does not, because the error does not scale with dx. Over the
three finest rungs the error in *radians* is 0.056, 0.150, 0.091: no trend, and
consistent with a phase offset the scheme does not remove by refining. Dividing
a roughly constant radian error by a shrinking dx makes the measured number in
cells *grow*, so the band tightens faster than the error falls.

The N = 400 PASS was therefore not representative, and the band is wrong rather
than the solver. The band is **not** widened here — the rules of this repo
forbid that — and the FAIL stands at three of four rungs. What the right band
is cannot be settled from this data: 0.15 rad at N = 800 against 0.09 rad at
N = 1600 is not enough points to separate "constant" from "slowly falling", and
the fit window's own left edge moves relative to the wave by less than a cell.
A FOLLOWUP proposes re-declaring it in radians against a measured rate, on a
ladder that includes N = 3200.

### 7.4 FINDING: a margin in physical units is not resolution-independent

G2 asks that the pre-shock field be frozen to round-off: ahead of the shock
u = 0 and p = const, so ρ_t = −(ρu)_x = 0 identically and a well-formed scheme
preserves the initial sine exactly. It holds to 2.2e−16 at N = 800 and 1600 and
to 1.4e−13 at N = 400 — and fails at **1.4e−6** at N = 200.

That is not a drift. Sorting the window's cells by error gives
1.38e−6, 5.50e−8, 2.16e−9, 8.41e−11, 3.25e−12 at x = 2.675, 2.725, 2.775,
2.825, 2.875 — a factor of ~25 per cell, decaying away from the window's **left
edge**, which is where the shock is. The window starts at the measured shock
position plus `preshock_margin_shock = 0.25`; at N = 200 that is 5 cells, and
the shock's measured 10 %–90 % capture width at N = 200 is **4.75 cells**. The
margin does not clear the front.

So the gate is measuring the exponential foot of the captured shock, not a
failure to preserve the pre-shock state. The band (a round-off band) is left
exactly as declared and the FAIL is recorded; the fix is to declare the margin
in cells, or as a multiple of the measured capture width, which is a change to
the *window* and therefore post-hoc in this landing. A FOLLOWUP proposes it.

### 7.5 This is still the scheme behaving as the primary source says it will

Shu & Osher report (printed p. 22) that *"ENO-RF-3 with 200 points has roughly
the same resolution as the second order MUSCL type TVD scheme [9] with 800
points."* The ladder now measures that statement directly rather than quoting
it: the independent ENO reference's entropy amplitude at N = 200 is **0.61636**
of its converged 0.64106 — 96 % — while MUSCL-minmod needs between N = 800
(0.4154) and N = 1600 (0.7881) to reach even two thirds. The 4× resolution
penalty the paper names is, on this measure, an underestimate for *minmod*
specifically, which is the most clipping of the common limiters.

## 8. Weaknesses — read this before trusting the gate

1. **The independent reference is independent of implementation and method, not
   of authorship.** `eno3_reference.rs` links **none** of the crates under test
   and shares no line of code with them (§9.1): different order (3 vs 2),
   different reconstruction (adaptive-stencil ENO on characteristic variables vs
   minmod-limited MUSCL on primitives), different flux (Roe with an entropy fix
   vs HLLC), different mesh, different data layout, its own boundary conditions
   and its own EOS. A systematic error in `cfd_muscl`, `cfd_flux`, `cfd_eos` or
   `field_core` therefore cannot cancel between the two. But it was written by
   the same agent in the same sitting from the same textbook algorithms, so a
   *conceptual* error shared by both — a misread initial condition, a wrong sign
   in the jump relations — would still cancel. It is **not third-party
   validation**. What limits that risk, rather than removing it, is that the
   reference is itself gated against closed form (G12: its shock sits 0.0186
   from the exact-RH trajectory, its pre-shock field is frozen to 1.7e−13
   against exact cell averages) and against formal order on a problem with an
   exact solution (G11: 2.998). Genuine third-party validation would be the
   paper's own Figure 46 solid line, digitized — the machinery is committed
   (`reference/digitize_fig46.py`) and a FOLLOWUP proposes it.
2. **The reference is converged on the measure that is gated, and not proved
   converged on any other.** G10 measures the *entropy amplitude over the gate
   window* changing by 0.18 % between N = 3200 and N = 6400. Nothing here shows
   the reference converged in, say, L1 of the whole field, and the shock
   position itself is still 0.0186 off the exact trajectory at N = 6400 — within
   its band, but not small.
3. **The per-rung amplitude band is wide** (§7.2): a factor of three at
   N = 1600. One calibration point plus a bounded exponent cannot support
   better. The curve's *shape* is gated tightly (G8), and that is where the
   benchmark's weight sits; a run that was wrong by 2× at one rung and right at
   the others would pass G4 there and fail G8.
4. **G8's exponent rests on four points and one fitted line.** p = 1.369 with
   rms 0.171 over three octaves is a good fit, but [1, 3] is a wide admissible
   range and the fit would have to be badly wrong to leave it. It is a real
   measurement; it is not a tight gate.
5. **The frozen-Mach shock trajectory is a model** (§5). The band is the full
   gap between it and the planar model plus three cells of smear, which makes
   G3 loose: it would not catch a sub-2 %-of-a-wavelength error in shock speed.
   Note that G3's *measured* error grows monotonically with N (0.0045, 0.0123,
   0.0153, 0.0167) while the band shrinks — the band is still met at N = 1600,
   but by a factor of 2.7 rather than 39, and a fifth rung would likely fail it.
   That is the model's error, not the solver's, and §5 says so.
6. **The published JCP pagination is unconfirmed** (§2, and §9's last
   subsection). `acquisition_status.md` lists the article as `saved_scidb` at
   `complete/papers/scidb_10.1016_0021-9991_89_90222-2.pdf`; that file is **not
   present** on either NAS mount, which was checked directly. Every page
   citation in §2 is to the authors' own ICASE-88-24 / NASA CR-181656 report,
   which NTRS serves free and which was read. **The journal pagination
   "pp. 32–78" is therefore an unconfirmed secondary claim** and should not be
   relied on; the report's printed page numbers are the verified ones.
7. **The phase gate's band is wrong and is left wrong** (§7.3). Three of four
   rungs FAIL it. The repo's rules forbid widening a band to make a result pass,
   and this data cannot settle what the right band is.
8. **G2's window is resolution-dependent and is left so** (§7.4). The N = 200
   FAIL is a property of a margin declared in physical units, not of the solver.
9. **The loss-mechanism separation is settled by a REPORTED number, not by a
   gate** (§10). G13 and G14 were declared against the ageing control at the
   single age `t_reference`, and that definition is wrong — the wave train is
   not all one age. The age-matched decomposition that *is* right was computed
   after the rungs ran, so banding it now would be post-hoc, and it is reported
   instead. A FOLLOWUP proposes declaring it as a gate.
10. **The ageing control is an idealisation.** It advects a pure sinusoid of
    declared amplitude ratio 0.16442 on a periodic domain with a perfectly
    uniform mean and no acoustic family. The real post-shock train has a
    slowly varying mean, an overlapping acoustic family of amplitude ~0.19
    (§6), and a left edge. The age-matched prediction over-predicts the loss by
    8 % at N = 400 and by 39 % for the first-order arm (§10), which is the size
    of those idealisations.
11. **One flux, one integrator.** The three arms vary only the reconstruction.
    Nothing here separates HLLC from Roe or SSP-RK3 from anything else in the
    solver under test.
12. **No MPI, no AMR, 1-D.** This is a uniform single-rank 1-D tube. Nothing
    here says the same wave survives a 2:1 AMR seam or a rank boundary.
13. **The independent reference is not bitwise portable, and cannot be**
    (§9.3). ENO grows its stencil by *comparing* two undivided differences and
    keeping the smaller, so stencil choice is a discrete branch on
    floating-point data: a last-bit difference between instruction sets flips
    the branch where the candidates nearly tie, and the two stencils differ at
    O(h³), not at round-off. Regenerating the reference on aarch64 moves its
    raw field by up to **4.7e−4** — nine orders above the solver under test's
    own 4.7e−13 cross-platform drift. Inside the gate window it is 1.7e−5
    (relative 4e−6, 450× below the 0.18 % G10 measures) and no gated digit
    moves, so nothing here is at risk today. But the reference's reproducibility
    is **method-limited rather than round-off-limited**, which means a future
    gate tightened past ~1e−5 on the reference field would become
    platform-dependent. The committed copy is the x86_64 Linux one and §9.3
    says so.

## 9. The independent reference, and how this was reproduced

### 9.1 What `eno3_reference.rs` is

A separate binary (`cargo run --release --bin shu_osher_eno3`) in one file,
against `std` plus `toml` for reading the same `config.toml`. It links **none**
of the crates under test — it has its own mesh, its own ghost cells and
boundary conditions, its own ideal-gas relations, its own reconstruction, its
own Riemann solver and its own time loop.

* **Reconstruction**: classic third-order ENO via the primitive function
  (Harten, Engquist, Osher & Chakravarthy 1987; Shu & Osher 1988/89). Cell
  averages are integrated once to the primitive function at the interfaces, a
  three-cell stencil is grown out of the target cell by repeatedly taking
  whichever one-sided extension has the smaller undivided difference, and the
  cubic interpolant of the primitive function is differentiated at the
  interface.
* **Characteristic-wise**, not component-wise: the stencil's cell averages are
  projected onto the left eigenvectors of the Roe-averaged Jacobian, each field
  is reconstructed on its own adaptive stencil, and the result is projected
  back. Doing ENO component-wise on a Mach 3 shock reintroduces the
  oscillations the adaptive stencil exists to avoid.
* **Flux**: Roe with Harten's entropy fix on the acoustic fields only (the
  entropy field advects at u₂ = 2.63 against |u| + a = 4.57, so the fix never
  touches the wave this benchmark measures).
* **Time**: SSP-RK3, written out in three lines rather than called. This is the
  one ingredient shared in *form* with the solver under test.
* **Initial data**: exact cell **averages** of the paper's (5.11) — the
  pre-shock sine is integrated analytically over each cell. The solver under
  test initialises from point values; G12 is compared against cell averages for
  that reason, because at N = 6400 the two differ by 5e−7, far above round-off.

It writes **no verdict**. `--case <N>` writes raw per-cell numbers;
`--order-test` writes L1/L∞ on a smooth problem with an exact solution. Both
honour `--max-secs` with the same contract as the benchmark's own runner: a
capped run writes nothing, records `stop_reason = "wall_clock_cap"` and exits 3.

What it buys, and what it does not, is §8 item 1.

### 9.2 Hosts, cost, and the cross-platform check

Everything was produced at this commit on **elizabeth-hpc, x86_64 Linux**:

| job | cells | wall | steps |
|---|---|---|---|
| ladder rung, MUSCL-minmod | 200 | 0.3 s | 420 |
| ″ | 400 | 0.8 s | 844 |
| ″ | 800 | 4.6 s | 1706 |
| ″ | 1600 | 21.5 s | 3435 |
| capture arm, `muscl_mc` | 400 | 1.1 s | 851 |
| capture arm, `first_order` | 400 | 0.8 s | 839 |
| 6 ageing controls | 26–208 | 3.1 s total | 416–3376 |
| ENO reference | 6400 | 37 s | — |
| ENO convergence | 3200, 1600 | 11 s total | — |
| ENO order test | 40–320 | < 1 s | — |

**The whole ladder is 32 s and the reference is 37 s.** The goal statement
expected N = 1600 to dominate and to need the Mac minis; it does not — the
N = 1600 rung is 21.5 s, and the single most expensive job is the ENO reference
at 37 s. The declared wall-clock caps (120/180/300/600 s for the rungs,
1200 s for the reference) are therefore a factor of 20–30 of headroom, which is
what they were sized for.

**Cross-platform, the weaker check.** The gate was rebuilt and re-run on
**mini-2 (aarch64-apple-darwin, macOS 27.2.1)** through `mac-run --host auto`,
reading the committed `reference/` directory. (The stronger check — regenerating
every simulation on the minis and gating *that* — is §9.3, and it found one
thing this check could not see.) Its output is committed verbatim as
`data/mac_gate.log` and is **byte-identical** to `data/gate.log` produced on
x86_64 Linux — all 38 verdicts, every reported number, every digit. The ENO
order test was also re-run natively there and reproduced its four L1 errors
**bit-identically** (2.5773279669e−4, 3.2343302432e−5, 4.0464800477e−6,
5.0591426813e−7).

**Two independent reductions agree.** `main.rs --gate` (Rust) and `sweep.py`
(Python, standard library only for the verdicts) are deliberately separate
implementations of the same arithmetic: the Rust binary writes raw per-cell
numbers and no verdict, the Python script writes verdicts. Every value in the
38-row table agrees between them to the printed digits, so a bug in one
reduction cannot also write its own pass.

### 9.3 The whole ladder, regenerated on the Mac minis — and one thing that is *not* bitwise portable

§9.2's cross-platform check re-ran the *gate* on a Mac against the committed
`reference/` data. That is the weaker of the two checks available, because the
data it judged was still the x86_64 copy. This subsection records the stronger
one: **every simulation the gate reads was re-run from scratch on the Mac
minis** through `sweep.py --run` (eleven dispatched jobs, sixteen runs, each
going out as `mac-run --host auto`), on 2026-12-05, and the Rust gate was then
rebuilt and run *there* against that Mac-generated data. Both minis took work —
twelve of the sixteen runs landed on mini-1 and four on mini-2 — and the whole
thing, builds included, took under three minutes of wall clock. One job (the
ENO `N = 3200` convergence run) lost its ssh connection mid-dispatch and exited
255; it was re-dispatched on its own and completed on mini-2, which is why the
count below is sixteen and not fifteen. The gate's output is committed verbatim
as **`data/mac_ladder_gate.log`**.

**Every verdict survives, and so does almost every digit.** `diff` between
`data/gate.log` (x86_64 Linux data, x86_64 Linux gate) and
`data/mac_ladder_gate.log` (aarch64 data, aarch64 gate) is **one line of 71**:

```
-G12  PASS  1.71e-13, 1.50e-14, 5.60e-14 <= 1.0e-10   ENO reference pre-shock frozen ...
+G12  PASS  1.68e-13, 1.67e-14, 5.76e-14 <= 1.0e-10   ENO reference pre-shock frozen ...
```

All 38 verdicts, all four retentions, p = 1.3687, the fit rms, the ENO order
2.9977, the convergence 0.0018, every phase and every shock position: identical
to the printed digits. The one line that moves is a round-off residual against
a band twelve hundred times larger than it.

**The raw per-cell data, however, is *not* bit-identical — and the two halves
of the benchmark fail to be so for very different reasons.** Comparing the
committed CSVs cell by cell against the Mac-generated ones:

| file | fields compared | largest \|Δ\| anywhere | in which field, and its value there | mechanism |
|---|---|---|---|---|
| `case_muscl_rk3_N200.csv` | 800 | **0 — bit-identical** | — | — |
| `case_muscl_rk3_N400.csv` | 1600 | **0 — bit-identical** | — | — |
| `case_muscl_rk3_N800.csv` | 3200 | 4.62e−13 | p, where p = 3.707178 | FP round-off over 1706 steps |
| `case_muscl_rk3_N1600.csv` | 6400 | 4.72e−13 | p, where p = 2.591914 | FP round-off over 3435 steps |
| `eno3_N1600.csv` | 6400 | 1.16e−04 | p, where p = 10.18326 | **stencil selection** |
| `eno3_N3200.csv` | 12800 | 2.63e−04 | p, where p = 10.97100 | **stencil selection** |
| `eno3_N6400.csv` | 25600 | 4.72e−04 | ρ, where ρ = 3.893360 | **stencil selection** |

The solver under test is reproducible to round-off and, at the two coarse rungs,
*exactly*: N = 200 and N = 400 came back byte for byte, which is the same
cross-machine determinism the first landing recorded. The accumulation at
N = 800/1600 is 4.7e−13 over three thousand steps, i.e. ordinary last-bit drift
from a different FMA/vectorisation schedule, and it is nine orders of magnitude
below anything gated.

**The ENO reference is different in kind, and this is a new weakness** (item 13
below). Its reconstruction grows a three-cell stencil by *comparing* two
undivided differences and keeping the smaller (§9.1). That comparison is a
**discrete branch on floating-point data**: where the two candidates are nearly
equal, a last-bit difference flips which stencil is chosen, and the two choices
give interpolants that differ at O(h³) — not at round-off. So the reference is
*not* bitwise portable even in principle, and the 4.7e−4 above is that effect,
not an error.

Three things bound what it costs, and the first is the one that matters:

* **Inside the gate window** `[0.833, 2.265]`, where every wave gate is
  evaluated, the largest disagreement is **1.7e−5** — against ρ ≈ 4, a relative
  4e−6, which is **450× smaller than the 0.18 % residual G10 measures between
  N = 3200 and N = 6400**. The reference's gated entropy amplitude 0.64106 does
  not move in any printed digit.
* The large differences sit at x ≈ −1.55 and x ≈ −2.56, in the far-left
  post-shock field that no gate reads.
* **Ahead of the shock** (x ≥ 2.647) the disagreement is **1.9e−14**, i.e. round-off
  — as it must be, since there the exact solution is stationary and the stencil
  comparison has no near-ties to resolve. That is G12's domain, and it is why
  G12 is the only line of the gate log that moves at all.

1671 of 6400 cells of `eno3_N6400.csv` differ by more than 1e−6 and all 6400
differ in their last digit, so this is a property of the method, not a
localized glitch. It is reported here rather than suppressed, and the committed
data stays the **x86_64 Linux** copy that every number in §7, §9.2 and
`bench.toml` was read from.

**A note on what this did *not* show.** The goal statement for this work
expected N = 1600 to dominate the cost and to need the minis for that reason.
It does not (§9.2): the rung is 21.5 s on elizabeth-hpc and 5.9 s on a mini, and
the ladder was never the expensive thing. The minis earned their place here for
a different reason — a second instruction set, which is what turned one
reproduction into a portability measurement.

### 9.4 Re-proved on today's `main` — 177 commits, one forced code change

The ladder was measured on a `main` that has since taken **177 commits**
(`origin/main` @ `961035e`), which were merged in and the whole benchmark
re-proved there rather than assumed unaffected.

**One of those commits forced a code change here.** `60df1b8` ("Take FIELD's
x_edges") gave `field_core::UniformMeshConfig` a third per-axis spacing array,
`x_edges`, so every construction site must now name it. That commit patched the
one site this benchmark had on `main` — the shock case's mesh — but the *ageing
control's* mesh (`main.rs`, the `run_advect` path) landed on this branch
afterwards and so was outside its reach. Without `x_edges: None` the
`bench_shu_osher` binary does not compile at all (`E0063: missing field
x_edges`), which is why the merge is a code change and not only a text one.

**That change is claimed bitwise by FIELD and is proved bitwise here.**
`field_core/src/uniform.rs` states that "a non-graded x axis keeps the
historical closed-form arithmetic `lo + (g + 1/2)·dx` *bitwise*, so no existing
result moves". Rather than take that on trust, all six ageing controls were
re-run through the new path on the merged tree (`--advect` at 26/52/104/208
cells for `muscl_minmod`, and at 52 for `muscl_mc` and `first_order`) and every
one of the six CSVs came back **bit-identical to the committed copy** — which is
a doubly strict result, because the committed copies were written on x86_64
Linux and the re-run was on an Apple-silicon mini.

**Everything else reproduced on the merged tree:**

| what | result |
|---|---|
| `cargo build --release --workspace --all-targets` (mini-2) | **exit 0** |
| `cargo test --release --workspace` (mini-2) | **exit 0** — 284 passed, 0 failed, 3 ignored, 74 test binaries |
| Rust `--gate`, rebuilt from the merged source | exit 1; `data/gate.log` **byte-identical** |
| `sweep.py` re-derivation, all 38 verdicts | **identical, verdict for verdict, to the pre-merge run** |
| `plots/shu_osher_density.png`, `plots/shu_osher_ladder.png` | regenerated **byte-identically** |
| `python3 tools/registry.py check` | **registry check OK** |
| `examples/VALIDATION.md`, regenerated by the generator | differs from `main` by **one line** — this benchmark's row |

The merge also *closed* a caveat this benchmark had carried since it landed:
`tools/registry.py index` could not be run on a clean tree before (see
`bench.toml`), so the row had to be hand-placed. Main's `a6e1b42` and `5c641ea`
fixed both blockers, so the row in this merge is the generator's own output.

**One thing is red on the merged tree, and it is red on `main` too.** The repo's
pinned clippy gate (`cargo +1.96.1 clippy --locked --workspace --all-targets --
-D warnings` plus CI's four named `-A`s) exits **101** with exactly one error:

```
error: unused import: `FvMesh`
   --> crates/cfd_boundary/src/lib.rs:685:26
```

That is in a `#[test]` module of `cfd_boundary` and has nothing to do with this
benchmark. It was **measured on a clean, detached worktree of `origin/main`
@ `961035e`** and reproduces there identically — same single error, same file,
same line — so the merged tree inherits it and does not cause it. CI's own
comment records the tree as clean under this gate at `main @ 4e1fd11`, so one of
the 177 commits since turned it red; most likely `60df1b8`, which is what
removed the last use of `FvMesh` from that test. It is **not fixed here** —
`cfd_boundary` is not this benchmark's code — and is reported as a follow-up
instead.

### 9.5 The wall-clock cap, exercised rather than asserted

Every run takes a `--max-secs` cap, and the contract around it is that a
truncated run is reported **INCOMPLETE, never PASS**. That contract had only
ever been read, never fired, because nothing in the ladder comes close to its
cap. It is now a **negative control**, run on mini-1:

```
$ bench_shu_osher ... --case muscl_minmod:1600 --max-secs 0.5      # needs ~6 s
case muscl_minmod N=1600: steps=374 t_final=0.199194 stop=wall_clock_cap ...
INCOMPLETE: stop_reason = wall_clock_cap (not a PASS); wrote no
  muscl_rk3_N1600.csv and no muscl_rk3_N1600.json
exit=3                                   # files written: []

$ shu_osher_eno3 ... --case 6400 --max-secs 0.5                    # needs ~15 s
eno3 N=6400: steps=586 t_final=0.076717 stop=wall_clock_cap ...
INCOMPLETE: ... wrote no eno3_N6400.csv and no eno3_N6400.json
exit=3                                   # files written: []
```

Both binaries honour it the same way: non-zero exit, and **nothing on disk**, so
a truncated run cannot be reduced into `reference/` or gated even by accident.

Then the gate itself was run against a `reference/` directory with the N = 1600
rung deleted, to see what it does with a rung that is missing because it was
capped:

```
G7   INCOMPLETE  no output file  reached_t_final   rung N = 1600 reached t = 1.8
G2…G6 INCOMPLETE  -   -   rung N = 1600: not judged, the run is INCOMPLETE
G8   INCOMPLETE  -   -   not judged: 3 of 4 rungs produced a retention
G9   INCOMPLETE  -   -   not judged: 3 of 4 rungs produced a retention
OVERALL: FAIL (13 of 36 checks not PASS; 8 INCOMPLETE)      exit 1
```

The part that matters is the last two lines. A missing rung does not quietly
shrink the ladder to the three that *did* run: **G8 and G9, the ladder-level
gates, refuse to judge at all**, so the measured loss exponent and the
monotonicity claim cannot be reported off a partial ladder. That is the failure
mode a resolution ladder with a time budget is most exposed to, and it is now
checked rather than hoped for.

## 10. Separating the two loss mechanisms

§8 item 8 of the previous landing recorded, as an *inference* from two
half-window amplitudes at one resolution, that most of the amplitude loss
happens at the **shock transit** rather than during post-shock **ageing**. This
section measures the split. The answer reverses the inference.

### 10.1 The design

Refining the mesh cannot separate the two: it changes the capture width and the
post-shock points-per-wavelength together. Two arms were declared in
`config.toml` before any rung ran:

* **the ageing arm** — the already-processed post-shock entropy wave
  (ρ = ρ₂(1 + 0.16442 sin k₂x), u = u₂, p = p₂) advected on a *periodic* domain
  of exactly four post-shock wavelengths at the same points per wavelength as
  each rung, with **no shock anywhere in the problem**. With u and p uniform the
  Euler equations reduce to linear advection of density, so the exact amplitude
  is constant for all time and everything the run loses is the scheme's own
  dissipation of a wave of that steepness. Amplitude is fitted at eight declared
  snapshot times, so the loss is measured **as a function of wave age**.
* **the capture-width arm** — three reconstructions at the *same* rung
  (N = 400), so the points per wavelength and the elapsed time are held fixed
  and only the number of cells the shock is smeared over moves. The width is
  **measured** (10 %–90 % pressure rise, in cells), never assumed:

  | arm | reconstruction | measured capture width |
  |---|---|---|
  | `muscl_mc` | HLLC + monotonized-central MUSCL | 2.40 cells |
  | `muscl_minmod` | HLLC + minmod MUSCL (the scheme under test) | 4.17 cells |
  | `first_order` | HLLC on cell averages, no reconstruction | 10.56 cells |

  A span of 4.41×, against a declared requirement of 1.50× (G13 PASS).

### 10.2 Why G13 and G14 FAIL as declared

G13 was declared as `f_age = L_age / L_tot` with `L_age` the control's
log-decrement **at the single age t_reference = 1.8**, and banded to [0, 1.2] —
above 1.2 meaning "the control destroys more of the wave than the full shock
problem does, so it is not a valid stand-in". The measurement is
**f_age = 3.133**, so the control is not a valid stand-in, exactly as the band
says, and G13 FAILs. G14 inherits the same `L_age` and FAILs with it.

The reason is in closed form and should have been seen when the band was
declared. The wave at post-shock position x crossed the shock at
t_c = (x − x_contact)/(s − u₂) and has aged t_ref − t_c since. Across the gate
window [0.833, 2.265] the ages run from **0.135** (just behind the shock) to
**1.691** (at the contact). A control held at age 1.8 is older than every wave
in the train, and at 13 points per wavelength the control's retention falls
three decades over that interval (0.96 at age 0.15 down to 9.6e−4 at age 1.8),
so using one age over-predicts the loss by a large factor.

### 10.3 The age-matched decomposition — the result

The control's eight snapshots give the retention r(age) at each rung's points
per wavelength. Taking the **independent reference's own fitted decomposition**
over the window, multiplying *only its entropy term* by r(age(x)) cell by cell,
and running the identical two-family fit on the result gives `L_agem` — what the
gate would measure if ageing were the whole mechanism:

```
   N    ppw   L_tot   L_agem   f_agem = L_agem/L_tot   L_tr = L_tot - L_agem
 200   6.52  4.1316   4.8911              1.184                 -0.760
 400  13.03  2.2182   2.3871              1.076                 -0.169
 800  26.06  0.8786   0.8736              0.994                 +0.005
1600  52.13  0.2381   0.2324              0.976                 +0.006
```

**Post-shock ageing accounts for essentially the whole loss.** At the two finest
rungs the age-matched ageing-only prediction reproduces the measured
log-decrement to 0.6 % and 2.4 %, leaving a shock-transit residue of +0.005 and
+0.006 in L — 0.6 % and 2.4 % of the total, i.e. nothing measurable. At the two
coarse rungs the prediction *over*-shoots (f_agem > 1), by 8 % at N = 400 and
18 % at N = 200, which bounds the transit contribution at **|L_tr| ≤ 0.17 at
N = 400** and attributes the overshoot to the control's idealisations (§8
item 10) rather than to a negative transit loss, which is unphysical.

The same decomposition across the capture-width arm, at fixed N = 400 and fixed
age distribution:

```
 arm            width   L_tot    L_agem   f_agem   L_tr
 muscl_mc        2.40   1.0504   1.0763   1.025   -0.026
 muscl_minmod    4.17   2.2182   2.3871   1.076   -0.169
 first_order    10.56   3.4740   4.8245   1.389   -1.351
```

Widening the captured front by 4.4× (2.40 → 10.56 cells) at fixed points per
wavelength and fixed wave age does **not** produce a transit loss: `L_tr` stays
≤ 0 and becomes more negative, i.e. the wave in the shock problem survives
slightly *better* than pure advection of the same wave predicts, and
increasingly so as the front widens. The honest reading is that the shock
transit costs the entropy wave nothing measurable on this problem, and that the
small negative residue is the control's idealisation — a perfectly uniform mean
and no acoustic family make the control's wave marginally easier for minmod to
clip than the real train is. **§8 item 8 of the previous landing was wrong: the
loss is ageing, not transit.**

This is reported, not gated. The declared G13/G14 definitions stand as they were
written and FAIL; the age-matched definition was arrived at after the rungs ran,
and a band declared now would be post-hoc. The FOLLOWUP is to declare it.

## 11. Files

```
bench.toml                        registry fragment: VALIDATION.md's row is generated from this
config.toml                       problem, ladder, arms + every band (committed before the runs)
data/gate.log                     verbatim stdout of `--gate` on x86_64 Linux; bench.toml reads the row out of it
data/mac_gate.log                 the same gate on mini-2, aarch64-apple-darwin -- byte-identical (§9.2)
data/mac_ladder_gate.log          the same gate on aarch64, judging data REGENERATED on the minis (§9.3)
main.rs                           --case / --advect / --reduce / --gate; writes no verdict in --case
eno3_reference.rs                 the INDEPENDENT third-order ENO reference, a separate binary (§9.1)
sweep.py                          Mac dispatch of 11 jobs, independent re-derivation of all 38 verdicts, plots
plots/shu_osher_density.png       density field, every rung against the reference
plots/shu_osher_ladder.png        retention vs N with the declared band, the L(N) power law, the loss split
reference/digitize_fig46.py       measures eps from the paper's own Figure 46 (§2)
reference/so1989_fig46_preshock.toml  what that measurement returned, with its provenance
reference/case_muscl_rk3_N{200,400,800,1600}.csv/.json   the four gated rungs
reference/case_muscl_mc_N400.csv/.json      capture-width arm, narrower front
reference/case_first_order_N400.csv/.json   capture-width arm, wider front
reference/advect_muscl_minmod_C{26,52,104,208}.csv/.json  ageing controls, one per rung's ppw
reference/advect_{muscl_mc,first_order}_C52.csv/.json     ageing controls for the other two arms
reference/eno3_N6400.csv/.json    the independent reference
reference/eno3_N6400_avg{200,400,800,1600}.csv            its exact block average onto each rung
reference/eno3_N{1600,3200}.csv/.json  its own grid-convergence runs (G10)
reference/eno3_order_test.json    its formal order of accuracy on a smooth problem (G11)
reference/fine_N12800_avg{400,1600}.csv  the SUPERSEDED self-reference, kept only so the
reference/fine_N12800.json               0.109 calibration anchor stays reproducible (§7.1)
```

`reference/` is everything the gate reads: `--gate` and `sweep.py` with no
flags re-derive all 38 verdicts and both figures from it, with no Mac, no
solver run and no network.

### Provenance of the committed reference

`reference/fine_N12800.json` is the metadata the generating run wrote itself:

```json
{ "scheme": "muscl_rk3_hllc_minmod", "n": 12800, "cfl": 0.4, "gamma": 1.4,
  "eps": 0.2, "steps": 27663, "t_reference": 1.80000000000000004e0,
  "t_final": 1.80000000000000004e0, "stop_reason": "reached_t_final",
  "min_rho": 8.0000002172e-1, "min_p": 1.0000000000e0,
  "positivity_violation": false,
  "wall_seconds": 594.005, "host": "Elizabeths-Mac-Mini-2.local" }
```

The committed CSVs are exact conservative block averages of that run's cell
averages (12800 = 32 × 400 = 8 × 1600), computed by `--reduce`.

**The committed data has now been regenerated from scratch five times**, on
2026-12-05, each time on a fresh `cargo build --release` and a fresh worktree
sync. The fifth is the one the sidecars above record. Each of the last two was
run against a *different* `main`, which is the point of repeating them: the
fourth followed `main` deleting `SolverConfig::muscl` (two call sites here had
to go), and the fifth follows `main` taking another nine commits on top —
`bench_amr_interface_order`, a rewrite of `crates/cfd_solver/src/lib.rs`, and
the generated-index changes in `tools/registry.py` and `validation/run.sh`.
A regeneration is the only way to show that a change under a benchmark did not
move it. Neither did.

| | first generation | third run (`sweep.py --run`) | fourth run (rebased on `main`) | fifth run (this commit, merged with `main` @ `9d2bc18`) | agreement |
|---|---|---|---|---|---|
| N = 400 | 844 steps, min_rho 8.0000003081e-1, **mini-1** | 844 steps, min_rho 8.0000003081e-1, mini-2 | 844 steps, min_rho 8.0000003081e-1, mini-2 | 844 steps, min_rho 8.0000003081e-1, mini-2 | `case_muscl_rk3_N400.csv` **bit-identical** |
| N = 12800 | 27663 steps, min_rho 8.0000002172e-1, mini-2 | 27663 steps, min_rho 8.0000002172e-1, mini-2 | 27663 steps, min_rho 8.0000002172e-1, mini-2 | 27663 steps, min_rho 8.0000002172e-1, mini-2 | `fine_N12800_avg400.csv` and `fine_N12800_avg1600.csv` **bit-identical** |

Across all five, `git diff` on `reference/` touches exactly two fields —
`wall_seconds` and `host` — and no CSV at all. The fifth run also left
`data/gate.log` **byte-identical** and regenerated
`plots/shu_osher_density.png` **byte-identical**, so all nine verdicts, every
reported number and the committed figure came back unchanged; the whole of
`git diff` after it is the two `wall_seconds` fields. Note that the N = 400
case moved **hosts** between the first and third runs (mini-1 was wedged by
then, and still is; see §1), and still came back bit-identical, so this is
cross-machine determinism on aarch64-apple-darwin, not just a repeat on one
box. `wall_seconds` went 0.288 s → 0.352 s → 0.303 s → 0.340 s for N = 400 and
581.4 s → 374.0 s → 531.3 s → 594.0 s for N = 12800; that spread tracks how
many other agents' jobs mini-2 was running at the time (it was saturated at
4/4 for the whole of the fifth run, which both cases had to queue behind) and
timings are the only thing that moves.

The sidecars committed here are the **fifth** run's, because that is the run
witnessed end to end at this commit.

### Provenance of the paper citations

Every page citation in §2 was re-verified against the NTRS PDF
(`ntrs_19880014833.pdf`, 68 pages, downloaded from
`https://ntrs.nasa.gov/api/citations/19880014833/downloads/19880014833.pdf`;
the file is `.gitignore`d rather than committed, as it is NASA's to serve). The
printed = PDF-index − 4 offset holds at every calibration point, and the content
is as §2 describes:

| PDF index | printed | what is actually on it |
|---|---|---|
| 22 | `-18-` | end of the linear-case discussion |
| 24 | `-20-` | `(5.8b)`, "γ = 1.4 is used" |
| 26 | `-22-` | Example 8; eq. (5.11) with 3.857143 / 2.629369 / 10.33333; "a moving Mach = 3 shock interacting with sine waves in density"; "We take ε = 0.1"; "ENO-RF-3 … 1600 grid points … can be regarded as the exact solution"; the MUSCL-800 sentence quoted in §7 |
| 35 | `-31-` | the Figure 42–58 caption list, incl. "ENO-RF-3, (5.8a,b)-(5.11), 200 points, **t = 1.8**, density" |
| 58 | `-54.-` | Figure 46 itself |

`reference/digitize_fig46.py` was also re-run against that freshly downloaded
PDF and reproduced its committed numbers exactly — mean 0.9844, amplitude
0.1873 at the paper's k = 5, and amplitude 0.1874 at k = 5.140 free — so the
ε = 0.2 decision in §2 rests on a measurement that reproduces, not on a
remembered one.

The one citation that remains **unverified** is the published JCP pagination
(§2, weakness 5). `acquisition_status.md` lists `ShuOsher1989` as
`saved_scidb` at `complete/papers/scidb_10.1016_0021-9991_89_90222-2.pdf`; that
file is **not** present under `/home/suehr/nas-media2/complete/papers/`, which
was checked directly. The ICASE/NASA report is what was read.

### A note on the superseded self-reference

The subsection above records the provenance of `reference/fine_N12800.*`, the
fine MUSCL grid the FIRST landing of this benchmark gated against. It is kept,
unchanged, for exactly one reason: the calibration retention **0.109** that
every amplitude band in `config.toml` is anchored to was measured against it,
so it has to stay reproducible. **It is no longer any gate's denominator** —
the wave gates now read `reference/eno3_N6400_avg*.csv`. It is not re-run by
the ladder sweep, and `--reduce` skips the step that would regenerate it unless
a fine case is actually present in `out/`. Its five-times-reproduced history
below therefore describes a superseded artefact, and is left as written because
deleting it would delete the evidence the anchor rests on.
