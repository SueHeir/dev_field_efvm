# Committed numbers vs freshly measured ones

`examples/make_validation_plots.py` is gone. It hard-coded every measured value
it plotted — `Cd 5.6312`, `L1 6.782218e-3`, `fitted order 0.848`, and the rest —
so the committed PNGs stayed green no matter what the binaries actually did, and
it machine-overwrote `examples/VALIDATION.md` and every per-example `README.md`
on each run. It has been replaced by a per-example `sweep.py` that runs the
binary, parses its real stdout, recomputes the metric sweep-side, reads the
acceptance band out of `config.toml`, regenerates the plot, and exits non-zero
on FAIL. No sweep writes a README or `VALIDATION.md`.

This file records, honestly, what the freshly measured numbers are and how far
each committed number was from them. Nothing here was widened to make anything
pass.

## How these were measured

| | |
|---|---|
| Date | 2026-12-05 |
| Binaries | `cargo run --release -p dev_field_efvm --bin <case>` on `mini-1` / `mini-2` (`mac-run`), Apple M6, `aarch64-apple-darwin` |
| Cross-check | `isentropic_vortex`, `sod_shock_tube`, `config_driven`, `sphere_drag_resolved` re-run end to end on elizabeth-hpc (`x86_64-unknown-linux-gnu`) through the queue; identical results |
| Plots | regenerated locally from the captured stdout (the Macs have no matplotlib — hence each sweep's `--log` mode) |
| Rebase | these sweeps are rebased onto `88d1ba2`, which moved example artifacts from the repo root into `examples/<case>/out/`; `config_driven`'s sweep therefore takes the artifact path from the run's own `OutputPlugin: wrote ...` line rather than assuming one. The four cheap cases were re-run after the rebase with identical results. `cylinder_drag_validation`, `sphere_drag_validation` and `dkt_sedimentation` are untouched by that commit, so their stdout — and these numbers — are unaffected. |

Wall times, for scheduling only: cylinder 347 s (mini-1), DKT 558 s (mini-1),
sphere drag 1047 s (mini-2), vortex 38 s (mini-2); the rest are ~1 s. Two or
three of these ran concurrently on each Mac, so these are loaded-machine
numbers, not benchmarks.

## Deltas

### `isentropic_vortex` — gate drifted in the committed plot, not in the solver

| quantity | committed | freshly measured | delta |
|---|---|---|---|
| resolutions plotted | 40, 80, 160 | 40, 80, 160, 320 (what `config.toml` declares) | one grid missing |
| L1(rho) | 5.029291e-3, 2.774181e-3, 1.467073e-3 | 5.029291e-3, 2.774181e-3, 1.467073e-3, 7.577411e-4 | 0.00 % on the three shared grids |
| fitted order | 0.889 | **0.911** | +0.022 |

The three shared errors reproduce bit-for-bit, on both macOS/aarch64 and
Linux/x86_64. The order did not drift: `0.889` is the least-squares fit over the
stale three-grid set, and `0.911` is the fit over the four grids the config
declares — which is the fit the binary's own gate has always used. The committed
caption therefore quoted a number the gate never computed. Both are inside the
declared band `1.0 +/- 0.2`; **PASS** either way.

### `cylinder_drag_validation` — reproduces exactly

| quantity | committed | freshly measured | delta |
|---|---|---|---|
| Cd (marker, last 10 %) | 5.6312 | 5.6312 | 0.0000 |
| relative error vs Schäfer–Turek 5.5795 | 0.93 % | 0.927 % | — |
| steady peak-to-peak | not plotted | 0.19 % (gate 2.0 %) | gate was invisible |

**PASS.** The committed bar chart showed only the drag tolerance; the case also
gates on a steady plateau, which the new plot now shows alongside the drag
history.

### `sphere_drag_validation`

| quantity | committed | freshly measured | delta |
|---|---|---|---|
| Cd (marker, last 20 %) | 2.5402 | 2.5402 | 0.0000 |
| relative error vs Schiller–Naumann 2.6095 | 2.66 % | 2.656 % | — |
| steady peak-to-peak | not plotted | 2.65 % (gate 3.0 %) | gate was invisible, and it is the tight one |

**PASS**, but note the margin: the drag clears its 5 % tolerance comfortably
while the steadiness gate passes with only 0.35 percentage points to spare. That
is consistent with the grid-convergence note in `config.toml`, which records the
next finer grid (D/dx = 14) failing the same gate at ptp 4.8 %. The committed
bar chart showed none of this. Both reference correlations are now evaluated
sweep-side — Schiller & Naumann 1935 and Clift, Grace & Weber 1978 — and the
sweep additionally checks that `config.toml`'s `cd_ref` really is
Schiller–Naumann at the configured Reynolds number, so the reference cannot be
quietly retuned to the measurement.

### `sphere_drag_resolved` — reproduces, one gate was missing from the plot

| quantity | committed | freshly measured | delta |
|---|---|---|---|
| solid volume error | 0.0010 | 9.74e-4 (0.097 %) | rounding only |
| buoyancy error | 0.0058 | 5.76e-3 (0.576 %) | rounding only |
| uniform-pressure residual | not plotted | 4.35e-12 (tol 2.0e-2) | third gate was invisible |

**PASS.** Both analytic references (`4/3 pi R^3` and `-rho_f V g`) are now
recomputed sweep-side from `config.toml` geometry and checked against the
binary's own, so a changed radius or density cannot silently move the reference.

### `dkt_sedimentation` — the committed "measured" drafting bar was the threshold

| quantity | committed | freshly measured | delta |
|---|---|---|---|
| drafting closure | 40.0 % | **51.7 %** | the committed bar plotted the *gate* (40 %), not the measurement |
| kissing gap | 3.47 cells | 3.47 cells (0.347 d) | 0.00 |
| tumbling lateral separation | 5.75 d | 5.754 d | rounding only |
| max Mach | not plotted | 0.286 (gate 0.30) | tightest margin in the case, and it was invisible |

**PASS.** The old caption, "drafting reaches the threshold", described a plot in
which the measured bar had been set equal to the threshold. The real closure
clears the gate by 11.7 percentage points. The Mach guard — the narrowest margin
here, 4.7 % of headroom — was not plotted at all; it is now.

### `sod_shock_tube` — the committed numbers do not exist in the binary

| quantity | committed | freshly measured |
|---|---|---|
| L1(rho) at N = 100, 200, 400 | 1.733831e-2, 1.070826e-2, 6.782218e-3 | **no such quantity** |
| fitted order | 0.5 (design line) | **no such quantity** |
| "wrong-gamma control fails" | asserted | **no such control exists** |

`sod_shock_tube` is a demo. Its own docstring says so, it prints `DEMO (not a
validation): Sod shock tube profile; no PASS/FAIL gate`, it reads no config
file, it runs one fixed 100-cell grid, and it computes no error of any kind.
There is no refinement sweep, no exact-solution comparison and no wrong-gamma
control anywhere in it. All three committed numbers were invented. The delta is
not a percentage; the measurement never existed.

What the new sweep measures instead, from the real run:

| quantity | measured |
|---|---|
| final time | 1.75326e-4 s after 60 RK3 steps |
| star state (independent Riemann solve, Toro 1997 ch. 4) | p\* = 3.031302e4 Pa, u\* = 293.29 m/s |
| sample-mean \|rho − rho_exact\| over the 25 printed cells | 1.009e-2 (diagnostic, **not** gated) |
| far field still at Sod's initial states / physical bounds held | yes / yes |

The star state matches the published nondimensional Sod values (p\* = 0.30313,
u\* = 0.92745) scaled by this case's `p = 1e5`, which is the check that the
sweep's own Riemann solver is right. The sweep reports the error and gates only
on the structural checks, because **no acceptance band is declared anywhere for
this case** and inventing one here would repeat the original mistake.

Separately: `examples/sod_shock_tube/config.toml` is a verbatim copy of
`examples/config_driven/config.toml`, down to the `cargo run ... --bin
config_driven` line in its header comment, and the `sod_shock_tube` binary never
reads it. Left in place; see the follow-up note below.

### `config_driven` — the committed numbers do not exist in the binary

| quantity | committed | freshly measured |
|---|---|---|
| "L1 density error" at N = 400 | 6.782218e-3 | **no such quantity** (and the configured grid is 100 x 1 x 1) |
| "gate" | 1.25e-2 | **no gate is declared in `config.toml`** |

`config_driven` is a demo of the declarative TOML input path; it prints `DEMO
(not a validation) ... no PASS/FAIL gate` and computes no error. Both committed
numbers were invented, and `6.782218e-3` is the same invented value reused from
`sod_shock_tube` above.

What the new sweep measures instead, from the real run and the real VTK it
writes:

| quantity | measured |
|---|---|
| steps taken vs `[run].steps` | 80 / 80 |
| VTK `DIMENSIONS` vs `[grid]` + 1 | (101, 2, 2) / (101, 2, 2) |
| VTK cell count vs `nx*ny*nz` | 100 / 100 |
| x extent vs `[grid].bounds_*` | [0, 1] / [0, 1] |
| mass drift vs analytic initial mass | 1.78e-13 (diagnostic, not gated) |
| field finite, positive, inside the initial-state bounds | yes |

Those are the things the demo actually demonstrates, and every one of them is
recomputed from `config.toml` rather than hard-coded.

## What this change does not cover

* `periodic_advected_pulse` already had a real `sweep.py`; it is untouched.
  Note that it still rewrites its own `README.md`, which is the same clobbering
  hazard this change removed elsewhere.
* `p4est_multirank`, `poisson_mms` and `restart_determinism` are outside this
  change (p4est needs `--features mpi_backend` and is not available on the
  Macs). Their committed plots were produced by the deleted generator and are
  **not** regenerable now: `p4est_multirank`'s plotted `fitted order 0.848` and
  error series, and the all-zero placeholder bars for `poisson_mms` and
  `restart_determinism`, are unverified. They should get sweeps of their own.
* The per-example `README.md` files the deleted generator wrote are left where
  they are, for the concurrent documentation work to replace. Three of them
  still restate claims this change showed to be untrue, and nothing rewrites
  them now: `sod_shock_tube/README.md` ("exact-solution gate: L1 density error
  decreases under refinement and wrong-gamma control fails" — the binary has no
  gate, no refinement sweep and no wrong-gamma control),
  `dkt_sedimentation/README.md` ("drafting reaches the threshold" — it clears it
  by 11.7 points), and `p4est_multirank/README.md` (`fitted order 0.848`, an
  unverified number from the generator).
* `examples/VALIDATION.md` is left exactly as it is. It is a bare machine-written
  link list, which is what the deleted generator produced; rewriting it to the
  DIRT standard is a separate, concurrent piece of work.

## Honest weaknesses of the new sweeps

* The drag cases print `Cd(t)` only every `[run].print_every` steps, so the
  sweep cannot recompute the window-averaged `Cd` or its peak-to-peak from
  stdout; it recomputes the *decision* (relative error against the configured
  reference, both gates) and cross-checks the plateau coarsely over the printed
  tail. Full independence would need the binary to print the averaging-window
  samples.
* `sod_shock_tube` prints density to four decimals and pressure to 1 Pa, so its
  measured diagnostic is quantization-limited at about 5e-5 and 5e-6.
* `sod_shock_tube` reads no config, so the sweep has to restate Sod's initial
  states. The far-field check is what catches it if `main.rs` ever changes them.
* Agreement between a sweep's recomputed verdict and the binary's own
  `VALIDATION:` line is itself a gate, so the two can no longer drift apart
  silently — but both still rest on the same simulation output.

## Independent re-verification, 2026-12-05

The numbers above were re-measured from scratch in a second, independent pass:
every sweep was re-run against freshly built binaries, and each regenerated PNG
was compared byte-for-byte with the one committed here.

| | |
|---|---|
| Linux/x86_64 | elizabeth-hpc, `qsub -q build`, `cargo build --release --bins` then each `sweep.py` |
| macOS/aarch64 | `cylinder_drag_validation` on `Elizabeths-Mac-Mini` (mini-1); `dkt_sedimentation` and `sphere_drag_validation` on `Elizabeths-Mac-Mini-2` (mini-2), via `mac-run`; stdout captured there and re-plotted locally with `--log` |

| case | re-run on | freshly measured | matches the table above | plot |
|---|---|---|---|---|
| `isentropic_vortex` | Linux | L1 5.029291e-3, 2.774181e-3, 1.467073e-3, 7.577411e-4; recomputed fit 0.9111 (binary 0.9110) | yes | bit-identical |
| `sod_shock_tube` | Linux | p\* = 3.031302e4 Pa, u\* = 293.2863 m/s, t = 1.753260e-4 s, sample-mean \|drho\| 1.009101e-2 | yes | bit-identical |
| `config_driven` | Linux | 80/80 steps, DIMENSIONS (101, 2, 2), 100 cells, mass drift 1.779e-13 | yes | bit-identical |
| `sphere_drag_resolved` | Linux | volume 0.097 %, buoyancy 0.576 %, uniform-p residual 4.350e-12 | yes | bit-identical |
| `cylinder_drag_validation` | mini-1 **and** Linux | Cd 5.6312, rel. error 0.927 %, ptp 0.190 % — identical on both | yes | bit-identical |
| `dkt_sedimentation` | mini-2 **and** Linux | drafting 51.7 %, kiss 0.347 d = 3.47 cells, tumble 5.754 d, max Mach 0.286 — identical on both | yes | **replaced, see below** |
| `sphere_drag_validation` | mini-2 | Cd 2.5402, rel. error 2.656 %, ptp 2.650 %; SN 2.6095 / CGW 2.7352 | yes | bit-identical |

All seven sweeps exited 0. No band was touched: no `config.toml` is modified
anywhere in this change.

**`dkt_sedimentation`'s committed plot did not reproduce byte-for-byte.** Every
gated quantity did — the four phase metrics above are identical on Linux/x86_64
and macOS/aarch64, and the two architectures produce *the same PNG as each
other* — but both differ from the previously committed PNG over 0.5 % of its
pixels, confined to the settling-gap trace in the left panel (rows 150-496,
columns 203-736; the gate panel and every caption are unchanged). The committed
image was therefore stale with respect to the current sweep, and has been
replaced with the freshly measured one. This is a plot-provenance difference,
not a measurement drift: no gate value moved.

**`sphere_drag_validation` took two attempts.** Its first Mac run completed
(mini-2, exit 0, 1034 s wall) but the captured stdout was destroyed by a
concurrent `mac-run` worktree sync before it could be pulled back. The re-run
(mini-2, exit 0, 995 s wall) reproduces every committed number — Cd 2.5402,
2.656 % relative error, 2.650 % peak-to-peak — and its regenerated plot is
bit-identical. The reference was also checked by hand, independently of the
sweep: Schiller & Naumann 1935, `Cd = 24/Re (1 + 0.15 Re^0.687)`, gives
2.609549 at Re = 20, i.e. the `cd_ref = 2.6095` in its `config.toml`. The sweep
asserts that equality on every run, so a quietly retuned reference would fail
the gate rather than pass it. Note again the margin: the steadiness gate passes
with 0.35 percentage points to spare, and it is the binding one.

### The gates were falsification-tested

Reproducing a PASS does not show a sweep *can* fail, so two were driven red on
purpose, by doctoring a captured log and replaying it through `--log`:

| test | result |
|---|---|
| `isentropic_vortex`, finest-grid L1 7.577411e-4 → 3.900000e-3 | recomputed fit 0.2020 (binary line still says 0.9110); `SWEEP: FAIL (monotone=False order_ok=False fit_agrees=False)`; **exit 1** |
| `cylinder_drag_validation`, Cd 5.6312 → 9.9999 | recomputed rel. error 79.226 % vs 5.0 % tolerance; `SWEEP: FAIL (cd_ok=False verdicts_agree=False)`; **exit 1** |
| the same two logs, undoctored | `SWEEP: PASS`; **exit 0** |

Both detections are sweep-side: in each case the binary's own printed verdict
line still read `PASS`, and the sweep's independent recomputation is what caught
the drift — which is the property the deleted generator did not have.
