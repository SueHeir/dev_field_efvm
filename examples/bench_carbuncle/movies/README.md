# `bench_carbuncle` movies

Rendered from `.cfdmovie` snapshot streams written by `cfd_output`'s
`MovieWriterPlugin` **during the benchmark runs themselves**, not from re-runs
made for the picture. See the [movie gallery](../../../README.md#movie-gallery)
for the embedded versions and the gate, and
[docs/reference/movie-format.md](../../../docs/reference/movie-format.md) for
the stream format.

| file | field | what it shows |
|---|---|---|
| `carbuncle_m20_schlieren_hllc_vs_rusanov.{mp4,gif}` | numerical schlieren, `exp(-12·\|∇ρ\|/\|∇ρ\|ₚ₉₉.₅)` | HLLC (left) breaking the bow shock into a carbuncle; Rusanov (right) holding a smooth symmetric front |
| `carbuncle_m20_pressure_hllc_vs_rusanov.{mp4,gif}` | pressure | the same two runs; the HLLC nose spike is clearest here |

Case, both panels: `--mach 20 --cells-per-d 40 --flux {hllc,rusanov}`, SSP-RK3
at CFL 0.5, 12 000 steps, 50 × 81 interior, ghost-cell immersed cylinder.
Recorded every 50 completed steps plus the initial condition and the final
step: 241 frames, 19.5 MB per stream.

**These movies are not evidence.** The benchmark's verdict is in
[`../README.md`](../README.md) §4 and comes from the committed JSON: HLLC at
M∞ = 20, 40 cells/D is a **FAIL** (Kitamura grade 0, protrusion P = 4.02 cells
against a band of 1 cell), Rusanov is a **PASS** (grade 2, P = 0.45 cells). The
movie shows what that verdict looks like; it does not establish it, and a
reader should not grade a flux by eye.

Immersed-body cells are drawn in flat grey. They are masked, not plotted: the
IBM leaves mirrored states in them that are right for the flux stencil and far
outside the fluid range, so plotting them would set the colour limits for every
frame. The recorder writes `NaN` there, plus an explicit `solid` field.

Regenerate with `tools/make_movies.py --run` (needs a Mac) then `--render`.

Computed on `Elizabeths-Mac-Mini` (aarch64-apple-darwin), 2026-12-05; the host
is recorded in each stream's header and printed on every frame.
