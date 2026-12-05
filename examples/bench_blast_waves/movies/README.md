# `bench_blast_waves` movies

Rendered from a `.cfdmovie` snapshot stream written by `cfd_output`'s
`MovieWriterPlugin` **during the benchmark run itself**. See the
[movie gallery](../../../README.md#movie-gallery) for the embedded version and
the gate, and
[docs/reference/movie-format.md](../../../docs/reference/movie-format.md) for
the stream format.

| file | field | what it shows |
|---|---|---|
| `blast_waves_density.{mp4,gif}` | density | Woodward & Colella's two interacting blast waves to `t = 0.038`, N = 400 — MUSCL-minmod HLLC + SSP-RK3 (left) against first-order HLLC (right) |

Frames are taken every `2e-4` of **simulation time**, not every N steps. This
case's step is CFL-limited and drops by more than an order of magnitude through
the collision, so a per-step cadence would spend most of the movie on the quiet
early phase and flash through the part worth watching. 191 frames, 1.2 MB per
stream.

The colour — here, the y-axis — scale is fixed over the whole movie, at the
99.5th percentile of density across every frame (≈ 19.2). The late-time peaks
sit near 6, so they look small; that is the honest cost of a fixed scale, and
the alternative (a scale that moves with each frame) would make a collapsing
peak look constant.

**This movie is not evidence.** The gated result is in
[`../README.md`](../README.md), against Woodward & Colella, *J. Comput. Phys.*
**54** (1984) 115–173, Fig. 2h and Table I.

Regenerate with `tools/make_movies.py --run` (needs a Mac) then `--render`.

Computed on `Elizabeths-Mac-Mini` (aarch64-apple-darwin), 2026-12-05; the host
is recorded in the stream header and printed on every frame.
