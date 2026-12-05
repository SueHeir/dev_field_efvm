# `.cfdmovie` — the snapshot stream format, version 1

A run records a *movie*, not a directory of VTK files. `MovieWriterPlugin`
(`crates/cfd_output/src/movie.rs`) appends one fixed-size frame per sample to a
single binary stream; `tools/render_movie.py` turns that into MP4 + GIF.

## Why a new format rather than VTK

`bench_carbuncle`'s Mach 20 cylinder at 40 cells/D runs 12 000 steps on a
50 × 81 interior. A frame every ten steps as legacy ASCII VTK is on the order of
a gigabyte of text, most of it coordinate arrays and field names repeated 1 200
times. The same 1 200 frames of four `f32` scalars is 97 MB, and the geometry is
written once. Measured, for the 241-frame movies this repo commits renders of:

| stream | cells | fields | frames | bytes |
|---|---|---|---|---|
| `cyl_m20_n40_hllc.cfdmovie` | 50 × 81 | 5 | 241 | 19 526 159 |
| `wc_hllc1_N400.cfdmovie` | 400 × 1 | 4 | 191 | 1 226 626 |

`f32` is a deliberate loss. A movie is a picture; 24 bits of mantissa is far
below what a colour map resolves. The run's own validated output stays `f64` and
is untouched — see "the gate" below.

## Layout

Little-endian throughout. The header is written lazily, with the first frame,
because mesh dimensions and the solid mask are only known after `app.prepare()`.

```text
magic      8 bytes   "CFDMOVIE"
version    u32       1
flags      u32       0 (reserved; readers must accept 0 and reject others they
                        do not understand)
dims       3 × u32   ni, nj, nk — interior cells on this rank
bounds_lo  3 × f64   outer face coordinate, low side, per axis
bounds_hi  3 × f64   outer face coordinate, high side, per axis
n_fields   u32
  repeated n_fields times:
    name_len u32
    name     name_len bytes, UTF-8
meta_len   u32
meta       meta_len bytes, UTF-8, "key = value\n" lines
```

then zero or more frames, each exactly `4 + 8 + 8 + 4·n_fields·ni·nj·nk` bytes:

```text
sentinel   u32       0x4D415246  ("FRAM" little-endian)
step       u64       completed solver steps
time       f64       simulation time
values     n_fields × ni·nj·nk × f32,  i-fastest (k-outer), field-major
```

### Why fixed-size frames and a sentinel

A reader gets the frame count from the file length with no index and no
trailer, so a run killed by a wall clock still leaves every *complete* frame
readable — which is the normal shape of a wall-clocked case here. The sentinel
is what makes a truncated final frame detectable instead of being decoded as
data. `MovieFile::parse` drops a trailing partial frame silently and errors on a
bad sentinel; `render_movie.py` does the same and says how many bytes it
dropped.

The cost of fixed frames is that the mesh may not change size mid-stream. The
recorder refuses to write a frame whose `dims` differ from the header's rather
than corrupt the segmentation, so **AMR regrid and rank-count changes are out
of scope for version 1**. That is a real limitation, recorded here rather than
discovered later: a future version 2 would carry a per-frame length prefix.

## Fields

| name | meaning |
|---|---|
| `density`, `pressure`, `temperature`, `mach`, `speed` | the obvious primitives, through the run's `Eos` |
| `schlieren` | **raw** `\|∇ρ\|`, central differences reaching into the ghost band |
| `solid` | `1.0` in an immersed-body cell, `0.0` in fluid; per frame, so a moving body records correctly |

Numerical schlieren is stored unshaded on purpose. The conventional mapping

```text
S = exp(-k · |∇ρ| / |∇ρ|_max)
```

needs a maximum over the *whole* movie, which only the renderer — who has seen
every frame — can take. Storing a shaded value would bake in a per-frame
normalisation, and a colour scale that moves from frame to frame is exactly what
a movie must not have.

Cells inside an immersed body report `NaN` for every field except `solid`. Their
interior states are whatever the IBM last mirrored there: right for the flux
stencil, wrong for a colour scale, and big enough to set the limits for every
frame. `NaN` is masked by the renderer; a number there would be a measurement
that was never made.

## Provenance

The `meta` block carries the plate title plus `host`, `arch` and
`created_unix`. `host` is `MAC_RUN_HOST` when the run was pushed to a Mac mini —
that is the machine that did the arithmetic — and the local hostname otherwise.
The renderer prints both into the figure, so a committed movie says where it was
computed, which is the fleet's rule for any number off a Mac.

## The gate: recording must not change the run

Two layers, both required:

1. `crates/cfd_output/src/movie.rs::tests::recording_does_not_move_the_solution`
   steps the same app twice, once with the plugin and once without, and compares
   the final `CfdState` as **raw bit patterns** — a movie that moved the answer
   by one ULP is still a movie that moved the answer. The same test then checks
   that the last recorded frame is exactly the `f32` image of that state.
2. `tools/movie_gate.py` runs a real benchmark case twice, recorded and not, and
   compares every output file byte for byte. Only wall-clock timings and
   host/arch strings are allowed to differ, and every skipped line is printed.
   For `bench_blast_waves` it additionally checks the stream's last frame
   against the bench's own committed `rho` column, cell by cell, as exact `f32`
   equality.

Both gates passed on `Elizabeths-Mac-Mini` (aarch64-apple-darwin) on
2026-12-05; the evidence is quoted in the top-level README's gallery section.

## Reading one

Rust: `cfd_output::MovieFile::read(path)`.
Python: `tools/render_movie.py --probe <path>` prints the header, or import the
`Movie` class from that file.
