#!/usr/bin/env python3
"""Render a `.cfdmovie` stream (see `crates/field_efvm_output/src/movie.rs`) to MP4 + GIF.

    tools/render_movie.py --probe out/dmr.cfdmovie
    tools/render_movie.py out/blast.cfdmovie --field density \
        --title "Woodward-Colella blast waves" --out examples/bench_blast_waves/movies/blast
    tools/render_movie.py --compare a.cfdmovie b.cfdmovie --labels "HLLC,Rusanov" \
        --field schlieren --out .../movies/cyl_m20

Why this shape
--------------
* **No system ffmpeg.** `ffmpeg` is not installed on elizabeth-hpc or the Macs,
  and installing it is not an agent's call. The `imageio-ffmpeg` wheel ships a
  static ffmpeg binary, so `uv run --with imageio-ffmpeg` gets one with no root
  and no package manager. If even that fails the GIF is still written, by
  Pillow, and the script says so and exits 0 — a missing MP4 must not fail a
  bench's plot stage.
* **Fixed colour scale, stated on the plate.** A movie whose colour limits are
  recomputed per frame shows a shock that is always the same brightness and
  hides the thing you wanted to see. Limits are taken **once**, over every
  frame that will be rendered, and printed into the figure. `--vmin/--vmax`
  override them.
* **`python -I`, under `uv`.** Re-execs itself through `uv run` with the three
  wheels it needs, as `bench_carbuncle/sweep.py` does for matplotlib. `-I`
  keeps `sys.path[0]` and the environment out of it, so a stray `numpy.py`
  next to a `.cfdmovie` cannot be imported.
* **It reads only the stream.** No app, no solver, no Mac. Committed movies are
  therefore regenerable from a fresh clone plus the `.cfdmovie` files.

Numerical schlieren
-------------------
`--field schlieren` reads the raw `|∇ρ|` the plugin stored and shades it the
conventional way,

    S = exp(-k · |∇ρ| / |∇ρ|_max)        (k = --schlieren-k, default 12)

on an inverted grey map, so a strong gradient is dark. `|∇ρ|_max` is a
percentile over the whole movie (`--clip-percentile`, default 99.5) rather than
the true maximum, because a single carbuncle cell or a staircase-body corner
otherwise sets the scale and washes the whole field out.
"""

from __future__ import annotations

import argparse
import math
import os
import struct
import sys
from pathlib import Path

MAGIC = b"CFDMOVIE"
VERSION = 1
FRAME_SENTINEL = 0x4D415246

UV_FLAG = "CFD_RENDER_MOVIE_UV"
WHEELS = ["numpy", "matplotlib", "pillow", "imageio-ffmpeg"]


def ensure_deps() -> None:
    """Re-exec under `uv run` with the wheels this script needs."""
    try:
        import imageio_ffmpeg  # noqa: F401
        import matplotlib  # noqa: F401
        import numpy  # noqa: F401
        import PIL  # noqa: F401
        return
    except ImportError:
        pass
    if os.environ.get(UV_FLAG):
        sys.exit(f"render_movie: {' / '.join(WHEELS)} unavailable even under uv")
    os.environ[UV_FLAG] = "1"
    args = ["uv", "run", "--quiet"]
    for w in WHEELS:
        args += ["--with", w]
    # `-I`: isolated. Keeps the cwd and any PYTHON* env out of sys.path.
    args += ["python3", "-I", str(Path(__file__).resolve()), *sys.argv[1:]]
    os.execvp("uv", args)


# ───────────────────────────── the format ─────────────────────────────────────


class Movie:
    """A decoded `.cfdmovie`. Frames are memory-mapped lazily by index."""

    def __init__(self, path: Path):
        import numpy as np

        self.path = Path(path)
        raw = self.path.read_bytes()
        if raw[:8] != MAGIC:
            raise ValueError(f"{path}: not a .cfdmovie (magic {raw[:8]!r})")
        off = 8
        (version, _flags) = struct.unpack_from("<II", raw, off)
        off += 8
        if version != VERSION:
            raise ValueError(f"{path}: unsupported .cfdmovie version {version}")
        ni, nj, nk = struct.unpack_from("<III", raw, off)
        off += 12
        self.dims = (int(ni), int(nj), int(nk))
        self.bounds_lo = struct.unpack_from("<3d", raw, off)
        off += 24
        self.bounds_hi = struct.unpack_from("<3d", raw, off)
        off += 24
        (n_fields,) = struct.unpack_from("<I", raw, off)
        off += 4
        self.fields: list[str] = []
        for _ in range(n_fields):
            (ln,) = struct.unpack_from("<I", raw, off)
            off += 4
            self.fields.append(raw[off : off + ln].decode("utf-8"))
            off += ln
        (ml,) = struct.unpack_from("<I", raw, off)
        off += 4
        meta_text = raw[off : off + ml].decode("utf-8")
        off += ml
        self.meta: dict[str, str] = {}
        for line in meta_text.splitlines():
            if " = " in line:
                k, v = line.split(" = ", 1)
                self.meta[k] = v

        self.n_cells = ni * nj * nk
        self.values_per_frame = self.n_cells * n_fields
        self.frame_bytes = 4 + 8 + 8 + 4 * self.values_per_frame
        self._header_bytes = off
        self._raw = raw

        n_whole = (len(raw) - off) // self.frame_bytes
        self.steps: list[int] = []
        self.times: list[float] = []
        for f in range(n_whole):
            p = off + f * self.frame_bytes
            (sent,) = struct.unpack_from("<I", raw, p)
            if sent != FRAME_SENTINEL:
                raise ValueError(f"{path}: bad frame sentinel {sent:#x} at byte {p}")
            step, t = struct.unpack_from("<Qd", raw, p + 4)
            self.steps.append(int(step))
            self.times.append(float(t))
        self.n_frames = n_whole
        self._np = np
        trailing = len(raw) - off - n_whole * self.frame_bytes
        self.truncated_bytes = trailing

    def field_index(self, name: str) -> int:
        if name not in self.fields:
            raise SystemExit(
                f"{self.path}: no field {name!r}; it has {', '.join(self.fields)}"
            )
        return self.fields.index(name)

    def plane(self, frame: int, name: str):
        """One field of one frame as a `(nj, ni)` array (k = 0 slice)."""
        np = self._np
        fi = self.field_index(name)
        ni, nj, nk = self.dims
        base = self._header_bytes + frame * self.frame_bytes + 20 + 4 * fi * self.n_cells
        a = np.frombuffer(self._raw, dtype="<f4", count=self.n_cells, offset=base)
        a = a.reshape((nk, nj, ni))
        return a[0].astype(np.float64)

    def line(self, frame: int, name: str):
        """One field of one frame along x, for a 1-D (`nj = nk = 1`) run."""
        return self.plane(frame, name)[0]

    def solid_plane(self, frame: int):
        if "solid" not in self.fields:
            return None
        return self.plane(frame, "solid") > 0.5

    def describe(self) -> str:
        ni, nj, nk = self.dims
        lines = [
            f"{self.path}",
            f"  dims        {ni} x {nj} x {nk}  ({self.n_cells} cells)",
            f"  extent      x [{self.bounds_lo[0]:.6g}, {self.bounds_hi[0]:.6g}]"
            f"  y [{self.bounds_lo[1]:.6g}, {self.bounds_hi[1]:.6g}]"
            f"  z [{self.bounds_lo[2]:.6g}, {self.bounds_hi[2]:.6g}]",
            f"  fields      {', '.join(self.fields)}",
            f"  frames      {self.n_frames}",
            f"  bytes/frame {self.frame_bytes}",
        ]
        if self.n_frames:
            lines.append(
                f"  steps       {self.steps[0]} .. {self.steps[-1]}"
                f"   t {self.times[0]:.6g} .. {self.times[-1]:.6g}"
            )
        if self.truncated_bytes:
            lines.append(
                f"  NOTE        {self.truncated_bytes} trailing bytes = one partial"
                " frame, dropped (the run was cut short)"
            )
        for k, v in self.meta.items():
            lines.append(f"  {k:<11} {v}")
        return "\n".join(lines)


# ───────────────────────────── scaling ───────────────────────────────────────

LABELS = {
    "density": r"$\rho$",
    "pressure": r"$p$",
    "temperature": r"$T$",
    "mach": r"$M$",
    "speed": r"$|u|$",
    "schlieren": r"numerical schlieren $\exp(-k|\nabla\rho|/|\nabla\rho|_{\max})$",
}
CMAPS = {
    "density": "inferno",
    "pressure": "magma",
    "temperature": "inferno",
    "mach": "turbo",
    "speed": "viridis",
    # Not `gray_r`: the stored shading S = exp(-k|grad rho|/max) is *low* where
    # the gradient is strong, so plain `gray` puts the shock dark on a light
    # field — the way a real schlieren photograph reads.
    "schlieren": "gray",
}


def frame_indices(n: int, want: int | None) -> list[int]:
    """Up to `want` frame indices, evenly spaced, always including the last."""
    if want is None or want <= 0 or n <= want:
        return list(range(n))
    idx = [round(i * (n - 1) / (want - 1)) for i in range(want)]
    out: list[int] = []
    for i in idx:
        if not out or i > out[-1]:
            out.append(i)
    return out


def scan_limits(movies, field: str, frames_per_movie, pct: float):
    """Colour limits over every frame that will be rendered, ignoring NaN."""
    import numpy as np

    lo_c, hi_c = [], []
    for mv, idxs in zip(movies, frames_per_movie):
        for f in idxs:
            a = mv.plane(f, field)
            a = a[np.isfinite(a)]
            if a.size == 0:
                continue
            lo_c.append(np.percentile(a, 100.0 - pct))
            hi_c.append(np.percentile(a, pct))
    if not lo_c:
        return 0.0, 1.0
    return float(min(lo_c)), float(max(hi_c))


def shade_schlieren(a, gmax: float, k: float):
    import numpy as np

    with np.errstate(invalid="ignore"):
        s = np.exp(-k * np.clip(a, 0.0, None) / max(gmax, 1e-300))
    return s


# ───────────────────────────── rendering ─────────────────────────────────────


def build_figure(args, movies, labels, field, is_1d):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(movies)
    if is_1d:
        height = 4.2
        fig, axes = plt.subplots(
            1, n, figsize=(6.4 * n, height), dpi=args.dpi, squeeze=False, layout="constrained"
        )
    else:
        # Aspect from the first movie's extent, so the picture is to scale.
        mv = movies[0]
        w = mv.bounds_hi[0] - mv.bounds_lo[0]
        h = mv.bounds_hi[1] - mv.bounds_lo[1]
        ar = max(h / w, 1e-3)
        height = 5.6 * ar + 1.1
        fig, axes = plt.subplots(
            1,
            n,
            figsize=(5.6 * n, height),
            dpi=args.dpi,
            squeeze=False,
            layout="constrained",
        )
    # Constrained layout accounts for neither the bare `fig.text` provenance
    # line nor the two-line `suptitle`, so reserve a strip for each. Its `rect`
    # is (left, bottom, WIDTH, HEIGHT) — not (…, right, top); getting that wrong
    # pushes the axes straight through the title.
    foot = 0.30 / height
    head = 0.50 / height
    fig.get_layout_engine().set(rect=(0.0, foot, 1.0, 1.0 - foot - head))
    return fig, [axes[0][i] for i in range(n)]


def render(args) -> int:
    import numpy as np
    from PIL import Image

    movies = [Movie(Path(p)) for p in args.inputs]
    if args.probe:
        for mv in movies:
            print(mv.describe())
        return 0

    for mv in movies:
        if mv.n_frames == 0:
            sys.exit(f"{mv.path}: no complete frames to render")
    field = args.field
    labels = (args.labels.split(",") if args.labels else [mv.path.stem for mv in movies])
    if len(labels) != len(movies):
        sys.exit(f"--labels has {len(labels)} entries for {len(movies)} inputs")

    # Frame selection. Panels are aligned by *index*, so a comparison of two
    # runs with different step counts is rendered over each run's own frames and
    # the per-panel time stamp says which time each panel is actually at.
    per_movie = [frame_indices(mv.n_frames, args.max_frames) for mv in movies]
    n_render = min(len(x) for x in per_movie)
    per_movie = [x[:n_render] for x in per_movie]
    print(f"[render] {n_render} frames x {len(movies)} panel(s), field={field}")

    is_1d = all(mv.dims[1] == 1 and mv.dims[2] == 1 for mv in movies)

    # Fixed scale, taken once.
    if field == "schlieren":
        _, gmax = scan_limits(movies, field, per_movie, args.clip_percentile)
        vmin, vmax = 0.0, 1.0
        print(f"[render] |grad rho| max (p{args.clip_percentile}) = {gmax:.6g}, k = {args.schlieren_k}")
    else:
        gmax = None
        vmin, vmax = scan_limits(movies, field, per_movie, args.clip_percentile)
        if args.vmin is not None:
            vmin = args.vmin
        if args.vmax is not None:
            vmax = args.vmax
        if not math.isfinite(vmin) or not math.isfinite(vmax) or vmax <= vmin:
            vmin, vmax = (vmin, vmin + 1.0) if math.isfinite(vmin) else (0.0, 1.0)
        print(f"[render] fixed colour scale: [{vmin:.6g}, {vmax:.6g}]")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = build_figure(args, movies, labels, field, is_1d)
    # `.copy()`: `get_cmap` hands back the *registered* colormap, and mutating a
    # registered one is deprecated in matplotlib >= 3.9. Immersed-body cells are
    # NaN in the stream, so "bad" is the body colour.
    cmap = plt.get_cmap(args.cmap or CMAPS.get(field, "viridis")).copy()
    cmap.set_bad(color="#3a3a3a")
    host = movies[0].meta.get("host", "unknown-host")
    arch = movies[0].meta.get("arch", "")
    title = args.title or movies[0].meta.get("title", movies[0].path.stem)

    artists = []
    for ax, mv, lab in zip(axes, movies, labels):
        ni, nj, _ = mv.dims
        if is_1d:
            x = np.linspace(mv.bounds_lo[0], mv.bounds_hi[0], ni + 1)
            x = 0.5 * (x[:-1] + x[1:])
            (ln,) = ax.plot(x, np.zeros(ni), lw=1.3, color="#1b3a6b")
            ax.set_xlim(mv.bounds_lo[0], mv.bounds_hi[0])
            ax.set_ylim(vmin, vmax)
            ax.set_xlabel("x")
            ax.set_ylabel(LABELS.get(field, field))
            ax.grid(alpha=0.25)
            artists.append(ln)
        else:
            extent = (mv.bounds_lo[0], mv.bounds_hi[0], mv.bounds_lo[1], mv.bounds_hi[1])
            im = ax.imshow(
                np.zeros((nj, ni)),
                origin="lower",
                extent=extent,
                vmin=vmin,
                vmax=vmax,
                cmap=cmap,
                interpolation="nearest",
                aspect="equal",
            )
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            artists.append(im)
        ax.set_title(lab, fontsize=11)
    if not is_1d:
        cb = fig.colorbar(artists[-1], ax=axes, shrink=0.85, pad=0.02)
        cb.set_label(LABELS.get(field, field))

    plate = fig.suptitle("", fontsize=13)
    foot = fig.text(
        0.01,
        0.012,
        "",
        fontsize=7.5,
        color="#444444",
        ha="left",
        va="bottom",
    )

    scale_note = (
        f"fixed scale [{vmin:.4g}, {vmax:.4g}]"
        if field != "schlieren"
        else f"fixed scale, k={args.schlieren_k}, |grad rho|max={gmax:.4g}"
    )

    def draw(f_local: int):
        for ax_i, (mv, idxs) in enumerate(zip(movies, per_movie)):
            f = idxs[f_local]
            a = mv.plane(f, field) if not is_1d else None
            if field == "schlieren" and not is_1d:
                a = shade_schlieren(a, gmax, args.schlieren_k)
            if is_1d:
                v = mv.line(idxs[f_local], field)
                if field == "schlieren":
                    v = shade_schlieren(v, gmax, args.schlieren_k)
                artists[ax_i].set_ydata(v)
            else:
                solid = mv.solid_plane(f)
                if solid is not None:
                    a = np.where(solid, np.nan, a)
                artists[ax_i].set_data(np.ma.masked_invalid(a))
            axes[ax_i].set_title(
                f"{labels[ax_i]}\nstep {mv.steps[f]}   t = {mv.times[f]:.6g}", fontsize=10
            )
        plate.set_text(title)
        foot.set_text(
            f"dev_field_efvm · {scale_note} · host {host} {arch} · frame {f_local + 1}/{n_render}"
        )
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
        return np.ascontiguousarray(buf)

    first = draw(0)
    h, w, _ = first.shape
    print(f"[render] frame size {w} x {h}")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    mp4 = out.with_suffix(".mp4")
    gif = out.with_suffix(".gif")

    # ── MP4 via the imageio-ffmpeg wheel ────────────────────────────────────
    writer = None
    mp4_err = None
    try:
        import imageio_ffmpeg

        print(f"[render] ffmpeg {imageio_ffmpeg.get_ffmpeg_version()} (wheel)")
        writer = imageio_ffmpeg.write_frames(
            str(mp4),
            (w, h),
            fps=args.fps,
            codec="libx264",
            pix_fmt_in="rgb24",
            pix_fmt_out="yuv420p",
            macro_block_size=16,
            quality=None,
            output_params=["-crf", str(args.crf), "-preset", "medium", "-movflags", "+faststart"],
        )
        writer.send(None)
    except Exception as e:  # noqa: BLE001 - a missing MP4 must not fail the stage
        mp4_err = e
        writer = None

    gif_every = max(1, args.gif_stride)
    gif_frames: list = []
    for f_local in range(n_render):
        rgb = first if f_local == 0 else draw(f_local)
        if writer is not None:
            writer.send(rgb.tobytes())
        if f_local % gif_every == 0 or f_local == n_render - 1:
            img = Image.fromarray(rgb)
            if args.gif_width and img.width > args.gif_width:
                scale = args.gif_width / img.width
                img = img.resize(
                    (args.gif_width, max(2, int(round(img.height * scale)))), Image.LANCZOS
                )
            gif_frames.append(img.convert("P", palette=Image.ADAPTIVE, colors=args.gif_colors))
    if writer is not None:
        writer.close()
        print(f"[render] wrote {mp4}  ({mp4.stat().st_size / 1e6:.2f} MB)")
    else:
        print(f"[render] NO MP4: {mp4_err} — the GIF below is the deliverable")

    gif_frames[0].save(
        gif,
        save_all=True,
        append_images=gif_frames[1:],
        duration=max(20, int(round(1000.0 * gif_every / args.fps))),
        loop=0,
        optimize=True,
        disposal=2,
    )
    print(f"[render] wrote {gif}  ({gif.stat().st_size / 1e6:.2f} MB, {len(gif_frames)} frames)")

    plt.close(fig)
    over = [p for p in (mp4, gif) if p.exists() and p.stat().st_size > args.max_mb * 1e6]
    for p in over:
        print(
            f"[render] WARNING {p.name} is {p.stat().st_size / 1e6:.2f} MB, over the"
            f" {args.max_mb} MB commit budget — lower --max-frames / --gif-width / --dpi"
        )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help=".cfdmovie file(s); several = side-by-side panels")
    ap.add_argument("--probe", action="store_true", help="print each file's header and exit")
    ap.add_argument("--field", default="density", help="field to render (see --probe)")
    ap.add_argument("--out", default="movie", help="output path stem; .mp4 and .gif are appended")
    ap.add_argument("--title", default=None, help="plate title (default: the stream's own)")
    ap.add_argument("--labels", default=None, help="comma-separated per-panel labels")
    ap.add_argument("--fps", type=float, default=24.0)
    ap.add_argument("--dpi", type=int, default=100)
    ap.add_argument("--crf", type=int, default=23, help="x264 quality, lower = bigger/better")
    ap.add_argument("--max-frames", type=int, default=240, help="subsample to at most this many; 0 = all")
    ap.add_argument("--cmap", default=None)
    ap.add_argument("--vmin", type=float, default=None)
    ap.add_argument("--vmax", type=float, default=None)
    ap.add_argument("--clip-percentile", type=float, default=99.5)
    ap.add_argument("--schlieren-k", type=float, default=12.0)
    ap.add_argument("--gif-width", type=int, default=720, help="0 = same as the MP4")
    ap.add_argument("--gif-stride", type=int, default=2, help="keep every Nth frame in the GIF")
    ap.add_argument("--gif-colors", type=int, default=128)
    ap.add_argument("--max-mb", type=float, default=5.0, help="warn above this size")
    args = ap.parse_args()
    if args.max_frames == 0:
        args.max_frames = None
    return render(args)


if __name__ == "__main__":
    ensure_deps()
    sys.exit(main())
