#!/usr/bin/env python3
"""Drive the double Mach reflection benchmark, measure its triple points, and
regenerate the committed plots and the README verdict block.

    python3 examples/bench_double_mach_reflection/sweep.py --run   # run + analyse
    python3 examples/bench_double_mach_reflection/sweep.py         # analyse out/

    # the landing run: the three affordable rungs pinned to one Mac mini
    python3 .../sweep.py --run --only uniform --mac-host mini-2 \
        --resolutions 60,120,240
    python3 .../sweep.py --run --only amr     # p4est, so elizabeth-hpc

Every number in the verdict comes from the density arrays the Rust binary wrote
(`out/<case>/rho.npy`); the acceptance bands come from `config.toml` and are
never recomputed from the results.

Uniform cases go to a Mac mini through `~/projects/fleet/bin/mac-run`; the AMR
cases need p4est, which is not installed on the Macs, so they run locally.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

CASE = Path(__file__).resolve().parent
ROOT = CASE.parents[1]
OUT = ROOT / "out"
PLOTS = CASE / "plots"
BIN = "double_mach_reflection"


# ── configuration ────────────────────────────────────────────────────────────


def load_config() -> dict:
    with (CASE / "config.toml").open("rb") as f:
        return tomllib.load(f)


# ── running ──────────────────────────────────────────────────────────────────


def run_uniform(n: int, mac_host: str | None = None) -> None:
    """Run one uniform case on a Mac mini, falling back to the local queue.

    `mac_host` pins every case to one named Mac (`mini-1` / `mini-2`). The
    resolution series is compared against itself, so letting `mac-run --host
    auto` spread the ladder across two machines mixes two sets of last-bit
    floating-point results into one convergence reading. Pin the host when the
    ladder itself is the measurement; leave it unset to use whichever Mac is
    free. The host that actually ran each case is recorded in its
    `summary.json` from `MAC_RUN_HOST` either way.
    """
    out = f"out/uniform_{n}"
    cmd = [
        str(Path.home() / "projects/fleet/bin/mac-run"),
        *(("--host", mac_host) if mac_host else ()),
        "--pull",
        out,
        "--",
        f"cargo build --release --bin {BIN} >/dev/null && "
        f"./target/release/{BIN} --mode uniform --n {n} --out {out}",
    ]
    print(f"[sweep] uniform n={n} -> mac-run")
    rc = subprocess.run(cmd, cwd=ROOT).returncode
    if rc == 75:  # no usable Mac: fall back to the local queue
        print("[sweep] no Mac available; running locally")
        rc = subprocess.run(
            ["cargo", "run", "--release", "--bin", BIN, "--",
             "--mode", "uniform", "--n", str(n), "--out", out],
            cwd=ROOT,
        ).returncode
    if rc != 0:
        raise SystemExit(f"uniform n={n} failed with exit {rc}")


def run_amr(base: int, levels: int) -> None:
    out = f"out/amr_{base}x{2 ** levels}"
    print(f"[sweep] amr base={base} levels={levels} -> local (p4est)")
    rc = subprocess.run(
        ["cargo", "run", "--release", "--features", "mpi_backend", "--bin", BIN, "--",
         "--mode", "amr", "--n", str(base), "--levels", str(levels), "--out", out],
        cwd=ROOT,
    ).returncode
    if rc != 0:
        raise SystemExit(f"amr base={base} failed with exit {rc}")


# ── loading ──────────────────────────────────────────────────────────────────


class Field:
    """One run's sampled density/vertical-momentum picture plus its metadata."""

    def __init__(self, path: Path):
        self.path = path
        self.meta = json.loads((path / "summary.json").read_text())
        self.rho = np.load(path / "rho.npy")
        self.rhov = np.load(path / "rhov.npy")
        lvl = path / "level.npy"
        self.level = np.load(lvl) if lvl.exists() else None
        ny, nx = self.rho.shape
        vx, vy = self.meta["view_x"], self.meta["domain_y"]
        self.x = (np.arange(nx) + 0.5) * vx / nx
        self.y = (np.arange(ny) + 0.5) * vy / ny
        self.h = self.meta["finest_h"]

    @property
    def label(self) -> str:
        if self.meta["mode"] == "amr":
            return f"AMR base 1/{self.meta['n_base']} + {self.meta['levels']} level"
        return f"uniform 1/{self.meta['n_base']}"


# ── the detection rule ───────────────────────────────────────────────────────


def _cross_from_right(vals: np.ndarray, coord: np.ndarray, level: float):
    """Largest coordinate at which `vals >= level`, linearly interpolated.

    Scans from the high end inward for the first sample at or above `level`,
    then interpolates between it and its right-hand neighbour. Returns None if
    nothing reaches the level.
    """
    idx = np.nonzero(vals >= level)[0]
    if idx.size == 0:
        return None
    i = idx[-1]
    if i + 1 >= vals.size:
        return float(coord[i])
    a, b = vals[i], vals[i + 1]
    if a == b:
        return float(coord[i])
    f = (a - level) / (a - b)
    return float(coord[i] + f * (coord[i + 1] - coord[i]))


def _fit(u: np.ndarray, v: np.ndarray):
    """Least-squares v = a + b*u; returns (a, b)."""
    b, a = np.polyfit(u, v, 1)
    return a, b


def primary_triple_point(f: Field, det: dict):
    """Intersection of the incident-shock front and the Mach-stem front.

    Front locus: for each sample row, the largest x where rho >= rho_half
    (the midpoint of the incident shock's density jump). Above the triple
    point that locus is the incident shock; below it, the Mach stem, which
    stands further downstream. Two straight-line fits over the declared bands
    intersect at the triple point.
    """
    xs, ys = [], []
    for j, y in enumerate(f.y):
        xf = _cross_from_right(f.rho[j], f.x, det["rho_half"])
        if xf is not None:
            xs.append(xf)
            ys.append(y)
    xs, ys = np.asarray(xs), np.asarray(ys)
    inc = (ys >= det["incident_band"][0]) & (ys <= det["incident_band"][1])
    stem = (ys >= det["machstem_band"][0]) & (ys <= det["machstem_band"][1])
    if inc.sum() < 3 or stem.sum() < 3:
        return None, (xs, ys)
    ai, bi = _fit(ys[inc], xs[inc])
    am, bm = _fit(ys[stem], xs[stem])
    if abs(bi - bm) < 1e-9:
        return None, (xs, ys)
    y_tp = (am - ai) / (bi - bm)
    return (ai + bi * y_tp, y_tp), (xs, ys)


def secondary_triple_point(f: Field, det: dict):
    """Intersection of the reflected shock and the secondary Mach stem.

    Front locus: for each sample column, the largest y where rho >= rho_sec,
    a level that sits above the once-shocked density 8.0 found ahead of both
    fronts and below the twice-shocked density behind them. The locus kinks at
    the secondary triple point; two straight-line fits either side of the kink
    intersect there.
    """
    xs, ys = [], []
    for i, x in enumerate(f.x):
        yt = _cross_from_right(f.rho[:, i], f.y, det["rho_sec"])
        if yt is not None:
            xs.append(x)
            ys.append(yt)
    xs, ys = np.asarray(xs), np.asarray(ys)
    refl = (xs >= det["reflected_band"][0]) & (xs <= det["reflected_band"][1])
    stem = (xs >= det["secondary_stem_band"][0]) & (xs <= det["secondary_stem_band"][1])
    if refl.sum() < 3 or stem.sum() < 3:
        return None, (xs, ys)
    ar, br = _fit(xs[refl], ys[refl])
    am, bm = _fit(xs[stem], ys[stem])
    if abs(br - bm) < 1e-9:
        return None, (xs, ys)
    x_tp = (am - ar) / (br - bm)
    return (x_tp, ar + br * x_tp), (xs, ys)


# ── AMR structure diagnostics ────────────────────────────────────────────────


def jet_peak(f: Field, box):
    x0, x1, y0, y1 = box
    i = (f.x >= x0) & (f.x <= x1)
    j = (f.y >= y0) & (f.y <= y1)
    sub = f.rho[np.ix_(j, i)]
    k = np.unravel_index(np.nanargmax(sub), sub.shape)
    return float(sub[k]), float(f.x[i][k[1]]), float(f.y[j][k[0]])


def slip_line(f: Field, cut_x: float, band):
    """Locate the primary slip line on a vertical cut, and measure how sharp it
    is: the largest density jump between adjacent samples inside the band."""
    i = int(np.argmin(np.abs(f.x - cut_x)))
    j = (f.y >= band[0]) & (f.y <= band[1])
    col = f.rho[j, i]
    yy = f.y[j]
    d = np.abs(np.diff(col))
    k = int(np.argmax(d))
    return float(0.5 * (yy[k] + yy[k + 1])), float(d[k])


# ── bands ────────────────────────────────────────────────────────────────────


def accepted_interval(ref: dict, key: str, h: float):
    """Hull of the two published readings, widened by the figure-reading
    uncertainty and by the declared resolution allowance in finest cells."""
    a = ref[f"{key}_wc"]
    b = ref[f"{key}_kemm"]
    pad = ref["read_uncertainty"] + ref["resolution_cells"] * h
    return [
        (min(a[0], b[0]) - pad, max(a[0], b[0]) + pad),
        (min(a[1], b[1]) - pad, max(a[1], b[1]) + pad),
    ]


# ── plots ────────────────────────────────────────────────────────────────────


def contour_levels(cfg):
    p = cfg["problem"]
    return np.linspace(p["contour_lo"], p["contour_hi"], p["contour_n"])


def plot_resolution_series(cfg, fields, results):
    levels = contour_levels(cfg)
    n = len(fields)
    fig, axes = plt.subplots(n, 1, figsize=(9.2, 2.1 * n + 0.9), dpi=150, sharex=True)
    axes = np.atleast_1d(axes)
    for ax, f in zip(axes, fields):
        ax.contour(f.x, f.y, f.rho, levels=levels, colors="k", linewidths=0.35)
        tp = results[f.path.name]
        for key, c, m in (("primary", "#cc3311", "o"), ("secondary", "#0077bb", "s")):
            p = tp.get(key)
            if p:
                ax.plot(p[0], p[1], m, mfc="none", mec=c, ms=7, mew=1.3)
        ax.set_aspect("equal")
        ax.set_xlim(0, cfg["problem"]["view_x"])
        ax.set_ylim(0, 1)
        ax.set_ylabel("y")
        ax.set_title(
            f"{f.label}  (t = {f.meta['time']:.3f}, {f.meta['n_cells']} cells)",
            fontsize=9,
        )
    axes[-1].set_xlabel("x")
    fig.suptitle(
        "Double Mach reflection, density, "
        f"{cfg['problem']['contour_n']} contours "
        f"{cfg['problem']['contour_lo']}–{cfg['problem']['contour_hi']} "
        "(the levels of Woodward & Colella 1984 Fig. 4a)",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(PLOTS / "density_resolution_series.png")
    plt.close(fig)


def plot_triple_points(cfg, fields, results):
    ref = cfg["reference"]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0), dpi=150)
    for ax, key, title in zip(axes, ("primary", "secondary"), ("Primary", "Secondary")):
        hs, xs, ys = [], [], []
        for f in fields:
            if f.meta["mode"] != "uniform":
                continue
            p = results[f.path.name].get(key)
            if p:
                hs.append(f.h)
                xs.append(p[0])
                ys.append(p[1])
        wc, km = ref[f"{key}_wc"], ref[f"{key}_kemm"]
        ax.plot(xs, ys, "o-", color="#4477aa", label="this solver, uniform")
        for h, x, y in zip(hs, xs, ys):
            ax.annotate(f"1/{int(round(1 / h))}", (x, y), fontsize=7,
                        textcoords="offset points", xytext=(5, 4))
        for f in fields:
            if f.meta["mode"] != "amr":
                continue
            p = results[f.path.name].get(key)
            if p:
                ax.plot(p[0], p[1], "D", color="#ee7733", label=f.label)
        ax.plot(*wc, "*", ms=13, color="#cc3311", label="WC1984 Fig. 4a (read)")
        ax.plot(*km, "P", ms=9, color="#009988", label="Kemm 2014 Fig. 4 (read)")
        hmin = min(hs) if hs else 1 / 480
        (xlo, xhi), (ylo, yhi) = accepted_interval(ref, key, hmin)
        ax.add_patch(
            plt.Rectangle((xlo, ylo), xhi - xlo, yhi - ylo, fc="#999999", alpha=0.18,
                          ec="#555555", ls="--", lw=0.8, label="accepted band (finest)")
        )
        ax.set_title(f"{title} triple point at t = 0.2", fontsize=10)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7, loc="best")
    fig.tight_layout()
    fig.savefig(PLOTS / "triple_point_convergence.png")
    plt.close(fig)


def plot_amr_compare(cfg, amr: Field, uni: Field, results):
    levels = contour_levels(cfg)
    fig = plt.figure(figsize=(9.6, 7.2), dpi=150)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 1.35])
    for row, f, name in ((0, uni, "AMR off"), (1, amr, "AMR on")):
        ax = fig.add_subplot(gs[row, :])
        ax.contour(f.x, f.y, f.rho, levels=levels, colors="k", linewidths=0.35)
        ax.set_aspect("equal")
        ax.set_xlim(0, cfg["problem"]["view_x"])
        ax.set_ylim(0, 1)
        ax.set_title(f"{name}: {f.label}, {f.meta['n_cells']} cells", fontsize=9)
        ax.set_ylabel("y")
    axl = fig.add_subplot(gs[2, 0])
    if amr.level is not None:
        im = axl.pcolormesh(amr.x, amr.y, amr.level, cmap="viridis", shading="auto")
        fig.colorbar(im, ax=axl, label="refinement level", fraction=0.03)
    axl.set_aspect("equal")
    axl.set_xlim(0, cfg["problem"]["view_x"])
    axl.set_ylim(0, 1)
    axl.set_title("final AMR level map", fontsize=9)
    axl.set_xlabel("x")

    axz = fig.add_subplot(gs[2, 1])
    box = cfg["gates"]["jet_box"]
    for f, c, lab in ((uni, "#333333", "AMR off"), (amr, "#ee7733", "AMR on")):
        axz.contour(f.x, f.y, f.rho, levels=levels, colors=c, linewidths=0.5)
        axz.plot([], [], color=c, label=lab)
    axz.set_xlim(2.1, 2.95)
    axz.set_ylim(0, 0.45)
    axz.set_aspect("equal")
    axz.set_title("wall jet and primary slip line", fontsize=9)
    axz.axvline(cfg["gates"]["slip_cut_x"], color="#0077bb", ls=":", lw=0.9)
    axz.add_patch(plt.Rectangle((box[0], box[2]), box[1] - box[0], box[3] - box[2],
                                fc="none", ec="#cc3311", ls="--", lw=0.8))
    axz.legend(fontsize=7)
    axz.set_xlabel("x")
    fig.tight_layout()
    fig.savefig(PLOTS / "amr_on_off.png")
    plt.close(fig)


# ── verdict ──────────────────────────────────────────────────────────────────


def fmt_pt(p):
    return "n/a" if p is None else f"({p[0]:.3f}, {p[1]:.3f})"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true", help="execute the cases first")
    ap.add_argument("--only", default=None, help="uniform | amr")
    ap.add_argument(
        "--resolutions",
        default=None,
        metavar="60,120,240",
        help="run only these uniform rungs (default: all of [resolutions].uniform). "
             "Filters the RUN loop only -- the analysis always reads the full "
             "declared ladder from config.toml, so a rung left out still shows up "
             "in the verdict as a case not present in out/ instead of silently "
             "disappearing. Use it to run the expensive 1/480 rung as its own job.",
    )
    ap.add_argument(
        "--mac-host",
        default=None,
        metavar="mini-1|mini-2",
        help="pin every uniform case to one named Mac mini (see run_uniform)",
    )
    args = ap.parse_args()
    cfg = load_config()
    res, det, ref, gates = cfg["resolutions"], cfg["detect"], cfg["reference"], cfg["gates"]
    PLOTS.mkdir(exist_ok=True)

    if args.run:
        if args.only in (None, "uniform"):
            todo = res["uniform"]
            if args.resolutions:
                want = [int(t) for t in args.resolutions.split(",") if t.strip()]
                unknown = [n for n in want if n not in res["uniform"]]
                if unknown:
                    raise SystemExit(
                        f"--resolutions {unknown} not in the declared ladder "
                        f"{res['uniform']}; add it to config.toml first so the "
                        f"band and the declared case list stay the source of truth"
                    )
                todo = want
            for n in todo:
                run_uniform(n, args.mac_host)
        if args.only in (None, "amr"):
            run_amr(res["amr_base"], res["amr_levels"])

    cases = [OUT / f"uniform_{n}" for n in res["uniform"]]
    cases.append(OUT / f"amr_{res['amr_base']}x{2 ** res['amr_levels']}")
    fields = [Field(p) for p in cases if (p / "summary.json").exists()]
    if not fields:
        raise SystemExit("no completed cases found under out/ — run with --run")
    missing = [p.name for p in cases if not (p / "summary.json").exists()]

    results, rows = {}, []
    for f in fields:
        p1, _ = primary_triple_point(f, det)
        p2, _ = secondary_triple_point(f, det)
        results[f.path.name] = {"primary": p1, "secondary": p2}
        rows.append((f, p1, p2))

    uni = [f for f in fields if f.meta["mode"] == "uniform"]
    uni.sort(key=lambda f: f.h)
    amrs = [f for f in fields if f.meta["mode"] == "amr"]

    checks = []

    # G1/G2 — the finest uniform run against the published interval.
    if uni:
        finest = uni[0]
        for key, label in (("primary", "G1 primary triple point"),
                           ("secondary", "G2 secondary triple point")):
            p = results[finest.path.name][key]
            (xlo, xhi), (ylo, yhi) = accepted_interval(ref, key, finest.h)
            ok = p is not None and xlo <= p[0] <= xhi and ylo <= p[1] <= yhi
            checks.append((
                f"{label} ({finest.label})",
                fmt_pt(p),
                f"x in [{xlo:.3f}, {xhi:.3f}], y in [{ylo:.3f}, {yhi:.3f}]",
                ok,
            ))

    # G3/G4 — AMR against the matched uniform run.
    match = next((f for f in uni if f.meta["finest_n"] == res["amr_match"]), None)
    for amr in amrs:
        if match is None:
            checks.append((f"G3 AMR vs matched uniform ({amr.label})", "n/a",
                           f"needs uniform 1/{res['amr_match']}", False))
            continue
        tol = gates["amr_triple_point_cells"] * amr.h
        for key, label in (("primary", "G3a primary"), ("secondary", "G3b secondary")):
            a, u = results[amr.path.name][key], results[match.path.name][key]
            if a is None or u is None:
                checks.append((f"{label} AMR vs uniform", "n/a", "detection failed", False))
                continue
            d = math.hypot(a[0] - u[0], a[1] - u[1])
            checks.append((f"{label} triple point, AMR vs matched uniform",
                           f"{d:.4f} ({d / amr.h:.1f} cells)",
                           f"<= {tol:.4f} ({gates['amr_triple_point_cells']:.0f} cells)",
                           d <= tol))
        ja, jx, _ = jet_peak(amr, gates["jet_box"])
        ju, jxu, _ = jet_peak(match, gates["jet_box"])
        rel = abs(ja / ju - 1.0)
        checks.append(("G4a wall-jet peak density, AMR vs uniform",
                       f"{ja:.3f} vs {ju:.3f} (rel {rel:.3f})",
                       f"rel <= {gates['jet_peak_rel_tol']}",
                       rel <= gates["jet_peak_rel_tol"]))
        dx = abs(jx - jxu)
        checks.append(("G4b wall-jet peak location",
                       f"dx = {dx:.4f} ({dx / amr.h:.1f} cells)",
                       f"<= {gates['jet_location_cells']:.0f} cells",
                       dx <= gates["jet_location_cells"] * amr.h))
        ya, sa = slip_line(amr, gates["slip_cut_x"], gates["slip_band"])
        yu, su = slip_line(match, gates["slip_cut_x"], gates["slip_band"])
        dy = abs(ya - yu)
        checks.append((f"G4c primary slip line at x = {gates['slip_cut_x']}",
                       f"y = {ya:.3f} vs {yu:.3f} ({dy / amr.h:.1f} cells)",
                       f"<= {gates['slip_location_cells']:.0f} cells",
                       dy <= gates["slip_location_cells"] * amr.h))
        frac = sa / su if su > 0 else 0.0
        checks.append(("G4d primary slip-line sharpness retained",
                       f"{sa:.3f} / {su:.3f} = {frac:.2f}",
                       f">= {gates['slip_sharpness_frac']}",
                       frac >= gates["slip_sharpness_frac"]))
        checks.append(("G5b regrid transfer mass residual",
                       f"{amr.meta['regrid_mass_residual']:.3e} "
                       f"over {amr.meta['n_regrids']} regrids",
                       f"<= {gates['regrid_mass_tol']:.0e}",
                       amr.meta["regrid_mass_residual"] <= gates["regrid_mass_tol"]))

    # G5a — the discrete mass budget, every case.
    worst = max(f.meta["mass_residual"] for f in fields)
    checks.append(("G5a discrete mass budget |M(T) - M(0) + outflow| / M(0), worst case",
                   f"{worst:.3e}", f"<= {gates['mass_residual_tol']:.0e}",
                   worst <= gates["mass_residual_tol"]))

    plot_resolution_series(cfg, uni + amrs, results)
    plot_triple_points(cfg, fields, results)
    if amrs and match is not None:
        plot_amr_compare(cfg, amrs[0], match, results)

    verdict = "PASS" if all(bool(c[3]) for c in checks) else "FAIL"
    lines = [
        "| gate | measured | band | verdict |",
        "| --- | --- | --- | --- |",
    ]
    for name, meas, band, ok in checks:
        lines.append(f"| {name} | {meas} | {band} | {'PASS' if ok else 'FAIL'} |")
    lines.append("")
    lines.append("| case | cells | steps | wall s | host | arch | primary TP | secondary TP |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for f, p1, p2 in rows:
        m = f.meta
        lines.append(
            f"| {f.label} | {m['n_cells']} | {m['steps']} | {m['wall_s']:.0f} | "
            f"{m['host']} | {m['arch']} | {fmt_pt(p1)} | {fmt_pt(p2)} |"
        )
    if missing:
        lines.append("")
        lines.append(f"Cases not present in `out/`: {', '.join(missing)}.")
    lines.append("")
    lines.append(f"**Overall: {verdict}**")
    block = "\n".join(lines)

    readme = CASE / "README.md"
    if readme.exists():
        text = readme.read_text()
        start, end = "<!-- BEGIN RESULTS -->", "<!-- END RESULTS -->"
        if start in text and end in text:
            head = text.split(start)[0]
            tail = text.split(end)[1]
            readme.write_text(f"{head}{start}\n{block}\n{end}{tail}")

    (CASE / "results.json").write_text(
        json.dumps(
            {
                "verdict": verdict,
                "checks": [
                    {"name": n, "measured": str(m), "band": str(b), "pass": bool(ok)}
                    for n, m, b, ok in checks
                ],
                "cases": {
                    f.path.name: {**f.meta, **results[f.path.name]} for f in fields
                },
                "missing": missing,
            },
            indent=2,
        )
        + "\n"
    )
    print(block)
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
