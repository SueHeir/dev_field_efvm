#!/usr/bin/env python3
"""Validation sweep, gate aggregation, plotting, and 1080p MP4 rendering for
`bench_moving_ibm_nozzle` (prescribed-motion rigid-body IBM + moving nozzle).

Usage:
    uv run --with matplotlib --with numpy --with imageio-ffmpeg \
        python3 examples/bench_moving_ibm_nozzle/sweep.py --plot-only
"""

import argparse
import csv
import json
import os
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "out"
PLOTS_DIR = ROOT / "plots"


# ─── .cfdmovie v1 reader ─────────────────────────────────────────────────────

def read_cfdmovie(path: Path):
    """Decode a dev_field_efvm `.cfdmovie` (version 1) binary stream."""
    with open(path, "rb") as f:
        magic = f.read(8)
        if magic != b"CFDMOVIE":
            raise ValueError(f"Bad magic {magic!r} in {path}")
        version, _flags = struct.unpack("<II", f.read(8))
        if version != 1:
            raise ValueError(f"Unsupported .cfdmovie version {version}")
        ni, nj, nk = struct.unpack("<III", f.read(12))
        bounds_lo = struct.unpack("<ddd", f.read(24))
        bounds_hi = struct.unpack("<ddd", f.read(24))
        (n_fields,) = struct.unpack("<I", f.read(4))
        fields = []
        for _ in range(n_fields):
            (nlen,) = struct.unpack("<I", f.read(4))
            fields.append(f.read(nlen).decode("utf-8"))
        (mlen,) = struct.unpack("<I", f.read(4))
        meta_raw = f.read(mlen).decode("utf-8")

        n_cells = ni * nj * nk
        frame_bytes = 4 + 8 + 8 + 4 * n_fields * n_cells
        frames = []
        while True:
            hdr = f.read(20)
            if len(hdr) < 20:
                break
            sentinel, step, time = struct.unpack("<IQd", hdr)
            if sentinel != 0x4D415246:
                break
            raw = f.read(4 * n_fields * n_cells)
            if len(raw) < 4 * n_fields * n_cells:
                break
            arr = np.frombuffer(raw, dtype="<f4").reshape((n_fields, nk, nj, ni))
            frames.append((step, time, arr))

    return {
        "dims": (ni, nj, nk),
        "bounds_lo": bounds_lo,
        "bounds_hi": bounds_hi,
        "fields": fields,
        "meta": meta_raw,
        "frames": frames,
    }


# ─── Gate 5: cross-rank MPI invariance aggregation ───────────────────────────

def check_mpi_invariance(out_dir: Path) -> dict:
    p1 = out_dir / "mpi_np1.json"
    p2 = out_dir / "mpi_np2.json"
    p4 = out_dir / "mpi_np4.json"
    if not (p1.exists() and p2.exists() and p4.exists()):
        return {"verdict": "MISSING"}

    d1 = json.loads(p1.read_text())
    d2 = json.loads(p2.read_text())
    d4 = json.loads(p4.read_text())

    keys = [
        "sim_time",
        "fluid_rho",
        "fluid_rho_u",
        "fluid_rho_v",
        "fluid_rho_e",
        "nozzle_rho",
        "nozzle_rho_v",
        "nozzle_rho_e",
        "rho_l2",
        "p_l2",
        "p_max",
    ]
    diffs_np2 = {}
    diffs_np4 = {}
    max_rel = 0.0
    for k in keys:
        v1 = float(d1[k])
        denom = max(abs(v1), 1e-12)
        r2 = abs(float(d2[k]) - v1) / denom
        r4 = abs(float(d4[k]) - v1) / denom
        diffs_np2[k] = r2
        diffs_np4[k] = r4
        max_rel = max(max_rel, r2, r4)

    band = 1e-11
    cov_match = (
        d1["n_covered"] == d2["n_covered"] == d4["n_covered"]
        and d1["n_fresh"] == d2["n_fresh"] == d4["n_fresh"]
    )
    passed = (
        max_rel <= band
        and cov_match
        and d1["verdict"] == "PASS"
        and d2["verdict"] == "PASS"
        and d4["verdict"] == "PASS"
    )
    res = {
        "gate": "mpi_rank_invariance_summary",
        "host": d1["host"],
        "arch": d1["arch"],
        "ranks_tested": [1, 2, 4],
        "band_rel_diff": band,
        "max_rel_diff": max_rel,
        "cell_transitions_match": cov_match,
        "n_covered": d1["n_covered"],
        "n_fresh": d1["n_fresh"],
        "diffs_np2_vs_np1": diffs_np2,
        "diffs_np4_vs_np1": diffs_np4,
        "verdict": "PASS" if passed else "FAIL",
    }
    (out_dir / "mpi_invariance.json").write_text(json.dumps(res, indent=2) + "\n")
    print(
        f"[mpi_invariance] max_rel_diff={max_rel:.2e} (band <= {band:.0e}) "
        f"transitions_match={cov_match} -> {res['verdict']}"
    )
    return res


# ─── Static validation plots ─────────────────────────────────────────────────

def plot_galilean(out_dir: Path, plots_dir: Path):
    gj = json.loads((out_dir / "galilean.json").read_text())
    t_s, cd_s, t_m, cd_m = [], [], [], []
    with open(out_dir / "galilean_cd_trace.csv") as f:
        for row in csv.DictReader(f):
            if row["arm"] == "static":
                t_s.append(float(row["t_star"]))
                cd_s.append(float(row["cd"]))
            else:
                t_m.append(float(row["t_star"]))
                cd_m.append(float(row["cd"]))

    th, cp_s, cp_m = [], [], []
    with open(out_dir / "galilean_cp.csv") as f:
        for row in csv.DictReader(f):
            th.append(np.degrees(float(row["theta_rad"])))
            cp_s.append(float(row["cp_static"]))
            cp_m.append(float(row["cp_moving"]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150)
    ax1.plot(t_s, cd_s, lw=2.0, color="#1f77b4", label=f"Stationary body in flow (Cd={gj['cd_static']:.3f})")
    ax1.plot(t_m, cd_m, lw=2.0, ls="--", color="#d62728", label=f"Translating body in still gas (Cd={gj['cd_moving']:.3f})")
    ax1.set_xlabel(r"Convective time $t^* = U_\infty t / D$")
    ax1.set_ylabel(r"Drag coefficient $C_D$")
    ax1.set_title(f"Galilean Drag Check (diff = {100*gj['cd_rel_diff']:.2f}%, band <= 5%)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=9)

    ax2.plot(th, cp_s, lw=2.0, color="#1f77b4", label="Stationary body in uniform flow")
    ax2.plot(th, cp_m, lw=2.0, ls="--", color="#d62728", label="Translating body in still gas")
    ax2.set_xlabel(r"Azimuthal angle $\theta$ [deg]")
    ax2.set_ylabel(r"Surface pressure coefficient $C_p$")
    ax2.set_title(f"Surface Pressure Profile (RMS = {100*gj['cp_rms_rel']:.2f}%, band <= 5%)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=9)

    fig.suptitle(
        f"Gate 1: Galilean Invariance (Re={gj['re']:.0f}, {gj['cells_per_d']} cells/D) — {gj['verdict']}",
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(plots_dir / "galilean_validation.png")
    plt.close(fig)


def plot_impulsive(out_dir: Path, plots_dir: Path):
    ij = json.loads((out_dir / "impulsive.json").read_text())
    t_star, cd = [], []
    with open(out_dir / "impulsive_cd_trace.csv") as f:
        for row in csv.DictReader(f):
            t_star.append(float(row["t_star"]))
            cd.append(float(row["cd"]))

    fig, ax = plt.subplots(figsize=(8.0, 4.8), dpi=150)
    ax.plot(t_star, cd, lw=2.0, color="#1f77b4", label=f"Moving IBM cylinder (late Cd={ij['cd_late']:.3f})")
    cd_ref = ij["cd_ref"]
    band = ij["band_cd"]
    ax.axhline(cd_ref, color="#2ca02c", lw=1.8, ls="-", label=f"Literature ref (Dennis & Chang 1970: {cd_ref:.2f})")
    ax.axhspan(cd_ref * (1 - band), cd_ref * (1 + band), color="#2ca02c", alpha=0.14, label=f"Pass band (±{int(100*band)}%)")
    ax.set_xlabel(r"Convective travel $t^* = U_0 t / D$")
    ax.set_ylabel(r"Drag coefficient $C_D$")
    ax.set_ylim(0.0, max(3.5, min(6.0, float(np.nanpercentile(cd, 95)) * 1.2)))
    ax.set_title(
        f"Gate 2: Impulsively Started Translating Cylinder (Re=40, {ij['cells_per_d']} cells/D) — {ij['verdict']}"
    )
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(plots_dir / "impulsive_re40.png")
    plt.close(fig)


def plot_budget_and_mpi(out_dir: Path, plots_dir: Path, mpi_summary: dict):
    bj = json.loads((out_dir / "budget.json").read_text())
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.6), dpi=150)

    labels = ["Mass", "Mom-x", "Mom-y", "Energy"]
    n_vals = [
        max(bj["normal_interp"]["rel_err_rho"], 1e-16),
        max(bj["normal_interp"]["rel_err_px"], 1e-16),
        max(bj["normal_interp"]["rel_err_py"], 1e-16),
        max(bj["normal_interp"]["rel_err_e"], 1e-16),
    ]
    c_vals = [
        max(bj["conservative_redist"]["rel_err_rho"], 1e-16),
        max(bj["conservative_redist"]["rel_err_px"], 1e-16),
        max(bj["conservative_redist"]["rel_err_py"], 1e-16),
        max(bj["conservative_redist"]["rel_err_e"], 1e-16),
    ]
    x = np.arange(len(labels))
    w = 0.35
    ax1.bar(x - w / 2, n_vals, w, label="NormalInterpolated", color="#1f77b4")
    ax1.bar(x + w / 2, c_vals, w, label="ConservativeRedistribute", color="#ff7f0e")
    ax1.axhline(1e-11, color="#d62728", ls="--", lw=1.5, label="Gate band (1e-11)")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-16, 1e-9)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylabel("Relative discrete budget closure error")
    ax1.set_title(f"Gate 3: Moving Body + Nozzle Budget ({bj['verdict']})")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(fontsize=8)

    if mpi_summary.get("verdict") in ("PASS", "FAIL"):
        mkeys = ["fluid_rho", "fluid_rho_v", "fluid_rho_e", "nozzle_rho", "rho_l2", "p_max"]
        mlabs = ["Fluid M", "Fluid Py", "Fluid E", "Nozzle M", "rho L2", "p max"]
        v2 = [max(mpi_summary["diffs_np2_vs_np1"][k], 1e-16) for k in mkeys]
        v4 = [max(mpi_summary["diffs_np4_vs_np1"][k], 1e-16) for k in mkeys]
        xm = np.arange(len(mkeys))
        ax2.bar(xm - w / 2, v2, w, label="np=2 vs np=1", color="#2ca02c")
        ax2.bar(xm + w / 2, v4, w, label="np=4 vs np=1", color="#9467bd")
        ax2.axhline(1e-11, color="#d62728", ls="--", lw=1.5, label="Gate band (1e-11)")
        ax2.set_yscale("log")
        ax2.set_ylim(1e-16, 1e-9)
        ax2.set_xticks(xm)
        ax2.set_xticklabels(mlabs, rotation=20, ha="right")
        ax2.set_ylabel("Relative diff vs 1 MPI rank")
        ax2.set_title(f"Gate 5: MPI Rank Invariance ({mpi_summary['verdict']})")
        ax2.grid(True, which="both", alpha=0.25)
        ax2.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(plots_dir / "budget_and_mpi.png")
    plt.close(fig)


# ─── Demo: 1080p MP4 renderer + keyframes PNG ────────────────────────────────

def render_demo_1080p(out_dir: Path, plots_dir: Path):
    movie_path = out_dir / "descending_jet_demo.cfdmovie"
    traj_path = out_dir / "demo_trajectory.csv"
    if not movie_path.exists():
        print("[render] skipping MP4: descending_jet_demo.cfdmovie not found")
        return

    mov = read_cfdmovie(movie_path)
    fields = mov["fields"]
    idx_mach = fields.index("mach")
    idx_sch = fields.index("schlieren")
    idx_solid = fields.index("solid")
    idx_p = fields.index("pressure")

    ni, nj, _nk = mov["dims"]
    x0, y0, _ = mov["bounds_lo"]
    x1, y1, _ = mov["bounds_hi"]
    extent = [x0, x1, y0, y1]
    frames = mov["frames"]
    print(f"[render] loaded {len(frames)} frames ({ni}x{nj}) from {movie_path.name}")

    # Load trajectory for altitude/velocity readout.
    traj_t, traj_y, traj_vy = [], [], []
    if traj_path.exists():
        with open(traj_path) as f:
            for row in csv.DictReader(f):
                traj_t.append(float(row["time"]))
                traj_y.append(float(row["body_y"]))
                traj_vy.append(float(row["body_vy"]))
    traj_t = np.array(traj_t) if traj_t else np.array([0.0])
    traj_y = np.array(traj_y) if traj_y else np.array([2.15])
    traj_vy = np.array(traj_vy) if traj_vy else np.array([-55.0])

    # Fixed global Schlieren scale across the entire movie (99th percentile).
    sch_p99 = max(
        float(np.percentile(arr[idx_sch, 0][arr[idx_solid, 0] < 0.5], 99.0))
        for _, _, arr in frames
    )
    sch_p99 = max(sch_p99, 1e-6)

    # Save 2x2 keyframes PNG first.
    key_indices = [
        min(5, len(frames) - 1),
        len(frames) // 3,
        (2 * len(frames)) // 3,
        len(frames) - 1,
    ]
    fig_k, axes_k = plt.subplots(2, 2, figsize=(12, 8.5), dpi=150)
    for ax, fi in zip(axes_k.flat, key_indices):
        step, t, arr = frames[fi]
        mach = np.ma.masked_where(arr[idx_solid, 0] > 0.5, arr[idx_mach, 0])
        im = ax.imshow(mach, origin="lower", extent=extent, cmap="inferno", vmin=0.0, vmax=3.5, aspect="equal")
        ax.imshow(
            np.ma.masked_where(arr[idx_solid, 0] <= 0.5, arr[idx_solid, 0]),
            origin="lower",
            extent=extent,
            cmap="gray",
            vmin=0.0,
            vmax=2.5,
            aspect="equal",
        )
        by = float(np.interp(t, traj_t, traj_y))
        ax.set_title(f"t = {t*1e3:.2f} ms | nozzle alt = {by - 0.25:.2f} m", fontsize=10)
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")
    cbar_ax = fig_k.add_axes([0.92, 0.15, 0.018, 0.7])
    fig_k.colorbar(im, cax=cbar_ax, label="Mach number")
    fig_k.suptitle("Demo: Descending Vehicle with Supersonic Underexpanded Jet over Flat Wall", fontsize=12, fontweight="bold")
    fig_k.savefig(plots_dir / "demo_keyframes.png", bbox_inches="tight")
    plt.close(fig_k)

    # Render crisp 1920x1080 (1080p) MP4 via ffmpeg pipe.
    import imageio_ffmpeg
    ffmpeg_exe = imageio_ffmpeg.get_ffmpeg_exe()
    mp4_path = plots_dir / "descending_jet_demo_1080p.mp4"

    width, height = 1920, 1080
    dpi = 120
    fig = plt.figure(figsize=(width / dpi, height / dpi), dpi=dpi, facecolor="#0d1117")
    gs = fig.add_gridspec(1, 2, left=0.055, right=0.94, top=0.86, bottom=0.10, wspace=0.14)
    ax_m = fig.add_subplot(gs[0, 0])
    ax_s = fig.add_subplot(gs[0, 1])

    for ax in (ax_m, ax_s):
        ax.set_facecolor("#161b22")
        ax.tick_params(colors="#e6edf3", labelsize=11)
        ax.xaxis.label.set_color("#e6edf3")
        ax.yaxis.label.set_color("#e6edf3")
        for spine in ax.spines.values():
            spine.set_color("#30363d")

    step0, t0, arr0 = frames[0]
    mach0 = np.ma.masked_where(arr0[idx_solid, 0] > 0.5, arr0[idx_mach, 0])
    sch0 = np.ma.masked_where(arr0[idx_solid, 0] > 0.5, np.exp(-4.5 * arr0[idx_sch, 0] / sch_p99))
    sol0 = np.ma.masked_where(arr0[idx_solid, 0] <= 0.5, np.ones_like(arr0[idx_solid, 0]))

    im_m = ax_m.imshow(mach0, origin="lower", extent=extent, cmap="inferno", vmin=0.0, vmax=3.6, aspect="equal")
    im_sol_m = ax_m.imshow(sol0, origin="lower", extent=extent, cmap="Blues", vmin=0.0, vmax=1.8, aspect="equal")
    im_s = ax_s.imshow(sch0, origin="lower", extent=extent, cmap="bone", vmin=0.0, vmax=1.0, aspect="equal")
    im_sol_s = ax_s.imshow(sol0, origin="lower", extent=extent, cmap="Blues", vmin=0.0, vmax=1.8, aspect="equal")

    # Ground plane highlight line.
    for ax in (ax_m, ax_s):
        ax.axhline(y0 + 0.008, color="#58a6ff", lw=2.5, alpha=0.9)
        ax.set_xlabel("x [m]", fontsize=12)
        ax.set_ylabel("y [m]", fontsize=12)

    ax_m.set_title("Mach Number", color="#f0f6fc", fontsize=14, fontweight="bold", pad=10)
    ax_s.set_title(r"Numerical Schlieren $\exp(-4.5\,|\nabla\rho|/|\nabla\rho|_{99})$", color="#f0f6fc", fontsize=14, fontweight="bold", pad=10)

    cax = fig.add_axes([0.455, 0.10, 0.012, 0.76])
    cb = fig.colorbar(im_m, cax=cax)
    cb.ax.tick_params(colors="#e6edf3", labelsize=10)
    cb.set_label("Mach", color="#e6edf3", fontsize=11)

    title_txt = fig.suptitle("", color="#f0f6fc", fontsize=16, fontweight="bold", y=0.955)
    sub_txt = fig.text(0.5, 0.905, "", color="#8b949e", fontsize=12, ha="center")

    cmd = [
        ffmpeg_exe,
        "-y",
        "-f", "rawvideo",
        "-vcodec", "rawvideo",
        "-s", f"{width}x{height}",
        "-pix_fmt", "rgb24",
        "-r", "30",
        "-i", "-",
        "-an",
        "-vcodec", "libx264",
        "-pix_fmt", "yuv420p",
        "-crf", "20",
        "-preset", "fast",
        str(mp4_path),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stderr=subprocess.PIPE)
    assert proc.stdin is not None

    for step, t, arr in frames:
        sol_mask = arr[idx_solid, 0] > 0.5
        mach = np.ma.masked_where(sol_mask, arr[idx_mach, 0])
        sch = np.ma.masked_where(sol_mask, np.exp(-4.5 * arr[idx_sch, 0] / sch_p99))
        sol = np.ma.masked_where(~sol_mask, np.ones_like(arr[idx_solid, 0]))

        im_m.set_data(mach)
        im_sol_m.set_data(sol)
        im_s.set_data(sch)
        im_sol_s.set_data(sol)

        by = float(np.interp(t, traj_t, traj_y))
        bvy = float(np.interp(t, traj_t, traj_vy))
        p_gmax = float(np.max(arr[idx_p, 0, 0, :])) / 10_000.0
        title_txt.set_text("Descending Rigid-Body IBM with Supersonic Underexpanded Jet over Flat Wall")
        sub_txt.set_text(
            f"t = {t*1e3:6.2f} ms   |   step = {step:5d}   |   nozzle altitude = {by - 0.25:4.2f} m   |   "
            f"v_y = {bvy:6.1f} m/s   |   peak ground p/p_amb = {p_gmax:5.2f}"
        )

        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].tobytes()
        proc.stdin.write(buf)

    proc.stdin.close()
    stderr = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
    rc = proc.wait()
    plt.close(fig)
    if rc != 0:
        raise RuntimeError(f"ffmpeg failed (rc={rc}): {stderr[-500:]}")
    size_mb = mp4_path.stat().st_size / (1024 * 1024)
    print(f"[render] wrote 1080p MP4: {mp4_path} ({size_mb:.2f} MB, {len(frames)} frames @ 30 fps)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plot-only", action="store_true", help="Regenerate plots and 1080p MP4 from existing out/")
    ap.add_argument("--out", type=Path, default=OUT_DIR)
    ap.add_argument("--plots", type=Path, default=PLOTS_DIR)
    args = ap.parse_args()

    args.plots.mkdir(parents=True, exist_ok=True)
    mpi_summary = check_mpi_invariance(args.out)

    if (args.out / "galilean.json").exists():
        plot_galilean(args.out, args.plots)
    if (args.out / "impulsive.json").exists():
        plot_impulsive(args.out, args.plots)
    if (args.out / "budget.json").exists():
        plot_budget_and_mpi(args.out, args.plots, mpi_summary)
    render_demo_1080p(args.out, args.plots)

    # Aggregate overall summary.json.
    gates = {}
    for name, fname in [
        ("galilean", "galilean.json"),
        ("impulsive", "impulsive.json"),
        ("budget", "budget.json"),
        ("positivity", "positivity.json"),
        ("mpi_invariance", "mpi_invariance.json"),
        ("axisym_rz", "axisym.json"),
        ("demo", "demo.json"),
    ]:
        p = args.out / fname
        if p.exists():
            gates[name] = json.loads(p.read_text())["verdict"]
        else:
            gates[name] = "MISSING"

    all_pass = all(v == "PASS" for v in gates.values())
    summary = {"gates": gates, "overall": "PASS" if all_pass else "FAIL"}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("[summary]", json.dumps(summary))
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
