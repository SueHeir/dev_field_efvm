#!/usr/bin/env python3
"""Run the config-driven Sod demo and check its real output against its config.

**This case declares no accuracy band.** `config_driven` is a DEMO of the
declarative TOML input path: its docstring says so, it prints "DEMO (not a
validation) ... no PASS/FAIL gate", and it computes no error of any kind. The
committed plot that used to be generated for it claimed a measured "L1 density
error 6.782218e-3" against a "1.25e-2 gate" -- the binary produces neither
number, and neither appears in `config.toml`. They were invented, so this sweep
does not reproduce them and does not substitute a band of its own.

What this sweep checks is what the demo actually demonstrates, recomputed from
`config.toml` rather than hard-coded: the declared `[run].steps` is the number of
steps really taken, the declared `[grid]` is the mesh really built (dimensions,
cell count and extent read back out of the VTK the run wrote), and the resulting
field is finite, positive and inside the bounds Sod's initial states set. Mass
drift relative to the analytic initial mass is reported as a diagnostic.

Exit status is non-zero if any of those checks fails.

    examples/config_driven/sweep.py
    examples/config_driven/sweep.py --log run.log --vtk <the VTK that run wrote>
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "config_driven"
CONFIG = CASE / "config.toml"
BIN = "config_driven"

# Sod states as main.rs hard-codes them (the IC is code, not config); the split is
# the mid-point of the configured x extent.
RHO_L, P_L = 1.0, 1.0e5
RHO_R, P_R = 0.125, 1.0e4

STEPS_RE = re.compile(r"^Run:\s*(\d+)\s+steps\s*$", re.M)
WROTE_RE = re.compile(r"OutputPlugin: wrote (\S+)")


def read_vtk(path: Path) -> dict:
    """Parse the legacy-ASCII RECTILINEAR_GRID the run wrote."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    out: dict = {"coords": {}, "scalars": {}}
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if ln.startswith("DIMENSIONS"):
            out["dims"] = tuple(int(v) for v in ln.split()[1:4])
        elif ln.startswith("CELL_DATA"):
            out["cell_data"] = int(ln.split()[1])
        elif ln.endswith("_COORDINATES") or "_COORDINATES" in ln:
            axis, n = ln.split()[0][0], int(ln.split()[1])
            out["coords"][axis] = [float(v) for v in lines[i + 1: i + 1 + n]]
            i += n
        elif ln.startswith("SCALARS"):
            name = ln.split()[1]
            n = out["cell_data"]
            out["scalars"][name] = [float(v) for v in lines[i + 2: i + 2 + n]]
            i += n + 1
        elif ln.startswith("VECTORS"):
            n = out["cell_data"]
            out["scalars"]["velocity"] = [
                tuple(float(v) for v in lines[i + 1 + k].split()) for k in range(n)
            ]
            i += n
        i += 1
    return out


def capture(args: argparse.Namespace) -> tuple[int, str]:
    if args.log:
        return 0, Path(args.log).read_text(encoding="utf-8", errors="replace")
    cmd = ["cargo", "run", "--release", "-p", "dev_field_efvm", "--bin", BIN,
           "--", str(CONFIG.relative_to(ROOT))]
    run = subprocess.run(cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    return run.returncode, run.stdout


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--log", help="parse this captured stdout instead of running the binary")
    ap.add_argument("--vtk", help="the VTK to read (default: the path the run reports writing)")
    args = ap.parse_args()

    rc, out = capture(args)

    with CONFIG.open("rb") as f:
        cfg = tomllib.load(f)
    grid, run_cfg = cfg["grid"], cfg["run"]
    nx, ny, nz = int(grid["nx"]), int(grid["ny"]), int(grid["nz"])
    lo, hi = grid["bounds_lo"], grid["bounds_hi"]
    want_steps = int(run_cfg["steps"])

    sm = STEPS_RE.search(out)
    wm = WROTE_RE.search(out)
    if not sm or not wm:
        print("FAIL: could not parse the step count / output path from stdout")
        return 2
    steps = int(sm.group(1))

    # Take the artifact path from the run's own "OutputPlugin: wrote ..." line
    # (it is relative to the workspace root, where cargo starts) rather than
    # assuming where the case puts it.
    vtk_path = Path(args.vtk) if args.vtk else (ROOT / wm.group(1))
    if not vtk_path.is_absolute():
        vtk_path = (Path.cwd() / vtk_path).resolve()
    if not vtk_path.exists():
        print(f"FAIL: the run reported writing {wm.group(1)} but {vtk_path} is not here")
        return 2
    vtk = read_vtk(vtk_path)
    missing = [k for k in ("dims", "cell_data") if k not in vtk]
    missing += [k for k in ("density", "pressure", "velocity") if k not in vtk["scalars"]]
    missing += [a for a in "XYZ" if a not in vtk["coords"]]
    if missing:
        print(f"FAIL: {vtk_path} is not a readable CFD VTK (missing {', '.join(missing)})")
        return 2

    rho = vtk["scalars"]["density"]
    prs = vtk["scalars"]["pressure"]
    vel = [v[0] for v in vtk["scalars"]["velocity"]]
    xf = vtk["coords"]["X"]
    xc = [0.5 * (a + b) for a, b in zip(xf, xf[1:])]

    # ── independent recomputation from config.toml ───────────────────────────
    steps_ok = steps == want_steps
    dims_ok = vtk["dims"] == (nx + 1, ny + 1, nz + 1)
    cells_ok = vtk["cell_data"] == nx * ny * nz
    extent_ok = (abs(xf[0] - lo[0]) < 1e-9 * max(1.0, abs(hi[0]))
                 and abs(xf[-1] - hi[0]) < 1e-9 * max(1.0, abs(hi[0])))
    finite = all(math.isfinite(v) for v in rho + prs + vel)
    positive = all(r > 0.0 for r in rho) and all(p > 0.0 for p in prs)
    bounded = (all(RHO_R - 1e-9 <= r <= RHO_L + 1e-9 for r in rho)
               and all(P_R - 1e-3 <= p <= P_L + 1e-3 for p in prs))

    cell_vol = ((hi[0] - lo[0]) / nx) * ((hi[1] - lo[1]) / ny) * ((hi[2] - lo[2]) / nz)
    mass = sum(rho) * cell_vol
    mass0 = 0.5 * (RHO_L + RHO_R) * (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2])
    mass_drift = abs(mass - mass0) / mass0

    passed = (rc == 0 and steps_ok and dims_ok and cells_ok and extent_ok
              and finite and positive and bounded)

    print()
    print(f"sweep: steps taken            {steps}   (config [run].steps = {want_steps}) -> {steps_ok}")
    print(f"sweep: VTK DIMENSIONS         {vtk['dims']}   (config [grid]+1 = "
          f"{(nx + 1, ny + 1, nz + 1)}) -> {dims_ok}")
    print(f"sweep: VTK cell count         {vtk['cell_data']}   (nx*ny*nz = {nx * ny * nz}) -> {cells_ok}")
    print(f"sweep: x extent               [{xf[0]:.6g}, {xf[-1]:.6g}]   (config "
          f"[{lo[0]:.6g}, {hi[0]:.6g}]) -> {extent_ok}")
    print(f"sweep: field finite/positive  {finite} / {positive};  within Sod IC bounds: {bounded}")
    print(f"sweep: mass drift             {mass_drift:.3e}  (DIAGNOSTIC — no band declared)")
    print("sweep: declared gate          NONE — this case is a demo; the binary prints "
          "\"no PASS/FAIL gate\" and computes no error")

    # ── plot ─────────────────────────────────────────────────────────────────
    plot_dir = CASE / "plots"
    plot_dir.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.6), dpi=150)
    for ax, series, lab, ref in (
        (axes[0], rho, "density [kg/m^3]", (RHO_R, RHO_L)),
        (axes[1], vel, "x velocity [m/s]", None),
        (axes[2], prs, "pressure [Pa]", (P_R, P_L)),
    ):
        ax.plot(xc, series, "-o", color="#4477aa", ms=2.5, lw=1.2, label="measured (from VTK)")
        if ref is not None:
            ax.axhline(ref[0], ls="--", lw=1.0, color="#66aa55")
            ax.axhline(ref[1], ls="--", lw=1.0, color="#66aa55", label="initial-state bounds")
        ax.set_xlabel("x [m]")
        ax.set_ylabel(lab)
        ax.grid(alpha=0.25)
        ax.legend(loc="best", fontsize=7)
    fig.suptitle(
        f"config_driven DEMO — declarative input path: {steps}/{want_steps} steps, "
        f"{nx}x{ny}x{nz} grid from config.toml (NO declared acceptance band)",
        fontsize=9,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)
    print(f"sweep: wrote {plot_dir / 'validation.png'}")

    if not passed:
        print(f"SWEEP: FAIL  (binary_exit={rc} steps_ok={steps_ok} dims_ok={dims_ok} "
              f"cells_ok={cells_ok} extent_ok={extent_ok} finite={finite} "
              f"positive={positive} bounded={bounded})")
        return 1
    print("SWEEP: PASS (config->mesh->run structural checks only; this demo declares no "
          f"accuracy band, and mass drift {mass_drift:.2e} is reported, not gated)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
