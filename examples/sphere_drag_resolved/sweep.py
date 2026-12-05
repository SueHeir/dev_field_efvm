#!/usr/bin/env python3
"""Run the sphere surface-load handoff checks and regenerate the committed plot.

Every plotted number comes from this invocation's stdout; every tolerance is read
from `config.toml`. The two analytic references (sphere volume 4/3 pi R^3 and the
Archimedes buoyancy -rho_f V g) are recomputed here from the config geometry, so
the relative errors on the plot are the sweep's own, not the binary's.

    examples/sphere_drag_resolved/sweep.py
    examples/sphere_drag_resolved/sweep.py --log run.log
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
CASE = ROOT / "examples" / "sphere_drag_resolved"
CONFIG = CASE / "config.toml"
BIN = "sphere_drag_resolved"

NUM = r"[-+0-9.eE]+"
VOL_RE = re.compile(rf"solid volume:\s*({NUM})\s*\(ref\s*({NUM}),")
UNI_RE = re.compile(rf"\|F\|/\|F_hydro\|\s*=\s*({NUM})")
HYD_RE = re.compile(rf"hydrostatic Fz:\s*({NUM})\s*\(Archimedes\s*({NUM}),")
VERDICT_RE = re.compile(r"VALIDATION:\s*(PASS|FAIL)")


def config() -> dict:
    with CONFIG.open("rb") as f:
        return tomllib.load(f)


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
    args = ap.parse_args()

    rc, out = capture(args)

    vol_m, uni_m, hyd_m = VOL_RE.search(out), UNI_RE.search(out), HYD_RE.search(out)
    verdict = VERDICT_RE.search(out)
    if not (vol_m and uni_m and hyd_m and verdict):
        print("FAIL: could not parse the handoff results from stdout")
        return 2

    vol_num = float(vol_m.group(1))
    vol_ref_rust = float(vol_m.group(2))
    uniform_ratio = float(uni_m.group(1))
    fz_num = float(hyd_m.group(1))
    buoy_ref_rust = float(hyd_m.group(2))

    cfg = config()
    radius = float(cfg["sphere"]["radius"])
    rho_f = float(cfg["gas"]["rho"])
    gz = float(cfg["gravity"]["gz"])
    tol_vol = float(cfg["validation"]["tol_volume"])
    tol_uni = float(cfg["validation"]["tol_uniform_ratio"])
    tol_buoy = float(cfg["validation"]["tol_buoyancy"])

    # ── independent recomputation of both analytic references ────────────────
    vol_ref = 4.0 / 3.0 * math.pi * radius**3          # exact sphere volume
    buoy_ref = -rho_f * vol_ref * gz                   # Archimedes, F_z = -rho_f V g_z
    vol_err = abs(vol_num - vol_ref) / vol_ref
    buoy_err = abs(fz_num - buoy_ref) / abs(buoy_ref)
    refs_agree = (abs(vol_ref - vol_ref_rust) / vol_ref < 1e-6
                  and abs(buoy_ref - buoy_ref_rust) / abs(buoy_ref) < 1e-5)

    pass_vol = vol_err <= tol_vol
    pass_uni = uniform_ratio <= tol_uni
    pass_buoy = buoy_err <= tol_buoy
    passed = pass_vol and pass_uni and pass_buoy and refs_agree and rc == 0

    print()
    print(f"sweep: solid volume           {vol_num:.6e}  vs analytic {vol_ref:.6e}"
          f"  -> {100 * vol_err:.3f}%  (tol {100 * tol_vol:.1f}%)")
    print(f"sweep: hydrostatic Fz         {fz_num:.6e}  vs Archimedes {buoy_ref:.6e}"
          f"  -> {100 * buoy_err:.3f}%  (tol {100 * tol_buoy:.1f}%)")
    print(f"sweep: uniform-p residual     {uniform_ratio:.3e}  (tol {tol_uni:.1e})")
    print(f"sweep: reference agreement    {refs_agree}  (sweep-side vs binary-side analytics)")
    print(f"sweep: binary verdict         {verdict.group(1)}  (exit {rc})")

    # ── plot ─────────────────────────────────────────────────────────────────
    plot_dir = CASE / "plots"
    plot_dir.mkdir(exist_ok=True)
    labels = ["solid volume\nvs 4/3 pi R^3", "hydrostatic Fz\nvs Archimedes",
              "uniform-p residual\n|F|/|F_hydro|"]
    errs = [vol_err, buoy_err, uniform_ratio]
    tols = [tol_vol, tol_buoy, tol_uni]
    oks = [pass_vol, pass_buoy, pass_uni]

    fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=150)
    x = range(len(labels))
    ax.bar(x, [max(e, 1e-13) for e in errs], 0.5,
           color=["#4477aa" if ok else "#aa3333" for ok in oks], label="measured")
    for i, t in enumerate(tols):
        ax.plot([i - 0.32, i + 0.32], [t, t], "s--", color="#aa5544", ms=4,
                label="declared tolerance" if i == 0 else None)
    ax.set_yscale("log")
    ax.set_xticks(list(x), labels, fontsize=8)
    ax.set_ylabel("relative error / residual")
    ax.set_title("Sphere surface-load handoff — analytic cut-cell checks")
    ax.grid(axis="y", which="both", alpha=0.25)
    ax.set_ylim(min(min(errs), min(tols)) * 0.05, max(max(errs), max(tols)) * 60.0)
    ax.legend(loc="upper right", fontsize=8)
    for i, (e, ok) in enumerate(zip(errs, oks)):
        ax.annotate(f"{e:.2e}\n{'PASS' if ok else 'FAIL'}", (i, max(e, 1e-13)),
                    textcoords="offset points", xytext=(0, 5), ha="center", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)
    print(f"sweep: wrote {plot_dir / 'validation.png'}")

    if not passed:
        print(f"SWEEP: FAIL  (volume_ok={pass_vol} buoyancy_ok={pass_buoy} "
              f"uniform_ok={pass_uni} refs_agree={refs_agree} binary_exit={rc})")
        return 1
    print(f"SWEEP: PASS  (volume {100 * vol_err:.2f}% <= {100 * tol_vol:.1f}%; "
          f"buoyancy {100 * buoy_err:.2f}% <= {100 * tol_buoy:.1f}%; "
          f"uniform residual {uniform_ratio:.1e} <= {tol_uni:.1e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
