#!/usr/bin/env python3
"""Run the resolved sphere-drag gate at Re = 20 and regenerate its plot.

No number on the plot is hard-coded. The drag history, the window-averaged Cd and
the peak-to-peak come from this invocation's real stdout; both acceptance limits
come from `config.toml`; and the two reference correlations are evaluated here,
independently of the Rust implementation:

    Schiller & Naumann (1935)   Cd = 24/Re (1 + 0.15 Re^0.687)
    Clift, Grace & Weber (1978) Cd = 24/Re (1 + 0.1935 Re^0.6305)   (20 <= Re < 260)

The gate decision is recomputed from the parsed Cd and the config band and then
compared with the binary's own `VALIDATION:` line, so a drifted gate exits
non-zero here instead of leaving a stale PNG committed.

    examples/sphere_drag_validation/sweep.py
    examples/sphere_drag_validation/sweep.py --log run.log

`--log` exists because this case is run on the Mac minis (`mac-run`), which have
no matplotlib: capture stdout there, plot here. Record the host for any timing.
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
CASE = ROOT / "examples" / "sphere_drag_validation"
CONFIG = CASE / "config.toml"
BIN = "sphere_drag_validation"

HDR_RE = re.compile(r"#\s*Re\s*=\s*([0-9.]+)\s+mu\s*=\s*([0-9.eE+-]+)\s+U\s*=\s*([0-9.]+)")
CORR_RE = re.compile(r"#\s*Cd\(SN 1935\)\s*=\s*([0-9.]+)\s+Cd\(CGW 1978\)\s*=\s*([0-9.]+)")
ROW_RE = re.compile(r"^\s*(\d+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s*$")
CD_RE = re.compile(r"#\s*Cd \(marker, averaged over last ([0-9.]+)%\):\s*(-?[0-9.]+)")
PTP_RE = re.compile(r"#\s*Cd peak-to-peak over window:\s*([0-9.]+)%")
VERDICT_RE = re.compile(r"VALIDATION:\s*(PASS|FAIL)")


def cd_schiller_naumann(re_: float) -> float:
    """Schiller & Naumann 1935 standard-drag correlation, evaluated sweep-side."""
    return 24.0 / re_ * (1.0 + 0.15 * re_**0.687)


def cd_clift_grace_weber(re_: float) -> float:
    """Clift, Grace & Weber 1978 standard-drag curve (Table 5.2), sweep-side."""
    if re_ < 0.01:
        return 24.0 / re_ * (1.0 + 3.0 / 16.0 * re_)
    if re_ < 20.0:
        return 24.0 / re_ * (1.0 + 0.1315 * re_ ** (0.82 - 0.05 * math.log10(re_)))
    if re_ < 260.0:
        return 24.0 / re_ * (1.0 + 0.1935 * re_**0.6305)
    return cd_schiller_naumann(re_)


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

    hdr, corr = HDR_RE.search(out), CORR_RE.search(out)
    cd_m, ptp_m, verdict = CD_RE.search(out), PTP_RE.search(out), VERDICT_RE.search(out)
    trace = [(int(m.group(1)), float(m.group(2)), float(m.group(3)))
             for m in (ROW_RE.match(l) for l in out.splitlines()) if m]
    if not (hdr and corr and cd_m and ptp_m and verdict) or len(trace) < 3:
        print("FAIL: could not parse the drag trace / result block from stdout")
        return 2

    cd = float(cd_m.group(2))
    avg_pct = float(cd_m.group(1))
    ptp_rel = float(ptp_m.group(1)) / 100.0
    re_run, mu_run = float(hdr.group(1)), float(hdr.group(2))
    sn_run, cgw_run = float(corr.group(1)), float(corr.group(2))

    with CONFIG.open("rb") as f:
        cfg = tomllib.load(f)
    val, flow, sph, run_cfg = cfg["validation"], cfg["flow"], cfg["sphere"], cfg["run"]
    cd_ref = float(val["cd_ref"])
    tol_rel = float(val["tol_rel"])
    ptp_tol = float(val["steady_ptp_tol"])
    steps = int(run_cfg["steps"])
    avg_frac = float(run_cfg["average_frac"])

    # ── independent recomputation ────────────────────────────────────────────
    sn = cd_schiller_naumann(re_run)
    cgw = cd_clift_grace_weber(re_run)
    corr_ok = abs(sn - sn_run) <= 5e-4 and abs(cgw - cgw_run) <= 5e-4
    ref_is_sn = abs(cd_ref - sn) <= 5e-4   # config's cd_ref really is Schiller-Naumann
    mu_want = flow["rho"] * flow["u_inf"] * sph["diameter"] / flow["reynolds"]
    wiring_ok = (abs(mu_run - mu_want) <= 5e-6 * max(1.0, mu_want)
                 and abs(re_run - float(flow["reynolds"])) <= 1e-3)
    window_ok = abs(avg_pct / 100.0 - avg_frac) < 1e-9
    rel = abs(cd - cd_ref) / cd_ref
    pass_cd = rel <= tol_rel
    pass_steady = ptp_rel <= ptp_tol
    sweep_verdict = "PASS" if (pass_cd and pass_steady) else "FAIL"
    agrees = sweep_verdict == verdict.group(1)
    passed = (pass_cd and pass_steady and agrees and corr_ok and ref_is_sn
              and wiring_ok and window_ok and rc == 0)

    late = [c for s, c, _ in trace if s >= 0.75 * steps]
    late_ptp = (max(late) - min(late)) / abs(cd) if len(late) >= 2 else float("nan")

    print()
    print(f"sweep: Re / mu wiring         Re={re_run:.3f} mu={mu_run:.6f}  "
          f"(config implies mu = rho*U*D/Re = {mu_want:.6f}) -> {wiring_ok}")
    print(f"sweep: correlations (sweep)   SN {sn:.4f}   CGW {cgw:.4f}   "
          f"(binary printed {sn_run:.4f} / {cgw_run:.4f}) -> {corr_ok}")
    print(f"sweep: config cd_ref          {cd_ref:.4f}  == Schiller-Naumann(Re) -> {ref_is_sn}")
    print(f"sweep: Cd (marker, last {avg_pct:.0f}%)  {cd:.4f}")
    print(f"sweep: recomputed rel. error  {100 * rel:.3f}%   (declared tolerance "
          f"{100 * tol_rel:.1f}%) -> {pass_cd}")
    print(f"sweep: steady peak-to-peak    {100 * ptp_rel:.3f}%   (declared gate "
          f"{100 * ptp_tol:.1f}%) -> {pass_steady}")
    print(f"sweep: printed-trace late ptp {100 * late_ptp:.3f}%  over the last 25% of "
          f"{steps} steps (coarse cross-check, not a gate)")
    print(f"sweep: verdicts               sweep={sweep_verdict}  binary={verdict.group(1)}"
          f"  (exit {rc}) -> agree={agrees}")

    # ── plot ─────────────────────────────────────────────────────────────────
    plot_dir = CASE / "plots"
    plot_dir.mkdir(exist_ok=True)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.0, 4.0), dpi=150,
                                 gridspec_kw={"width_ratios": [2.0, 1.0]})
    steps_t = [t[0] for t in trace]
    ax.plot(steps_t, [t[1] for t in trace], "o-", ms=3, color="#4477aa",
            label="Cd (surface markers)")
    ax.plot(steps_t, [t[2] for t in trace], "s--", ms=3, color="#999933", alpha=0.8,
            label="Cd (staircase, diagnostic)")
    ax.axhline(sn, color="#66aa55", ls="--", label=f"Schiller-Naumann 1935  Cd = {sn:.4f}")
    ax.axhline(cgw, color="#882255", ls=":", label=f"Clift-Grace-Weber 1978  Cd = {cgw:.4f}")
    ax.axhspan(cd_ref * (1 - tol_rel), cd_ref * (1 + tol_rel), color="#66aa55", alpha=0.16,
               label=f"accepted +/-{100 * tol_rel:.0f}%")
    ax.axvspan((1.0 - avg_frac) * steps, steps, color="#cc6677", alpha=0.10,
               label=f"averaging window (last {100 * avg_frac:.0f}%)")
    ax.set_xlabel("RK substep")
    ax.set_ylabel("drag coefficient Cd")
    ax.set_title("Resolved sphere drag history (Re = 20, D/dx = 12)")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=7)

    bx.bar([0], [cd], 0.5, color="#4477aa" if pass_cd else "#aa3333", label="measured")
    bx.axhline(sn, color="#66aa55", ls="--", label="Schiller-Naumann")
    bx.axhline(cgw, color="#882255", ls=":", label="Clift-Grace-Weber")
    bx.axhspan(cd_ref * (1 - tol_rel), cd_ref * (1 + tol_rel), color="#66aa55", alpha=0.2,
               label=f"+/-{100 * tol_rel:.0f}% band")
    bx.set_xticks([0], ["Re = 20"])
    bx.set_xlim(-0.9, 0.9)
    bx.set_ylim(0.0, max(cd, cgw) * 1.35)
    bx.set_ylabel("Cd")
    bx.set_title("Gate")
    bx.grid(axis="y", alpha=0.25)
    bx.legend(loc="upper right", fontsize=6.5)
    bx.text(
        0.04, 0.04,
        f"Cd {cd:.4f} vs {cd_ref:.4f}\n"
        f"error {100 * rel:.2f}% <= {100 * tol_rel:.0f}%: {'PASS' if pass_cd else 'FAIL'}\n"
        f"ptp {100 * ptp_rel:.2f}% <= {100 * ptp_tol:.0f}%: {'PASS' if pass_steady else 'FAIL'}",
        transform=bx.transAxes, fontsize=7.5,
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
    )
    fig.tight_layout()
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)
    print(f"sweep: wrote {plot_dir / 'validation.png'}")

    if not passed:
        print(f"SWEEP: FAIL  (cd_ok={pass_cd} steady_ok={pass_steady} verdicts_agree={agrees} "
              f"corr_ok={corr_ok} ref_is_sn={ref_is_sn} wiring_ok={wiring_ok} "
              f"window_ok={window_ok} binary_exit={rc})")
        return 1
    print(f"SWEEP: PASS  (Cd {cd:.4f} vs Schiller-Naumann {cd_ref:.4f}, {100 * rel:.2f}% <= "
          f"{100 * tol_rel:.0f}%; ptp {100 * ptp_rel:.2f}% <= {100 * ptp_tol:.0f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
