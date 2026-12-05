#!/usr/bin/env python3
"""Run the drafting-kissing-tumbling gate and regenerate its committed plot.

No number on the plot is hard-coded. The settling trace and all four phase
metrics come from this invocation's real stdout; every gate comes from
`config.toml`; the drafting closure, the kissing gap in cells and the resolution
d/dx are recomputed sweep-side from the printed quantities and the configured
geometry rather than trusting the binary's arithmetic; and the resulting verdict
is compared with the binary's own `VALIDATION:` line. A drifted gate exits
non-zero here instead of leaving a stale PNG committed.

    examples/dkt_sedimentation/sweep.py
    examples/dkt_sedimentation/sweep.py --log run.log

`--log` exists because this case is run on the Mac minis (`mac-run`), which have
no matplotlib: capture stdout there, plot here. Record the host for any timing.
"""

from __future__ import annotations

import argparse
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
CASE = ROOT / "examples" / "dkt_sedimentation"
CONFIG = CASE / "config.toml"
BIN = "dkt_sedimentation"

NUM = r"[-+0-9.eE]+"
GEOM_RE = re.compile(rf"#\s*d\s*=\s*({NUM})\s+d/dx\s*=\s*({NUM})\s+cells\s*=\s*(\d+)x(\d+)")
PHYS_RE = re.compile(rf"#\s*u_g\s*=\s*({NUM})\s+Ga\s*=\s*({NUM})\s+g\s*=\s*({NUM})\s+mu\s*=\s*({NUM})")
ROW_RE = re.compile(
    rf"^\s*(\d+)\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s*$")
MAXGAP_RE = re.compile(rf"#\s*max approach gap:\s*({NUM})\s*d\s*\(initial\s*({NUM})\s*d\)")
DRAFT_RE = re.compile(
    rf"#\s*DRAFTING:.*?closed by\s*({NUM})%.*?gate ≥\s*({NUM})%.*?caught-up:\s*(true|false)")
KISS_RE = re.compile(
    rf"#\s*KISSING:\s*min gap\s*({NUM})\s*d\s*=\s*({NUM})\s*cells at t\s*=\s*({NUM})s")
TUMBLE_RE = re.compile(rf"#\s*TUMBLING:.*?\|Δx\|\s*({NUM})\s*d.*?overtake:\s*(true|false)")
MACH_RE = re.compile(rf"#\s*max Mach over run:\s*({NUM})")
VERDICT_RE = re.compile(r"VALIDATION:\s*(PASS|FAIL)")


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

    geom, phys = GEOM_RE.search(out), PHYS_RE.search(out)
    maxgap, draft, kiss = MAXGAP_RE.search(out), DRAFT_RE.search(out), KISS_RE.search(out)
    tumble, mach, verdict = TUMBLE_RE.search(out), MACH_RE.search(out), VERDICT_RE.search(out)
    trace = [tuple(float(m.group(i)) for i in range(1, 8))
             for m in (ROW_RE.match(l) for l in out.splitlines()) if m]
    if not all((geom, phys, maxgap, draft, kiss, tumble, mach, verdict)) or len(trace) < 5:
        print("FAIL: could not parse the DKT trace / phase analysis from stdout")
        return 2

    d_run, dpdx_run = float(geom.group(1)), float(geom.group(2))
    nx_run, ny_run = int(geom.group(3)), int(geom.group(4))
    ga_run, mu_run = float(phys.group(2)), float(phys.group(4))
    gap_max_d = float(maxgap.group(1))
    draft_pct_run = float(draft.group(1))
    caught_up = draft.group(3) == "true"
    kiss_gap_d, kiss_cells_run, t_kiss = (float(kiss.group(1)), float(kiss.group(2)),
                                          float(kiss.group(3)))
    tumble_d = float(tumble.group(1))
    overtook = tumble.group(2) == "true"
    mach_max = float(mach.group(1))

    with CONFIG.open("rb") as f:
        cfg = tomllib.load(f)
    val, grid, part, flow = cfg["validation"], cfg["grid"], cfg["particle"], cfg["flow"]
    draft_gate = float(val["draft_close_frac"])
    kiss_gate = float(val["kiss_gap_cells"])
    tumble_gate = float(val["tumble_lateral_d"])
    mach_gate = float(val["max_mach"])
    diam = float(part["diameter"])

    # ── independent recomputation ────────────────────────────────────────────
    dx = (grid["bounds_hi"][0] - grid["bounds_lo"][0]) / grid["nx"]
    dpdx = diam / dx                                       # resolution from config alone
    nu = mu_run / float(flow["rho"])
    ga = float(part["u_grav"]) * diam / nu                 # Galileo number from config + mu
    geom_ok = (abs(d_run - diam) <= 1e-12 and abs(dpdx - dpdx_run) <= 0.05
               and nx_run == grid["nx"] and ny_run == grid["ny"])
    ga_ok = abs(ga - ga_run) <= 0.05 and abs(ga - float(part["re_settle"])) <= 0.05

    draft_closed = (gap_max_d - kiss_gap_d) / gap_max_d    # recomputed from printed gaps
    kiss_cells = kiss_gap_d * dpdx                         # d-units -> cells, config dx
    draft_agrees = abs(100.0 * draft_closed - draft_pct_run) <= 1.0
    kiss_agrees = abs(kiss_cells - kiss_cells_run) <= 0.05 * max(1.0, kiss_cells_run)

    pass_draft = draft_closed >= draft_gate and caught_up
    pass_kiss = kiss_cells <= kiss_gate
    pass_tumble = tumble_d >= tumble_gate and overtook
    pass_mach = mach_max <= mach_gate
    sweep_verdict = "PASS" if (pass_draft and pass_kiss and pass_tumble and pass_mach) else "FAIL"
    agrees = sweep_verdict == verdict.group(1)
    passed = (pass_draft and pass_kiss and pass_tumble and pass_mach and agrees
              and geom_ok and ga_ok and draft_agrees and kiss_agrees and rc == 0)

    print()
    print(f"sweep: geometry               d={d_run} m, d/dx={dpdx:.2f} from config "
          f"(binary printed {dpdx_run:.1f}), grid {nx_run}x{ny_run} -> {geom_ok}")
    print(f"sweep: Galileo number         Ga={ga:.2f} recomputed (binary {ga_run:.2f}, "
          f"config re_settle {part['re_settle']}) -> {ga_ok}")
    print(f"sweep: DRAFTING               closure {100 * draft_closed:.1f}% recomputed "
          f"(binary {draft_pct_run:.1f}%), gate >= {100 * draft_gate:.0f}%, "
          f"trailing-caught-up={caught_up} -> {pass_draft}")
    print(f"sweep: KISSING                min gap {kiss_gap_d:.3f} d = {kiss_cells:.2f} cells "
          f"recomputed (binary {kiss_cells_run:.2f}) at t={t_kiss:.5f}s, "
          f"gate <= {kiss_gate:.1f} cells -> {pass_kiss}")
    print(f"sweep: TUMBLING               max post-kiss |dx| {tumble_d:.3f} d, "
          f"gate >= {tumble_gate:.2f} d, overtake={overtook} -> {pass_tumble}")
    print(f"sweep: MACH                   {mach_max:.3f}, gate <= {mach_gate:.2f} -> {pass_mach}")
    print(f"sweep: verdicts               sweep={sweep_verdict}  binary={verdict.group(1)}"
          f"  (exit {rc}) -> agree={agrees}")

    # ── plot ─────────────────────────────────────────────────────────────────
    plot_dir = CASE / "plots"
    plot_dir.mkdir(exist_ok=True)
    t = [r[1] for r in trace]
    gap = [r[4] for r in trace]
    lat = [abs(r[6] - r[5]) / diam for r in trace]
    dy = [(r[3] - r[2]) / diam for r in trace]   # (trailing - leading) vertical separation

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.0), dpi=150)
    ax.plot(t, gap, "o-", ms=3, color="#4477aa", label="surface gap / d")
    ax.axhline(kiss_gate / dpdx, color="#66aa55", ls="--",
               label=f"kissing gate {kiss_gate:.0f} cells = {kiss_gate / dpdx:.2f} d")
    ax.axhline(gap_max_d, color="#999933", ls=":", label=f"max approach gap {gap_max_d:.3f} d")
    ax.plot([t_kiss], [kiss_gap_d], "*", ms=14, color="#cc6677",
            label=f"kiss {kiss_gap_d:.3f} d = {kiss_cells:.2f} cells")
    ax.set_xlabel("time [s]")
    ax.set_ylabel("surface gap / d")
    ax.set_title("Drafting -> kissing (approach window)")
    ax.grid(alpha=0.25)
    # Zoom on the approach: after the kiss the pair separates by several
    # diameters, which would otherwise squash the drafting phase into a line.
    t_hi = min(1.35 * t_kiss, max(t))
    win = [g for tt, g in zip(t, gap) if tt <= t_hi]
    ax.set_xlim(0.0, t_hi)
    ax.set_ylim(0.0, max(win + [gap_max_d, kiss_gate / dpdx]) * 1.45)
    ax.legend(loc="lower left", fontsize=7)
    ax.text(
        0.97, 0.96,
        f"closure {100 * draft_closed:.1f}% >= {100 * draft_gate:.0f}%: "
        f"{'PASS' if pass_draft else 'FAIL'}  (caught-up {caught_up})\n"
        f"kiss {kiss_cells:.2f} <= {kiss_gate:.0f} cells: {'PASS' if pass_kiss else 'FAIL'}",
        transform=ax.transAxes, fontsize=7.5, ha="right", va="top",
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
    )

    bx.plot(t, lat, "o-", ms=3, color="#4477aa", label="lateral separation |dx| / d")
    bx.plot(t, dy, "s--", ms=3, color="#999933", alpha=0.8,
            label="vertical (trailing - leading) / d")
    bx.axhline(tumble_gate, color="#66aa55", ls="--", label=f"tumble gate {tumble_gate:.2f} d")
    bx.axhline(0.0, color="#888888", lw=0.8)
    bx.axvline(t_kiss, color="#cc6677", ls=":", label="kiss")
    bx.set_xlabel("time [s]")
    bx.set_ylabel("separation / d")
    bx.set_title("Tumbling")
    bx.grid(alpha=0.25)
    bx.legend(loc="best", fontsize=7)
    bx.text(
        0.03, 0.04,
        f"max post-kiss |dx| {tumble_d:.3f} d >= {tumble_gate:.2f} d: "
        f"{'PASS' if pass_tumble else 'FAIL'}  (overtake {overtook})\n"
        f"max Mach {mach_max:.3f} <= {mach_gate:.2f}: {'PASS' if pass_mach else 'FAIL'}",
        transform=bx.transAxes, fontsize=7.5,
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
    )
    fig.suptitle(
        f"Drafting-kissing-tumbling, resolved 2-D FSI — Ga = {ga:.0f}, "
        f"rho_p/rho_f = {part['density_ratio']}, d/dx = {dpdx:.0f}",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)
    print(f"sweep: wrote {plot_dir / 'validation.png'}")

    if not passed:
        print(f"SWEEP: FAIL  (draft_ok={pass_draft} kiss_ok={pass_kiss} tumble_ok={pass_tumble} "
              f"mach_ok={pass_mach} verdicts_agree={agrees} geom_ok={geom_ok} ga_ok={ga_ok} "
              f"draft_arith={draft_agrees} kiss_arith={kiss_agrees} binary_exit={rc})")
        return 1
    print(f"SWEEP: PASS  (draft {100 * draft_closed:.0f}% >= {100 * draft_gate:.0f}%; "
          f"kiss {kiss_cells:.2f} <= {kiss_gate:.0f} cells; tumble {tumble_d:.2f} d >= "
          f"{tumble_gate:.2f} d & overtake; M {mach_max:.3f} <= {mach_gate:.2f})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
