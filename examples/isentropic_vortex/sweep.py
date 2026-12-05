#!/usr/bin/env python3
"""Run the isentropic-vortex order gate and regenerate its committed plot.

Nothing here is hard-coded from a previous run: every number on the plot is
parsed out of this invocation's real stdout, every acceptance limit is read from
`config.toml`, and the fitted order is recomputed sweep-side from the measured
errors rather than trusting the binary's own printed fit. A drifted or failing
gate therefore shows up as a FAIL here (non-zero exit), not as a stale PNG.

    examples/isentropic_vortex/sweep.py                 # build + run + plot
    examples/isentropic_vortex/sweep.py --log run.log   # re-plot a captured run

`--log` exists because the heavy cases in this suite are run on the Mac minis
(`mac-run`), which have no matplotlib: capture stdout there, plot here.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from math import log
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402  (after the Agg backend choice)

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover - old interpreters
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "isentropic_vortex"
CONFIG = CASE / "config.toml"
BIN = "isentropic_vortex"

# "   40   5.029291e-3      —"  /  "   80   2.774181e-3   0.858"
ROW_RE = re.compile(r"^\s*(\d+)\s+([0-9][0-9.eE+-]*)\s+(?:—|-|([0-9.]+))\s*$")
FIT_RE = re.compile(
    r"fitted order\s*=\s*([0-9.]+)\s*\(design\s*([0-9.]+)\s*±\s*([0-9.]+)\)\s*→\s*(PASS|FAIL)"
)


def thresholds() -> tuple[list[int], float, float]:
    """Read, rather than duplicate, the executable's declared acceptance limits."""
    with CONFIG.open("rb") as f:
        cfg = tomllib.load(f)
    conv = cfg["convergence"]
    return (
        sorted(int(n) for n in conv["resolutions"]),
        float(conv["design_order"]),
        float(conv["order_tol"]),
    )


def fitted_order(ns: list[int], errs: list[float]) -> float:
    """Least-squares slope of log(err) vs log(N), negated: the convergence order.

    Recomputed here from the measured errors so the plotted order is independent
    of the Rust-side fit; the two are printed side by side and must agree.
    """
    xs = [log(n) for n in ns]
    ys = [log(e) for e in errs]
    m = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    return -(m * sxy - sx * sy) / (m * sxx - sx * sx)


def capture(args: argparse.Namespace) -> tuple[int, str]:
    if args.log:
        return 0, Path(args.log).read_text(encoding="utf-8", errors="replace")
    cmd = [
        "cargo", "run", "--release", "-p", "dev_field_efvm", "--bin", BIN,
        "--", str(CONFIG.relative_to(ROOT)),
    ]
    run = subprocess.run(cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    return run.returncode, run.stdout


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--log", help="parse this captured stdout instead of running the binary")
    args = ap.parse_args()

    rc, out = capture(args)

    rows: list[tuple[int, float, float | None]] = []
    for line in out.splitlines():
        m = ROW_RE.match(line)
        if m:
            printed = float(m.group(3)) if m.group(3) else None
            rows.append((int(m.group(1)), float(m.group(2)), printed))
    fit = FIT_RE.search(out)
    if len(rows) < 2 or not fit:
        print("FAIL: could not parse the convergence table / fitted order from stdout")
        return 2

    ns = [r[0] for r in rows]
    errs = [r[1] for r in rows]
    order_rust = float(fit.group(1))
    verdict_rust = fit.group(4)

    want_ns, design_order, order_tol = thresholds()
    lo, hi = design_order - order_tol, design_order + order_tol

    # ── independent recomputation ────────────────────────────────────────────
    order = fitted_order(ns, errs)
    pairwise = [log(a / b) / log(nb / na)
                for (na, a), (nb, b) in zip(zip(ns, errs), zip(ns[1:], errs[1:]))]
    monotone = all(b < a for a, b in zip(errs, errs[1:]))
    swept_declared_grids = ns == want_ns
    order_ok = lo <= order <= hi
    agrees = abs(order - order_rust) <= 5e-3
    passed = monotone and order_ok and swept_declared_grids and agrees and rc == 0

    print()
    print(f"sweep: resolutions swept      {ns}  (config declares {want_ns})")
    print(f"sweep: measured L1(rho)       {['%.6e' % e for e in errs]}")
    print(f"sweep: pairwise orders        {['%.3f' % p for p in pairwise]}")
    print(f"sweep: recomputed fit         {order:.4f}   (binary printed {order_rust:.4f})")
    print(f"sweep: accepted band          {lo:.2f} .. {hi:.2f}  (design {design_order} ± {order_tol})")
    print(f"sweep: monotone refinement    {monotone}")
    print(f"sweep: binary verdict         {verdict_rust}  (exit {rc})")

    # ── plot (every value below comes from this run) ──────────────────────────
    plot_dir = CASE / "plots"
    plot_dir.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(5.8, 4.0), dpi=150)
    ax.loglog(ns, errs, "o-", color="#4477aa", label="measured L1 density error")
    ref = [errs[0] * (ns[0] / n) ** design_order for n in ns]
    lo_ref = [errs[0] * (ns[0] / n) ** lo for n in ns]
    hi_ref = [errs[0] * (ns[0] / n) ** hi for n in ns]
    ax.loglog(ns, ref, "--", color="#66aa55", label=f"design O(N^-{design_order:g})")
    ax.fill_between(ns, lo_ref, hi_ref, color="#66aa55", alpha=0.16,
                    label=f"accepted slope {lo:.2f}–{hi:.2f}")
    ax.set_title("Isentropic vortex (Shu 1998) — spatial order gate")
    ax.set_xlabel("grid resolution N (cells per side)")
    ax.set_ylabel("L1 density error")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower left", fontsize=8)
    ax.text(
        0.97, 0.95,
        f"fit {order_rust:.3f}; independently recomputed {order:.3f}\n"
        f"monotone refinement: {'PASS' if monotone else 'FAIL'}\n"
        f"order gate ({lo:.2f}–{hi:.2f}): {'PASS' if order_ok else 'FAIL'}",
        transform=ax.transAxes, fontsize=7.5, ha="right", va="top",
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
    )
    fig.tight_layout()
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)
    print(f"sweep: wrote {plot_dir / 'validation.png'}")

    if not passed:
        print(f"SWEEP: FAIL  (monotone={monotone} order_ok={order_ok} "
              f"grids_ok={swept_declared_grids} fit_agrees={agrees} binary_exit={rc})")
        return 1
    print(f"SWEEP: PASS  (order {order:.3f} in {lo:.2f}..{hi:.2f}, monotone, "
          f"finest L1 {errs[-1]:.6e} at N={ns[-1]})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
