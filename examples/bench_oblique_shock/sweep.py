#!/usr/bin/env python3
"""bench_oblique_shock — gate the runs against the exact oblique-shock relations
and regenerate the committed plots.

The Rust binary does the measuring; this script only *judges* and *draws*. It
reads one JSON per case out of ``results/`` (written as each case finishes, so a
sweep cut short by a timeout still produces a partial but honest table), applies
the pass bands below, and writes ``plots/*.png`` plus ``RESULTS.md``.

    examples/bench_oblique_shock/sweep.py            # judge + plot
    examples/bench_oblique_shock/sweep.py --run      # run every case first

The bands are stated in README.md and were fixed *before* any case was run; do
not edit them to make a point pass. Recording a FAIL is the correct outcome.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RESULTS = os.path.join(HERE, "results")
PLOTS = os.path.join(HERE, "plots")

GAMMA = 1.4

# ── pass bands, fixed before the first run (see README.md) ───────────────────
BANDS = {
    # kind:            (|beta error| deg, relative error on p2/p1, rho2/rho1, M2)
    "gated_grid":      (1.0, 0.02),
    "matrix":          (1.5, 0.03),
    "near_detachment": (3.0, 0.06),
}
# Applies to every point: the post-shock stream must be parallel to the wedge
# surface. This is the geometric consistency check that would catch a measured
# beta that happened to be right for the wrong reason.
FLOW_ANGLE_BAND_DEG = 0.5

CASE_ORDER = [
    "grid_n64", "grid_n128", "grid_n256", "grid_n384",
    "m2_t10", "m2_t20", "m3_t10", "m3_t20", "m5_t10", "m5_t20",
    "neardetach_m2_t22",
]


# ── exact relations, mirrored from oblique.rs for the theory curves ──────────
def theta_of_beta(m1: float, beta: float, g: float = GAMMA) -> float:
    return math.atan(
        2 / math.tan(beta) * (m1 * m1 * math.sin(beta) ** 2 - 1)
        / (m1 * m1 * (g + math.cos(2 * beta)) + 2)
    )


def detachment(m1: float, g: float = GAMMA):
    lo, hi = math.asin(1 / m1) + 1e-12, math.pi / 2 - 1e-12
    for _ in range(300):
        a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if theta_of_beta(m1, a, g) < theta_of_beta(m1, b, g):
            lo = a
        else:
            hi = b
    beta = 0.5 * (lo + hi)
    return beta, theta_of_beta(m1, beta, g)


def load() -> list[dict]:
    if not os.path.isdir(RESULTS):
        return []
    out = []
    for fn in sorted(os.listdir(RESULTS)):
        if not fn.endswith(".json"):
            continue
        with open(os.path.join(RESULTS, fn)) as fh:
            out.append(json.load(fh))
    rank = {lbl: i for i, lbl in enumerate(CASE_ORDER)}
    out.sort(key=lambda r: (rank.get(r["label"], 999), r["label"]))
    return out


def judge(r: dict) -> tuple[bool, list[str]]:
    """PASS/FAIL for one case against its kind's band. Returns (ok, reasons)."""
    band_beta, band_rel = BANDS.get(r["kind"], BANDS["matrix"])
    bad = []
    e = r["error"]
    if abs(e["beta_deg"]) > band_beta:
        bad.append(f"beta err {e['beta_deg']:+.3f} deg > {band_beta} deg")
    for key, name in (
        ("p2_over_p1_rel", "p2/p1"),
        ("rho2_over_rho1_rel", "rho2/rho1"),
        ("m2_rel", "M2"),
    ):
        if abs(e[key]) > band_rel:
            bad.append(f"{name} err {100 * e[key]:+.2f} % > {100 * band_rel:.0f} %")
    ang = r["measured"]["post_shock_flow_angle_deg"]
    if abs(ang) > FLOW_ANGLE_BAND_DEG:
        bad.append(f"post-shock flow {ang:+.3f} deg off the wall > {FLOW_ANGLE_BAND_DEG} deg")
    if r["run"]["stop_reason"] == "nonphysical":
        bad.append("run went non-physical")
    return (not bad), bad


# ── plots ─────────────────────────────────────────────────────────────────────
def make_plots(rows: list[dict]) -> list[str]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    os.makedirs(PLOTS, exist_ok=True)
    written = []

    # 1. theta-beta-M: exact curves with every measured point on top.
    fig, ax = plt.subplots(figsize=(7.0, 5.2))
    for m, c in ((2.0, "tab:blue"), (3.0, "tab:orange"), (5.0, "tab:green")):
        bmax, tmax = detachment(m)
        betas = np.linspace(math.asin(1 / m) + 1e-6, math.pi / 2 - 1e-6, 2000)
        thetas = np.array([theta_of_beta(m, b) for b in betas])
        weak = betas <= bmax
        ax.plot(np.degrees(thetas[weak]), np.degrees(betas[weak]), color=c, lw=1.6,
                label=f"exact, M={m:g} (weak)")
        ax.plot(np.degrees(thetas[~weak]), np.degrees(betas[~weak]), color=c, lw=0.9,
                ls=":", alpha=0.7)
        ax.plot([math.degrees(tmax)], [math.degrees(bmax)], "x", color=c, ms=7)
    seen = set()
    for r in rows:
        kind = r["kind"]
        mk = {"gated_grid": "o", "matrix": "s", "near_detachment": "D"}.get(kind, "o")
        lab = {"gated_grid": "measured (grid sweep, M=3 $\\theta$=20$^\\circ$)",
               "matrix": "measured (M-$\\theta$ matrix)",
               "near_detachment": "measured (near detachment)"}.get(kind, kind)
        ax.plot(r["theta_deg"], r["measured"]["beta_deg"], mk, mfc="none", mec="k",
                ms=7, mew=1.3, label=None if lab in seen else lab)
        seen.add(lab)
    ax.set_xlabel(r"deflection $\theta$  [deg]")
    ax.set_ylabel(r"wave angle $\beta$  [deg]")
    ax.set_title(r"$\theta$–$\beta$–M: measured shock angle vs exact relation"
                 "\n(× marks detachment, $\\theta_{max}$)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    p = os.path.join(PLOTS, "theta_beta_m.png")
    fig.savefig(p, dpi=140)
    plt.close(fig)
    written.append(p)

    # 2. grid convergence of the gated point.
    grid = [r for r in rows if r["kind"] == "gated_grid"]
    if grid:
        grid.sort(key=lambda r: r["nx"])
        nx = np.array([r["nx"] for r in grid], float)
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
        band = BANDS["gated_grid"]
        ax = axes[0]
        ax.axhspan(-band[0], band[0], color="tab:green", alpha=0.12,
                   label=f"band $\\pm${band[0]}$^\\circ$")
        ax.axhline(0.0, color="k", lw=0.8)
        ax.plot(nx, [r["error"]["beta_deg"] for r in grid], "o-", color="tab:blue")
        ax.set_xscale("log", base=2)
        ax.set_xticks(nx)
        ax.set_xticklabels([f"{int(n)}" for n in nx])
        ax.set_xlabel("$n_x$")
        ax.set_ylabel(r"$\beta_{meas}-\beta_{exact}$  [deg]")
        ax.set_title(r"shock-angle error, M=3, $\theta$=20$^\circ$")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)

        ax = axes[1]
        for key, name, c in (("p2_over_p1_rel", "$p_2/p_1$", "tab:red"),
                             ("rho2_over_rho1_rel", r"$\rho_2/\rho_1$", "tab:purple"),
                             ("m2_rel", "$M_2$", "tab:brown")):
            ax.plot(nx, [abs(r["error"][key]) for r in grid], "o-", color=c, label=name)
        ax.axhline(band[1], color="tab:green", ls="--", lw=1.0,
                   label=f"band {100 * band[1]:.0f} %")
        ref = abs(grid[0]["error"]["p2_over_p1_rel"]) or 1e-3
        ax.plot(nx, ref * (nx[0] / nx), "k:", lw=0.9, label="$O(h)$")
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks(nx)
        ax.set_xticklabels([f"{int(n)}" for n in nx])
        ax.set_xlabel("$n_x$")
        ax.set_ylabel("|relative error|")
        ax.set_title("post-shock jump errors")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
        fig.tight_layout()
        p = os.path.join(PLOTS, "grid_convergence.png")
        fig.savefig(p, dpi=140)
        plt.close(fig)
        written.append(p)

    # 3. residual histories — the steady-state criterion, shown not asserted.
    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    for r in rows:
        h = np.array(r["residual_history"], float)
        if h.size == 0:
            continue
        ax.semilogy(h[:, 1] / (h[-1, 1] / max(r["run"]["flow_throughs"], 1e-30)),
                    h[:, 2], lw=1.1, label=f"{r['label']} ({r['run']['stop_reason']})")
    ax.axhline(1e-4, color="k", ls="--", lw=1.0, label="target drop $10^{-4}$")
    ax.set_xlabel("flow-through times  $t\\,u_1/L_x$")
    ax.set_ylabel(r"$\|\Delta\rho/\Delta t\|_2$ / first-step value")
    ax.set_title("steady-state convergence per case")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=6.5, ncol=2)
    fig.tight_layout()
    p = os.path.join(PLOTS, "residual_history.png")
    fig.savefig(p, dpi=140)
    plt.close(fig)
    written.append(p)

    # 4. density field + fitted shock, for whichever cases dumped one.
    dumps = [r for r in rows
             if os.path.exists(os.path.join(RESULTS, f"field_{r['label']}.csv"))]
    if dumps:
        fig, axes = plt.subplots(1, len(dumps), figsize=(6.2 * len(dumps), 4.4),
                                 squeeze=False)
        for ax, r in zip(axes[0], dumps):
            path = os.path.join(RESULTS, f"field_{r['label']}.csv")
            with open(path) as fh:
                header = fh.readline()
            meta = dict(kv.split("=") for kv in header.lstrip("# ").split())
            dx = float(meta["dx"])
            sx, sy = int(meta["stride_x"]), int(meta["stride_y"])
            rho = np.loadtxt(path, delimiter=",", comments="#")
            xs = (np.arange(rho.shape[1]) * sx + 0.5) * dx
            ys = (np.arange(rho.shape[0]) * sy + 0.5) * dx
            pc = ax.pcolormesh(xs, ys, rho, shading="nearest", cmap="magma")
            fig.colorbar(pc, ax=ax, label=r"$\rho$  [kg m$^{-3}$]")
            pts = np.array(r["shock_points"], float)
            ax.plot(pts[:, 0], pts[:, 1], ".", color="tab:cyan", ms=2.5,
                    label="detected shock (max $|\\partial\\rho/\\partial y|$)")
            th = math.radians(r["theta_deg"])
            xl = np.array([0.0, r["lx"]])
            ax.plot(xl, math.tan(math.radians(r["exact"]["beta_deg"]) - th) * xl,
                    "w--", lw=1.2, label=r"exact $\beta$ from the leading edge")
            ax.set_xlim(0, r["lx"])
            ax.set_ylim(0, r["ly"])
            ax.set_aspect("equal")
            ax.set_xlabel("x  [m]  (wedge surface along y=0)")
            ax.set_ylabel("y  [m]")
            ax.set_title(f"{r['label']}: M={r['mach']:g}, "
                         f"$\\theta$={r['theta_deg']:g}$^\\circ$, "
                         f"$n_x$={r['nx']}\n"
                         f"$\\beta$ meas {r['measured']['beta_deg']:.2f}$^\\circ$ vs "
                         f"exact {r['exact']['beta_deg']:.2f}$^\\circ$")
            ax.legend(fontsize=7, loc="lower right")
        fig.tight_layout()
        p = os.path.join(PLOTS, "density_field.png")
        fig.savefig(p, dpi=140)
        plt.close(fig)
        written.append(p)

    return written


def table(rows: list[dict]) -> tuple[str, int, int]:
    hdr = ("| case | kind | M | θ° | n_x | β meas° | β exact° | Δβ° | p₂/p₁ err | "
           "ρ₂/ρ₁ err | M₂ err | stop | resid drop | verdict |")
    sep = "|" + "---|" * 14
    lines = [hdr, sep]
    npass = nfail = 0
    for r in rows:
        ok, bad = judge(r)
        npass += ok
        nfail += (not ok)
        e, m, x = r["error"], r["measured"], r["exact"]
        lines.append(
            f"| `{r['label']}` | {r['kind']} | {r['mach']:g} | {r['theta_deg']:g} | "
            f"{r['nx']} | {m['beta_deg']:.3f} | {x['beta_deg']:.3f} | "
            f"{e['beta_deg']:+.3f} | {100 * e['p2_over_p1_rel']:+.2f} % | "
            f"{100 * e['rho2_over_rho1_rel']:+.2f} % | {100 * e['m2_rel']:+.2f} % | "
            f"{r['run']['stop_reason']} | {r['run']['resid_over_resid0']:.1e} | "
            f"**{'PASS' if ok else 'FAIL'}**"
            + ("" if ok else " — " + "; ".join(bad)) + " |"
        )
    return "\n".join(lines), npass, nfail


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true",
                    help="run every case locally before judging (slow; prefer mac-run)")
    args = ap.parse_args()

    if args.run:
        rc = subprocess.call([os.path.join(HERE, "run_cases.sh"), *CASE_ORDER], cwd=ROOT)
        if rc != 0:
            print(f"warning: run_cases.sh exited {rc}; judging whatever landed", file=sys.stderr)

    rows = load()
    if not rows:
        print("no results in results/ — run the cases first", file=sys.stderr)
        return 2

    tbl, npass, nfail = table(rows)
    missing = [c for c in CASE_ORDER if c not in {r["label"] for r in rows}]
    print(tbl)
    print(f"\n{npass} PASS, {nfail} FAIL, {len(missing)} missing: {missing or 'none'}")

    hosts = sorted({r["host"] for r in rows})
    arches = sorted({r["arch"] for r in rows})
    body = [
        "# bench_oblique_shock — results",
        "",
        "Generated by `sweep.py` from `results/*.json`. Bands are in "
        "[README.md](README.md) and were fixed before the first run.",
        "",
        f"Hosts: {', '.join(hosts)} ({', '.join(arches)}).",
        f"Scheme: {rows[0]['scheme']}.",
        "",
        tbl,
        "",
        f"**{npass} PASS, {nfail} FAIL**"
        + (f", {len(missing)} case(s) missing: {', '.join(missing)}" if missing else "."),
        "",
    ]
    with open(os.path.join(HERE, "RESULTS.md"), "w") as fh:
        fh.write("\n".join(body))

    try:
        for p in make_plots(rows):
            print("wrote", os.path.relpath(p, ROOT))
    except ImportError as exc:
        print(f"plots skipped ({exc}); set BENCH_PYTHON to an env with matplotlib",
              file=sys.stderr)

    return 1 if (nfail or missing) else 0


if __name__ == "__main__":
    sys.exit(main())
