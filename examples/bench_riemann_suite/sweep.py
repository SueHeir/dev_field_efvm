#!/usr/bin/env python3
"""
bench_riemann_suite driver: run the gated exact-Riemann battery and regenerate the
committed plots.

The standard 1-D Riemann problems (Toro, *Riemann Solvers and Numerical Methods
for Fluid Dynamics*, 3rd ed., Springer 2009, Table 4.1, plus Lax 1954) are run
against a self-contained exact Riemann solver on N = 100/200/400/800 for three
shipped spatial paths (first-order HLLC, MUSCL+HLLC minmod, MUSCL+HLLC
monotonized-central). Each (case, scheme, N) is gated on the volume-weighted L1
density error against the exact solution, and every run is screened for
non-positive density/pressure and NaN.

Commands (run from anywhere):

    python3 examples/bench_riemann_suite/sweep.py start   # build + run -> CSVs
    python3 examples/bench_riemann_suite/sweep.py graph    # replot from the CSVs
    python3 examples/bench_riemann_suite/sweep.py          # both, in order

Options:
    --calibrate      run in calibration mode (prints C_obs, enforces no band).
    --local          build/run on this machine instead of via `mac-run`.

Outputs:
    data/riemann_suite_summary.csv    one row per (case, scheme, N)   (tracked)
    data/negative_control.csv         wrong-gamma control             (tracked)
    data/positivity_findings.csv      every non-physical state found  (tracked)
    data/profiles/*.csv               finest-grid profiles            (gitignored)
    plots/convergence.png             L1 vs N with the pass bands     (tracked)
    plots/profiles.png                finest-grid density profiles    (tracked)
    plots/validation.png             README hero: verdict + bands     (tracked)

Heavy work goes to the Mac minis via `~/projects/fleet/bin/mac-run` (fleet rule for
the grass stack); `--local` is the fallback. The binary's exit status is the gate:
0 = every band met and no positivity failure, non-zero = at least one FAIL. A FAIL
is a real result; this script plots it and reports it rather than hiding it.
"""

import csv
import os
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
PLOT_DIR = os.path.join(SCRIPT_DIR, "plots")
PROF_DIR = os.path.join(DATA_DIR, "profiles")
MAC_RUN = os.path.expanduser("~/projects/fleet/bin/mac-run")

BIN = "bench_riemann_suite"

# Display order and labels. Keys must match `CASES` in main.rs.
CASES = [
    ("sod", "Sod (anchor)"),
    ("lax", "Lax"),
    ("toro2_123", "Toro 2: 123 problem\n(near vacuum)"),
    ("toro3", "Toro 3: strong shock\n(p ratio 1e5)"),
    ("toro4", "Toro 4: two-shock\ncollision"),
]
SCHEMES = [
    ("hllc1", "HLLC 1st order", "#4477aa", "o"),
    ("muscl_minmod", "MUSCL+HLLC minmod", "#ee6677", "s"),
    ("muscl_mc", "MUSCL+HLLC MC", "#228833", "^"),
]


# ───────────────────────────────── run ───────────────────────────────────────


def run(calibrate: bool, local: bool) -> int:
    """Build and run the gate. Returns the binary's exit status."""
    os.makedirs(DATA_DIR, exist_ok=True)
    extra = " --calibrate" if calibrate else ""
    cmd = f"cargo build --release --bin {BIN} && ./target/release/{BIN}{extra}"
    if local or not os.path.exists(MAC_RUN):
        print(f"[sweep] local: {cmd}")
        return subprocess.call(["bash", "-lc", cmd], cwd=REPO_ROOT)
    argv = [
        MAC_RUN,
        "--pull",
        "examples/bench_riemann_suite/data",
        "--",
        cmd,
    ]
    print("[sweep] " + " ".join(argv))
    rc = subprocess.call(argv, cwd=REPO_ROOT)
    if rc == 75:
        print("[sweep] no usable Mac (exit 75); falling back to a local run")
        return subprocess.call(["bash", "-lc", cmd], cwd=REPO_ROOT)
    return rc


# ──────────────────────────────── plots ──────────────────────────────────────


def read_summary():
    path = os.path.join(DATA_DIR, "riemann_suite_summary.csv")
    if not os.path.exists(path):
        sys.exit(f"[sweep] missing {path}; run `sweep.py start` first")
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            r["n"] = int(r["n"])
            for k in ("l1_rho", "band", "c_obs", "min_rho", "min_p", "t_achieved"):
                r[k] = float(r[k]) if r[k] not in ("", None) else float("nan")
            rows.append(r)
    return rows


def read_control():
    path = os.path.join(DATA_DIR, "negative_control.csv")
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        out = []
        for r in csv.DictReader(fh):
            r["n"] = int(r["n"])
            r["wrong_gamma_l1_rho"] = float(r["wrong_gamma_l1_rho"])
            r["band"] = float(r["band"])
            r["control_fails_band"] = r["control_fails_band"] == "true"
            out.append(r)
        return out


def plot_convergence(rows):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(CASES), figsize=(3.3 * len(CASES), 3.2), dpi=150)
    for ax, (case, title) in zip(axes, CASES):
        nan_rows = []
        for key, label, color, marker in SCHEMES:
            sel = sorted(
                (r for r in rows if r["case"] == case and r["scheme"] == key),
                key=lambda r: r["n"],
            )
            if not sel:
                continue
            ns = [r["n"] for r in sel]
            errs = [r["l1_rho"] for r in sel]
            ax.loglog(ns, errs, marker + "-", color=color, label=label, ms=4.5, lw=1.4)
            bands = [r["band"] for r in sel]
            if all(b == b for b in bands):  # not NaN
                ax.loglog(ns, bands, ":", color=color, lw=1.1, alpha=0.8)
            for r in sel:
                if r["verdict"] != "FAIL":
                    continue
                if r["l1_rho"] == r["l1_rho"]:  # finite: band exceeded
                    ax.plot([r["n"]], [r["l1_rho"]], "x", color="black", ms=9, mew=2, zorder=5)
                else:
                    # No L1 exists: the run went non-physical. Mark it on the band
                    # line so the reader sees *that* grid failed, and label it.
                    nan_rows.append((r["n"], r["band"], color))
        for n, band_v, color in nan_rows:
            ax.plot([n], [band_v], "X", color=color, ms=10, mew=1.2, mec="black", zorder=6)
        if nan_rows:
            ax.text(
                0.5,
                0.04,
                "X = run went NaN /\nnon-positive: no L1 exists",
                transform=ax.transAxes,
                ha="center",
                fontsize=6.3,
                color="crimson",
            )
        ax.set_title(title, fontsize=8.5)
        ax.set_xlabel("N cells")
        ax.set_xticks([100, 200, 400, 800])
        ax.set_xticklabels(["100", "200", "400", "800"])
        ax.minorticks_off()
        ax.grid(True, which="major", alpha=0.22)
        ax.tick_params(labelsize=7.5)
    axes[0].set_ylabel("L1 density error vs exact")
    axes[0].legend(loc="lower left", fontsize=6.4)
    fig.suptitle(
        "bench_riemann_suite: L1 density error vs the exact Riemann solution\n"
        "solid = measured, dotted = pass band (C/N^r), x = FAIL",
        fontsize=9,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    out = os.path.join(PLOT_DIR, "convergence.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"[sweep] wrote {out}")


def plot_profiles(rows):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    finest = max(r["n"] for r in rows)
    fig, axes = plt.subplots(
        len(SCHEMES), len(CASES), figsize=(3.0 * len(CASES), 2.5 * len(SCHEMES)), dpi=150
    )
    for j, (skey, slabel, color, _m) in enumerate(SCHEMES):
        for i, (case, title) in enumerate(CASES):
            ax = axes[j][i]
            path = os.path.join(PROF_DIR, f"{case}_{skey}_n{finest}.csv")
            if not os.path.exists(path):
                ax.text(
                    0.5,
                    0.5,
                    "no profile exists:\nthe run went non-physical\n"
                    "within 2-3 steps\n(positivity FAIL)",
                    ha="center",
                    va="center",
                    fontsize=7,
                    color="crimson",
                    transform=ax.transAxes,
                )
                ax.set_xticks([])
                ax.set_yticks([])
                if j == 0:
                    ax.set_title(title, fontsize=8.5)
                continue
            xs, num, exact = [], [], []
            with open(path, newline="") as fh:
                lines = [ln for ln in fh if not ln.startswith("#")]
            for r in csv.DictReader(lines):
                xs.append(float(r["x"]))
                num.append(float(r["rho_num"]))
                exact.append(float(r["rho_exact"]))
            ax.plot(xs, exact, "-", color="#999999", lw=2.4, label="exact")
            ax.plot(xs, num, "-", color=color, lw=1.0, label=f"N={finest}")
            if j == 0:
                ax.set_title(title, fontsize=8.5)
            if i == 0:
                ax.set_ylabel(f"{slabel}\ndensity", fontsize=7.5)
            if j == len(SCHEMES) - 1:
                ax.set_xlabel("x")
            ax.grid(True, alpha=0.2)
            ax.tick_params(labelsize=7)
            if i == 0 and j == 0:
                ax.legend(loc="best", fontsize=6.5)
    fig.suptitle(
        f"bench_riemann_suite: density at the comparison time, N = {finest}, "
        "against the exact solution",
        fontsize=9.5,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = os.path.join(PLOT_DIR, "profiles.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"[sweep] wrote {out}")


def plot_validation(rows, control):
    """README hero plot: per (case, scheme) margin to the band at the finest grid,
    with the wrong-gamma control on the same axis."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    finest = max(r["n"] for r in rows)
    labels, ratios, colors, verdicts, nan_bars = [], [], [], [], []
    for case, title in CASES:
        for skey, slabel, color, _m in SCHEMES:
            sel = [r for r in rows if r["case"] == case and r["scheme"] == skey and r["n"] == finest]
            if not sel:
                continue
            r = sel[0]
            labels.append(f"{case}\n{skey}")
            v = r["l1_rho"] / r["band"] if r["band"] == r["band"] and r["band"] > 0 else float("nan")
            nan_bars.append(v != v)
            # A run with no finite L1 is drawn at a nominal height of 3 so the
            # FAIL is visible; the bar is hatched and labelled "NaN" to make
            # clear the height is not a measurement.
            ratios.append(v if v == v else 3.0)
            colors.append(color)
            verdicts.append(r["verdict"])

    ctrl = {}
    for c in control:
        if c["n"] == max(x["n"] for x in control):
            ctrl[(c["case"], c["scheme"])] = c["wrong_gamma_l1_rho"] / c["band"]

    fig, ax = plt.subplots(figsize=(10.5, 3.9), dpi=150)
    x = range(len(labels))
    bars = ax.bar(x, ratios, 0.62, color=colors, edgecolor="black", linewidth=0.4)
    for b, is_nan in zip(bars, nan_bars):
        if is_nan:
            b.set_hatch("xxx")
    for xi, (lab, v) in enumerate(zip(labels, ratios)):
        case, skey = lab.split("\n")
        if (case, skey) in ctrl:
            ax.plot([xi], [min(ctrl[(case, skey)], 40.0)], "kv", ms=5, zorder=4)
    for b, vd, is_nan in zip(bars, verdicts, nan_bars):
        if vd == "FAIL":
            ax.text(
                b.get_x() + b.get_width() / 2,
                b.get_height() * 1.04,
                "FAIL\n(NaN)" if is_nan else "FAIL",
                ha="center",
                fontsize=6.5,
                color="crimson",
                fontweight="bold",
            )
    ax.axhline(1.0, color="crimson", lw=1.3, ls="--", label="pass band (ratio = 1)")
    ax.set_yscale("log")
    ax.set_ylabel("L1 error / pass band\n(finest grid)")
    ax.set_xticks(list(x))
    ax.set_xticklabels(labels, fontsize=5.8, rotation=0)
    ax.plot([], [], "kv", ms=5, label=r"wrong-$\gamma$ control (must be > 1)")
    ax.legend(loc="upper left", fontsize=7)
    ax.grid(axis="y", which="both", alpha=0.25)
    ax.set_title(
        f"bench_riemann_suite verdict at N = {finest}: bars below the dashed line PASS; "
        r"the wrong-$\gamma$ control sits above it",
        fontsize=9,
    )
    fig.text(
        0.01,
        0.015,
        "Hatched bars have no finite L1 (the run went non-physical); they are drawn at a "
        "nominal height of 3 so the FAIL is visible.",
        fontsize=6.2,
        color="#444444",
    )
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    out = os.path.join(PLOT_DIR, "validation.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"[sweep] wrote {out}")


def graph():
    os.makedirs(PLOT_DIR, exist_ok=True)
    rows = read_summary()
    control = read_control()
    plot_convergence(rows)
    plot_profiles(rows)
    plot_validation(rows, control)

    n_fail = sum(1 for r in rows if r["verdict"] == "FAIL")
    n_pass = sum(1 for r in rows if r["verdict"] == "PASS")
    n_wh = sum(1 for r in rows if r["verdict"] == "WITHHELD")
    print(f"[sweep] {n_pass} PASS, {n_fail} FAIL, {n_wh} WITHHELD over {len(rows)} rows")
    pos = os.path.join(DATA_DIR, "positivity_findings.csv")
    if os.path.exists(pos):
        with open(pos, newline="") as fh:
            found = list(csv.DictReader(fh))
        if found:
            print(f"[sweep] {len(found)} positivity/NaN finding(s) recorded in {pos}:")
            for f in found:
                print(
                    f"         {f['case']}/{f['scheme']} N={f['n']}: {f['kind']} at "
                    f"x={float(f['x']):.4f}, rho={float(f['rho']):.3e}, p={float(f['p']):.3e}"
                )
        else:
            print("[sweep] no positivity/NaN findings")
    # Only the finest grid is gated for the control (see the band doc comment in
    # main.rs); coarser grids are reported.
    gate_n = max(c["n"] for c in control) if control else 0
    bad_ctrl = [c for c in control if not c["control_fails_band"] and c["n"] >= gate_n]
    soft_ctrl = [c for c in control if not c["control_fails_band"] and c["n"] < gate_n]
    if bad_ctrl:
        print(f"[sweep] FAIL: {len(bad_ctrl)} wrong-gamma control run(s) passed their band at N={gate_n}")
    if soft_ctrl:
        print(
            f"[sweep] note: {len(soft_ctrl)} wrong-gamma control run(s) sit inside their band on a "
            f"coarser grid (reported, not gated): "
            + ", ".join(f"{c['case']}/{c['scheme']}@N={c['n']}" for c in soft_ctrl)
        )
    return 1 if n_fail else 0


def main():
    argv = sys.argv[1:]
    calibrate = "--calibrate" in argv
    local = "--local" in argv
    cmds = [a for a in argv if not a.startswith("--")] or ["start", "graph"]
    rc = 0
    for c in cmds:
        if c == "start":
            rc = run(calibrate, local)
            print(f"[sweep] gate binary exited {rc}")
        elif c == "graph":
            graph()
        else:
            sys.exit(f"[sweep] unknown command {c!r} (want: start, graph)")
    sys.exit(rc)


if __name__ == "__main__":
    main()
