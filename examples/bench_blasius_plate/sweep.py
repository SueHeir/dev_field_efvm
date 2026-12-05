#!/usr/bin/env python3
"""Mesh-refinement ladder + plots for the Blasius flat-plate viscous gate.

    $BENCH_PYTHON examples/bench_blasius_plate/sweep.py              # run + plot
    $BENCH_PYTHON examples/bench_blasius_plate/sweep.py --stage run  # run only (stdlib)
    $BENCH_PYTHON examples/bench_blasius_plate/sweep.py --stage plot # plot committed JSON

The `run` stage is **pure stdlib** so it can execute on a machine without
numpy/matplotlib (the Mac fleet); the `plot` stage needs numpy + matplotlib and is
meant to run on elizabeth-hpc under `$BENCH_PYTHON`.  The two talk only through
`results/*.json`, which the Rust binary writes.

The ladder holds the wall-normal grading function fixed (`height`, `stretch`) and
scales `(nx, ny)` together, so every level is the same stretching function sampled
more finely: `dy_wall ∝ 1/ny` and `dx ∝ 1/nx`.  That makes it a self-similar mesh
family, which is what an observed-order fit needs.

`LEVELS` is the ladder; `PROBES` are extra single runs used to *measure* a
systematic instead of asserting it (currently: the same mesh at half the Mach
number, which isolates the compressible-solver-vs-incompressible-reference error).
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RESULTS = os.path.join(HERE, "results")
PLOTS = os.path.join(HERE, "plots")
BIN = os.path.join(REPO, "target", "release", "bench_blasius_plate")

# (nx, ny), coarse -> fine.  nx/ny held at ~4.53 so dx/dy_wall is
# level-independent; `height` and `stretch` come from config.toml unchanged, so the
# whole ladder is one stretching function sampled more finely.
LEVELS = [(145, 32), (204, 45), (290, 64)]

# Extra diagnostic runs: (label, {toml overrides}).
# Probes run on LEVELS[PROBE_LEVEL] rather than on the gated rung: the point is to
# isolate a *modelling* difference at fixed mesh, which any fixed mesh does, and the
# coarsest rung makes it cheap.
PROBE_LEVEL = 0
PROBES = [
    # Halving M at fixed Re_L and fixed mesh changes nothing in the incompressible
    # reference, so whatever it moves is the compressibility systematic.
    ("mach010", {"flow.mach": 0.1}),
]

PALETTE = ["#4477aa", "#ee6677", "#228833", "#ccbb44", "#66ccee", "#aa3377"]
REF_COLOR = "#000000"


# ── config generation ────────────────────────────────────────────────────────

def read_config():
    with open(os.path.join(HERE, "config.toml")) as fh:
        return fh.read()


def gated_level():
    """The ladder rung that `config.toml` itself defines — the gated case.

    Keeping this derived from `config.toml` (rather than hard-coded) means
    `validation/run.sh`, which runs `config.toml` directly, and `sweep.py` can
    never disagree about which rung carries the PASS/FAIL.
    """
    src = read_config()
    got = {}
    cur = None
    for line in src.splitlines():
        m = re.match(r"^\s*\[([A-Za-z_][\w]*)\]\s*$", line)
        if m:
            cur = m.group(1)
            continue
        if cur == "grid":
            m = re.match(r"^\s*(nx|ny)\s*=\s*(\d+)", line)
            if m:
                got[m.group(1)] = int(m.group(2))
    if "nx" not in got or "ny" not in got:
        raise SystemExit("sweep.py: could not read grid.nx/grid.ny from config.toml")
    level = (got["nx"], got["ny"])
    if level not in LEVELS:
        raise SystemExit(
            f"sweep.py: config.toml is {level[0]}x{level[1]}, which is not one of the "
            f"ladder levels {LEVELS}. Add it, or point config.toml at a rung."
        )
    return level


def override(src, key, value):
    """Set `section.key = value` in a flat TOML body (one value per line)."""
    section, field = key.split(".")
    out, cur, done = [], None, False
    for line in src.splitlines():
        m = re.match(r"^\s*\[([A-Za-z_][\w]*)\]\s*$", line)
        if m:
            cur = m.group(1)
        elif cur == section and re.match(rf"^\s*{field}\s*=", line):
            rendered = "true" if value is True else "false" if value is False else repr(value)
            comment = line.split("#", 1)
            tail = ("  # " + comment[1].strip()) if len(comment) > 1 else ""
            line = f"{field} = {rendered}{tail}"
            done = True
        out.append(line)
    if not done:
        raise SystemExit(f"sweep.py: could not find {key} in config.toml")
    return "\n".join(out) + "\n"


def case_config(label, overrides):
    src = read_config()
    for k, v in overrides.items():
        src = override(src, k, v)
    src = override(src, "output.json", f"examples/bench_blasius_plate/results/{label}.json")
    src = override(src, "output.label", label)
    return src


# ── run stage ────────────────────────────────────────────────────────────────

def cases():
    gated = gated_level()
    out = []
    for nx, ny in LEVELS:
        label = f"ny{ny}"
        if (nx, ny) == gated:
            label += "_gated"
        out.append((label, {"grid.nx": nx, "grid.ny": ny}, (nx, ny) == gated))
    pnx, pny = LEVELS[PROBE_LEVEL]
    for label, ov in PROBES:
        o = {"grid.nx": pnx, "grid.ny": pny}
        o.update(ov)
        out.append((label, o, False))
    return out


def run_stage(jobs, keep_configs):
    if not os.path.exists(BIN):
        raise SystemExit(
            f"sweep.py: {BIN} not found.\n"
            "  build it first:  cargo build --release -p dev_field_efvm "
            "--bin bench_blasius_plate\n"
            "  (on the Mac fleet: mac-run -- cargo build --release "
            "--bin bench_blasius_plate)"
        )
    os.makedirs(RESULTS, exist_ok=True)
    cfg_dir = os.path.join(HERE, "generated")
    os.makedirs(cfg_dir, exist_ok=True)

    todo = [c for c in cases() if not jobs or c[0] in jobs]
    paths = []
    for label, ov, _ in todo:
        p = os.path.join(cfg_dir, f"{label}.toml")
        with open(p, "w") as fh:
            fh.write(
                "# GENERATED by sweep.py from config.toml — do not edit.\n"
                f"# overrides: {ov}\n"
            )
            fh.write(case_config(label, ov))
        paths.append((label, p))

    def one(item):
        label, path = item
        log = os.path.join(RESULTS, f"{label}.log")
        with open(log, "w") as fh:
            rc = subprocess.call([BIN, os.path.relpath(path, REPO)], cwd=REPO,
                                 stdout=fh, stderr=subprocess.STDOUT)
        verdict = "?"
        with open(log) as fh:
            for line in fh:
                if line.startswith("VALIDATION:"):
                    verdict = line.strip()
        print(f"[run] {label:<16} rc={rc}  {verdict}", flush=True)
        return label, rc

    # One OS process per case, all concurrent: the solver is single-threaded, so
    # the ladder is embarrassingly parallel across cores.
    with ThreadPoolExecutor(max_workers=min(len(paths), os.cpu_count() or 4)) as ex:
        results = list(ex.map(one, paths))

    if not keep_configs:
        shutil.rmtree(cfg_dir, ignore_errors=True)
    return results


# ── analysis helpers (stdlib) ────────────────────────────────────────────────

def load(label):
    p = os.path.join(RESULTS, f"{label}.json")
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)


def all_results():
    out = []
    for label, _, gated in cases():
        d = load(label)
        if d is not None:
            d["_label"] = label
            d["_gated"] = gated
            out.append(d)
    return out


def ladder(results):
    """Ladder levels only (excludes the probes), coarse -> fine."""
    gated = gated_level()
    want = {f"ny{ny}" + ("_gated" if (nx, ny) == gated else "") for nx, ny in LEVELS}
    return sorted([r for r in results if r["_label"] in want], key=lambda r: r["ny"])


def summary(results):
    lines = []
    lad = ladder(results)
    lines.append("## Mesh-refinement ladder")
    lines.append("")
    lines.append("| level | nx x ny | dy_wall [m] | cells in d99 (lo..hi Re_x) | "
                 "max |Cf err| | max |d* err| | max |theta err| | max |d99 err| | "
                 "max profile L2 | max |u_e/U-1| | steps | wall s | verdict |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in lad:
        st = r["stations"]
        lines.append(
            "| {label} | {nx} x {ny} | {dyw:.3e} | {clo}..{chi} | {ecf:.2f}% | {eds:.2f}% | "
            "{eth:.2f}% | {ed:.2f}% | {l2:.4f} | {ee:.2f}% | {steps} | {wall:.0f} | {verdict} |".format(
                label=r["_label"], nx=r["nx"], ny=r["ny"], dyw=r["dy_wall"],
                clo=st[0]["cells_in_delta"], chi=st[-1]["cells_in_delta"],
                ecf=100 * max(s["cf_rel_err"] for s in st),
                eds=100 * max(s["dstar_rel_err"] for s in st),
                eth=100 * max(s["theta_rel_err"] for s in st),
                ed=100 * max(s["eta99_rel_err"] for s in st),
                l2=max(s["profile_l2"] for s in st),
                ee=100 * max(abs(s["u_edge_ratio"] - 1.0) for s in st),
                steps=r["steps"], wall=r["wall_seconds"],
                verdict="PASS" if r["pass"] else "FAIL",
            )
        )
    lines.append("")
    gated = [r for r in results if r["_gated"]]
    if gated:
        g = gated[0]
        lines.append(f"## Gated level ({g['_label']}: {g['nx']} x {g['ny']})")
        lines.append("")
        lines.append("| Re_x | x [m] | cells in d99 | Cf*sqrt(Re_x) | err | eta_99 | err | "
                     "d* coef | err | theta coef | err | profile L2 | neg. control | "
                     "u_e/U | rho_e/rho |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for s in g["stations"]:
            lines.append(
                "| {rex:.0f} | {x:.4f} | {n} | {cf:.5f} | {ecf:.2f}% | {e99:.4f} | {e99e:.2f}% | "
                "{ds:.4f} | {dse:.2f}% | {th:.4f} | {the:.2f}% | {l2:.4f} | {neg:.4f} | "
                "{ue:.4f} | {re:.4f} |".format(
                    rex=s["re_x"], x=s["x"], n=s["cells_in_delta"], cf=s["cf_scaled"],
                    ecf=100 * s["cf_rel_err"], e99=s["eta99"], e99e=100 * s["eta99_rel_err"],
                    ds=s["dstar_scaled"], dse=100 * s["dstar_rel_err"],
                    th=s["theta_scaled"], the=100 * s["theta_rel_err"],
                    l2=s["profile_l2"], neg=s["profile_l2_wrong_nu"],
                    ue=s["u_edge_ratio"], re=s["rho_edge_ratio"],
                )
            )
        lines.append("")
        lines.append(f"Reference: `Cf*sqrt(Re_x)` = {g['cf_ref']:.6f}, "
                     f"`eta_99` = {g['eta99_ref']:.6f}, "
                     f"`d*` = {g['dstar_ref']:.6f}, `theta` = {g['theta_ref']:.6f}.")
        lines.append("")

    # Probe comparison: same mesh, different Mach.
    probe_labels = [p[0] for p in PROBES]
    probes = [r for r in results if r["_label"] in probe_labels]
    if probes and gated:
        lines.append("## Probes (same mesh as ladder level %d x %d)"
                     % LEVELS[PROBE_LEVEL])
        lines.append("")
        lines.append("| run | M | max |Cf err| | max |d* err| | max |theta err| | "
                     "max |d99 err| | max profile L2 | max |u_e/U-1| | rho_e/rho_inf span |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        base = [r for r in results if r["_label"] == f"ny{LEVELS[PROBE_LEVEL][1]}"]
        for r in base + probes:
            st = r["stations"]
            lines.append(
                "| {l} | {m} | {ecf:.2f}% | {eds:.2f}% | {eth:.2f}% | {ed:.2f}% | "
                "{l2:.4f} | {ee:.2f}% | {rlo:.5f}..{rhi:.5f} |".format(
                    l=r["_label"], m=r["mach"],
                    ecf=100 * max(s["cf_rel_err"] for s in st),
                    eds=100 * max(s["dstar_rel_err"] for s in st),
                    eth=100 * max(s["theta_rel_err"] for s in st),
                    ed=100 * max(s["eta99_rel_err"] for s in st),
                    l2=max(s["profile_l2"] for s in st),
                    ee=100 * max(abs(s["u_edge_ratio"] - 1.0) for s in st),
                    rlo=min(s["rho_edge_ratio"] for s in st),
                    rhi=max(s["rho_edge_ratio"] for s in st),
                )
            )
        lines.append("")
    return "\n".join(lines)


def observed_orders(results):
    """Least-squares slope of log(error) vs log(dy_wall) across the ladder."""
    import math
    lad = ladder(results)
    if len(lad) < 3:
        return {}
    h = [math.log(r["dy_wall"]) for r in lad]
    orders = {}
    for name, pick in (
        ("Cf", lambda st: max(s["cf_rel_err"] for s in st)),
        ("delta99", lambda st: max(s["eta99_rel_err"] for s in st)),
        ("profile_L2", lambda st: max(s["profile_l2"] for s in st)),
        ("dstar", lambda st: max(s["dstar_rel_err"] for s in st)),
        ("theta", lambda st: max(s["theta_rel_err"] for s in st)),
    ):
        e = [math.log(pick(r["stations"])) for r in lad]
        n = len(h)
        hm = sum(h) / n
        em = sum(e) / n
        num = sum((hi - hm) * (ei - em) for hi, ei in zip(h, e))
        den = sum((hi - hm) ** 2 for hi in h)
        orders[name] = num / den
    return orders


# ── plot stage ───────────────────────────────────────────────────────────────

def plot_stage(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    os.makedirs(PLOTS, exist_ok=True)
    lad = ladder(results)
    gated = next((r for r in results if r["_gated"]), None)
    if gated is None:
        raise SystemExit("sweep.py: no gated-level result in results/ — run the run stage first")

    ref = np.loadtxt(os.path.join(HERE, "blasius_reference.csv"), delimiter=",", comments="#")
    r_eta, r_fp = ref[:, 0], ref[:, 2]

    # ---- 1. profiles at every station, gated mesh -------------------------
    fig, ax = plt.subplots(figsize=(6.0, 4.4), dpi=150)
    ax.plot(r_fp, r_eta, "-", color=REF_COLOR, lw=2.0, zorder=1,
            label="Blasius $f'(\\eta)$ (ODE shooting)")
    # negative control: the same reference, but with nu wrong by the configured
    # factor. For nu -> f*nu the profile drawn in the TRUE eta coordinate is
    # f'(eta/sqrt(f)), i.e. the same curve stretched by sqrt(f) in eta.
    wf = gated.get("wrong_nu_factor", 2.0)
    ax.plot(r_fp, r_eta * wf ** 0.5, "--", color="#999999", lw=1.2, zorder=1,
            label=f"negative control ($\\nu \\times {wf:g}$)")
    for k, s in enumerate(gated["stations"]):
        ax.plot(s["u_over_ue"], s["eta"], "o", ms=3.4, mfc="none",
                color=PALETTE[k % len(PALETTE)], zorder=2,
                label=f"$Re_x$ = {s['re_x']:.3g}")
    ax.axhline(gated["eta99_ref"], color="#bbbbbb", lw=0.8, ls=":")
    ax.text(0.02, gated["eta99_ref"] + 0.08, "$\\eta_{99}$ = %.3f" % gated["eta99_ref"],
            fontsize=7, color="#666666")
    ax.set_xlabel("$u / u_e$")
    ax.set_ylabel("$\\eta = y\\,\\sqrt{u_e/(\\nu_e x)}$")
    ax.set_xlim(0, 1.08)
    ax.set_ylim(0, gated["eta_max"])
    ax.set_title("Blasius similarity profile, %d x %d mesh" % (gated["nx"], gated["ny"]))
    ax.legend(fontsize=7, loc="lower right")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "profiles.png"))
    plt.close(fig)

    # ---- 2. skin friction vs Re_x, all levels ----------------------------
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.0, 5.4), dpi=150, sharex=True,
                                 gridspec_kw={"height_ratios": [2, 1]})
    rex = np.array([s["re_x"] for s in gated["stations"]])
    grid = np.logspace(np.log10(rex.min() * 0.8), np.log10(rex.max() * 1.25), 100)
    a1.loglog(grid, gated["cf_ref"] / np.sqrt(grid), "-", color=REF_COLOR, lw=2.0,
              label="Blasius $C_f = %.6f/\\sqrt{Re_x}$" % gated["cf_ref"])
    for k, r in enumerate(lad):
        x = [s["re_x"] for s in r["stations"]]
        y = [s["cf"] for s in r["stations"]]
        a1.loglog(x, y, "o--", ms=4, lw=0.9, color=PALETTE[k % len(PALETTE)],
                  label="%d x %d" % (r["nx"], r["ny"]))
    a1.set_ylabel("$C_f$")
    a1.set_title("Skin friction over a decade of $Re_x$")
    a1.legend(fontsize=7)
    a1.grid(True, which="both", alpha=0.25)

    tol = gated["tol_cf"]
    a2.axhspan(-100 * tol, 100 * tol, color="#ddcc77", alpha=0.30,
               label="pass band $\\pm$%.0f%%" % (100 * tol))
    a2.axhline(0.0, color=REF_COLOR, lw=1.0)
    for k, r in enumerate(lad):
        x = [s["re_x"] for s in r["stations"]]
        y = [100 * (s["cf_scaled"] / r["cf_ref"] - 1.0) for s in r["stations"]]
        a2.semilogx(x, y, "o--", ms=4, lw=0.9, color=PALETTE[k % len(PALETTE)])
    a2.set_xlabel("$Re_x$")
    a2.set_ylabel("$C_f$ error [%]")
    a2.legend(fontsize=7, loc="best")
    a2.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "skin_friction.png"))
    plt.close(fig)

    # ---- 3. thicknesses -------------------------------------------------
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.2, 3.6), dpi=150)
    a1.axhline(gated["eta99_ref"], color=REF_COLOR, lw=2.0,
               label="Blasius $\\eta_{99}$ = %.4f" % gated["eta99_ref"])
    t = gated["tol_delta99"]
    a1.axhspan(gated["eta99_ref"] * (1 - t), gated["eta99_ref"] * (1 + t),
               color="#ddcc77", alpha=0.30, label="pass band $\\pm$%.0f%%" % (100 * t))
    for k, r in enumerate(lad):
        a1.semilogx([s["re_x"] for s in r["stations"]],
                    [s["eta99"] for s in r["stations"]], "o--", ms=4, lw=0.9,
                    color=PALETTE[k % len(PALETTE)], label="%d x %d" % (r["nx"], r["ny"]))
    a1.set_xlabel("$Re_x$")
    a1.set_ylabel("$\\delta_{99}\\sqrt{Re_x}/x$")
    a1.set_title("99 % thickness")
    a1.legend(fontsize=6.5)
    a1.grid(True, which="both", alpha=0.25)

    for name, key, ref_key, col in (
        ("$\\delta^*$", "dstar_scaled", "dstar_ref", PALETTE[0]),
        ("$\\theta$", "theta_scaled", "theta_ref", PALETTE[1]),
    ):
        a2.semilogx([s["re_x"] for s in gated["stations"]],
                    [100 * (s[key] / gated[ref_key] - 1.0) for s in gated["stations"]],
                    "o-", ms=4, color=col, label=f"{name} (ref {gated[ref_key]:.4f})")
    a2.axhline(0.0, color=REF_COLOR, lw=1.0)
    a2.set_xlabel("$Re_x$")
    a2.set_ylabel("error [%]")
    a2.set_title("Integral thicknesses (non-gating), %d x %d" % (gated["nx"], gated["ny"]))
    a2.legend(fontsize=7)
    a2.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "thicknesses.png"))
    plt.close(fig)

    # ---- 4. mesh convergence -------------------------------------------
    orders = observed_orders(results)
    fig, ax = plt.subplots(figsize=(5.6, 4.0), dpi=150)
    h = np.array([r["dy_wall"] for r in lad])
    series = (
        ("max $|C_f$ err$|$", lambda st: max(s["cf_rel_err"] for s in st), "Cf"),
        ("max $|\\delta_{99}$ err$|$", lambda st: max(s["eta99_rel_err"] for s in st), "delta99"),
        ("max profile L2", lambda st: max(s["profile_l2"] for s in st), "profile_L2"),
        ("max $|\\delta^*$ err$|$", lambda st: max(s["dstar_rel_err"] for s in st), "dstar"),
        ("max $|\\theta$ err$|$", lambda st: max(s["theta_rel_err"] for s in st), "theta"),
    )
    anchor = None
    for k, (name, pick, okey) in enumerate(series):
        e = np.array([pick(r["stations"]) for r in lad])
        if anchor is None:
            anchor = e[-1]
        ax.loglog(h, e, "o-", ms=5, color=PALETTE[k % len(PALETTE)],
                  label=f"{name}  (order {orders.get(okey, float('nan')):.2f})")
    ax.loglog(h, anchor * (h / h[-1]), ":", color="#888888", lw=1.2, label="first order")
    ax.loglog(h, anchor * (h / h[-1]) ** 2, "--", color="#888888", lw=1.2,
              label="second order")
    ax.set_xlabel("$\\Delta y_{wall}$ [m]   ($\\Delta x \\propto \\Delta y_{wall}$)")
    ax.set_ylabel("relative error (worst station)")
    ax.set_title("Mesh-refinement ladder")
    ax.legend(fontsize=7)
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "convergence.png"))
    plt.close(fig)

    # ---- 5. approach to steady state -----------------------------------
    fig, ax = plt.subplots(figsize=(6.0, 3.8), dpi=150)
    t = gated["history"]["t_over_ft"]
    for k, (s, series) in enumerate(zip(gated["stations"], gated["history"]["cf_scaled"])):
        ax.plot(t, series, "-", lw=1.3, color=PALETTE[k % len(PALETTE)],
                label=f"$Re_x$ = {s['re_x']:.3g}")
    ax.axhline(gated["cf_ref"], color=REF_COLOR, lw=1.6,
               label="Blasius $2f''(0)$ = %.5f" % gated["cf_ref"])
    ax.set_xlabel("$t\\,U_\\infty/L$ (flow-throughs)")
    ax.set_ylabel("$C_f\\sqrt{Re_x}$")
    ax.set_ylim(0.5 * gated["cf_ref"], 3.0 * gated["cf_ref"])
    ax.set_title("Approach to steady state (impulsive start), %d x %d"
                 % (gated["nx"], gated["ny"]))
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "history.png"))
    plt.close(fig)

    print(f"[plot] wrote 5 figures to {PLOTS}")


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", choices=("run", "plot", "all"), default="all")
    ap.add_argument("--only", nargs="*", default=[],
                    help="run only these case labels (see LEVELS/PROBES)")
    ap.add_argument("--keep-configs", action="store_true",
                    help="leave the generated TOMLs in generated/ for inspection")
    args = ap.parse_args()

    rc = 0
    if args.stage in ("run", "all"):
        for label, code in run_stage(args.only, args.keep_configs):
            if code != 0:
                rc = 1

    results = all_results()
    if not results:
        raise SystemExit("sweep.py: no results in results/")

    if args.stage in ("plot", "all"):
        plot_stage(results)

    print()
    print(summary(results))
    orders = observed_orders(results)
    if orders:
        print("Observed order vs dy_wall: " +
              ", ".join(f"{k} {v:.2f}" for k, v in orders.items()))
    print()

    gated = [r for r in results if r["_gated"]]
    if gated:
        verdict = "PASS" if gated[0]["pass"] else "FAIL"
        print(f"SWEEP VERDICT (gated level {gated[0]['_label']}): {verdict}")
        if verdict == "FAIL":
            rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())
