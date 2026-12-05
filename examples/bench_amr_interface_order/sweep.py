#!/usr/bin/env python3
"""`bench_amr_interface_order` sweep driver — build, run, plot.

Three explicit stages:

    sweep.py --plan     # print the case matrix and the declared bands; no compute
    sweep.py --build    # cargo build --release --features mpi_backend
    sweep.py --run      # run the full matrix (writes out/json/, out/run.log)
    sweep.py --plot     # regenerate plots/ and the README tables from out/json/

Why this stays on elizabeth-hpc and not the Macs
------------------------------------------------
The whole benchmark is a `field_p4est` forest study, and `~/.claude/skills/
mac-fleet/SKILL.md` records that the Macs have no p4est install. So this is one
of the named exceptions where `qsub` on elizabeth-hpc is correct and `mac-run`
is not. Run it through the build queue, never in the foreground:

    qsub -N amr-order -q build -- bash -lc \\
      'source ~/projects/.build-env && cd <worktree> && \\
       examples/bench_amr_interface_order/sweep.py --run'

Why --run is a single process and not a fan-out
-----------------------------------------------
The entire 36-case matrix is quasi-1D: the biggest mesh in the gated ladder is
2304 cells, and the whole matrix finishes in ~65 s (plus ~4 min for the
`--fo-extra` diagnostic). Splitting that across hosts would cost more in rsync
and MPI start-up than it saves, and a single process keeps one results.json that
cannot half-exist. The binary carries its own `--max-secs` wall cap and records
anything it did not reach as WITHHELD.

`--plot` touches no compute: it reads `out/json/` and nothing else, so the
committed figures regenerate from a fresh clone that already has the JSON.
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent  # workspace root
OUT = HERE / "out"
JSON = OUT / "json"
PLOTS = HERE / "plots"

BIN = "bench_amr_interface_order"
FEATURES = "mpi_backend"

CONFIGS = ["uniform_fine", "uniform_coarse", "interface"]
SCHEMES = ["first_order", "muscl_minmod", "muscl_mc"]
LADDER = [64, 128, 256, 512]
LADDER_FO_EXTRA = [1024, 2048]

# Mirrors `BANDS` in main.rs. Kept here only for --plan/--plot text; the Rust
# side is the single source of truth for the verdicts.
BANDS = {
    "first_order": (1.0, 0.80, 1.25),
    "muscl_mc": (2.0, 1.80, 2.30),
    "muscl_minmod": None,  # reported, not gated
}


def sh(cmd: list[str], **kw) -> int:
    print("+", " ".join(cmd), flush=True)
    return subprocess.call(cmd, cwd=str(ROOT), **kw)


def stage_plan() -> int:
    print(f"{len(SCHEMES) * len(CONFIGS) * len(LADDER)} gated-ladder cases:")
    for s in SCHEMES:
        for c in CONFIGS:
            print(f"  {s:<13} {c:<15} n = {LADDER}")
    print(f"\n+ {len(CONFIGS) * len(LADDER_FO_EXTRA)} diagnostic cases (--fo-extra):")
    for c in CONFIGS:
        print(f"  first_order   {c:<15} n = {LADDER_FO_EXTRA}")
    print("\ndeclared bands on the fitted L1 order (never widened):")
    for s in SCHEMES:
        b = BANDS[s]
        if b is None:
            print(f"  {s:<13} reported, NOT gated (minmod has no clean design order on smooth flow)")
        else:
            print(f"  {s:<13} design {b[0]}, band [{b[1]}, {b[2]}]")
    print("\nthe seam-local Linf order (mid-run) is reported, NOT gated — see main.rs")
    return 0


def stage_build() -> int:
    env = dict(os.environ)
    env.setdefault("P4EST_PREFIX", str(pathlib.Path.home() / ".local" / "p4est-validation"))
    return sh(
        ["cargo", "build", "--release", "-p", "dev_field_efvm", "--example", BIN, "--features", FEATURES],
        env=env,
    )


def stage_run(max_secs: float, fo_extra: bool) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    exe = ROOT / "target" / "release" / BIN
    if not exe.exists():
        print(f"{exe} missing — run `sweep.py --build` first", file=sys.stderr)
        return 2
    cmd = [str(exe), "--max-secs", str(max_secs)]
    if fo_extra:
        cmd.append("--fo-extra")
    log = OUT / "run.log"
    with log.open("w") as fh:
        rc = subprocess.call(cmd, cwd=str(ROOT), stdout=fh, stderr=subprocess.STDOUT)
    print((OUT / "run.log").read_text())
    print(f"exit {rc} (non-zero = a gated ladder left its band; that is a recorded FAIL)")
    return 0  # a FAIL is evidence, not a driver error


def _load() -> dict:
    p = JSON / "results.json"
    if not p.exists():
        print(f"{p} missing — run `sweep.py --run` first", file=sys.stderr)
        sys.exit(2)
    return json.loads(p.read_text())


def stage_plot() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    res = _load()
    cases = res["cases"]
    PLOTS.mkdir(parents=True, exist_ok=True)

    def pick(scheme, config, field="l1"):
        rows = [c for c in cases if c["scheme"] == scheme and c["config"] == config and c["n"] in LADDER]
        rows.sort(key=lambda r: r["n"])
        return np.array([r["n"] for r in rows], float), np.array([r[field] for r in rows], float)

    colour = {"uniform_fine": "#1f77b4", "uniform_coarse": "#ff7f0e", "interface": "#2ca02c"}
    marker = {"first_order": "s", "muscl_minmod": "^", "muscl_mc": "o"}

    # ── Figure 1: the convergence ladders ──────────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), sharey=True)
    for ax, scheme in zip(axes, SCHEMES):
        for config in CONFIGS:
            n, e = pick(scheme, config)
            if len(n) < 2:
                continue
            ax.loglog(n, e, marker=marker[scheme], color=colour[config], lw=1.6, ms=6, label=config)
        n0 = LADDER[0]
        e0 = max(
            (pick(scheme, c)[1][0] for c in CONFIGS if len(pick(scheme, c)[1])), default=1.0
        )
        ns = np.array(LADDER, float)
        ax.loglog(ns, e0 * (ns / n0) ** -1.0, "k--", lw=0.9, label="slope 1")
        ax.loglog(ns, e0 * (ns / n0) ** -2.0, "k:", lw=0.9, label="slope 2")
        band = BANDS[scheme]
        ttl = scheme if band is None else f"{scheme}  (design {band[0]}, band [{band[1]}, {band[2]}])"
        ax.set_title(ttl, fontsize=9)
        ax.set_xlabel("coarse-side base resolution $n$")
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel(r"mesh-average $L_1$ error in $\rho$")
    axes[0].legend(fontsize=7.5, loc="lower left")
    fig.suptitle(
        "MUSCL order across a 2:1 coarse/fine AMR seam — "
        "exact entropy wave on a p4est forest",
        fontsize=10.5,
    )
    fig.tight_layout()
    fig.savefig(PLOTS / "convergence.png", dpi=150)
    plt.close(fig)

    # ── Figure 2: where the error sits, at the finest rung ─────────────────
    fig, axes = plt.subplots(2, 1, figsize=(9.5, 6.6), sharex=True, height_ratios=[2, 1])
    for scheme in SCHEMES:
        p = JSON / f"profile_{scheme}_interface.csv"
        if not p.exists():
            continue
        d = np.genfromtxt(p, delimiter=",", names=True)
        # Several cells share an x in the refined half (2x2 in y,z); average them.
        xs = np.unique(np.round(d["x"], 12))
        err = np.array([np.mean(np.abs(d["err"][np.round(d["x"], 12) == x])) for x in xs])
        axes[0].semilogy(xs, np.maximum(err, 1e-16), lw=1.2, marker=marker[scheme], ms=2.5,
                         label=f"{scheme} (interface)")
        if scheme == "muscl_mc":
            rho = np.array([np.mean(d["rho_num"][np.round(d["x"], 12) == x]) for x in xs])
            exa = np.array([np.mean(d["rho_exact_avg"][np.round(d["x"], 12) == x]) for x in xs])
            axes[1].plot(xs, rho, lw=1.3, label="muscl_mc $\\rho$")
            axes[1].plot(xs, exa, "k--", lw=0.9, label="exact cell average")
    for ax in axes:
        ax.axvline(0.5, color="crimson", lw=1.1, ls="-.", label="2:1 seam")
        ax.grid(True, alpha=0.25)
    axes[0].set_ylabel(r"$|\rho - \bar\rho_{\rm exact}|$")
    axes[0].set_title(
        f"interface configuration, finest rung n = {LADDER[-1]}, at $t = t_{{\\rm final}}$ "
        "(pulse centre at x = 0.75; fine mesh for x < 0.5)",
        fontsize=9.5,
    )
    axes[0].legend(fontsize=8)
    axes[1].set_ylabel(r"$\rho$")
    axes[1].set_xlabel("x")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOTS / "error_profile.png", dpi=150)
    plt.close(fig)

    # ── Figure 3: the LOCAL order at the seam, pulse centred on it ─────────
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    for scheme in SCHEMES:
        for config in CONFIGS:
            n, e = pick(scheme, config, "linf_seam_mid")
            if len(n) < 2:
                continue
            ax.loglog(n, e, marker=marker[scheme], color=colour[config], lw=1.3, ms=5,
                      label=f"{scheme} / {config}")
    ns = np.array(LADDER, float)
    ref = pick("muscl_mc", "interface", "linf_seam_mid")[1]
    if len(ref):
        ax.loglog(ns, ref[0] * (ns / LADDER[0]) ** -1.0, "k--", lw=0.9, label="slope 1")
        ax.loglog(ns, ref[0] * (ns / LADDER[0]) ** -2.0, "k:", lw=0.9, label="slope 2")
    ax.set_xlabel("coarse-side base resolution $n$")
    ax.set_ylabel(r"$L_\infty$ in a $\pm 2$-coarse-cell band about the seam")
    ax.set_title("local accuracy AT the seam, with the pulse centre on it\n"
                 "(reported, not gated)", fontsize=9.5)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(PLOTS / "seam_local_order.png", dpi=150)
    plt.close(fig)

    # ── Markdown tables for the README ─────────────────────────────────────
    print("\n<!-- generated by sweep.py --plot; paste into README section 4 -->\n")
    print("| scheme | config | " + " | ".join(f"L1 (n={n})" for n in LADDER)
          + " | fitted order | finest pair | design | band | verdict |")
    print("|---|---|" + "---|" * (len(LADDER) + 5))
    by = {(l["scheme"], l["config"]): l for l in res["ladders"]}
    for s in SCHEMES:
        for c in CONFIGS:
            l = by.get((s, c))
            if l is None:
                continue
            errs = [r["l1"] for r in sorted(
                (r for r in cases if r["scheme"] == s and r["config"] == c and r["n"] in LADDER),
                key=lambda r: r["n"])]
            cells = " | ".join(f"{e:.4e}" for e in errs)
            band = ("—" if not l["gated"] else f"[{l['band_lo']}, {l['band_hi']}]")
            design = "—" if not l["gated"] else f"{l['design_order']}"
            print(f"| `{s}` | `{c}` | {cells} | **{l['fitted_order']:.3f}** | "
                  f"{l['finest_pair_order']:.3f} | {design} | {band} | **{l['verdict']}** |")

    print("\n| scheme | config | seam-local Linf order (mid-run, not gated) |")
    print("|---|---|---|")
    for r in res.get("seam_local_orders", []):
        print(f"| `{r['scheme']}` | `{r['config']}` | {r['linf_seam_mid_order']:.3f} |")

    fod = res.get("first_order_diagnostic", [])
    if fod:
        print("\n| config | n | L1 | fitted order over all rungs (diagnostic, not gated) |")
        print("|---|---|---|---|")
        for r in fod:
            print(f"| `{r['config']}` | {r['n']} | "
                  + ", ".join(f"{e:.3e}" for e in r["l1"])
                  + f" | {r['fitted_order_all_rungs']:.3f} |")

    print(f"\nwrote {PLOTS}/convergence.png, {PLOTS}/error_profile.png, "
          f"{PLOTS}/seam_local_order.png")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--max-secs", type=float, default=2100.0)
    ap.add_argument("--no-fo-extra", action="store_true",
                    help="skip the first_order diagnostic ladder extension")
    a = ap.parse_args()
    if not (a.plan or a.build or a.run or a.plot):
        ap.print_help()
        return 2
    rc = 0
    if a.plan:
        rc |= stage_plan()
    if a.build:
        rc |= stage_build()
    if a.run:
        rc |= stage_run(a.max_secs, not a.no_fo_extra)
    if a.plot:
        rc |= stage_plot()
    return rc


if __name__ == "__main__":
    sys.exit(main())
