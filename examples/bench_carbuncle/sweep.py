#!/usr/bin/env python3
"""`bench_carbuncle` sweep driver.

The four-stage crash-safe harness itself lives in `examples/_sweeplib/` and is
shared with every other benchmark in this repo; read
`examples/_sweeplib/README.md` for why each stage exists and what each one
guarantees. This file is now only what is specific to *this* benchmark: the case
matrix, and the plots and tables that are read off it.

    sweep.py --plan      # print the case matrix and exit; no compute
    sweep.py --anchor    # run ONE case end to end, then cost the matrix from it
    sweep.py --build     # cargo build --release, once per Mac host (ONLY upload)
    sweep.py --run       # launch every case concurrently, split across the Macs
    sweep.py --plot      # regenerate plots/ and the README table from out/json/

`--build` is the single point at which the worktree is uploaded, because `--run`
uses `mac-run --no-sync`: mac-run uploads with `rsync -a --delete`, so a
concurrent upload would delete another running case's JSON before it could be
pulled. Re-run `--build` after any source edit, even when nothing needs
recompiling.

Case matrix (see README §2 for why these and not others)
--------------------------------------------------------
(a) Quirk duct, ONE resolution (Quirk's own 20 x 800), three fluxes, plus two
    non-gating diagnostics.
(b) Cylinder bow shock, Mach {10, 20} x {20, 40} cells/D x three fluxes.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "_sweeplib"))

from sweeplib import Case, Sweep, classify, fmt  # noqa: E402

# Hard per-case wall clock, seconds. Every case is expected to finish far inside
# this (the committed records are 2-35 s); it exists so that one pathological
# case cannot eat the whole budget.
CAP_DUCT = 1200
CAP_CYL = 1200

DUCT_FLUXES = ["rusanov", "hllc", "muscl_hllc"]       # the three gated fluxes
CYL_FLUXES = ["rusanov", "hllc", "muscl_hllc"]
CYL_MACH = [10, 20]
CYL_CELLS = [20, 40]

DUCT_NX, DUCT_NY, DUCT_STEPS = 800, 20, 2000


def duct_case(cid: str, flux: str, eps: str, gated: bool, anchor: bool = False) -> Case:
    return Case(
        id=cid,
        bin="bench_carbuncle_quirk",
        group="quirk_duct",
        gated=gated,
        anchor=anchor,
        cap=CAP_DUCT,
        # cell-steps, for the --anchor projection only.
        work=DUCT_STEPS * DUCT_NX * DUCT_NY,
        args=["--flux", flux, "--nx", str(DUCT_NX), "--ny", str(DUCT_NY),
              "--eps", eps, "--steps", str(DUCT_STEPS)],
        meta=dict(flux_key=flux, nx=DUCT_NX, ny=DUCT_NY),
    )


def cases() -> list[Case]:
    out: list[Case] = []
    # (a) Quirk duct, one resolution: Quirk's own 20 x 800 unit-spacing grid.
    # Rusanov is the timing anchor: it is the cheapest gated case, and the one
    # whose PASS is the control that makes the HLLC FAIL meaningful.
    for f in DUCT_FLUXES:
        out.append(duct_case(f"quirk_{f}", f, "1e-6", gated=True,
                             anchor=(f == "rusanov")))
    # Non-gating diagnostic: same wave structure without this repo's Thornber
    # low-Mach correction, so "HLLC fails" can be separated from "this repo's
    # HLLC variant fails".
    out.append(duct_case("quirk_hllc_textbook", "hllc_textbook", "1e-6", gated=False))
    # Non-gating control: unperturbed grid. Establishes that the measured
    # deviation is driven by Quirk's seed and not by an asymmetry in the code.
    out.append(duct_case("quirk_hllc_eps0", "hllc", "0", gated=False))
    # (b) Cylinder bow shock. The step budget scales with resolution (the
    # binary's own default, 6000 * n / 20), so `work` does too.
    for f in CYL_FLUXES:
        for m in CYL_MACH:
            for n in CYL_CELLS:
                steps = 6000 * n // 20
                out.append(
                    Case(
                        id=f"cyl_{f}_m{m}_n{n}",
                        bin="bench_carbuncle_cylinder",
                        group="cylinder",
                        gated=True,
                        cap=CAP_CYL,
                        # The mesh is built from cells/D, so cell count grows
                        # like n^2; 2.6 n x 2.2 n is the aspect of the domain
                        # the binary sets up. Only the --anchor projection uses
                        # this, and it says it is an extrapolation.
                        work=steps * int(2.6 * n) * int(2.2 * n),
                        args=["--flux", f, "--mach", str(m), "--cells-per-d", str(n)],
                        meta=dict(flux_key=f, mach=float(m), cells_per_d=n),
                    )
                )
    return out


# ───────────────────────────── results table ──────────────────────────────────

def results_markdown(sweep: Sweep, recs: list[dict]) -> str:
    duct = [r for r in recs if r.get("case") == "quirk_duct"]
    cyl = [r for r in recs if r.get("case") == "cylinder"]
    hosts = sorted({r.get("host") for r in recs if r.get("host")})
    targets = sorted({r.get("target") for r in recs if r.get("target")})
    L: list[str] = []
    L.append(
        "Generated by `sweep.py --plot` from `out/json/*.json` — one JSON per case, "
        "written by the case itself (atomically, via `examples/_sweeplib`) the moment "
        "it finished. Hosts: "
        + (", ".join(hosts) if hosts else "unknown")
        + (f" (`{', '.join(targets)}`, release build)" if targets else "")
        + ". Regenerate with `sweep.py --build && sweep.py --run && sweep.py --plot`."
    )
    L.append("")

    gated_fail = 0
    gated_total = 0

    L.append("### (a) Quirk odd-even duct — 20 x 800 unit-spacing cells, Ms = 6, "
             "centre-line +/- 1e-6, 2000 steps, ONE resolution")
    L.append("")
    L.append("| flux | `Dmax` | band | steps | stop_reason | wall [s] | verdict |")
    L.append("|---|---|---|---|---|---|---|")
    order = {"rusanov": 0, "hllc": 1, "muscl_hllc": 2, "hllc_textbook": 3}
    for r in sorted(duct, key=lambda r: (0 if "eps0" not in r.get("id", "") else 1,
                                         order.get(r.get("flux_key", ""), 9))):
        gating = "eps0" not in r.get("id", "") and r.get("flux_key") != "hllc_textbook"
        label = r.get("flux", r.get("flux_key", "?"))
        if r.get("flux_key") == "hllc_textbook":
            label += " — *non-gating diagnostic*"
        if "eps0" in r.get("id", ""):
            label = "control: HLLC on an unperturbed grid (`--eps 0`) — *validity check, not a gate*"
        # classify(), not the raw `verdict` field: a record claiming PASS on a
        # non-completing stop_reason is downgraded here too, so a capped case
        # cannot reach this table as a pass.
        v = classify(r)
        if gating:
            gated_total += 1
            if v != "PASS":
                gated_fail += 1
        L.append(
            f"| {label} | `{fmt(r.get('dmax'), '{:.6e}')}` | "
            f"`{fmt(r.get('band_dmax'), '{:g}')}` | "
            f"{r.get('steps_done', '?')}/{r.get('steps_requested', '?')} | "
            f"{r.get('stop_reason', '?')} | {fmt(r.get('wall_seconds'), '{:.0f}')} | "
            f"**{v}** |"
        )
    L.append("")

    L.append("### (b) Cylinder bow shock — Mach {10, 20}, {20, 40} cells/D, three fluxes")
    L.append("")
    L.append("`N` = stagnation-line non-monotonicity (band 0.02); `P` = nose protrusion in "
             "cells (band 1.0); grade = Kitamura 2/1/0. `resid` and `p_wall/p_t2 - 1` are "
             "reported, not gated.")
    L.append("")
    L.append("| flux | M | cells/D | `N` | `P` | grade | resid [orders] | "
             "`p_wall/p_t2 - 1` | steps | stop_reason | wall [s] | verdict |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sorted(cyl, key=lambda r: (order.get(r.get("flux_key", ""), 9),
                                        r.get("mach", 0), r.get("cells_per_d", 0))):
        gated_total += 1
        v = classify(r)
        if v != "PASS":
            gated_fail += 1
        pw = r.get("p_wall_over_pinf")
        pt = r.get("p_pitot_over_pinf")
        pwerr = "n/a"
        try:
            if pw is not None and pt:
                e = 100.0 * (float(pw) / float(pt) - 1.0)
                pwerr = f"{e:+.1f}%" if e == e else "n/a"
        except (TypeError, ValueError):
            pass
        # A non-physical state makes C1/C2 undefined, which is a different
        # failure from "a carbuncle was measured". Say which one it was.
        npa = r.get("nonphysical_at")
        ncol = fmt(r.get("N"), "{:.5f}")
        pcol = fmt(r.get("P"), "{:.3f}")
        if npa is not None:
            ncol = pcol = f"undefined (blow-up by step {npa})"
        L.append(
            f"| {r.get('flux_key', '?')} | {fmt(r.get('mach'), '{:.0f}')} | "
            f"{r.get('cells_per_d', '?')} | {ncol} | "
            f"{pcol} | {r.get('grade', '-')} | "
            f"{fmt(r.get('resid_orders'), '{:.2f}')} | {pwerr} | "
            f"{r.get('steps_done', '?')}/{r.get('steps_requested', '?')} | "
            f"{r.get('stop_reason', '?')} | {fmt(r.get('wall_seconds'), '{:.0f}')} | "
            f"**{v}** |"
        )
    L.append("")
    L.append(f"**{gated_total} gated points, {gated_fail} not PASS.**")
    return "\n".join(L)


# ───────────────────────────── stage: --plot ──────────────────────────────────

def plot(sweep: Sweep) -> int:
    sweep.ensure_plot_deps()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    recs = sweep.load_json()
    if not recs:
        print(f"no JSON in {sweep.json_dir}; run `sweep.py --run` first")
        return 2
    sweep.plot_dir.mkdir(parents=True, exist_ok=True)
    print(f"plotting from {len(recs)} JSON records in "
          f"{sweep.json_dir.relative_to(sweep.repo)}")

    duct = {r["id"]: r for r in recs if r.get("case") == "quirk_duct"}
    cyl = {r["id"]: r for r in recs if r.get("case") == "cylinder"}
    COL = {"rusanov": "tab:blue", "hllc": "tab:red", "muscl_hllc": "tab:orange",
           "hllc_textbook": "tab:purple"}

    # ── Fig 1: the duct. Transverse deviation growth, per flux. ──────────────
    if duct:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for r in duct.values():
            s = r.get("series") or []
            if not s:
                continue
            st = np.array([p["step"] for p in s], float)
            dp = np.array([p["dev_p"] for p in s], float)
            dr = np.array([p["dev_rho"] for p in s], float)
            lab = r.get("flux_key", "?") + ("  (eps=0 control)" if "eps0" in r["id"] else "")
            ls = "--" if "eps0" in r["id"] else "-"
            c = COL.get(r.get("flux_key"), "gray")
            ax[0].semilogy(st, np.maximum(dp, 1e-18), ls, color=c, label=lab)
            ax[1].semilogy(st, np.maximum(dr, 1e-18), ls, color=c, label=lab)
        band = next((r.get("band_dmax") for r in duct.values() if r.get("band_dmax")), None)
        if band:
            ax[0].axhline(float(band), color="k", lw=1.2, ls=":",
                          label=f"pass band {float(band):g}")
        ax[0].axhline(1e-6, color="gray", lw=0.8, ls="-.", label="seed 1e-6")
        ax[0].set_title("Quirk duct: max transverse pressure deviation\n"
                        r"$D=\max_i[\max_j p-\min_j p]/(p_2-p_1)$")
        ax[1].set_title("same, density: " r"$/(\rho_2-\rho_1)$" "\n(Quirk §3: the density"
                        " sawtooth is the one that runs away)")
        for a in ax:
            a.set_xlabel("step")
            a.grid(alpha=0.3)
            a.legend(fontsize=7)
        ax[0].set_ylabel("deviation / shock jump")
        fig.tight_layout()
        fig.savefig(sweep.plot_dir / "quirk_duct_deviation.png", dpi=130)
        plt.close(fig)
        print("  plots/quirk_duct_deviation.png")

    # ── Fig 2: cylinder pressure fields. ────────────────────────────────────
    panels = [r for r in cyl.values() if r.get("field")]
    if panels:
        panels.sort(key=lambda r: (r.get("mach", 0), r.get("cells_per_d", 0),
                                   r.get("flux_key", "")))
        ncol = 4
        nrow = int(np.ceil(len(panels) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.2 * nrow),
                                 squeeze=False)
        for a in axes.ravel():
            a.axis("off")
        for k, r in enumerate(panels):
            a = axes[k // ncol][k % ncol]
            a.axis("on")
            f = np.array(r["field"], float)
            good = np.isfinite(f[:, 2])
            sc = a.scatter(f[good, 0], f[good, 1], c=f[good, 2], s=2.0, marker="s",
                           cmap="inferno")
            if r.get("nonphysical_at") is not None:
                # Nothing finite to draw: say why, rather than leaving a blank box.
                a.set_xlim(-1.3, 0.05)
                a.set_ylim(-1.1, 1.1)
                a.text(0.5, 0.5,
                       f"non-physical state\nby step {r['nonphysical_at']}\n"
                       f"({int(good.sum())}/{len(f)} finite cells)",
                       transform=a.transAxes, ha="center", va="center", fontsize=8,
                       color="crimson")
            fr = np.array(r.get("front") or [], float)
            if fr.size:
                a.plot(fr[:, 1], fr[:, 0], "c-", lw=0.7, label="front")
                a.plot(fr[:, 2], fr[:, 0], "w--", lw=0.7, label="off-nose fit")
            a.set_title(f"{r.get('flux_key')}  M={fmt(r.get('mach'), '{:.0f}')}  "
                        f"{r.get('cells_per_d')} c/D\n"
                        f"{classify(r)}  P={fmt(r.get('P'), '{:.2f}')} cells  "
                        f"grade {r.get('grade')}", fontsize=8)
            a.set_aspect("equal")
            a.tick_params(labelsize=6)
            fig.colorbar(sc, ax=a, fraction=0.046).ax.tick_params(labelsize=6)
        fig.suptitle("Cylinder bow shock, $p/p_\\infty$. Cyan = captured front per row; "
                     "white dashed = parabola fitted OFF the nose ($0.3\\leq |y|/R\\leq 1$) and "
                     "extrapolated across it.", fontsize=9)
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        fig.savefig(sweep.plot_dir / "cylinder_fields.png", dpi=120)
        plt.close(fig)
        print("  plots/cylinder_fields.png")

    # ── Fig 3: stagnation lines + fronts + residuals. ───────────────────────
    if cyl:
        fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
        for r in sorted(cyl.values(), key=lambda r: (r.get("mach", 0),
                                                     r.get("cells_per_d", 0))):
            c = COL.get(r.get("flux_key"), "gray")
            ls = "-" if r.get("cells_per_d") == max(CYL_CELLS) else "--"
            lab = (f"{r.get('flux_key')} M{fmt(r.get('mach'), '{:.0f}')} "
                   f"n{r.get('cells_per_d')}")
            sl = np.array(r.get("stagline") or [], float)
            if sl.size:
                axes[0][0].plot(sl[:, 0], sl[:, 1], ls, color=c, lw=0.9, label=lab)
            fr = np.array(r.get("front") or [], float)
            if fr.size:
                axes[0][1].plot(fr[:, 0], (fr[:, 1] - fr[:, 2]) / float(r["dx"]),
                                ls, color=c, lw=0.9, label=lab)
            rs = np.array(r.get("resid") or [], float)
            if rs.size:
                axes[1][0].semilogy(rs[:, 0], np.maximum(rs[:, 1], 1e-18), ls,
                                    color=c, lw=0.9, label=lab)
        axes[0][0].set_title("Stagnation-line pressure (C1 looks for a drop walking wallward)")
        axes[0][0].set_xlabel("x"); axes[0][0].set_ylabel(r"$p/p_\infty$")
        axes[0][1].set_title("Front minus off-nose fit, in cells.\n"
                             "C2 gates $-$(this) over $|y|/R\\leq 0.3$; "
                             "negative here = shock ahead of the fit")
        axes[0][1].set_xlabel("y"); axes[0][1].set_ylabel(r"$(x_s-x_{fit})/\Delta x$")
        axes[0][1].axvspan(-0.15, 0.15, color="k", alpha=0.07)
        axes[1][0].set_title("Density residual (reported, not gated)")
        axes[1][0].set_xlabel("step"); axes[1][0].set_ylabel(r"$L_2(\Delta\rho)$")
        # Summary scatter: P against its band.
        ax = axes[1][1]
        for r in cyl.values():
            P = r.get("P")
            if P is None:
                continue
            x = float(r.get("mach", 0)) + (0.6 if r.get("cells_per_d") == max(CYL_CELLS) else -0.6)
            ax.plot(x, float(P), "o", color=COL.get(r.get("flux_key"), "gray"),
                    ms=9 if r.get("cells_per_d") == max(CYL_CELLS) else 6,
                    mfc="none" if classify(r) == "PASS" else None)
            ax.annotate(f"{r.get('cells_per_d')}", (x, float(P)), fontsize=6,
                        xytext=(3, 3), textcoords="offset points")
        bs = next((r.get("band_spike") for r in cyl.values() if r.get("band_spike")), 1.0)
        ax.axhline(float(bs), color="k", ls=":", label=f"C2 band {float(bs)} cell")
        ax.axhline(2 * float(bs), color="gray", ls="-.",
                   label="Kitamura grade-1 edge (2 cells)")
        ax.set_title("Nose protrusion P per case\n(filled = not PASS; label = cells/D)")
        ax.set_xlabel(r"$M_\infty$"); ax.set_ylabel("P [cells]")
        for a in axes.ravel():
            a.grid(alpha=0.3)
            a.legend(fontsize=6)
        fig.tight_layout()
        fig.savefig(sweep.plot_dir / "cylinder_diagnostics.png", dpi=130)
        plt.close(fig)
        print("  plots/cylinder_diagnostics.png")

    md = results_markdown(sweep, recs)
    (sweep.dir / "out" / "results.md").write_text(md + "\n")
    sweep.update_readme(md)
    nores = [r["id"] for r in recs if classify(r) == "NO_RESULT"]
    if nores:
        print(f"  ! {len(nores)} case(s) with no result: {', '.join(nores)}")
    withheld = [r["id"] for r in recs if classify(r) == "WITHHELD"]
    if withheld:
        print(f"  ! {len(withheld)} case(s) WITHHELD (cut short; never a PASS): "
              f"{', '.join(withheld)}")
    return 0


if __name__ == "__main__":
    sys.exit(
        Sweep(
            name="bench_carbuncle",
            bench_dir=HERE,
            cases=cases(),
            build_bins=["bench_carbuncle_quirk", "bench_carbuncle_cylinder"],
            plot=plot,
        ).main()
    )
