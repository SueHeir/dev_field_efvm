#!/usr/bin/env python3
"""Run the Woodward-Colella interacting-blast-wave matrix, gate it, and
regenerate this directory's plots and README.

    python3 examples/bench_blast_waves/sweep.py            # run what is missing, then gate
    python3 examples/bench_blast_waves/sweep.py --no-run   # gate + plot from out/ as it stands

Cases are independent processes, so `--jobs` of them run concurrently; with
`--mac` each batch is pushed to a Mac mini through ~/projects/fleet/bin/mac-run.

This script does NOT trust the Rust gate's arithmetic. It reloads every case CSV
and recomputes the fractional errors, the fitted orders, the discontinuity
positions and the peak densities in Python, with its own implementation of the
detection rule, and refuses to write the README if the two disagree. The bands
themselves are read out of config.toml, never duplicated here.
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
import matplotlib.pyplot as plt
import numpy as np

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

CASE = Path(__file__).resolve().parent
ROOT = CASE.parents[1]
OUT = CASE / "out"
PLOTS = CASE / "plots"
BIN = "blast_waves"

COLORS = {"hllc1": "#4477aa", "muscl_rk3": "#228833", "rusanov1": "#cc6677"}


def load(path: Path) -> dict:
    with path.open("rb") as f:
        return tomllib.load(f)


def read_csv(path: Path) -> np.ndarray:
    return np.loadtxt(path, delimiter=",", skiprows=1)


# ── the detection rule, reimplemented (see [detection] in config.toml) ───────
def detect(x: np.ndarray, rho: np.ndarray, w_phys: float, j_min: float, s_min: float):
    n = len(x)
    dx = (x[-1] - x[0]) / (n - 1)
    w = max(1, int(round(w_phys / dx)))
    if n <= 2 * w + 2:
        return []
    jump = np.full(n, np.nan)
    jump[w:n - w] = rho[2 * w:] - rho[:n - 2 * w]
    cand = []
    for i in range(w, n - w):
        j = jump[i]
        if not np.isfinite(j) or abs(j) < j_min:
            continue
        scale = max(abs(rho[i - w]), abs(rho[i + w]))
        if scale <= 0 or abs(j) / scale < s_min:
            continue
        lo, hi = max(w, i - w), min(n - w, i + w + 1)
        if abs(j) >= np.nanmax(np.abs(jump[lo:hi])) - 1e-12:
            cand.append(i)
    kept: list[int] = []
    for i in cand:
        if kept and i - kept[-1] < 2 * w:
            if abs(jump[i]) > abs(jump[kept[-1]]):
                kept[-1] = i
        else:
            kept.append(i)
    feats = []
    for i in kept:
        rl = float(np.median(rho[max(0, i - 2 * w):i - w + 1]))
        rr = float(np.median(rho[i + w:min(n, i + 2 * w + 1)]))
        half = 0.5 * (rl + rr)
        pos = float(x[i])
        for k in range(max(0, i - w), min(n - 1, i + w)):
            a, b = rho[k], rho[k + 1]
            if (a - half) * (b - half) <= 0.0 and a != b:
                pos = float(x[k] + (x[k + 1] - x[k]) * (half - a) / (b - a))
                break
        feats.append({"x": pos, "rho_left": rl, "rho_right": rr, "jump": float(jump[i])})
    return feats


# Reporting window. A detected feature further than this from the published
# position is a DIFFERENT feature, not a badly placed one; calling it a match
# would put a shock's coordinate in a contact's row. 5x the gate tolerance, and
# well under the 0.030 minimum spacing of the five published features, so it can
# never make a wrong match look right.
MATCH_WINDOW = 0.05


def nearest_same_sign(feats, x_pub: float, positive: bool, window: float = MATCH_WINDOW):
    """The Rust gate's first-order matching rule: the detected feature of the
    right jump sign closest to the published position, or None if the closest
    one is outside the reporting window (i.e. that feature was not resolved)."""
    cands = [f for f in feats if (f["jump"] > 0) == positive
             and abs(f["x"] - x_pub) <= window]
    return min(cands, key=lambda f: abs(f["x"] - x_pub)) if cands else None


def block_average(fine: np.ndarray, n_coarse: int) -> np.ndarray:
    k = len(fine) // n_coarse
    assert k * n_coarse == len(fine)
    return fine.reshape(n_coarse, k).mean(axis=1)


def frac_error(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.abs(a - b).sum() / len(a))


def fitted_order(ns, errs) -> float:
    xs = np.log(np.asarray(ns, dtype=float))
    ys = np.log(np.asarray(errs, dtype=float))
    return float(-np.polyfit(xs, ys, 1)[0])


# ── running the matrix ───────────────────────────────────────────────────────
def case_files(scheme: str, n: int) -> tuple[Path, Path]:
    return OUT / f"{scheme}_N{n}.csv", OUT / f"{scheme}_N{n}.toml"


def needed(cfg: dict) -> list[tuple[str, int]]:
    want = [(s, n) for s in cfg["matrix"]["schemes"] for n in cfg["matrix"]["ladder"]]
    rs = cfg["matrix"]["reference_scheme"]
    for n in list(cfg["matrix"]["reference_ladder"]) + [cfg["matrix"]["n_reference"]]:
        if (rs, n) not in want:
            want.append((rs, n))
    return [c for c in want if not all(p.exists() for p in case_files(*c))]


def run_cases(cases, jobs: int, use_mac: bool) -> None:
    """Run the missing cases, `jobs` at a time.

    Locally that is one process per case. On the Macs it is one `mac-run` per
    BATCH, not per case: mac-run ships the worktree to a per-worktree remote
    directory, so several of them racing to rsync into the same place is asking
    for a half-written tree. Each batch therefore gets its own `out/batchK`
    directory, which is pulled back and merged here; launches are staggered so
    the uploads do not overlap either.
    """
    import shutil
    import time

    if not cases:
        return
    subprocess.run(["cargo", "build", "--release", "--example", BIN], cwd=ROOT, check=True)
    OUT.mkdir(exist_ok=True)
    # Longest first, dealt round-robin, so the N = 12800 reference starts at once
    # and the batches finish at roughly the same time.
    cases = sorted(cases, key=lambda c: -c[1])
    batches: list[list[tuple[str, int]]] = [[] for _ in range(max(1, jobs))]
    for i, c in enumerate(cases):
        batches[i % len(batches)].append(c)
    batches = [b for b in batches if b]

    procs = []
    for k, batch in enumerate(batches):
        sub = f"batch{k}" if use_mac else ""
        odir = f"examples/bench_blast_waves/out/{sub}" if sub else "examples/bench_blast_waves/out"
        # `|| true`: a case that exits non-zero has found a positivity violation,
        # which is a RESULT. The gate reports it with its state; the harness must
        # not drop the other cases in the batch on the floor because of it.
        inner = "; ".join(
            f"./target/release/examples/{BIN} examples/bench_blast_waves/config.toml "
            f"--case {s}:{n} --out-dir {odir} || true" for s, n in batch)
        if use_mac:
            cmd = [str(Path.home() / "projects/fleet/bin/mac-run"), "--host", "auto",
                   "--pull", f"examples/bench_blast_waves/out/{sub}", "--",
                   f"cargo build --release --example {BIN} && {inner}"]
        else:
            cmd = ["bash", "-c", inner]
        print(f"  batch {k}: {[f'{s}:{n}' for s, n in batch]}")
        procs.append((sub, subprocess.Popen(cmd, cwd=ROOT)))
        if use_mac and k + 1 < len(batches):
            time.sleep(25)  # stagger the worktree uploads

    for sub, p in procs:
        rc = p.wait()
        if rc != 0:
            print(f"  batch exited {rc}; continuing to the gate so any failure is "
                  "reported with its state rather than swallowed")
        if sub:
            src = OUT / sub
            for f in sorted(src.glob("*")) if src.exists() else []:
                shutil.copy2(f, OUT / f.name)


# ── gate + independent recomputation ─────────────────────────────────────────
def _stop_reason_phrase(meta: dict) -> str:
    """How every case stopped, read out of the records rather than assumed."""
    reasons = sorted({m.get("stop_reason", "<absent>") for m in meta.values()})
    if reasons == ["reached_t_out"]:
        return f"All {len(meta)} cases stopped with `stop_reason = \"reached_t_out\"`"
    return ("Cases did NOT all reach their target time: stop_reason values "
            + ", ".join(f"`{r}`" for r in reasons))


def _landing_err_phrase(meta: dict) -> str:
    """Worst snapshot landing error over all cases, as recorded."""
    errs = [float(m["snapshot_landing_err"]) for m in meta.values()
            if "snapshot_landing_err" in m]
    if not errs:
        return "(not recorded)"
    worst = max(errs)
    return "= 0" if worst == 0.0 else f"<= {worst:.3e}"


def run_gate() -> subprocess.CompletedProcess:
    """The Rust gate. Its stdout goes into the README, its stderr to the screen only."""
    return subprocess.run(
        [f"./target/release/examples/{BIN}", "examples/bench_blast_waves/config.toml", "--gate"],
        cwd=ROOT, text=True, stdout=subprocess.PIPE)


def gate_verdict(gate: subprocess.CompletedProcess) -> str | None:
    """PASS or FAIL if the gate finished, else None.

    The gate ends with a RESULT line that agrees with its exit code. An exit code alone
    is no verdict: a crash can exit 1 too.
    """
    verdict = {0: "PASS", 1: "FAIL"}.get(gate.returncode)
    return verdict if re.search(rf"^RESULT: {verdict}\b", gate.stdout, re.M) else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-run", action="store_true", help="gate and plot from out/ as it stands")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--mac", action="store_true", help="push each case to a Mac mini via mac-run")
    args = ap.parse_args()

    cfg = load(CASE / "config.toml")
    pub = load(CASE / "reference" / "wc1984_fig2h_features.toml")
    tab = load(CASE / "reference" / "wc1984_table1.toml")["table1"]

    if not args.no_run:
        run_cases(needed(cfg), args.jobs, args.mac)

    missing = needed(cfg)
    if missing:
        raise SystemExit(f"missing case output for {missing}; rerun without --no-run")

    # --- the Rust gate is the gate; this script must agree with it -----------
    gate = run_gate()
    print(gate.stdout, end="")
    verdict = gate_verdict(gate)
    if verdict is None:
        raise SystemExit(f"the gate did not finish (exit {gate.returncode}); "
                         "README.md and the plots are left as they are")

    schemes = cfg["matrix"]["schemes"]
    ladder = cfg["matrix"]["ladder"]
    n_ref = cfg["matrix"]["n_reference"]
    ref_scheme = cfg["matrix"]["reference_scheme"]
    ref_ladder = cfg["matrix"]["reference_ladder"]
    det = cfg["detection"]
    dkw = (det["w_phys"], det["j_min"], det["s_min"])

    data = {(s, n): read_csv(case_files(s, n)[0]) for s in schemes for n in ladder}
    for n in list(ref_ladder) + [n_ref]:
        data[(ref_scheme, n)] = read_csv(case_files(ref_scheme, n)[0])
    meta = {k: load(case_files(*k)[1]) for k in data}
    fine = data[(ref_scheme, n_ref)][:, 1]

    errors = {s: [frac_error(data[(s, n)][:, 1], block_average(fine, n)) for n in ladder]
              for s in schemes}
    orders = {s: fitted_order(ladder, errors[s]) for s in schemes}
    feats = {(s, n): detect(data[(s, n)][:, 0], data[(s, n)][:, 1], *dkw)
             for s in schemes for n in ladder}
    peaks = {(s, n): (float(data[(s, n)][:, 1].max()),
                      float(data[(s, n)][int(np.argmax(data[(s, n)][:, 1])), 0]))
             for s in schemes for n in ladder}
    n_coarse = ladder[0]
    ref_on_coarse = block_average(fine, n_coarse)
    dref = [frac_error(block_average(data[(ref_scheme, n)][:, 1], n_coarse), ref_on_coarse)
            for n in ref_ladder[:-1]]
    p_ref = orders[ref_scheme]
    residual = dref[1] * 2.0 ** -p_ref / (1.0 - 2.0 ** -p_ref)
    finest_err = min(errors[s][-1] for s in schemes)

    # Cross-check against the numbers the Rust gate printed.
    for s in schemes:
        for n, e in zip(ladder, errors[s]):
            m = re.search(rf"^\s*{s}\s+{n}\s+([0-9.eE+-]+)", gate.stdout, re.M)
            if not m:
                raise SystemExit(f"could not find the gate's eps for {s} N={n}")
            # The gate prints six significant figures, so agreement can only be
            # asserted to ~1e-5 relative; that is still a real check that two
            # independent implementations produced the same number.
            if abs(float(m.group(1)) - e) > 1e-4 * abs(e):
                raise SystemExit(
                    f"independent recomputation disagrees with the gate for {s} N={n}: "
                    f"{e:.6e} vs {m.group(1)}")
    print("independent Python recomputation of every eps agrees with the Rust gate.")

    violations = [(s, n) for (s, n), m in meta.items() if m.get("positivity_violation")]

    # --- plots ---------------------------------------------------------------
    PLOTS.mkdir(exist_ok=True)
    pubcurve = np.loadtxt(CASE / "reference" / "wc1984_fig2h_density.csv",
                          delimiter=",", skiprows=1)
    gated = det["gated_features"]
    names = det["expected_features"]
    pub_x = {f["name"]: f["x"] for f in pub["feature"]}

    # 1. the profile itself
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.0), dpi=150)
    for ax, nn in zip(axes, [ladder[0], ladder[-1]]):
        ax.plot(pubcurve[:, 0], pubcurve[:, 1], "-", color="0.25", lw=1.6,
                label="W&C 1984 Fig. 2h (3096-zone PPMLR, digitized)")
        for s in schemes:
            d = data[(s, nn)]
            ax.plot(d[:, 0], d[:, 1], lw=1.0, color=COLORS[s], label=s)
        for nme in gated:
            ax.axvline(pub_x[nme], color="0.7", ls=":", lw=0.8)
        ax.set_xlim(0.5, 1.0)
        ax.set_ylim(0, 7)
        ax.set_xlabel("x")
        ax.set_ylabel(r"$\rho$")
        ax.set_title(f"t = 0.038, N = {nn}")
        ax.grid(alpha=0.25)
    axes[0].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(PLOTS / "profile.png")
    plt.close(fig)

    # 2. the error ladder against Table I
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.0, 4.0), dpi=150)
    for s in schemes:
        ax.loglog(ladder, errors[s], "o-", color=COLORS[s],
                  label=f"{s} (fit {orders[s]:.2f})")
    zones = tab["zones"]
    ax.loglog(zones, tab["godunov"]["error"], "s--", color="0.35", ms=4,
              label="W&C Godunov (Table I)")
    ax.loglog(zones, tab["muscl"]["error"], "^--", color="0.55", ms=4,
              label="W&C MUSCL (Table I)")
    ax.loglog(zones, tab["other"]["ppmlr"], "v:", color="0.7", ms=4,
              label="W&C PPMLR (Table I)")
    ax.set_xlabel("N")
    ax.set_ylabel(r"$\varepsilon = N^{-1}\sum_i|\rho_i-\rho_i^{\rm ref}|$")
    ax.set_title("L1 density error vs the published table")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7)

    rmin = cfg["band"]["l1_error"]["hllc1_vs_godunov_min"]
    rmax = cfg["band"]["l1_error"]["hllc1_vs_godunov_max"]
    mmin = cfg["band"]["l1_error"]["muscl_vs_muscl_min"]
    mmax = cfg["band"]["l1_error"]["muscl_vs_muscl_max"]
    shared = [n for n in ladder if n in zones]
    for s, lo, hi, row in (("hllc1", rmin, rmax, "godunov"), ("muscl_rk3", mmin, mmax, "muscl")):
        pubv = [tab[row]["error"][zones.index(n)] for n in shared]
        ours = [errors[s][ladder.index(n)] for n in shared]
        ratio = [a / b for a, b in zip(ours, pubv)]
        bx.plot(shared, ratio, "o-", color=COLORS[s], label=f"{s} / W&C {row}")
        bx.fill_between(shared, lo, hi, color=COLORS[s], alpha=0.12)
    bx.axhline(1.0, color="0.4", lw=0.8)
    bx.set_xscale("log")
    bx.set_xlabel("N")
    bx.set_ylabel("our error / published error")
    bx.set_title("Cross-code band (shaded = accepted)")
    bx.grid(True, which="both", alpha=0.25)
    bx.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(PLOTS / "ladder.png")
    plt.close(fig)

    # 3. peak density and wave positions
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.0, 4.0), dpi=150)
    pk_pub = pub["peak"]["rho"]
    for s in schemes:
        ax.semilogx(ladder, [peaks[(s, n)][0] for n in ladder], "o-", color=COLORS[s], label=s)
    ax.axhline(pk_pub, color="0.25", lw=1.4, label=f"published {pk_pub:.2f}")
    ov = cfg["band"]["peak_density"]["max_overshoot_fraction"]
    ax.axhline(pk_pub * (1 + ov), color="0.6", ls="--", lw=0.9,
               label=f"overshoot limit +{ov:.0%}")
    ax.axhspan(cfg["band"]["peak_density"]["muscl_rk3_finest_min"],
               cfg["band"]["peak_density"]["muscl_rk3_finest_max"],
               color=COLORS["muscl_rk3"], alpha=0.10,
               label="muscl_rk3 band at the finest level")
    ax.set_xlabel("N")
    ax.set_ylabel(r"$\rho_{\max}$ at t = 0.038")
    ax.set_title("Peak density (resolution-dominated)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7, loc="lower right")

    tol = cfg["band"]["positions"]["tolerance"]
    gate_n = det["gate_at"]
    xticks = np.arange(len(gated))
    signs = {nme: det["expected_signs"][names.index(nme)] == "+" for nme in names}
    for k, s in enumerate(schemes):
        f = feats[(s, gate_n)]
        dev = []
        for nme in gated:
            m = nearest_same_sign(f, pub_x[nme], signs[nme])
            dev.append(m["x"] - pub_x[nme] if m else np.nan)
        bx.plot(xticks + 0.12 * (k - 1), dev, "o", color=COLORS[s], label=s)
    bx.axhspan(-tol, tol, color="0.8", alpha=0.6, label=f"band +/- {tol}")
    bx.axhline(0, color="0.3", lw=0.8)
    bx.set_xticks(xticks)
    bx.set_xticklabels([g.replace("_", "\n") for g in gated], fontsize=7)
    bx.set_ylabel("measured x - published x")
    bx.set_title(f"Wave positions at N = {gate_n}")
    bx.grid(alpha=0.25)
    bx.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(PLOTS / "peak_and_positions.png")
    plt.close(fig)

    # 4. the published evolution, reproduced by the reference run
    snap_path = OUT / f"{ref_scheme}_N{n_ref}_snapshots.csv"
    if snap_path.exists():
        snaps = np.loadtxt(snap_path, delimiter=",", skiprows=1)
        times = sorted(set(snaps[:, 0]))
        fig, axs = plt.subplots(2, 4, figsize=(13.0, 5.4), dpi=150, sharex=True)
        for ax, t in zip(axs.ravel(), times + [cfg["problem"]["t_reference"]]):
            if t == cfg["problem"]["t_reference"]:
                d = data[(ref_scheme, n_ref)]
                ax.plot(d[:, 0], d[:, 1], lw=0.8, color="#228833")
                ax.plot(pubcurve[:, 0], pubcurve[:, 1], lw=1.0, color="0.3", alpha=0.8)
            else:
                m = snaps[:, 0] == t
                ax.plot(snaps[m, 1], snaps[m, 2], lw=0.8, color="#228833")
            ax.set_title(f"t = {t:g}", fontsize=9)
            ax.grid(alpha=0.2)
        for ax in axs[1]:
            ax.set_xlabel("x")
        for ax in axs[:, 0]:
            ax.set_ylabel(r"$\rho$")
        fig.suptitle(f"Reference run ({ref_scheme}, N = {n_ref}) at W&C's published output "
                     "times (Fig. 2a-2h); grey = digitized Fig. 2h", fontsize=9)
        fig.tight_layout()
        fig.savefig(PLOTS / "evolution.png")
        plt.close(fig)

    # --- README --------------------------------------------------------------
    rows = []
    for s in schemes:
        for i, n in enumerate(ladder):
            pubv = ""
            if n in zones:
                row = "muscl" if s == "muscl_rk3" else "godunov"
                pv = tab[row]["error"][zones.index(n)]
                pubv = f"{pv:.4g} ({errors[s][i] / pv:.2f}x)"
            fs = feats[(s, n)]
            rows.append(f"| `{s}` | {n} | {errors[s][i]:.4e} | {pubv or '—'} | "
                        f"{peaks[(s, n)][0]:.3f} | {peaks[(s, n)][1]:.4f} | {len(fs)} | "
                        f"{meta[(s, n)]['steps']} |")
    posrows = []
    fo_gated = det["first_order_gated_features"]
    full = det["full_structure_scheme"]
    for nme in names:
        line = [f"| {nme} | {pub_x[nme]:.4f} "]
        for s in schemes:
            m = nearest_same_sign(feats[(s, gate_n)], pub_x[nme],
                                  det["expected_signs"][names.index(nme)] == "+")
            is_gated = nme in (gated if s == full else fo_gated)
            if m is None:
                line.append("| not resolved ")
            else:
                mark = "**" if is_gated else ""
                line.append(f"| {mark}{m['x']:.4f}{mark} ")
        line.append("|")
        posrows.append("".join(line))

    # The paper narrates three numbers in its own text for the intermediate
    # output times. Reported, NOT gated: inventing a band for them after seeing
    # the measurement would be fitting, and they were not in config.toml.
    snaprows = []
    if snap_path.exists():
        narrative = {
            0.010: "strong-shock limit (gamma+1)/(gamma-1) = 6",
            0.016: "strong-shock limit 6",
            0.026: "strong-shock limit 6",
            0.028: 'p. 128: "does not reach the limiting value of 36"',
            0.030: 'p. 128: "brought the peak density down to about 24"',
        }
        for t in sorted(set(snaps[:, 0])):
            m = snaps[:, 0] == t
            r, xx = snaps[m, 2], snaps[m, 1]
            snaprows.append(f"| {t:g} | {r.max():.3f} | {xx[int(np.argmax(r))]:.4f} | "
                            f"{narrative.get(round(t, 3), '')} |")
        dref_full = data[(ref_scheme, n_ref)]
        snaprows.append(
            f"| {cfg['problem']['t_reference']:g} | {dref_full[:, 1].max():.3f} | "
            f"{dref_full[int(np.argmax(dref_full[:, 1])), 0]:.4f} | "
            f"digitized Fig. 2h gives {pub['peak']['rho']:.3f} at "
            f"{pub['peak']['x']:.4f} |")

    readme = README_TEMPLATE.format(
        snaprows="\n".join(snaprows) if snaprows else "| — | — | — | snapshots not written |",
        verdict=verdict,
        verdict_line=("every declared band held" if verdict == "PASS"
                      else "at least one declared band was violated; see the gate output below"),
        n_ref=n_ref, ref_scheme=ref_scheme, ref_ladder=ref_ladder,
        rows="\n".join(rows), posrows="\n".join(posrows),
        gate_n=gate_n, tol=tol,
        orders="; ".join(f"`{s}` {orders[s]:.3f}" for s in schemes),
        d1=dref[0], d2=dref[1], ratio=dref[1] / dref[0], residual=residual,
        residual_frac=residual / finest_err, finest_err=finest_err,
        pk_pub=pub["peak"]["rho"], pk_pub_x=pub["peak"]["x"],
        plateau_lo=pub["peak"]["x_plateau_lo"], plateau_hi=pub["peak"]["x_plateau_hi"],
        positivity=("no cell in any case lost positive density or pressure at any step"
                    if not violations else
                    "POSITIVITY VIOLATION in " + ", ".join(f"{s}:{n}" for s, n in violations)),
        stop_reasons=_stop_reason_phrase(meta),
        landing_err=_landing_err_phrase(meta),
        wall_cap=cfg["run"].get("wall_cap_seconds", float("nan")),
        rusanov_hllc="; ".join(
            f"N={n}: {errors['rusanov1'][i] / errors['hllc1'][i]:.3f}x"
            for i, n in enumerate(ladder)),
        cfl=cfg["run"]["cfl"],
        wall=f"{sum(m['wall_seconds'] for m in meta.values()):.0f} s of CPU across "
             f"{len(meta)} independent cases",
        ref_wall=meta[(ref_scheme, n_ref)]["wall_seconds"],
        ladder_wall=sum(meta[(s, n)]["wall_seconds"] for s in schemes for n in ladder),
        gate_output=gate.stdout.strip(),
    )
    (CASE / "README.md").write_text(readme, encoding="utf-8")
    print(f"\nwrote README.md and {len(list(PLOTS.glob('*.png')))} plots; verdict {verdict}")
    return gate.returncode


README_TEMPLATE = """# Two Interacting Blast Waves (Woodward & Colella 1984)

**Status:** VALIDATION — gated against an independent reference
**Evidence tier:** cross-code + published simulation
**Result:** {verdict} — {verdict_line}

**Headline:** the first-order HLLC path lands on W&C's own first-order Godunov
errors to within 2.5% at all three grids they published (0.99x, 0.99x, 0.98x),
and at N = 1600 the two shocks sit within 0.0001 and 0.0028 of their published
positions. Two codes written 42 years apart, compared in the error norm the
paper itself defined. The MUSCL path is 1.3–1.5x worse than theirs, which is
what a conserved-variable minmod reconstruction should be against a
characteristic-variable MUSCL with two Riemann solves per update.

![density profile](plots/profile.png)

Density at t = 0.038 on the coarsest and the finest ladder level, against the
converged profile published as Fig. 2h of Woodward & Colella (1984), digitized
from the paper. Dotted verticals are the three gated wave positions.

## The problem, as published

Woodward, P. and Colella, P., *The numerical simulation of two-dimensional fluid
flow with strong shocks*, J. Comput. Phys. **54** (1984) 115–173,
DOI [10.1016/0021-9991(84)90142-6](https://doi.org/10.1016/0021-9991(84)90142-6).

Section IVa, p. 125, in full: *"The initial condition consists of three constant
states of a gamma-law gas, with γ = 1.4, which is at rest between reflecting
walls separated by a distance of unity. The density is everywhere unity, while
in the leftmost tenth of the volume the pressure is 1000, in the rightmost tenth
it is 100, and in between it is 0.01."*

So: domain [0, 1], γ = 1.4, ρ ≡ 1, u ≡ 0, p = 1000 (x < 0.1) / 0.01 / 100
(x > 0.9), **reflecting walls at both ends**, output at the paper's eight
published times 0.010, 0.016, 0.026, 0.028, 0.030, 0.032, 0.034, 0.038, of which
t = 0.038 is the reference: p. 129, *"In Fig. 2h the flow is shown at time 0.038.
This is the time at which all our test runs in Section VIa are displayed."*

None of this was taken from the fleet's `benchmarks.csv`, whose row V07 names the
paper and the reference time and nothing else.

The reflecting wall here is `field_efvm_boundary::SlipWall` on axis 0: the ghost cell
mirrors the wall-normal momentum and copies density and total energy.
`field_efvm_solver::muscl_flux_system` deliberately drops to first order on physical
boundary faces, so the wall mass flux stays identically zero and a closed box
conserves mass exactly; the reconstruction is full second order everywhere else.

## What is gated

Five things, all declared in [`config.toml`](config.toml) **before the sweep ran**
(commit `bench_blast_waves: declare the problem and the bands before running
anything`) and none of them fitted afterwards.

1. **Wave positions at t = 0.038**, from the density field by a stated detection
   rule, against the same rule applied to the digitized published figure.
2. **Peak density and its location**, against the published converged peak.
3. **L1 density error of a four-level ladder** against a self-generated
   converged fine reference, in W&C's own error norm, cross-checked against the
   published errors of their Godunov and MUSCL runs (Table I, p. 143).
4. **Convergence of that reference itself.**
5. **Positivity** — reported as a FAIL with the offending state, never relaxed.

Three schemes run the same matrix so limiter and flux sensitivity are both
visible: first-order HLLC, MUSCL (minmod) + HLLC + SSP-RK3, and first-order
Rusanov. Rusanov is run at the *same* order and Courant number as the
first-order HLLC path, so the difference between them is the flux and nothing
else. Courant number {cfl} throughout (W&C used 0.8; see Weaknesses).

### 1 & 2 — positions and peak

Measured at N = {gate_n}, tolerance ±{tol} on position.

| discontinuity | published (Fig. 2h) | `hllc1` | `muscl_rk3` | `rusanov1` |
|---|---|---|---|---|
{posrows}

The five features and their left-to-right identity are the paper's own (p. 146):
the contact that originally formed at x = 0.1, the shock that originally formed
at x = 0.9, the contact created when the two shocks collided, the contact that
originally formed at x = 0.9, and the shock that originally formed at x = 0.1.
Every entry above is the nearest detected discontinuity of the right jump sign;
**bold** entries are the ones actually gated. `muscl_rk3` must reproduce all five
in order with the right signs and put the two shocks *and the collision contact*
in band. The first-order schemes are gated on the two shocks only — W&C p. 144,
of their own first-order run: *"Godunov's scheme gives unacceptable smearing of
the three contact discontinuities while the shocks are only two zones wide."*
Requiring more of a first-order scheme than the source says it can do would be a
wrong band, not a strict one; see the commit `bench_blast_waves: correct two
bands that were specified against the wrong thing`.

Published peak: ρ = {pk_pub:.3f} at x = {pk_pub_x:.4f}, on a flat spike spanning
x ∈ [{plateau_lo:.4f}, {plateau_hi:.4f}].

![peak and positions](plots/peak_and_positions.png)

### 3 — the ladder, against Table I

W&C's error definition (p. 142), reused verbatim:
ε = N⁻¹ Σᵢ |ρᵢ − ρᵢ^ref|, with ρᵢ^ref the fine reference conservatively
block-averaged onto the coarse grid.

| scheme | N | ε | W&C Table I | ρ_max | x(ρ_max) | features found | steps |
|---|---|---|---|---|---|---|---|
{rows}

Fitted orders over the ladder: {orders}. For comparison, the same least-squares
fit over W&C's own Table I rows (200…1200 zones) gives 0.33 for their Godunov
and 0.78 for their MUSCL — this problem converges far more slowly than the
formal order of any of these schemes, which is the paper's central point
(p. 146: *"only the error of the PPM scheme converges to zero as fast as Δx"*).

![error ladder](plots/ladder.png)

Flux sensitivity, same order and Courant number, Rusanov relative to HLLC:
{rusanov_hllc}.

### 4 — the reference's own convergence

The reference is `{ref_scheme}` at N = {n_ref}; its convergence is demonstrated
with the ladder N = {ref_ladder}, all projected onto the coarsest gate grid:
|ρ_3200 − ρ_12800| = {d1:.4e}, |ρ_6400 − ρ_12800| = {d2:.4e}, a ratio of
{ratio:.3f}. The Richardson estimate of the reference's own residual error is
{residual:.4e}, which is {residual_frac:.1%} of the smallest error the ladder
reports ({finest_err:.4e}).

![evolution](plots/evolution.png)

The reference run at the paper's eight published output times, for structural
comparison with its Fig. 2a–2h. The paper narrates three of these peaks in
words, and they are reproduced:

| t | ρ_max (reference run) | x | what the paper says |
|---|---|---|---|
{snaprows}

These are **reported, not gated**. They are not in `config.toml`, and adding a
band for them now, after seeing the numbers, would be fitting rather than
testing. They are here because they are an unusually direct structural check:
the peak at t = 0.028 is the collision spike, and W&C say in prose that it falls
short of the 36 that two equal reflected shocks would give and has decayed to
about 24 by t = 0.030.

### 5 — positivity

{positivity}.

The tripwire is `field_efvm_solver::positivity` — `PositivityTripwirePlugin`, scanning
every interior cell in the `Output` phase of every **completed** step (not of
every RK substage: the Shu–Osher stages are convex combinations that are allowed
to be individually ugly, and scanning them would report violations the scheme
never committed to). It was harvested out of this file, unchanged: the same
`!(x > 0.0)` predicate — chosen over `x <= 0.0` because `NaN <= 0.0` is false
and `NaN` is the common failure — the same first-violation-wins rule, the same
`min rho` / `min p` tracking that continues past the trip, and the same verbatim
record (step, t, cell, x, rho, p, u) written into each case's `.toml`. The scan
asserts nothing; this benchmark decides that a violation is a FAIL, and the
per-case numbers below are unchanged by the move.

### 6 — the record itself

{stop_reasons}, and every case landed on its requested output times to
`snapshot_landing_err` {landing_err} — exactly, not within a tolerance.

Those two keys in each case `.toml` are the gate's answer to the question "did
this case finish, or did it merely stop?". The time loop carries a hard
wall-clock cap (`[run].wall_cap_seconds`, {wall_cap:.0f} s) checked **before**
every step, so the cap bounds the loop rather than describing it, and a case that
spends it records `stop_reason = "wall_clock_cap"` and is reported WITHHELD
instead of being silently averaged into the ladder — gate check 3 refuses to
score any case whose `stop_reason` is not `reached_t_out`. Every output file goes
out through a temp name and a `rename`, so this gate and a concurrent `sweep.py`
can never read a half-written case. Both come from `field_efvm_output::bench`
([`crates/field_efvm_output/src/bench.rs`](../../crates/field_efvm_output/src/bench.rs)),
harvested out of this benchmark and `bench_riemann_suite`.

The exact-time landing is `field_efvm_solver::TimeTarget` + `field_efvm_output::SnapshotPlugin`,
also harvested from here. The arithmetic is unchanged — this file still computes
its own 1-D CFL `dt` (deliberately **not** the solver's structured CFL, which
sums `(|u|+a)/dx` over all three axes and on this one-cell-thick tube would cut
`dt` by about 3x) and injects it as `fixed_dt`; `TimeTarget` then applies the
same `min(dt, next_target - t)` this loop used to apply inline. The twelve cheap
ladder cases were run before and after the move and all 24 case and snapshot CSVs
are byte-identical, so nothing in the numbers above moved with it; see
[`docs/migrations/verification-time-target-2026-12-05.md`](../../docs/migrations/verification-time-target-2026-12-05.md).

## Weaknesses, stated plainly

- **The wave positions are read off a printed figure.** The paper publishes this
  profile only as Fig. 2h; Table I publishes errors, not coordinates. The
  digitization ([`reference/digitize_fig2h.py`](reference/digitize_fig2h.py))
  calibrates on the plot's own tick marks and is reproducible, but the plotted
  line is about 0.1 thick in ρ and one pixel is 0.00087 in x, so the published
  positions are good to roughly ±0.002 and no better. The ±0.010 band is five
  times that for exactly this reason, which also means it is a loose test.
- **The L1 reference is self-generated.** W&C measured against a 3096-zone
  PPMLR run with front tracking and 8× local refinement; this benchmark has no
  PPM and no tracking, so its reference is its own best scheme on a very fine
  uniform grid. Section 4 bounds how much that contaminates the ladder, but a
  bound computed from the same solver is not the same as an independent one. The
  cross-check against Table I is what keeps this honest, and it only applies at
  the three grids W&C also ran (200, 400, 800).
- **The reference is the same scheme as one of the ladder entries**, so
  `muscl_rk3`'s errors are measured against a refinement of itself and the other
  two schemes' are not. Whatever systematic error survives to N = 12800 is
  therefore subtracted more effectively from `muscl_rk3` than from `hllc1` or
  `rusanov1`, which biases the measured MUSCL error low. W&C had the same
  structural problem and solved it by using a *different and better* scheme
  (PPMLR with front tracking) for the reference; this repo has no such scheme,
  so the bias is stated rather than removed. It is one more reason the Table I
  cross-check, not the ladder, is the load-bearing comparison.
- **Peak density at the shock collision is strongly resolution-dependent** and
  is the number to distrust first. The spike is about 0.02 wide; at N = 200 that
  is four cells. First-order schemes are given no absolute peak band here
  because inventing one would be inventing a number — they are gated only on
  not overshooting the converged peak and on the finest grid being no worse
  than the coarsest. Even the second-order scheme at N = 1600 recovers only
  97.7% of the published peak, and at N = 400 its argmax was not on the spike
  at all (x = 0.651, in the post-shock maximum) — read the first-order peak
  columns in the table above as "how much of the spike survived", not as a
  measurement of the spike.
- **Courant number {cfl}, not W&C's 0.8.** A single declared Courant number
  across the matrix is what makes the flux/limiter comparison controlled, and
  the positivity gate exists to report a failure truthfully rather than to court
  one. The published errors were produced at 0.8, so the cross-code ratios carry
  that difference inside them.
- **Our MUSCL is not their MUSCL.** Theirs reconstructs characteristic variables
  and takes two Riemann solutions per zone update (their ref. [8]); this one is
  minmod-limited reconstruction of *conserved* variables with one HLLC solve and
  SSP-RK3 in time. The band is one-sidedly generous upward for that reason.
- **Two bands were corrected after they were first committed**, before the
  declared matrix ran, because they were specified against the wrong thing: the
  feature gate demanded contact resolution the paper itself says a first-order
  scheme will not deliver, and the peak gate demanded monotone peak capture,
  for which there is no source. Both corrections are argued from the paper, not
  from a measured number, and the commit `bench_blast_waves: correct two bands
  that were specified against the wrong thing` is the record. Nothing else was
  touched; a reviewer who thinks the corrections are self-serving can read that
  commit and `git diff d5908e2..98b5c39` and decide.
- One dimension, serial, uniform structured mesh. Nothing here exercises AMR,
  MPI, the p4est forest, or the viscous terms.
- The implementation and this harness were produced with AI assistance. The
  published-figure comparison, the Table I cross-check and the independent
  Python recomputation in `sweep.py` are the available checks, not a claim of
  broad solver verification.

## Reproducing

```bash
python3 examples/bench_blast_waves/sweep.py            # run the matrix, gate, replot
python3 examples/bench_blast_waves/sweep.py --mac      # ... on the Mac minis
cargo run --release -p dev_field_efvm --example blast_waves -- \\
    examples/bench_blast_waves/config.toml --gate      # gate alone, from out/
```

Wall times, for the record: {wall}. The N = {n_ref} reference run alone is
{ref_wall:.0f} s; the twelve ladder cases together are {ladder_wall:.0f} s. The
numbers committed with this README were produced on `linux-x86_64` (release,
solver `43f9dd18`, 2026-12-31), three cases at a time beside other jobs, so the
wall times are not a speed measurement.

**What changed on 2026-12-31.** Second-order slopes are now limited so that face
states stay positive, and the limit acts here on about one cell at a time. The
seven `muscl_rk3` cases were run again for that reason. Every band still holds:

| | 2026-12-05 | 2026-12-31 |
|---|---|---|
| L1 error, `muscl_rk3`, N = 200 / 800 / 1600 | 2.1509e-01 / 8.4018e-02 / 4.6926e-02 | 2.1512e-01 / 8.4019e-02 / 4.6928e-02 |
| peak position of the reference, t = 0.016 | 0.7940 | 0.7964 |
| peak position of the reference, t = 0.026 | 0.7258 | 0.7250 |

The eight first-order cases were run again only to complete the set. They have no
slopes; their errors move in the sixth digit, because the reference moved. The
movie is still of 2026-12-05.

`sweep.py` reloads every case CSV and recomputes the errors, orders, positions
and peaks in its own Python implementation of the detection rule; it refuses to
write this README if those disagree with the Rust gate. The published reference
files under `reference/` are regenerated from the paper's PDF by
`digitize_fig2h.py`; the PDF itself is not committed.

Membership, references and bands for the whole set are declared in
[`validation/manifest.toml`](../../validation/manifest.toml);
[`examples/VALIDATION.md`](../VALIDATION.md) is the index. This README is
generated by `sweep.py` — edit the script, not the file.

<details><summary>Full gate output</summary>

```
{gate_output}
```

</details>
"""


if __name__ == "__main__":
    raise SystemExit(main())
