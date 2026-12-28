#!/usr/bin/env python3
"""Regenerate the committed plots for bench_mms_viscous_operator, and recompute
the whole measurement a SECOND time in independent NumPy.

Two jobs, and the second one is the point:

1. Plot `results/ladder.<tag>.csv` — error vs h on log-log with an h^2 guide,
   and the observed orders against the declared band.

2. **Independently re-implement both sides of the comparison**, here, in NumPy,
   from the operator's documented definition and from the stress tensor — not by
   calling the Rust. Then check that the independent L2 errors agree with the
   ones the Rust binary wrote. A disagreement means one of the two
   implementations is wrong and the gate is void; the script exits non-zero and
   says which quantity disagreed.

   This is deliberately a different kind of check from the Rust binary's own
   `--self-check`: that one verifies the *analytic reference* against finite
   differences of itself, this one verifies the *whole pipeline* (mesh geometry,
   cell gradients, face flux, conservative divergence, volume-weighted norm)
   against a second author's transcription of the same definitions.

Usage:
    $BENCH_PYTHON examples/bench_mms_viscous_operator/sweep.py            # plots + cross-check
    $BENCH_PYTHON examples/bench_mms_viscous_operator/sweep.py --run      # run the binary first
    $BENCH_PYTHON examples/bench_mms_viscous_operator/sweep.py --tag mac  # a different results tag

    $BENCH_PYTHON is ~/.venvs/bench/bin/python on elizabeth-hpc.
"""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CASE = Path(__file__).resolve().parent
ROOT = CASE.parent.parent
RESULTS = CASE / "results"
PLOTS = CASE / "plots"

# ── The declaration, repeated here so the plot cannot show a different band ───
FITTED_MIN, FITTED_MAX = 1.70, 2.30
PAIR_MIN, PAIR_MAX = 1.75, 2.25
QUANTITIES = ["mom", "work", "cond", "energy"]

GAMMA, R_GAS, PR = 1.4, 287.058, 0.72
MU_PINNED = 0.25
L = 1.0

# ── The manufactured fields, transcribed from bands.toml's description ────────
# (amp, (nx, ny, nz), is_sin)
TRIG3D = {
    "u": (0.30, [(0.70, (1, 0, 0), 1), (0.25, (0, 1, 0), 0), (0.15, (1, 1, 0), 1)]),
    "v": (-0.20, [(0.50, (0, 1, 0), 0), (0.30, (1, 0, 1), 1), (0.10, (1, -1, 0), 0)]),
    "w": (0.10, [(0.40, (0, 0, 1), 1), (0.20, (1, 0, 1), 0), (0.12, (0, 1, 1), 1)]),
    "T": (300.0, [(20.0, (1, 0, 0), 1), (12.0, (0, 1, 1), 0), (8.0, (1, 1, 1), 1)]),
    "rho": (1.20, [(0.10, (1, 0, 0), 0), (0.05, (0, 1, 0), 1)]),
}
_P, _M = (1, 1, 0), (1, -1, 0)
TAYLOR_GREEN = {
    "u": (0.0, [(0.5, _P, 1), (0.5, _M, 1)]),
    "v": (0.0, [(-0.5, _P, 1), (0.5, _M, 1)]),
    "w": (0.0, []),
    "T": (300.0, [(12.5, _P, 0), (12.5, _M, 0)]),
    "rho": (1.20, [(0.10, _P, 0)]),
}
FIELDS = {"trig3d": TRIG3D, "taylor_green": TAYLOR_GREEN}

CASES = {
    "trig3d-uniform": ("trig3d", "uniform", "constant"),
    "taylor-green-uniform": ("taylor_green", "uniform", "constant"),
    "trig3d-stretched": ("trig3d", "tanhexp", "constant"),
    "trig3d-stretched-sutherland": ("trig3d", "tanhexp", "sutherland"),
}

TAU = 2.0 * math.pi


def series(spec, X, Y, Z, d=None, dd=None):
    """Value, first or second derivative of one plane-wave series.

    `d=j` gives d/dx_j, `dd=(j, m)` gives d2/dx_j dx_m (mixed included).
    """
    mean, terms = spec
    out = np.zeros_like(X) + (mean if (d is None and dd is None) else 0.0)
    for amp, n, is_sin in terms:
        k = [TAU * ni / L for ni in n]
        th = k[0] * X + k[1] * Y + k[2] * Z
        f = np.sin(th) if is_sin else np.cos(th)
        df = np.cos(th) if is_sin else -np.sin(th)
        if dd is not None:
            out += -amp * k[dd[0]] * k[dd[1]] * f
        elif d is not None:
            out += amp * k[d] * df
        else:
            out += amp * f
    return out


def mu_of(t, model):
    if model == "constant":
        return np.full_like(t, MU_PINNED), np.zeros_like(t)
    mu_ref, t_ref, s = 1.827e-5, 291.15, 120.0
    mu = mu_ref * (t / t_ref) ** 1.5 * (t_ref + s) / (t + s)
    return mu, mu * (1.5 / t - 1.0 / (t + s))


def kappa_of(t, model):
    mu, dmu = mu_of(t, model)
    cp = GAMMA * R_GAS / (GAMMA - 1.0)
    return mu * cp / PR, dmu * cp / PR


def edges(kind, n, axis):
    """Interior cell edges, matching the maps declared in bands.toml."""
    xi = np.arange(n + 1) / n
    if kind == "uniform" or axis == 0:
        return xi * L
    if axis == 1:
        a = 1.5
        return 0.5 * (1.0 + np.tanh(a * (2 * xi - 1)) / np.tanh(a)) * L
    b = 1.6
    return ((np.exp(b * xi) - 1.0) / (math.exp(b) - 1.0)) * L


def raw_axis(kind, n, ng, axis):
    """Ghost-inclusive cell centres and thicknesses, replicating
    `UniformMesh::from_config`: ghost edges extrapolate the end cell's own
    thickness (which is why a stretched mesh has a kink at the boundary)."""
    e = edges(kind, n, axis)
    dl, dr = e[1] - e[0], e[-1] - e[-2]
    full = np.concatenate(
        [e[0] - dl * np.arange(ng, 0, -1), e, e[-1] + dr * np.arange(1, ng + 1)]
    )
    return 0.5 * (full[1:] + full[:-1]), np.diff(full)


def analytic(field, model, X, Y, Z):
    """The continuum terms: div(tau), div(tau.u), div(kappa grad T)."""
    f = FIELDS[field]
    comp = ["u", "v", "w"]
    vel = [series(f[c], X, Y, Z) for c in comp]
    dv = [[series(f[c], X, Y, Z, d=j) for j in range(3)] for c in comp]
    ddv = [[[series(f[c], X, Y, Z, dd=(j, m)) for m in range(3)] for j in range(3)] for c in comp]
    t = series(f["T"], X, Y, Z)
    dt = [series(f["T"], X, Y, Z, d=j) for j in range(3)]
    ddt = [[series(f["T"], X, Y, Z, dd=(j, m)) for m in range(3)] for j in range(3)]

    mu, dmu_dt = mu_of(t, model)
    kap, dkap_dt = kappa_of(t, model)
    dmu = [dmu_dt * dt[j] for j in range(3)]
    dkap = [dkap_dt * dt[j] for j in range(3)]

    div_u = dv[0][0] + dv[1][1] + dv[2][2]
    ddiv = [ddv[0][0][j] + ddv[1][1][j] + ddv[2][2][j] for j in range(3)]

    tau = [[None] * 3 for _ in range(3)]
    dtau = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            sym = dv[i][j] + dv[j][i]
            dsym = ddv[i][j][j] + ddv[j][i][j]
            tau[i][j] = mu * sym
            dtau[i][j] = dmu[j] * sym + mu * dsym
            if i == j:
                tau[i][j] = tau[i][j] - (2.0 / 3.0) * mu * div_u
                dtau[i][j] = dtau[i][j] - (2.0 / 3.0) * (dmu[j] * div_u + mu * ddiv[j])
    div_tau = [sum(dtau[i][j] for j in range(3)) for i in range(3)]
    work = sum(vel[i] * dtau[i][j] + tau[i][j] * dv[i][j] for i in range(3) for j in range(3))
    cond = sum(dkap[j] * dt[j] + kap * ddt[j][j] for j in range(3))
    return div_tau, work, cond


def discrete(field, model, kind, n, ng=2):
    """Re-implementation of `field_efvm_solver`'s viscous operator, from its documented
    definition: centred cell gradients on owned cells, face normal column from
    the two-point difference, face tangential columns from the mean of the two
    cells' gradients, face mu/kappa averaged, divided by the CELL THICKNESS."""
    cx, wx = raw_axis(kind, n, ng, 0)
    cy, wy = raw_axis(kind, n, ng, 1)
    cz, wz = raw_axis(kind, n, ng, 2)
    X, Y, Z = np.meshgrid(cx, cy, cz, indexing="ij")
    f = FIELDS[field]
    vel = [series(f[c], X, Y, Z) for c in ("u", "v", "w")]
    t = series(f["T"], X, Y, Z)
    mu, _ = mu_of(t, model)
    kap, _ = kappa_of(t, model)
    coord = [cx, cy, cz]

    sl = slice(ng, ng + n)
    owned = (sl, sl, sl)
    # Centred cell gradients, owned cells only. grad[i][j] on the owned block.
    grad = np.zeros((3, 3, n, n, n))
    for i in range(3):
        for j in range(3):
            lo = [sl, sl, sl]
            hi = [sl, sl, sl]
            lo[j] = slice(ng - 1, ng + n - 1)
            hi[j] = slice(ng + 1, ng + n + 1)
            span = coord[j][ng + 1 : ng + n + 1] - coord[j][ng - 1 : ng + n - 1]
            shape = [1, 1, 1]
            shape[j] = n
            grad[i][j] = (vel[i][tuple(hi)] - vel[i][tuple(lo)]) / span.reshape(shape)

    # Faces between owned cells: index r = ng-1+q .. for q in 0..n, i.e. the n+1
    # faces of the owned block along each axis. Only the n-1 interior ones have
    # a gradient on both sides, and the inner region never uses the others.
    def face_flux(axis):
        """stress[3], heat and energy on the faces between consecutive owned
        cells along `axis`: shape n-1 along that axis, n along the others."""
        a = [sl, sl, sl]
        b = [sl, sl, sl]
        a[axis] = slice(ng, ng + n - 1)
        b[axis] = slice(ng + 1, ng + n)
        a, b = tuple(a), tuple(b)
        ga = [slice(None)] * 3
        gb = [slice(None)] * 3
        ga[axis] = slice(0, n - 1)
        gb[axis] = slice(1, n)
        ga, gb = tuple(ga), tuple(gb)
        h = (coord[axis][ng + 1 : ng + n] - coord[axis][ng : ng + n - 1])
        shape = [1, 1, 1]
        shape[axis] = n - 1
        h = h.reshape(shape)
        g = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                if j == axis:
                    g[i][j] = (vel[i][b] - vel[i][a]) / h
                else:
                    g[i][j] = 0.5 * (grad[i][j][ga] + grad[i][j][gb])
        mu_f = 0.5 * (mu[a] + mu[b])
        kap_f = 0.5 * (kap[a] + kap[b])
        div_g = g[0][0] + g[1][1] + g[2][2]
        stress = [mu_f * (g[i][axis] + g[axis][i]) for i in range(3)]
        stress[axis] = stress[axis] - (2.0 / 3.0) * mu_f * div_g
        heat = -kap_f * (t[b] - t[a]) / h
        vbar = [0.5 * (vel[i][a] + vel[i][b]) for i in range(3)]
        work = sum(stress[i] * vbar[i] for i in range(3))
        return stress, heat, work

    thick = [wx[sl], wy[sl], wz[sl]]
    inner = (slice(1, n - 1), slice(1, n - 1), slice(1, n - 1))
    d_mom = [np.zeros((n - 2, n - 2, n - 2)) for _ in range(3)]
    d_work = np.zeros((n - 2, n - 2, n - 2))
    d_cond = np.zeros((n - 2, n - 2, n - 2))
    for axis in range(3):
        stress, heat, work = face_flux(axis)
        # For an inner cell at owned index q (1..n-2) the low face is index q-1
        # and the high face index q of the n-1 faces along `axis`.
        lo = [slice(1, n - 1)] * 3
        hi = [slice(1, n - 1)] * 3
        lo[axis] = slice(0, n - 2)
        hi[axis] = slice(1, n - 1)
        lo, hi = tuple(lo), tuple(hi)
        shape = [1, 1, 1]
        shape[axis] = n - 2
        inv_w = (1.0 / thick[axis][1 : n - 1]).reshape(shape)
        for i in range(3):
            d_mom[i] += (stress[i][hi] - stress[i][lo]) * inv_w
        d_work += (work[hi] - work[lo]) * inv_w
        d_cond += (-heat[hi] + heat[lo]) * inv_w

    vol = (
        wx[sl][inner[0], None, None] * wy[sl][None, inner[1], None] * wz[sl][None, None, inner[2]]
    )
    Xi, Yi, Zi = np.meshgrid(cx[sl][1 : n - 1], cy[sl][1 : n - 1], cz[sl][1 : n - 1], indexing="ij")
    div_tau, work_a, cond_a = analytic(field, model, Xi, Yi, Zi)

    def l2(err):
        return math.sqrt(float(np.sum(vol * err**2) / np.sum(vol)))

    e_mom = sum((d_mom[i] - div_tau[i]) ** 2 for i in range(3))
    return {
        "mom": math.sqrt(float(np.sum(vol * e_mom) / np.sum(vol))),
        "work": l2(d_work - work_a),
        "cond": l2(d_cond - cond_a),
        "energy": l2((d_work + d_cond) - (work_a + cond_a)),
    }


# ── Reading the Rust output ──────────────────────────────────────────────────


def load(tag):
    rows = []
    path = RESULTS / f"ladder.{tag}.csv"
    with open(path) as fh:
        for r in csv.DictReader(fh):
            r["n"] = int(r["n"])
            for k in ("h", "h_min", "l2", "linf", "ref_l2", "rel_l2", "floor", "pair_order"):
                r[k] = float(r[k])
            rows.append(r)
    return rows


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import log_log_slope as fitted_order
from sweeplib import not_rewritten, record_stamps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main")
    ap.add_argument("--run", action="store_true", help="run the Rust binary first")
    ap.add_argument("--max-n", type=int, default=32, help="finest level for the NumPy cross-check")
    ap.add_argument("--no-crosscheck", action="store_true")
    args = ap.parse_args()

    if args.run:
        before = record_stamps([RESULTS / f"ladder.{args.tag}.csv"])
        subprocess.run(
            ["cargo", "run", "--release", "--example", "bench_mms_viscous_operator", "--",
             "--tag", args.tag],
            cwd=ROOT, check=False,
        )
        if not_rewritten(before):
            sys.exit(1)

    rows = load(args.tag)
    PLOTS.mkdir(exist_ok=True)
    bad = []

    # ── 1. independent recomputation ─────────────────────────────────────────
    if not args.no_crosscheck:
        lines = [
            "Independent NumPy recomputation of the inner-region L2 errors.",
            "Both sides (the discrete operator and the analytic reference) are",
            "re-implemented in sweep.py from the documented definitions; the Rust",
            "numbers are read from results/ladder.%s.csv. Tolerance 1e-9 relative." % args.tag,
            "",
            f"{'case':<30} {'n':>4} {'quantity':<8} {'numpy':>14} {'rust':>14} {'rel diff':>11}",
        ]
        worst = 0.0
        for case, (field, kind, model) in CASES.items():
            ns = sorted({r["n"] for r in rows if r["case"] == case and r["n"] <= args.max_n})
            for n in ns:
                mine = discrete(field, model, kind, n)
                for q in QUANTITIES:
                    ref = [
                        r for r in rows
                        if r["case"] == case and r["variant"] == "stencil"
                        and r["region"] == "inner" and r["quantity"] == q and r["n"] == n
                    ]
                    if not ref:
                        continue
                    rust = ref[0]["l2"]
                    rel = abs(mine[q] - rust) / max(abs(rust), 1e-300)
                    worst = max(worst, rel)
                    lines.append(
                        f"{case:<30} {n:>4} {q:<8} {mine[q]:>14.6e} {rust:>14.6e} {rel:>11.3e}"
                    )
                    if rel > 1e-9:
                        bad.append(f"NumPy/Rust disagree: {case} n={n} {q} rel {rel:.3e}")
        lines += ["", f"worst relative disagreement: {worst:.3e}"]
        (RESULTS / f"independent_check.{args.tag}.txt").write_text("\n".join(lines) + "\n")
        print("\n".join(lines[-4:]))
        print(f"wrote results/independent_check.{args.tag}.txt")

    # ── 2. plots ─────────────────────────────────────────────────────────────
    cases = [c for c in CASES if any(r["case"] == c for r in rows)]
    fig, axes = plt.subplots(len(cases), 4, figsize=(17, 3.6 * len(cases)), squeeze=False)
    for ri, case in enumerate(cases):
        for ci, q in enumerate(QUANTITIES):
            ax = axes[ri][ci]
            for variant, style in (("stencil", "o-"), ("analytic-grad", "s--")):
                for region, alpha in (("inner", 1.0), ("full-interior", 0.35)):
                    sel = sorted(
                        [r for r in rows if r["case"] == case and r["variant"] == variant
                         and r["region"] == region and r["quantity"] == q],
                        key=lambda r: r["n"],
                    )
                    if not sel:
                        continue
                    h = [r["h"] for r in sel]
                    e = [r["l2"] for r in sel]
                    p = fitted_order(h, e)
                    ax.loglog(h, e, style, alpha=alpha,
                              label=f"{variant}/{region[:5]} p={p:.2f}")
            sel = sorted([r for r in rows if r["case"] == case and r["variant"] == "stencil"
                          and r["region"] == "inner" and r["quantity"] == q],
                         key=lambda r: r["n"])
            if sel:
                h0, e0 = sel[0]["h"], sel[0]["l2"]
                hh = np.array([r["h"] for r in sel])
                ax.loglog(hh, e0 * (hh / h0) ** 2, "k:", lw=1, label="$h^2$")
                ax.loglog(hh, [r["floor"] for r in sel], "r-.", lw=0.8, label="round-off floor")
            ax.set_title(f"{case}\n{q}", fontsize=8)
            ax.set_xlabel("h = L/N")
            ax.set_ylabel("volume-weighted $L_2$ error")
            ax.grid(True, which="both", alpha=0.25)
            ax.legend(fontsize=5.5, loc="lower right")
    fig.suptitle(
        "bench_mms_viscous_operator: discrete viscous flux divergence vs the continuum terms",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(PLOTS / "convergence.png", dpi=110)
    print("wrote plots/convergence.png")

    # order summary
    fig, ax = plt.subplots(figsize=(13, 5))
    labels, vals, cols = [], [], []
    for case in cases:
        for variant in ("stencil", "analytic-grad"):
            for q in QUANTITIES:
                sel = sorted([r for r in rows if r["case"] == case and r["variant"] == variant
                              and r["region"] == "inner" and r["quantity"] == q],
                             key=lambda r: r["n"])
                if len(sel) < 2:
                    continue
                p = fitted_order([r["h"] for r in sel], [r["l2"] for r in sel])
                labels.append(f"{case[:16]}/{variant[:4]}/{q}")
                vals.append(p)
                cols.append("tab:green" if FITTED_MIN <= p <= FITTED_MAX else "tab:red")
    ax.bar(range(len(vals)), vals, color=cols)
    ax.axhspan(FITTED_MIN, FITTED_MAX, color="tab:blue", alpha=0.15,
               label=f"declared band [{FITTED_MIN}, {FITTED_MAX}]")
    ax.axhline(2.0, color="k", ls=":", lw=1, label="formal order 2")
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels(labels, rotation=90, fontsize=5.5)
    ax.set_ylabel("fitted order of accuracy")
    ax.set_title("Observed order against the band declared before the first run")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOTS / "order_by_check.png", dpi=110)
    print("wrote plots/order_by_check.png")

    if bad:
        print("\nCROSS-CHECK FAILED:")
        for b in bad:
            print("  " + b)
        sys.exit(1)
    print("\ncross-check OK")


if __name__ == "__main__":
    main()
