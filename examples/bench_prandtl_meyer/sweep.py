#!/usr/bin/env python3
"""bench_prandtl_meyer — judge every committed case against the pre-stated bands
and regenerate every committed plot.

    $BENCH_PYTHON examples/bench_prandtl_meyer/sweep.py            # judge + plots
    python3       examples/bench_prandtl_meyer/sweep.py --judge-only  # judge only

`--judge-only` needs nothing but the standard library, so it can run as a CI
gate; the plots need matplotlib. Exits non-zero if any gated point leaves its
band or any expected case is missing, which is what makes this a gate and not a
report. It writes RESULTS.md next to itself.

THE BANDS BELOW WERE FIXED BEFORE THE PRODUCTION SWEEP RAN. Their derivation is
in README.md ("Pass bands"); nothing here was moved to accommodate a measured
value. If a number leaves its band the honest outcome is a recorded FAIL.
"""

import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")
PLOTS = os.path.join(HERE, "plots")

# ── the case set ─────────────────────────────────────────────────────────────
# label -> kind. Must match run_cases.sh.
EXPECTED = {
    "m2_t10": "matrix",
    "m2_t20": "matrix",
    "m3_t10": "matrix",
    "m3_t20": "matrix",
    "m5_t10": "matrix",
    "m5_t20": "strong",
    "grid_n48": "ladder",
    "grid_n96": "ladder",
    "grid_n384": "ladder",
    "shakedown_n64": "shakedown",
}
# The grid ladder, coarse -> fine. Its nx = 192 rung IS the gated matrix point
# m3_t20, so the ladder is literally "a four-level ladder at one gated point".
LADDER = ["grid_n48", "grid_n96", "m3_t20", "grid_n384"]
# Gated edge threshold (the other two values of eps are the sensitivity sweep).
EPS_GATED = 0.02

# ── pass bands, fixed before the sweep ───────────────────────────────────────
MATRIX = dict(
    m2_rel=0.010,          # downstream M2, relative
    p2_rel=0.025,          # downstream p2/p1, relative
    rho2_rel=0.020,        # downstream rho2/rho1, relative
    dn_angle_deg=0.5,      # downstream flow angle off the wall
    dn_spread=0.020,       # relative p spread in the downstream window
    up_p_rel=0.003,        # upstream freestream preservation, p
    up_m_rel=0.003,        # upstream freestream preservation, M
    up_angle_deg=0.2,      # upstream flow angle vs the imposed theta
    ray_m_rel=0.015,       # per-ray M, relative
    ray_sens_mult=0.015,   # per-ray p and rho: band = sensitivity x this
    char_deg=1.5,          # leading and trailing characteristic angle
    ent_fan_rms=5.0e-3,    # |ds/cv| rms inside the fan
    ent_fan_max=3.0e-2,    # |ds/cv| max inside the fan
    ent_dn_rms=2.0e-2,     # |ds/cv| rms in the downstream uniform window
    ent_dn_max=8.0e-2,     # |ds/cv| max in the downstream uniform window
    resid=1.0e-3,          # resid_core must have fallen by at least 1000x
)
# M1 = 5, theta = 20 deg is reported as its own entry with its own, wider band.
# Stated in advance, with the reason: the static pressure falls by a factor 24
# across the fan, M2 = 8.33 so |d ln p / d ln M| = 6.5 (a 1 % Mach error is a
# 6.5 % pressure error), and the downstream uniform wedge subtends only 6.90 deg,
# which at nx = 192 is ~12 cells thick -- far fewer, and far more
# wall-influenced, cells than any other case averages over.
STRONG = dict(MATRIX)
STRONG.update(
    m2_rel=0.020, p2_rel=0.050, rho2_rel=0.040, dn_spread=0.040,
    ray_m_rel=0.030, ray_sens_mult=0.030, char_deg=2.5,
    ent_fan_rms=1.0e-2, ent_fan_max=6.0e-2,
    ent_dn_rms=4.0e-2, ent_dn_max=1.5e-1,
)
# Coarse ladder rungs carry no accuracy band at all -- their job is to show the
# trend, and holding a 48-cell mesh to a 192-cell band would be theatre. They are
# still gated on physicality and on reaching a steady state.
COARSE = dict(resid=MATRIX["resid"])
# The grid ladder's own gates.
LADDER_MONOTONE_TOL = 1.10   # each finer rung's error <= 1.10 x the coarser one
LADDER_TOTAL_REDUCTION = 3.0  # coarsest/finest error ratio over an 8x refinement
LADDER_MIN_ORDER = 0.8        # observed order on the two finest rungs

BANDS = {"matrix": MATRIX, "strong": STRONG, "ladder": None, "shakedown": None}


class Verdict:
    def __init__(self):
        self.rows = []      # (case, check, measured, band, ok)
        self.missing = []

    def check(self, case, name, value, band, fmt="{:+.4g}", absolute=True):
        v = abs(value) if absolute else value
        ok = (v is not None) and math.isfinite(v) and v <= band
        self.rows.append((case, name, value, band, ok, fmt))
        return ok

    def note(self, case, name, value, fmt="{:+.4g}"):
        self.rows.append((case, name, value, None, None, fmt))

    @property
    def failures(self):
        return [r for r in self.rows if r[4] is False]


def load():
    cases = {}
    for label in EXPECTED:
        p = os.path.join(RESULTS, label + ".json")
        if os.path.exists(p):
            with open(p) as fh:
                cases[label] = json.load(fh)
    return cases


def edge(d, side, eps=EPS_GATED):
    for e in d["chars"][side]:
        if abs(e["eps"] - eps) < 1e-12:
            return e
    raise KeyError(f"no eps = {eps} record for {side}")


def judge_case(v, label, d, band):
    dn, up, ent = d["downstream"], d["upstream"], d["entropy"]
    # Always gated, on every case including the coarse rungs.
    v.check(label, "resid_core/r0", d["run"]["resid_core_over_r0"], band["resid"], "{:.3e}")
    v.note(label, "stop_reason", d["run"]["stop_reason"], "{}")
    v.note(label, "flow_throughs", d["run"]["flow_throughs"], "{:.2f}")
    if len(band) == 1:
        return
    # Downstream uniform state: no angular-position sensitivity at all (the total
    # turn is set exactly by the wall), so this band is the tight one.
    v.check(label, "M2 rel", dn["m2_rel"], band["m2_rel"])
    v.check(label, "p2/p1 rel", dn["p2_rel"], band["p2_rel"])
    v.check(label, "rho2/rho1 rel", dn["rho2_rel"], band["rho2_rel"])
    v.check(label, "dn flow angle deg", dn["flow_angle_deg"], band["dn_angle_deg"])
    v.check(label, "dn p spread", dn["p_rel_spread"], band["dn_spread"])
    # Freestream preservation upstream of the leading characteristic.
    v.check(label, "up p rel", up["p_rel"], band["up_p_rel"])
    v.check(label, "up M rel", up["m1_rel"], band["up_m_rel"])
    v.check(label, "up angle err deg", up["angle_err_deg"], band["up_angle_deg"])
    # Characteristic angles, bias-corrected (see README).
    for side in ("lead", "trail"):
        e = edge(d, side)
        v.check(label, f"phi_{side} err deg", e["err_deg"], band["char_deg"], "{:+.3f}")
        v.note(label, f"phi_{side} estimator bias deg", e["bias_deg"], "{:+.3f}")
    # Rays through the fan.
    for r in d["rays"]:
        xi = r["xi"]
        v.check(label, f"ray xi={xi:.2f} M rel", r["m_rel"], band["ray_m_rel"])
        v.check(label, f"ray xi={xi:.2f} p rel", r["p_rel"], r["sens_p"] * band["ray_sens_mult"])
        v.check(label, f"ray xi={xi:.2f} rho rel", r["rho_rel"],
                r["sens_rho"] * band["ray_sens_mult"])
    # Entropy: the defect this case exists to find.
    v.check(label, "entropy fan rms", ent["fan_rms"], band["ent_fan_rms"], "{:.3e}")
    v.check(label, "entropy fan max", ent["fan_max"], band["ent_fan_max"], "{:.3e}")
    v.check(label, "entropy dn rms", dn["ds_over_cv_rms"], band["ent_dn_rms"], "{:.3e}")
    v.check(label, "entropy dn max", dn["ds_over_cv_max"], band["ent_dn_max"], "{:.3e}")


def ladder_metrics(cases):
    """(nx, dx, |lead err|, |trail err|, max ray-M rms, entropy fan rms) per rung."""
    out = []
    for lab in LADDER:
        d = cases.get(lab)
        if d is None:
            continue
        out.append((
            lab,
            d["nx"],
            d["dx"],
            abs(edge(d, "lead")["err_deg"]),
            abs(edge(d, "trail")["err_deg"]),
            max(r["m_rms_rel"] for r in d["rays"]),
            d["entropy"]["fan_rms"],
        ))
    return out


def judge_ladder(v, cases):
    m = ladder_metrics(cases)
    if len(m) < len(LADDER):
        v.missing.append("grid ladder incomplete: have " + ", ".join(x[0] for x in m))
        return m
    names = [("phi_lead err", 3), ("phi_trail err", 4), ("ray M rms", 5), ("entropy fan rms", 6)]
    for name, col in names:
        errs = [x[col] for x in m]
        for a, b, ra, rb in zip(errs[:-1], errs[1:], m[:-1], m[1:]):
            v.check("ladder", f"{name}: {rb[0]} / {ra[0]}", b / a if a else float("inf"),
                    LADDER_MONOTONE_TOL, "{:.3f}")
        v.check("ladder", f"{name}: coarsest/finest reduction",
                -(errs[0] / errs[-1]) if errs[-1] else -float("inf"),
                -LADDER_TOTAL_REDUCTION, "{:.2f}", absolute=False)
        # Observed order on the two finest rungs.
        p = math.log(errs[-2] / errs[-1]) / math.log(m[-1][2] and (m[-2][2] / m[-1][2]))
        if col in (3, 4):
            v.check("ladder", f"{name}: observed order (two finest)", -p, -LADDER_MIN_ORDER,
                    "{:.3f}", absolute=False)
        else:
            v.note("ladder", f"{name}: observed order (two finest)", p, "{:.3f}")
    return m


# ── plots ────────────────────────────────────────────────────────────────────

def make_plots(cases, ladder):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(PLOTS, exist_ok=True)
    matrix = [l for l, k in EXPECTED.items() if k in ("matrix", "strong") and l in cases]
    matrix.sort(key=lambda l: (cases[l]["mach"], cases[l]["theta_deg"]))

    # 1. fan profiles: p/p1 and M against the normalised fan coordinate.
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
    for ax, lab in zip(axes.flat, matrix):
        d = cases[lab]
        prof = d["phi_profile"]
        xi = [r[1] for r in prof]
        ax.plot(xi, [r[3] for r in prof], "k-", lw=2, label="exact $p/p_1$")
        ax.plot(xi, [r[2] for r in prof], "o", ms=3, color="tab:red", label="solver $p/p_1$")
        ax2 = ax.twinx()
        ax2.plot(xi, [r[7] for r in prof], "-", lw=2, color="tab:blue", alpha=0.6)
        ax2.plot(xi, [r[6] for r in prof], "s", ms=3, color="tab:cyan")
        ax2.set_ylabel("$M$", color="tab:blue")
        ax.axvline(0.0, color="0.6", ls="--", lw=1)
        ax.axvline(1.0, color="0.6", ls="--", lw=1)
        for r in d["rays"]:
            ax.axvline(r["xi"], color="tab:green", ls=":", lw=0.8)
        ax.set_title(f"{lab}: $M_1$={d['mach']:g}, "
                     r"$\theta$=" + f"{d['theta_deg']:g}" + r"$^\circ$, "
                     + f"$n_x$={d['nx']}")
        ax.set_ylabel("$p/p_1$")
        if ax is axes.flat[0]:
            ax.legend(fontsize=7, loc="upper left")
    for ax in axes[1]:
        ax.set_xlabel(r"fan coordinate $\xi=(\varphi-\varphi_{trail})/"
                      r"(\varphi_{lead}-\varphi_{trail})$")
    fig.suptitle("Centred expansion fan: radially averaged profile vs the exact "
                 "self-similar solution\n(dashed = exact characteristics, dotted = gated rays)")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "fan_profiles.png"), dpi=110)
    plt.close(fig)

    # 2. characteristic angles, with the eps sensitivity shown as a bar.
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5))
    x = range(len(matrix))
    for ax, side, title in ((a1, "lead", "leading characteristic"),
                            (a2, "trail", "trailing characteristic")):
        for i, lab in enumerate(matrix):
            d = cases[lab]
            es = d["chars"][side]
            errs = [e["err_deg"] for e in es]
            ax.plot([i] * len(errs), errs, "_", ms=24, color="0.7")
            g = edge(d, side)
            ax.plot(i, g["err_deg"], "o", color="tab:red", ms=7,
                    label="gated $\\epsilon$=0.02" if i == 0 else None)
            band = BANDS[EXPECTED[lab]]["char_deg"]
            ax.plot([i - 0.3, i + 0.3], [band, band], "g-", lw=2,
                    label="band" if i == 0 else None)
            ax.plot([i - 0.3, i + 0.3], [-band, -band], "g-", lw=2)
        ax.axhline(0, color="k", lw=1)
        ax.set_xticks(list(x))
        ax.set_xticklabels(matrix, rotation=30, ha="right")
        ax.set_ylabel("measured - exact-estimator  [deg]")
        ax.set_title(title + r"  ($\epsilon\in\{0.01,0.02,0.05\}$ as grey ticks)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    fig.suptitle("Characteristic angles: bias-corrected error, and its sensitivity "
                 "to the pressure threshold")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "characteristic_angles.png"), dpi=110)
    plt.close(fig)

    # 3. grid convergence.
    if len(ladder) >= 2:
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5))
        dxs = [r[2] for r in ladder]
        series = [("$|\\Delta\\varphi_{lead}|$ [deg]", 3, "tab:red"),
                  ("$|\\Delta\\varphi_{trail}|$ [deg]", 4, "tab:blue")]
        for name, col, c in series:
            y = [r[col] for r in ladder]
            a1.loglog(dxs, y, "o-", color=c, label=name)
            p = math.log(y[0] / y[-1]) / math.log(dxs[0] / dxs[-1])
            a1.loglog(dxs, [y[-1] * (d / dxs[-1]) ** p for d in dxs], "--", color=c, alpha=0.5,
                      label=f"  fitted order {p:.2f}")
        a1.loglog(dxs, [ladder[-1][3] * (d / dxs[-1]) for d in dxs], "k:", alpha=0.6,
                  label="first order")
        a1.set_xlabel("$\\Delta x / L_x$")
        a1.set_ylabel("angle error [deg]")
        a1.set_title("Characteristic angles are grid-converged before being gated\n"
                     f"({LADDER[0]} -> {LADDER[-1]}, $M_1$=3, " r"$\theta$=20$^\circ$)")
        a1.legend(fontsize=8)
        a1.grid(which="both", alpha=0.3)
        for name, col, c in (("ray $M$ rms", 5, "tab:green"),
                             ("entropy fan rms $|\\Delta s/c_v|$", 6, "tab:purple")):
            y = [r[col] for r in ladder]
            a2.loglog(dxs, y, "o-", color=c, label=name)
            p = math.log(y[0] / y[-1]) / math.log(dxs[0] / dxs[-1])
            a2.loglog(dxs, [y[-1] * (d / dxs[-1]) ** p for d in dxs], "--", color=c, alpha=0.5,
                      label=f"  fitted order {p:.2f}")
        a2.set_xlabel("$\\Delta x / L_x$")
        a2.set_ylabel("relative error")
        a2.set_title("Mach number through the fan, and the spurious entropy")
        a2.legend(fontsize=8)
        a2.grid(which="both", alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(PLOTS, "grid_convergence.png"), dpi=110)
        plt.close(fig)

    # 4. entropy through the fan: the real defect this case can find.
    fig, ax = plt.subplots(figsize=(9, 5))
    for lab in matrix:
        d = cases[lab]
        prof = d["phi_profile"]
        xi = [r[1] for r in prof]
        ds = [math.log(r[2] / r[4] ** d["gamma"]) for r in prof]
        ax.plot(xi, ds, "-o", ms=3, label=f"{lab} ($M_1$={d['mach']:g}, "
                                          f"{d['theta_deg']:g}" + r"$^\circ$)")
    ax.axvline(0.0, color="0.6", ls="--")
    ax.axvline(1.0, color="0.6", ls="--")
    ax.axhline(0.0, color="k", lw=1)
    ax.set_xlabel(r"fan coordinate $\xi$")
    ax.set_ylabel(r"$\Delta s/c_v = \ln[(p/p_1)/(\rho/\rho_1)^\gamma]$")
    ax.set_title("Spurious entropy across an isentropic expansion (exact value: 0)\n"
                 "$\\xi<0$ is downstream of the fan, $\\xi>1$ upstream of it")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "entropy.png"), dpi=110)
    plt.close(fig)

    # 5. the pressure field of the dumped case, with the exact characteristics.
    fld = os.path.join(RESULTS, "field_m3_t20.csv")
    if os.path.exists(fld) and "m3_t20" in cases:
        d = cases["m3_t20"]
        rows = []
        meta = {}
        with open(fld) as fh:
            for line in fh:
                if line.startswith("#"):
                    for tok in line[1:].split():
                        if "=" in tok:
                            k, val = tok.split("=", 1)
                            meta[k] = val
                    continue
                rows.append([float(x) for x in line.strip().split(",")])
        fig, ax = plt.subplots(figsize=(10, 5.2))
        lx, ly = float(meta["lx"]), float(meta["ly"])
        im = ax.imshow(rows, origin="lower", extent=[0, lx, 0, ly], aspect="equal",
                       cmap="viridis")
        fig.colorbar(im, ax=ax, label="$p/p_1$")
        for name, ang, c in (("exact $\\varphi_{lead}$", d["exact"]["phi_lead_deg"], "w"),
                             ("exact $\\varphi_{trail}$", d["exact"]["phi_trail_deg"], "r")):
            t = math.radians(ang)
            r = min(lx / max(math.cos(t), 1e-9), ly / max(math.sin(t), 1e-9))
            ax.plot([0, r * math.cos(t)], [0, r * math.sin(t)], c + "--", lw=1.6, label=name)
        for rr in (float(d["annulus"]["r_lo"]), float(d["annulus"]["r_hi"])):
            th = [math.radians(a) for a in range(0, 91)]
            ax.plot([rr * math.cos(t) for t in th], [rr * math.sin(t) for t in th],
                    "k:", lw=1, alpha=0.7)
        ax.set_xlim(0, lx)
        ax.set_ylim(0, ly)
        ax.set_xlabel("$x/L_x$  (the downstream wall is $y=0$)")
        ax.set_ylabel("$y/L_x$")
        ax.set_title("m3_t20 pressure field; corner at the origin. Dashed: exact "
                     "characteristics.\nDotted arcs: the measurement annulus.")
        ax.legend(fontsize=8, loc="upper right")
        fig.tight_layout()
        fig.savefig(os.path.join(PLOTS, "pressure_field.png"), dpi=110)
        plt.close(fig)

    # 6. residual histories.
    fig, ax = plt.subplots(figsize=(9, 5))
    for lab in sorted(cases):
        h = cases[lab]["residual_history"]
        ax.semilogy([r[0] for r in h], [r[3] for r in h], "-", lw=1.2, label=lab)
    ax.axhline(MATRIX["resid"], color="k", ls="--", lw=1.5, label="gate $10^{-3}$")
    ax.axhline(1.0e-4, color="0.5", ls=":", lw=1.5, label="stop target $10^{-4}$")
    ax.set_xlabel("RK3 step")
    ax.set_ylabel(r"$\|\Delta\rho/\Delta t\|_2$ / first-step value (core cells)")
    ax.set_title("Approach to steady state, excluding an 8-cell disc around the "
                 "corner singularity")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "residual_history.png"), dpi=110)
    plt.close(fig)


# ── report ───────────────────────────────────────────────────────────────────

def write_results_md(cases, v, ladder):
    lines = ["# bench_prandtl_meyer — results",
             "",
             "Regenerated by `sweep.py`. Bands are declared in `sweep.py` and explained in "
             "[README.md](README.md); they were fixed before the production sweep ran.",
             ""]
    if cases:
        h = next(iter(cases.values()))
        hosts = sorted({c["host"] for c in cases.values()})
        arches = sorted({c["arch"] for c in cases.values()})
        lines += [f"Scheme: `{h['scheme']}`, CFL {h['cfl']:g}. "
                  f"Hosts: {', '.join(hosts)} ({', '.join(arches)}).", ""]
    lines += ["## Per-case summary", "",
              "| case | kind | $M_1$ | $\\theta$ | $n_x$ | $M_2$ err | $p_2/p_1$ err | "
              "$\\rho_2/\\rho_1$ err | $\\Delta\\varphi_{lead}$ | $\\Delta\\varphi_{trail}$ | "
              "fan $|\\Delta s/c_v|$ rms | stop | verdict |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    fails_by_case = {}
    for c, *_ in v.failures:
        fails_by_case[c] = fails_by_case.get(c, 0) + 1
    for lab in EXPECTED:
        d = cases.get(lab)
        if d is None:
            lines.append(f"| `{lab}` | {EXPECTED[lab]} | | | | | | | | | | | **MISSING** |")
            continue
        nf = fails_by_case.get(lab, 0)
        verdict = "PASS" if nf == 0 else f"**FAIL ({nf})**"
        if EXPECTED[lab] == "shakedown":
            verdict = "not gated"
        lines.append(
            f"| `{lab}` | {EXPECTED[lab]} | {d['mach']:g} | {d['theta_deg']:g}° | {d['nx']} | "
            f"{100 * d['downstream']['m2_rel']:+.3f} % | "
            f"{100 * d['downstream']['p2_rel']:+.3f} % | "
            f"{100 * d['downstream']['rho2_rel']:+.3f} % | "
            f"{edge(d, 'lead')['err_deg']:+.3f}° | {edge(d, 'trail')['err_deg']:+.3f}° | "
            f"{d['entropy']['fan_rms']:.2e} | {d['run']['stop_reason']} | {verdict} |")
    if ladder:
        lines += ["", "## Grid ladder ($M_1$ = 3, $\\theta$ = 20°)", "",
                  "| rung | $n_x$ | $\\Delta x/L_x$ | $|\\Delta\\varphi_{lead}|$ | "
                  "$|\\Delta\\varphi_{trail}|$ | ray $M$ rms | fan $|\\Delta s/c_v|$ rms |",
                  "|---|---|---|---|---|---|---|"]
        for r in ladder:
            lines.append(f"| `{r[0]}` | {r[1]} | {r[2]:.5f} | {r[3]:.4f}° | {r[4]:.4f}° | "
                         f"{100 * r[5]:.3f} % | {r[6]:.3e} |")
        if len(ladder) >= 2:
            lines.append("")
            for name, col in (("phi_lead", 3), ("phi_trail", 4), ("ray M rms", 5),
                              ("entropy fan rms", 6)):
                y0, y1 = ladder[0][col], ladder[-1][col]
                p = math.log(y0 / y1) / math.log(ladder[0][2] / ladder[-1][2])
                lines.append(f"- `{name}`: fitted order over the whole ladder **{p:.2f}**, "
                             f"total reduction {y0 / y1:.2f}x over an "
                             f"{ladder[0][2] / ladder[-1][2]:.0f}x refinement")
    lines += ["", "## Every gated check", "",
              "| case | check | measured | band | verdict |", "|---|---|---|---|---|"]
    for case, name, value, band, ok, fmt in v.rows:
        mstr = fmt.format(value) if not isinstance(value, str) else value
        bstr = "—" if band is None else f"{abs(band):.4g}"
        vstr = "—" if ok is None else ("PASS" if ok else "**FAIL**")
        lines.append(f"| `{case}` | {name} | {mstr} | {bstr} | {vstr} |")
    lines.append("")
    with open(os.path.join(HERE, "RESULTS.md"), "w") as fh:
        fh.write("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--judge-only", action="store_true",
                    help="skip the plots (no matplotlib needed)")
    args = ap.parse_args()

    cases = load()
    v = Verdict()
    for lab, kind in EXPECTED.items():
        d = cases.get(lab)
        if d is None:
            v.missing.append(lab)
            continue
        if kind == "shakedown":
            continue
        band = BANDS[kind]
        if band is None:  # ladder rung
            band = MATRIX if d["nx"] >= 192 else COARSE
        judge_case(v, lab, d, band)
    ladder = judge_ladder(v, cases)

    write_results_md(cases, v, ladder)
    if not args.judge_only:
        try:
            make_plots(cases, ladder)
        except ImportError as exc:
            print(f"plots skipped ({exc}); judging still ran", file=sys.stderr)

    print(f"{len(cases)}/{len(EXPECTED)} cases present, "
          f"{len(v.rows)} rows, {len(v.failures)} failures")
    for case, name, value, band, ok, fmt in v.failures:
        mstr = fmt.format(value) if not isinstance(value, str) else value
        print(f"  FAIL {case:12s} {name:34s} {mstr} (band {abs(band):.4g})")
    for m in v.missing:
        print(f"  MISSING {m}")
    if v.failures or v.missing:
        print("bench_prandtl_meyer: FAIL")
        return 1
    print("bench_prandtl_meyer: PASS — every gated point inside its pre-stated band")
    return 0


if __name__ == "__main__":
    sys.exit(main())
