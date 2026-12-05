#!/usr/bin/env python3
"""Run the Sod shock-tube demo and measure its real profile against the exact
Riemann solution.

**This case declares no acceptance band.** `sod_shock_tube` is a DEMO: its own
docstring says so, it prints "DEMO (not a validation) ... no PASS/FAIL gate", it
takes no config file, and nothing in the binary computes an error. The committed
plot that used to be generated for it claimed an "exact-solution gate" with an
L1 convergence series (1.733831e-2, 1.070826e-2, 6.782218e-3 at N=100/200/400)
that this binary never computes at any resolution. Those numbers were invented,
so this sweep does not reproduce them and does not invent a band of its own.

What it does instead, honestly:

* runs the binary and parses the profile it really prints;
* recomputes the exact Sod solution here (iterative p* solve, Toro 1997 ch.4) at
  the final time the run reports, as an independent reference;
* reports the measured sample-mean |rho - rho_exact| as a *diagnostic*, with no
  PASS/FAIL claim attached, because no band is declared anywhere;
* gates on the things that *are* checkable without inventing a number: the
  binary exits 0, the profile parses, the untouched far field still equals Sod's
  initial states, and no cell leaves the physical bounds the initial states set.

Exit status is non-zero if any of those structural checks fails.

    examples/sod_shock_tube/sweep.py
    examples/sod_shock_tube/sweep.py --log run.log
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "sod_shock_tube"
BIN = "sod_shock_tube"

# Sod's states as the binary hard-codes them (examples/sod_shock_tube/main.rs):
# left (rho, u, p) = (1.0, 0, 1e5), right = (0.125, 0, 1e4), discontinuity at
# x = 0.5, air gamma = 1.4 (cfd_eos::IdealGas::air). The binary reads no config,
# so the problem definition has to be restated here; the far-field check below is
# what catches it if main.rs ever changes the states out from under this sweep.
RHO_L, U_L, P_L = 1.0, 0.0, 1.0e5
RHO_R, U_R, P_R = 0.125, 0.0, 1.0e4
X0 = 0.5
GAMMA = 1.4

TIME_RE = re.compile(r"Sod shock tube — (\d+) RK3 steps, t = ([0-9.eE+-]+) s")
ROW_RE = re.compile(r"^(\d\.\d{3})\s+([0-9.]+)\s+(-?[0-9.]+)\s+(-?\d+)\s*$")


# ── exact Riemann solution (Toro, *Riemann Solvers and Numerical Methods for
# Fluid Dynamics*, 2nd ed., ch. 4) ───────────────────────────────────────────
def _f(p: float, rho_k: float, p_k: float, a_k: float) -> tuple[float, float]:
    """Pressure function and its derivative for one side of the star region."""
    g = GAMMA
    if p > p_k:  # shock
        a = 2.0 / ((g + 1.0) * rho_k)
        b = (g - 1.0) / (g + 1.0) * p_k
        q = math.sqrt(a / (b + p))
        return (p - p_k) * q, q * (1.0 - 0.5 * (p - p_k) / (b + p))
    # rarefaction
    pr = p / p_k
    return (
        2.0 * a_k / (g - 1.0) * (pr ** ((g - 1.0) / (2.0 * g)) - 1.0),
        1.0 / (rho_k * a_k) * pr ** (-(g + 1.0) / (2.0 * g)),
    )


def star_state() -> tuple[float, float]:
    """Newton solve for the star-region pressure and velocity."""
    g = GAMMA
    a_l = math.sqrt(g * P_L / RHO_L)
    a_r = math.sqrt(g * P_R / RHO_R)
    p = 0.5 * (P_L + P_R)
    for _ in range(200):
        fl, dfl = _f(p, RHO_L, P_L, a_l)
        fr, dfr = _f(p, RHO_R, P_R, a_r)
        dp = (fl + fr + (U_R - U_L)) / (dfl + dfr)
        p_new = max(p - dp, 1e-12)
        if abs(p_new - p) / (0.5 * (p_new + p)) < 1e-14:
            p = p_new
            break
        p = p_new
    fl, _ = _f(p, RHO_L, P_L, a_l)
    fr, _ = _f(p, RHO_R, P_R, a_r)
    return p, 0.5 * (U_L + U_R) + 0.5 * (fr - fl)


def sample(p_star: float, u_star: float, s: float) -> tuple[float, float, float]:
    """Exact (rho, u, p) along the ray x/t = s."""
    g = GAMMA
    a_l = math.sqrt(g * P_L / RHO_L)
    a_r = math.sqrt(g * P_R / RHO_R)
    if s <= u_star:  # left of the contact
        if p_star > P_L:  # left shock
            s_shock = U_L - a_l * math.sqrt(
                (g + 1.0) / (2.0 * g) * p_star / P_L + (g - 1.0) / (2.0 * g)
            )
            if s < s_shock:
                return RHO_L, U_L, P_L
            pr = p_star / P_L
            rho = RHO_L * (pr + (g - 1.0) / (g + 1.0)) / ((g - 1.0) / (g + 1.0) * pr + 1.0)
            return rho, u_star, p_star
        # left rarefaction
        a_star = a_l * (p_star / P_L) ** ((g - 1.0) / (2.0 * g))
        if s < U_L - a_l:
            return RHO_L, U_L, P_L
        if s > u_star - a_star:
            return RHO_L * (p_star / P_L) ** (1.0 / g), u_star, p_star
        c = 2.0 / (g + 1.0) + (g - 1.0) / ((g + 1.0) * a_l) * (U_L - s)
        return (
            RHO_L * c ** (2.0 / (g - 1.0)),
            2.0 / (g + 1.0) * (a_l + 0.5 * (g - 1.0) * U_L + s),
            P_L * c ** (2.0 * g / (g - 1.0)),
        )
    # right of the contact
    if p_star > P_R:  # right shock
        s_shock = U_R + a_r * math.sqrt(
            (g + 1.0) / (2.0 * g) * p_star / P_R + (g - 1.0) / (2.0 * g)
        )
        if s > s_shock:
            return RHO_R, U_R, P_R
        pr = p_star / P_R
        rho = RHO_R * (pr + (g - 1.0) / (g + 1.0)) / ((g - 1.0) / (g + 1.0) * pr + 1.0)
        return rho, u_star, p_star
    # right rarefaction
    a_star = a_r * (p_star / P_R) ** ((g - 1.0) / (2.0 * g))
    if s > U_R + a_r:
        return RHO_R, U_R, P_R
    if s < u_star + a_star:
        return RHO_R * (p_star / P_R) ** (1.0 / g), u_star, p_star
    c = 2.0 / (g + 1.0) - (g - 1.0) / ((g + 1.0) * a_r) * (U_R - s)
    return (
        RHO_R * c ** (2.0 / (g - 1.0)),
        2.0 / (g + 1.0) * (-a_r + 0.5 * (g - 1.0) * U_R + s),
        P_R * c ** (2.0 * g / (g - 1.0)),
    )


def capture(args: argparse.Namespace) -> tuple[int, str]:
    if args.log:
        return 0, Path(args.log).read_text(encoding="utf-8", errors="replace")
    cmd = ["cargo", "run", "--release", "-p", "dev_field_efvm", "--bin", BIN]
    run = subprocess.run(cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    return run.returncode, run.stdout


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--log", help="parse this captured stdout instead of running the binary")
    args = ap.parse_args()

    rc, out = capture(args)

    tm = TIME_RE.search(out)
    rows = [(float(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4)))
            for m in (ROW_RE.match(l) for l in out.splitlines()) if m]
    if not tm or len(rows) < 10:
        print("FAIL: could not parse the Sod profile / final time from stdout")
        return 2
    steps, t_final = int(tm.group(1)), float(tm.group(2))

    xs = [r[0] for r in rows]
    rho = [r[1] for r in rows]
    vel = [r[2] for r in rows]
    prs = [r[3] for r in rows]

    p_star, u_star = star_state()
    exact = [sample(p_star, u_star, (x - X0) / t_final) for x in xs]
    rho_e = [e[0] for e in exact]
    vel_e = [e[1] for e in exact]
    prs_e = [e[2] for e in exact]

    n = len(rows)
    l1_rho = sum(abs(a - b) for a, b in zip(rho, rho_e)) / n
    l1_p_rel = sum(abs(a - b) for a, b in zip(prs, prs_e)) / n / P_L

    # Structural checks (no invented numbers): the far field must still hold the
    # initial states, and nothing may leave the bounds those states set.
    # Print precision is 4 decimals on rho, so 1e-4 is the tightest meaningful
    # tolerance on a printed density.
    far_l = [r for r in rows if r[0] < 0.3]
    far_r = [r for r in rows if r[0] > 0.75]
    ic_left_ok = bool(far_l) and all(abs(r[1] - RHO_L) <= 1e-4 and abs(r[3] - P_L) <= 1.0
                                     for r in far_l)
    ic_right_ok = bool(far_r) and all(abs(r[1] - RHO_R) <= 1e-4 and abs(r[3] - P_R) <= 1.0
                                      for r in far_r)
    bounded = all(RHO_R - 1e-4 <= r <= RHO_L + 1e-4 for r in rho) and all(
        P_R - 1.0 <= p <= P_L + 1.0 for p in prs)
    finite = all(math.isfinite(v) for v in rho + vel + prs)
    passed = rc == 0 and ic_left_ok and ic_right_ok and bounded and finite

    print()
    print(f"sweep: run                    {steps} RK3 steps, t_final = {t_final:.6e} s, "
          f"{n} printed samples")
    print(f"sweep: exact star state       p* = {p_star:.6e} Pa, u* = {u_star:.4f} m/s "
          f"(independent Riemann solve, Toro ch.4)")
    print(f"sweep: sample-mean |drho|     {l1_rho:.6e}   (DIAGNOSTIC — no band declared)")
    print(f"sweep: sample-mean |dp|/p_L   {l1_p_rel:.6e}   (DIAGNOSTIC — no band declared)")
    print("sweep: NOTE                   stdout prints rho to 4 dp and p to 1 Pa, so these "
          "diagnostics are quantization-limited at ~5e-5 and ~5e-6")
    print(f"sweep: IC far field intact    left={ic_left_ok}  right={ic_right_ok}")
    print(f"sweep: physical bounds held   {bounded}   all finite: {finite}")
    print(f"sweep: declared gate          NONE — this case is a demo; the binary prints "
          f"\"no PASS/FAIL gate\" and computes no error")

    # ── plot ─────────────────────────────────────────────────────────────────
    plot_dir = CASE / "plots"
    plot_dir.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.6), dpi=150)
    for ax, meas, ref, lab in (
        (axes[0], rho, rho_e, "density [kg/m^3]"),
        (axes[1], vel, vel_e, "velocity [m/s]"),
        (axes[2], prs, prs_e, "pressure [Pa]"),
    ):
        ax.plot(xs, ref, "-", color="#66aa55", lw=1.6, label="exact Riemann")
        ax.plot(xs, meas, "o", color="#4477aa", ms=3.5, label="measured (printed cells)")
        ax.set_xlabel("x [m]")
        ax.set_ylabel(lab)
        ax.grid(alpha=0.25)
    axes[0].legend(loc="lower left", fontsize=7.5)
    fig.suptitle(
        f"Sod shock tube DEMO — t = {t_final:.3e} s, {steps} RK3 steps, 100 cells "
        f"(NO declared acceptance band; sample-mean |drho| = {l1_rho:.3e})",
        fontsize=9,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)
    print(f"sweep: wrote {plot_dir / 'validation.png'}")

    if not passed:
        print(f"SWEEP: FAIL  (binary_exit={rc} ic_left_ok={ic_left_ok} "
              f"ic_right_ok={ic_right_ok} bounded={bounded} finite={finite})")
        return 1
    print("SWEEP: PASS (structural checks only — this demo declares no accuracy band, "
          f"so the measured sample-mean |drho| = {l1_rho:.3e} is reported, not gated)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
