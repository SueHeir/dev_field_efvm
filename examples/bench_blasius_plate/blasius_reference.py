#!/usr/bin/env python3
"""Independent Blasius similarity solution by ODE shooting — the reference table
for `bench_blasius_plate`.

This file is deliberately *standalone*: pure-stdlib Python, no numpy, no scipy, no
contact with the Rust solver.  It integrates the Blasius equation from scratch with
a hand-written classical RK4 and a bisection shoot, and it writes
`blasius_reference.csv`, which is what the Rust gate reads.  Nothing here is a
self-comparison against `dev_field_efvm`.

Problem solved
--------------
With the similarity variable

    eta = y * sqrt(U_inf / (nu * x)),      f'(eta) = u / U_inf,

the Blasius boundary-layer equation and its boundary conditions are

    f''' + (1/2) f f'' = 0,
    f(0) = 0, f'(0) = 0, f'(inf) = 1.

(The 1/2 goes with this choice of `eta`; the pairing is fixed by the resulting
C_f = 2 f''(0) / sqrt(Re_x) = 0.664 / sqrt(Re_x), which is the form quoted in the
textbooks and in the benchmark README.)

Method
------
1. **Shooting.** Guess s = f''(0), integrate 0 -> ETA_INF with RK4 at step H, and
   bisect on s until f'(ETA_INF) = 1.  Bisection (not Newton) so the bracket is a
   proof: f'(inf) is monotone in s.
2. **Scaling check (a second, independent route to the same number).** The Blasius
   equation is invariant under f(eta) -> a f(eta/a)... concretely, if F solves the
   same ODE with F(0)=F'(0)=0, F''(0)=1 and F'(inf) -> c, then
       f(eta) = a F(a eta),   a = c**-0.5
   satisfies f'(inf) = 1 and f''(0) = a**3 = c**(-3/2).
   This needs *no iteration at all*, so it is an independent numerical path to
   f''(0).  The two must agree; the script asserts they do.
3. **Published-value cross-checks.**  Four constants of the Blasius solution are
   known to high precision in the literature and are checked here:

   | quantity                                   | published value        | source |
   |--------------------------------------------|------------------------|--------|
   | f''(0)                                     | 0.33205733621519630    | [1]    |
   | beta = lim (eta - f) = delta*·sqrt(U/nu x) | 1.7207876575205       | [1],[2]|
   | theta·sqrt(U/(nu x)) = int f'(1-f') d eta  | 2 f''(0) = 0.66411467 | [3]    |
   | eta at f' = 0.99  (delta_99)               | ~4.91                 | [2],[4]|

   [1] J. P. Boyd, "The Blasius Function: Computations Before Computers, the Value
       of Tricks, Undergraduate Projects, and Open Research Problems", SIAM Review
       50(4), 2008, 791-804.  (Quotes f''(0) = 0.33205733621519630 and
       beta = 1.7207876575205.)
   [2] H. Schlichting & K. Gersten, *Boundary-Layer Theory*, 9th ed., ch. 6.5
       (Blasius flat plate; delta_1/x = 1.7208/sqrt(Re_x), delta_99 table).
   [3] von Karman momentum integral for zero pressure gradient,
       tau_w = rho U^2 dtheta/dx, which forces theta's coefficient to be exactly
       2 f''(0) -- so this row is an *analytic* identity, and checking it validates
       the quadrature, not just the shoot.
   [4] F. M. White, *Viscous Fluid Flow*, 3rd ed., Table 4-1 / eq. (4-45)
       (delta_99 = 4.91 x / sqrt(Re_x)).

Usage
-----
    python3 blasius_reference.py                 # regenerate blasius_reference.csv
    python3 blasius_reference.py --check         # verify the committed CSV matches
"""

import argparse
import os
import sys

# ── integration controls ─────────────────────────────────────────────────────
# ETA_INF = 12 is far into the asymptotic region: 1 - f' there is ~1e-30, so the
# far-field condition is numerically exact and the shoot is not limited by domain
# truncation.  H = 2.5e-4 gives an RK4 local error ~H^4 ~ 4e-15 per step; the
# f''(0) agreement with the published value below is the real accuracy statement.
ETA_INF = 12.0
H = 2.5e-4

# Table output grid: dense enough that linear interpolation inside the Rust gate
# costs < 1e-7 in f' (|f'''| <= 0.34, so linear-interp error <= |f'''| dEta^2/8).
TABLE_DETA = 0.01
TABLE_ETA_MAX = 10.0

# Published cross-check constants (see the docstring's reference table).
FPP0_PUBLISHED = 0.33205733621519630      # Boyd 2008
BETA_PUBLISHED = 1.7207876575205          # Boyd 2008 / Schlichting & Gersten
ETA99_PUBLISHED = 4.91                    # White, Viscous Fluid Flow, eq. (4-45)

CSV_NAME = "blasius_reference.csv"


def rhs(y):
    """Blasius ODE as a first-order system: y = (f, f', f'')."""
    f, fp, fpp = y
    return (fp, fpp, -0.5 * f * fpp)


def rk4_march(fpp0, eta_end, h, sample_at=None):
    """Classical RK4 from eta=0 with f(0)=f'(0)=0, f''(0)=fpp0.

    Returns (y_end, samples) where `samples` is a list of (eta, f, f', f'') taken
    at the requested `sample_at` eta values (ascending; must be multiples of h to
    within round-off, which the caller arranges).
    """
    y = (0.0, 0.0, fpp0)
    eta = 0.0
    samples = []
    targets = list(sample_at) if sample_at else []
    ti = 0
    if targets and targets[0] <= 0.0:
        samples.append((0.0,) + y)
        ti = 1
    n = int(round(eta_end / h))
    for step in range(n):
        k1 = rhs(y)
        y2 = tuple(y[i] + 0.5 * h * k1[i] for i in range(3))
        k2 = rhs(y2)
        y3 = tuple(y[i] + 0.5 * h * k2[i] for i in range(3))
        k3 = rhs(y3)
        y4 = tuple(y[i] + h * k3[i] for i in range(3))
        k4 = rhs(y4)
        y = tuple(
            y[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            for i in range(3)
        )
        eta = (step + 1) * h
        while ti < len(targets) and eta >= targets[ti] - 0.5 * h:
            samples.append((targets[ti],) + y)
            ti += 1
    return y, samples


def shoot(h=H, eta_inf=ETA_INF):
    """Bisect on f''(0) until f'(eta_inf) = 1.  Returns f''(0)."""
    lo, hi = 0.1, 0.6
    f_lo = rk4_march(lo, eta_inf, h)[0][1] - 1.0
    f_hi = rk4_march(hi, eta_inf, h)[0][1] - 1.0
    if f_lo > 0.0 or f_hi < 0.0:
        raise RuntimeError(f"bracket failed: f'(inf)-1 = {f_lo} at {lo}, {f_hi} at {hi}")
    # f'(inf) is monotone increasing in f''(0), so the bracket is a guarantee.
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if hi - lo <= 1e-15 * max(1.0, mid):
            break
        if rk4_march(mid, eta_inf, h)[0][1] - 1.0 < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def scaling_route(h=H, eta_inf=ETA_INF):
    """Non-iterative route to f''(0) via the Blasius scaling invariance.

    Integrate once with F''(0) = 1; let c = F'(inf).  Then f(eta) = a F(a eta) with
    a = c**-0.5 satisfies the real far-field condition, and f''(0) = a**3.
    """
    c = rk4_march(1.0, eta_inf, h)[0][1]
    a = c ** -0.5
    return a ** 3


def table(fpp0, h=H):
    """Dense (eta, f, f', f'') table on the output grid."""
    n = int(round(TABLE_ETA_MAX / TABLE_DETA))
    targets = [i * TABLE_DETA for i in range(n + 1)]
    _, samples = rk4_march(fpp0, TABLE_ETA_MAX, h, sample_at=targets)
    return samples


def integral_thicknesses(rows):
    """delta* and theta coefficients by composite Simpson on the table grid.

    delta*·sqrt(U/(nu x)) = int_0^inf (1 - f') d eta   (+ the analytic tail, which
    is < 1e-30 beyond eta = 10 and so is dropped)
    theta ·sqrt(U/(nu x)) = int_0^inf f'(1 - f') d eta
    """
    fp = [r[2] for r in rows]
    n = len(rows) - 1
    assert n % 2 == 0, "Simpson needs an even number of intervals"

    def simpson(vals):
        s = vals[0] + vals[-1]
        s += 4.0 * sum(vals[1:-1:2])
        s += 2.0 * sum(vals[2:-2:2])
        return s * TABLE_DETA / 3.0

    return simpson([1.0 - v for v in fp]), simpson([v * (1.0 - v) for v in fp])


def eta_at(rows, level):
    """eta where f' first reaches `level`, by linear interpolation."""
    for (e0, _, p0, _), (e1, _, p1, _) in zip(rows, rows[1:]):
        if p0 < level <= p1:
            return e0 + (level - p0) * (e1 - e0) / (p1 - p0)
    raise RuntimeError(f"f' never reaches {level}")


def build():
    fpp0 = shoot()
    fpp0_scaled = scaling_route()
    rows = table(fpp0)
    beta = rows[-1][0] - rows[-1][1]          # lim (eta - f)
    dstar, theta = integral_thicknesses(rows)
    eta99 = eta_at(rows, 0.99)

    diag = {
        "fpp0": fpp0,
        "fpp0_scaling_route": fpp0_scaled,
        "beta": beta,
        "delta_star_coef": dstar,
        "theta_coef": theta,
        "eta99": eta99,
    }
    return rows, diag


def report(diag):
    out = []
    out.append("# Blasius similarity solution, computed by ODE shooting in this file.")
    out.append("#   f''' + (1/2) f f'' = 0,  f(0)=f'(0)=0, f'(inf)=1,")
    out.append("#   eta = y sqrt(U_inf/(nu x)),  u/U_inf = f'(eta).")
    out.append(f"# RK4 step h = {H:g}, far field eta_inf = {ETA_INF:g}, "
               f"table d eta = {TABLE_DETA:g} out to eta = {TABLE_ETA_MAX:g}.")
    out.append("#")
    out.append("# Self-consistency and published cross-checks")
    out.append("# (generator: examples/bench_blasius_plate/blasius_reference.py; "
               "sources cited in its docstring)")
    out.append("#")
    out.append(f"#   f''(0), bisection shoot          = {diag['fpp0']:.14f}")
    out.append(f"#   f''(0), scaling route (no shoot) = {diag['fpp0_scaling_route']:.14f}"
               f"   (|diff| = {abs(diag['fpp0']-diag['fpp0_scaling_route']):.2e})")
    out.append(f"#   f''(0), published [Boyd 2008]    = {FPP0_PUBLISHED:.14f}"
               f"   (rel. diff = {abs(diag['fpp0']-FPP0_PUBLISHED)/FPP0_PUBLISHED:.2e})")
    out.append(f"#   beta = lim(eta - f)              = {diag['beta']:.10f}"
               f"   published {BETA_PUBLISHED:.10f}"
               f"   (rel. diff = {abs(diag['beta']-BETA_PUBLISHED)/BETA_PUBLISHED:.2e})")
    out.append(f"#   delta* sqrt(U/(nu x)) = int(1-f') = {diag['delta_star_coef']:.10f}"
               f"   must equal beta      (|diff| = {abs(diag['delta_star_coef']-diag['beta']):.2e})")
    out.append(f"#   theta  sqrt(U/(nu x)) = int f'(1-f') = {diag['theta_coef']:.10f}"
               f"   must equal 2 f''(0) = {2*diag['fpp0']:.10f}"
               f"   (|diff| = {abs(diag['theta_coef']-2*diag['fpp0']):.2e})")
    out.append(f"#   eta_99 (f' = 0.99)               = {diag['eta99']:.6f}"
               f"   textbook ~{ETA99_PUBLISHED:g} [White eq. 4-45]")
    out.append("#")
    out.append("# Derived reference coefficients used by the gate:")
    out.append(f"#   C_f sqrt(Re_x)        = 2 f''(0) = {2*diag['fpp0']:.9f}")
    out.append(f"#   delta_99 sqrt(Re_x)/x = eta_99   = {diag['eta99']:.9f}")
    out.append(f"#   delta*   sqrt(Re_x)/x            = {diag['delta_star_coef']:.9f}")
    out.append(f"#   theta    sqrt(Re_x)/x            = {diag['theta_coef']:.9f}")
    out.append("#")
    out.append("# eta,f,fp,fpp")
    return out


def check_published(diag):
    """Hard assertions: if any of these trip, the table is not the Blasius solution."""
    fails = []

    def chk(name, got, want, rtol):
        if want == 0.0:
            ok = abs(got) <= rtol
        else:
            ok = abs(got - want) / abs(want) <= rtol
        if not ok:
            fails.append(f"{name}: got {got!r}, want {want!r} (rtol {rtol:g})")

    # Two independent numerical routes to f''(0) must agree to RK4 accuracy.
    chk("f''(0) shoot vs scaling route", diag["fpp0"], diag["fpp0_scaling_route"], 1e-10)
    # ... and both must reproduce the published high-precision constant.
    chk("f''(0) vs Boyd 2008", diag["fpp0"], FPP0_PUBLISHED, 1e-10)
    chk("beta vs Boyd 2008", diag["beta"], BETA_PUBLISHED, 1e-8)
    # Quadrature checks (analytic identities, independent of the published values).
    chk("int(1-f') vs beta", diag["delta_star_coef"], diag["beta"], 1e-8)
    chk("int f'(1-f') vs 2 f''(0)", diag["theta_coef"], 2.0 * diag["fpp0"], 1e-8)
    # eta_99 is only quoted to 3 figures in the textbooks, so this is a loose check.
    chk("eta_99 vs White 4-45", diag["eta99"], ETA99_PUBLISHED, 2e-3)
    if fails:
        raise SystemExit("blasius_reference.py cross-checks FAILED:\n  " + "\n  ".join(fails))


def write_csv(path, rows, diag):
    with open(path, "w") as fh:
        for line in report(diag):
            fh.write(line + "\n")
        for eta, f, fp, fpp in rows:
            fh.write(f"{eta:.4f},{f:.12f},{fp:.12f},{fpp:.12f}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="recompute and verify the committed CSV byte-for-byte")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, CSV_NAME)

    rows, diag = build()
    check_published(diag)
    for line in report(diag):
        print(line)

    if args.check:
        with open(path) as fh:
            old = fh.read()
        tmp = path + ".tmp"
        write_csv(tmp, rows, diag)
        with open(tmp) as fh:
            new = fh.read()
        os.remove(tmp)
        if old != new:
            print("MISMATCH: committed CSV differs from a fresh regeneration", file=sys.stderr)
            return 1
        print(f"OK: {CSV_NAME} matches a fresh regeneration")
        return 0

    write_csv(path, rows, diag)
    print(f"wrote {path} ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
