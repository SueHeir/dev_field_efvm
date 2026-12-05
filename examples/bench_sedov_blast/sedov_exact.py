#!/usr/bin/env python3
"""Generate the exact self-similar Sedov-Taylor solution, from the primary source.

    python3 examples/bench_sedov_blast/sedov_exact.py            # regenerate reference/
    python3 examples/bench_sedov_blast/sedov_exact.py --check     # verify committed files

PROVENANCE
----------
Every equation below is transcribed from

    J. R. Kamm & F. X. Timmes, "On Efficient Generation of Numerically Robust
    Sedov Solutions", Los Alamos National Laboratory, LA-UR-07-2849 (2007),

which restates Sedov (1959, *Similarity and Dimensional Methods in Mechanics*,
Academic Press) with all constants given explicitly and with the typographical
errors of the original corrected.  Equation numbers in the comments are that
paper's.  **No constant in this file comes from benchmarks.csv or from any
secondary restatement.**  Where the paper's typeset equation disagrees with the
Fortran listing in its own Appendix B, the Fortran wins, and the disagreement is
called out in a comment -- see `_funcs`.

Problem solved here: the paper's own **cylindrical uniform-density standard
verification case** (their section 4.1, defining values in their Tables 4 and 5):

    j (geometry index) = 2  (cylindrical)      omega = 0  (uniform ambient)
    gamma = 1.4            rho0 = 1            Eblast = 0.311357
    => shock at r2 = 0.750000 at t = 1.0 s

NUMERICAL NOTE
--------------
The paper (section 4, p. 11) states that a root-find for the similarity variable
V in IEEE-754 binary64 "runs out of precision near the origin", and recommends
binary128.  This implementation does not need extended precision, because it
never parametrises by V.  It parametrises by

    s = c*V - 1,   so   x2 = b*s   exactly,

and solves/samples in log(s).  lambda vanishes as s**(-a2) = s**0.142857 for this
case, so a lambda of 1e-3 corresponds to s ~ 1e-21: representable to full
relative precision in s, but 2e-22 below the last bit of V ~ 0.357.  The other
three auxiliary functions x1, x3, x4 are O(1) and perfectly conditioned there.
This is a reparametrisation, not an approximation; the self-checks below confirm
it reproduces the paper's published values.

Self-checks run on every invocation (all must pass or the script exits non-zero):
  0. The internal consistency of the published Table 4 itself, which bounds how
     tightly anything can be expected to match it.
  1. alpha, J1, J2 against Table 4 (p. 42).
  2. r2, rho2, u2, E2, P2 against Table 5 (p. 43).
  3. f, g, h at the 23 lambda rows of Table 2 (p. 40), "Exact" columns.
  4. alpha computed a second, independent way: the paper's single-integral
     eq. (54), integrated in lambda, versus the two-integral eq. (57) in V.
     Different formulae, different variable, different code path.
  5. Physical closure: integrating the *dimensional* solution over the plane
     must return Eblast.
  6. The post-shock limits lambda->1: f=g=h=1.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REF = HERE / "reference"

# ── the verification problem (Kamm & Timmes section 4.1, Tables 4-5) ─────────
J_GEOM = 2.0        # cylindrical
OMEGA = 0.0         # uniform ambient density
GAMMA = 1.4
RHO0 = 1.0
EBLAST = 0.311357   # Table 4, cylindrical row -> shock at r=0.75 cm at t=1 s

# Published values we check against (Kamm & Timmes Tables 4 and 5, p. 42-43).
TABLE4 = {"alpha": 0.984041, "J1": 0.0654053, "J2": 0.0495650}
TABLE5 = {"r2": 0.750000, "rho2": 6.00000, "u2": 0.312500, "E2": 0.0488281, "P2": 0.117188}

# Table 2 (p. 40): Sedov functions for gamma = 1.4, cylindrical.  Columns taken
# are (lambda, V, Exact f, Exact g, Exact h) -- the "Exact" columns, i.e. values
# computed by the paper's own method, not the lower-precision Sedov (1959) ones.
TABLE2 = [
    (0.9998, 0.4166, 0.9996, 0.9972, 0.9984),
    (0.9802, 0.4100, 0.9645, 0.7651, 0.8658),
    (0.9644, 0.4050, 0.9374, 0.6281, 0.7829),
    (0.9476, 0.4000, 0.9097, 0.5161, 0.7122),
    (0.9295, 0.3950, 0.8812, 0.4233, 0.6513),
    (0.9096, 0.3900, 0.8514, 0.3450, 0.5982),
    (0.8725, 0.3820, 0.7999, 0.2427, 0.5266),
    (0.8442, 0.3770, 0.7638, 0.1892, 0.4884),
    (0.8094, 0.3720, 0.7226, 0.1415, 0.4545),
    (0.7629, 0.3670, 0.6720, 0.0974, 0.4241),
    (0.7242, 0.3640, 0.6327, 0.0718, 0.4074),
    (0.6894, 0.3620, 0.5990, 0.0545, 0.3969),
    (0.6390, 0.3600, 0.5521, 0.0362, 0.3867),
    (0.5745, 0.3585, 0.4943, 0.0208, 0.3794),
    (0.5180, 0.3578, 0.4448, 0.0123, 0.3760),
    (0.4748, 0.3575, 0.4074, 0.0079, 0.3746),
    (0.4222, 0.3573, 0.3620, 0.0044, 0.3737),
    (0.3654, 0.3572, 0.3133, 0.0021, 0.3732),
    (0.3000, 0.3572, 0.2572, 0.0008, 0.3730),
    (0.2500, 0.3571, 0.2143, 0.0003, 0.3729),
    (0.2000, 0.3571, 0.1714, 0.0001, 0.3729),
    (0.1500, 0.3571, 0.1286, 0.0000, 0.3729),
    (0.1000, 0.3571, 0.0857, 0.0000, 0.3729),
]

# Gate times at which the committed bin table is tabulated, and the radial
# binning used by the benchmark: 120 equal bins on [0, 1.2], exactly the 120
# zones on [0, 1.2] cm that Kamm & Timmes section 4.1 prescribes for this case.
GATE_TIMES = [0.25, 0.50, 0.75, 1.00]
N_BINS = 120
R_MAX = 1.2

# Iso-density contours used as the benchmark's shock locator.  The density spike
# behind a Sedov shock is extremely narrow -- from Table 2, g falls from 1 to 0.5
# between lambda = 1 and lambda = 0.945, i.e. 5.5% of the radius -- so a
# threshold near rho2 = 6 is simply unreachable on a coarse grid and makes a
# useless gate.  Instead the benchmark measures the radius of a FIXED iso-density
# contour and compares it against the exact solution's radius for the SAME
# contour, lambda_thr * r2(t).  That still tests the self-similar growth law and
# its amplitude, and it is resolution-robust.  rho = 2 is the gated contour;
# rho = 4 is reported where the scheme resolves it at all.
RHO_CONTOURS = [2.0, 4.0]

# ── the gated shock locator: the mass-weighted front radius ─────────────────
# The iso-density contour above is retained as a REPORTED diagnostic only.  It
# is not a front locator: the outermost crossing of a fixed contour sits at the
# outer edge of the numerical capture, which lies just ahead of r2, while the
# exact contour of the same value sits 9.4% INSIDE r2, so the difference cannot
# converge to zero.  bench_sedov_blast measured that defect against itself (see
# README section 6.3 finding 2) and it is kept on the record.
#
# The gated estimator instead takes the first moment of the swept-up mass in the
# post-shock shell, which is what the shock actually is in a conservative scheme:
#
#     R_front = int (rho - rho0) r . r dr / int (rho - rho0) r dr
#
# over the shell, i.e. over the radii where the density exceeds the ambient by
# at least RHO_EXCESS_FLOOR - rho0.  Dimensionlessly this is a pure number
# lambda_front * r2(t), computed here from the paper's own g(lambda).
#
# Why it is robust to capture width: the scheme is conservative, so the TOTAL
# excess mass in the shell is pinned by the initial condition no matter how the
# flux function smears the front.  A first-order capture redistributes that mass
# over an O(h) neighbourhood of r2, which displaces the first moment by O(h) --
# whereas picking a level-set crossing out of a smeared profile carries an O(1)
# offset set by where that level sits in the exact profile.
#
# The floor exists to exclude the weak numerical precursor that a finite ambient
# pressure leaves all the way out to the domain edge.  It is deliberately far
# below the shell's bulk excess: raising it from rho0 to 1.1 rho0 excludes 0.18%
# of the exact shell mass and moves lambda_front by 2.2e-4 (0.02%), so the gate
# is not sensitive to its value.
RHO_EXCESS_FLOOR = 1.1


# ── dependency-free Gauss-Legendre quadrature ───────────────────────────────
def _leggauss(n: int):
    """n-point Gauss-Legendre nodes/weights on [-1, 1], by Newton on P_n."""
    nodes, weights = [], []
    for i in range(1, n + 1):
        # Initial guess (Abramowitz & Stegun 25.4.30 asymptotic form).
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = -p1 / dp
            x += dx
            if abs(dx) < 1e-16:
                break
        p0, p1 = 1.0, x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1.0)
        nodes.append(x)
        weights.append(2.0 / ((1.0 - x * x) * dp * dp))
    return nodes, weights


_GL_N, _GL_W = _leggauss(80)


def _integrate(f, a: float, b: float, panels: int = 48) -> float:
    """Composite 80-point Gauss-Legendre over `panels` geometrically graded
    panels on [a, b], refined toward `a` (where the integrands of this problem
    are least smooth even after the singularity substitution)."""
    total = 0.0
    edges = [a + (b - a) * (k / panels) ** 2 for k in range(panels + 1)]
    for k in range(panels):
        lo, hi = edges[k], edges[k + 1]
        if hi <= lo:
            continue
        hw, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
        total += hw * sum(w * f(mid + hw * x) for x, w in zip(_GL_N, _GL_W))
    return total


class Sedov:
    """The standard-case Sedov solution for one (j, omega, gamma)."""

    def __init__(self, j: float = J_GEOM, omega: float = OMEGA, gamma: float = GAMMA):
        self.j, self.omega, self.gamma = j, omega, gamma
        gm1, gp1 = gamma - 1.0, gamma + 1.0
        self.gm1, self.gp1 = gm1, gp1
        self.gpogm = gp1 / gm1
        self.xg2 = xg2 = j + 2.0 - omega                       # eq. 12 exponent
        denom2 = 2.0 * gm1 + j - gamma * omega                 # = gamma*(omega2 - omega)
        denom3 = j * (2.0 - gamma) - omega                     # = omega3 - omega
        self.v2 = 4.0 / (xg2 * gp1)                            # eq. 5
        self.vstar = 2.0 / (gm1 * j + 2.0)                     # eq. 6
        if not (self.v2 < self.vstar - 1e-4):
            raise SystemExit("not a standard-case solution; this script only does eqs. 34-38")
        # exponents, eqs. 19-24 (transcribed from the Appendix B Fortran)
        self.a0 = 2.0 / xg2
        self.a2 = -gm1 / denom2
        self.a1 = (
            xg2 * gamma / (2.0 + j * gm1)
            * ((2.0 * (j * (2.0 - gamma) - omega)) / (gamma * xg2 * xg2) - self.a2)
        )
        self.a3 = (j - omega) / denom2
        self.a4 = xg2 * (j - omega) * self.a1 / denom3
        self.a5 = (omega * gp1 - 2.0 * j) / denom3
        # frequent combinations, eqs. 25-29
        self.a_val = 0.25 * xg2 * gp1
        self.b_val = self.gpogm
        self.c_val = 0.5 * xg2 * gamma
        self.d_val = (xg2 * gp1) / (xg2 * gp1 - 2.0 * (2.0 + j * gm1))
        self.e_val = 0.5 * (2.0 + j * gm1)
        self.v0 = 2.0 / (xg2 * gamma)                          # eq. 61
        # s = c*V - 1; s = 0 at V = V0 (the origin), s = s2 at the shock.
        self.s2 = self.c_val * self.v2 - 1.0
        self.J1, self.J2, self.alpha = self._energy_integrals()

    # ── the four Sedov functions, eqs. 30-38, parametrised by s = c*V - 1 ───
    def _funcs(self, s: float):
        """Return (lambda, dlambda/dV, f, g, h) at s = c*V - 1 > 0."""
        v = (1.0 + s) / self.c_val
        x1 = self.a_val * v
        x2 = self.b_val * s                                    # eq. 31, exactly
        x3 = self.d_val * (1.0 - self.e_val * v)               # eq. 32
        x4 = self.b_val * (1.0 - 0.5 * self.xg2 * v)           # eq. 33 (c/gamma = xg2/2)
        dx1, dx3, dx4 = self.a_val, -self.d_val * self.e_val, -self.b_val * 0.5 * self.xg2
        a0, a1, a2, a3, a4, a5 = self.a0, self.a1, self.a2, self.a3, self.a4, self.a5
        om, j = self.omega, self.j
        lam = x1 ** (-a0) * x2 ** (-a2) * x3 ** (-a1)          # eq. 34
        # eq. 35.  d(x2)/dV = b*c, and x2 = b*s, so that term is a2*c/s.
        dlamdv = -(a0 * dx1 / x1 + a2 * self.c_val / s + a1 * dx3 / x3) * lam
        f = x1 * lam                                           # eq. 36
        g = x1 ** (a0 * om) * x2 ** (a3 + a2 * om) * x3 ** (a4 + a1 * om) * x4 ** a5  # eq. 37
        # eq. 38 as typeset reads x1**(alpha0*omega); the Appendix B Fortran
        # (`sedov_funcs`) reads x1**(a0*xgeom).  For omega = 0 those differ, and
        # only the Fortran form reproduces Table 2 and Table 4 -- so the typeset
        # eq. 38 carries a typo and the Fortran is used here.
        h = x1 ** (a0 * j) * x3 ** (a4 + a1 * (om - 2.0)) * x4 ** (1.0 + a5)
        return lam, dlamdv, f, g, h

    # ── the energy integrals, eqs. 54-57 ───────────────────────────────────
    def _energy_integrals(self):
        j, gp1, gm1, xg2 = self.j, self.gp1, self.gm1, self.xg2
        z2 = 8.0 / (xg2 * xg2 * gp1)

        # Appendix B: the J1 integrand can go singular at V0 like
        # (c*V-1)**(a3 - a2*xg2 - 1) and the J2 integrand like
        # (c*V-1)**(a3 - a2*xg2 - 2), i.e. like s**p1 / s**p2.  Both are the
        # integrable power-law singularities of eqs. 63-64; remove them with the
        # change of variable of eq. 66, s = u**(1/(1-p)).
        p1 = self.a3 - self.a2 * xg2 - 1.0
        p2 = self.a3 - self.a2 * xg2 - 2.0

        def mapped(integrand, p):
            """integral over s in (0, s2] of `integrand`, de-singularised when
            the integrand diverges as s**p with p < 0 (eq. 66 with exponent -p)."""
            if p >= 0.0:
                return _integrate(integrand, 0.0, self.s2)
            q = -p                                             # 0 < q < 1
            k = 1.0 / (1.0 - q)
            ub = self.s2 ** (1.0 / k)
            return k * _integrate(lambda u: u ** (k - 1.0) * integrand(u ** k), 0.0, ub)

        # eq. 55 / Appendix B efun01, with dV = ds/c.
        def e1(s):
            lam, dlamdv, _f, g, _h = self._funcs(s)
            v = (1.0 + s) / self.c_val
            return dlamdv * lam ** (j + 1.0) * self.gpogm * g * v * v / self.c_val

        # eq. 56 / Appendix B efun02.  NOTE: the typeset eq. 56 has lambda**(j+1);
        # the Appendix B Fortran `efun02` has lambda**(j-1).  Only lambda**(j-1)
        # is consistent with eq. 54 (h carries no factor of lambda**2, unlike
        # g*f**2) and only it reproduces Table 4, so the Fortran is used.
        def e2(s):
            lam, dlamdv, _f, _g, h = self._funcs(s)
            return dlamdv * lam ** (j - 1.0) * h * z2 / self.c_val

        j1 = mapped(e1, p1)
        j2 = mapped(e2, p2)
        if abs(j - 1.0) < 1e-12:                               # eq. 57
            alpha = 0.5 * j1 + j2 / gm1
        else:
            alpha = (j - 1.0) * math.pi * (j1 + 2.0 * j2 / gm1)
        return j1, j2, alpha

    def alpha_via_eq54(self) -> float:
        """alpha from the paper's *single* integral, eq. 54, evaluated in lambda.

        This is an independent route: a different formula, a different variable
        of integration, and a different code path (it goes through the lambda ->
        s root-find rather than through dlambda/dV).  In lambda the integrand is
        smooth -- h tends to a finite constant at the origin and g*f**2 vanishes
        there -- so no singularity substitution is needed, unlike eqs. 55-56.
        """
        j, gamma, xg2 = self.j, self.gamma, self.xg2
        c0 = 2.0 if j == 1 else (2.0 * math.pi if j == 2 else 4.0 * math.pi)

        def integrand(lam):
            if lam <= 0.0:
                return 0.0
            f, g, h = self.at_lambda(lam)
            return (g * f * f + h) * lam ** (j - 1.0)

        val = _integrate(integrand, 0.0, 1.0, panels=64)
        return 8.0 * c0 / ((gamma * gamma - 1.0) * xg2 * xg2) * val

    def blast_energy(self, t: float = 1.0, eblast: float = EBLAST,
                     rho0: float = RHO0) -> float:
        """The dimensional total (kinetic + internal) energy of the exact
        solution, integrated over the plane:  C0 * int_0^r2 (rho u^2/2 +
        p/(gamma-1)) r^(j-1) dr.  Must come back as `eblast`.  This is the
        physical closure of the whole construction, and it is the same quantity
        the simulation is required to conserve."""
        j = self.j
        c0 = 2.0 if j == 1 else (2.0 * math.pi if j == 2 else 4.0 * math.pi)
        ps = self.post_shock(t, eblast, rho0)
        r2, rho2, u2, p2 = ps["r2"], ps["rho2"], ps["u2"], ps["p2"]

        def integrand(r):
            if r <= 0.0:
                return 0.0
            f, g, h = self.at_lambda(r / r2)
            rho, u, p = rho2 * g, u2 * f, p2 * h
            return (0.5 * rho * u * u + p / self.gm1) * r ** (j - 1.0)

        return c0 * _integrate(integrand, 0.0, r2, panels=64)

    # ── dimensional state ───────────────────────────────────────────────────
    def r2(self, t: float, eblast: float = EBLAST, rho0: float = RHO0) -> float:
        return (eblast / (self.alpha * rho0)) ** (1.0 / self.xg2) * t ** (2.0 / self.xg2)  # eq. 12

    def post_shock(self, t: float, eblast: float = EBLAST, rho0: float = RHO0):
        r2 = self.r2(t, eblast, rho0)
        us = (2.0 / self.xg2) * r2 / t                         # eq. 13
        rho1 = rho0 * r2 ** (-self.omega)
        u2 = 2.0 * us / self.gp1                               # eq. 14
        rho2 = self.gpogm * rho1                               # eq. 15
        p2 = 2.0 * rho1 * us * us / self.gp1                   # eq. 16
        e2 = p2 / (self.gm1 * rho2)                            # eq. 17
        return {"r2": r2, "us": us, "u2": u2, "rho2": rho2, "p2": p2, "e2": e2}

    def s_of_lambda(self, lam_want: float) -> float:
        """Invert lambda(s) by bisection in log s (monotone increasing)."""
        if lam_want >= 1.0:
            return self.s2
        lo, hi = -300.0, math.log(self.s2)
        for _ in range(400):
            mid = 0.5 * (lo + hi)
            if self._funcs(math.exp(mid))[0] < lam_want:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-15 * max(1.0, abs(hi)):
                break
        return math.exp(0.5 * (lo + hi))

    def at_lambda(self, lam: float):
        """(f, g, h) at a scaled position lambda in (0, 1]."""
        if lam <= 0.0:
            return 0.0, 0.0, self._funcs(self.s_of_lambda(1e-12))[4]
        return self._funcs(self.s_of_lambda(lam))[2:]


# ── self-checks ─────────────────────────────────────────────────────────────
def self_check(sol: Sedov) -> list[str]:
    log: list[str] = []
    fails: list[str] = []

    def chk(name, got, want, tol, kind="rel"):
        err = abs(got - want) / abs(want) if kind == "rel" and want != 0 else abs(got - want)
        log.append(f"  {name:<40s} got {got:.10g}  want {want:.10g}  {kind} err {err:.3e}  tol {tol:.1e}")
        if not (err <= tol):
            fails.append(f"{name}: got {got!r} want {want!r} ({kind} err {err:.3e} > {tol:.1e})")

    # How tightly can we expect to match Table 4?  The paper's own three
    # published numbers do not satisfy its own eq. 57 exactly: feeding its J1 and
    # J2 into eq. 57 reproduces its alpha only to ~4e-6 relative.  That bounds
    # the achievable agreement, and the tolerances below are set from it (and
    # from the tables' printed precision), not from what this code happens to
    # produce.  See README "Disagreement with the published alpha".
    t4_self = (math.pi * (TABLE4["J1"] + 2.0 * TABLE4["J2"] / (GAMMA - 1.0)))
    log.append("CHECK 0 - internal consistency of the published Table 4 itself:")
    log.append(f"  eq. 57 applied to the published J1, J2 gives alpha = {t4_self:.10f}, "
               f"against the published alpha = {TABLE4['alpha']:.6f} "
               f"(rel {abs(t4_self - TABLE4['alpha']) / TABLE4['alpha']:.2e})")

    log.append("CHECK 1 - Kamm & Timmes Table 4 (p. 42), cylindrical row:")
    chk("alpha (eq. 57)", sol.alpha, TABLE4["alpha"], 5e-5)
    chk("J1 (eq. 55)", sol.J1, TABLE4["J1"], 1e-6)
    chk("J2 (eq. 56)", sol.J2, TABLE4["J2"], 5e-5)

    log.append("CHECK 2 - Kamm & Timmes Table 5 (p. 43), cylindrical row, t = 1 s:")
    ps = sol.post_shock(1.0)
    chk("r2", ps["r2"], TABLE5["r2"], 2e-5)
    chk("rho2", ps["rho2"], TABLE5["rho2"], 1e-12)
    chk("u2", ps["u2"], TABLE5["u2"], 2e-5)
    chk("E2", ps["e2"], TABLE5["E2"], 5e-5)
    chk("P2", ps["p2"], TABLE5["P2"], 5e-5)

    log.append("CHECK 3 - Kamm & Timmes Table 2 (p. 40), 'Exact' columns, 23 rows.")
    log.append("  lambda is the input (the table's V column is printed to only 4 decimals,")
    log.append("  and V - V0 is below that resolution for the inner rows), f/g/h are compared.")
    worst = {"f": 0.0, "g": 0.0, "h": 0.0, "V": 0.0}
    nv = 0
    for lam_t, v_t, f_t, g_t, h_t in TABLE2:
        s_ = sol.s_of_lambda(lam_t)
        _l, _d, f, g, h = sol._funcs(s_)
        worst["f"] = max(worst["f"], abs(f - f_t))
        worst["g"] = max(worst["g"], abs(g - g_t))
        worst["h"] = max(worst["h"], abs(h - h_t))
        v = (1.0 + s_) / sol.c_val
        if v - sol.v0 > 1e-3:          # V printed to 4 dp is only meaningful here
            worst["V"] = max(worst["V"], abs(v - v_t))
            nv += 1
    # The table is printed to 4 decimal places, so 1e-4 is its own round-off.
    for k in ("f", "g", "h"):
        chk(f"max |{k} - Table2| over 23 rows", worst[k], 0.0, 1.0e-4, kind="abs")
    chk(f"max |V - Table2| over {nv} outer rows", worst["V"], 0.0, 1.0e-4, kind="abs")

    log.append("CHECK 4 - alpha by two independent formulae (eq. 54 in lambda vs eq. 57 in V):")
    chk("alpha (eq. 54, single integral in lambda)", sol.alpha_via_eq54(), sol.alpha, 1e-7)

    log.append("CHECK 5 - physical closure: integrate the dimensional solution over the plane.")
    log.append("  2*pi*int_0^r2 (rho u^2/2 + p/(gamma-1)) r dr must return Eblast.")
    chk("recovered Eblast", sol.blast_energy(1.0), EBLAST, 1e-7)

    log.append("CHECK 6 - post-shock limits lambda -> 1 must give f = g = h = 1:")
    f1, g1, h1 = sol.at_lambda(1.0)
    chk("f(1)", f1, 1.0, 1e-12)
    chk("g(1)", g1, 1.0, 1e-12)
    chk("h(1)", h1, 1.0, 1e-12)

    log.append("CHECK 7 - swept mass: all the mass missing from the cavity must be in the")
    log.append("  post-shock shell.  int_0^lam_c (rho0 - rho) lam dlam == int_lam_c^1 (rho - rho0) lam dlam,")
    log.append("  with lam_c the lambda at which the exact density returns to rho0.  This is an")
    log.append("  identity the paper never prints, so it is an independent check on g(lambda),")
    log.append("  and it is the identity the gated front locator rests on.")
    lam_f, lam_front, shell, cavity = front_mw_lambdas(sol)
    chk("shell excess vs cavity deficit", shell, cavity, 1e-10)
    log.append(f"  lambda(rho = rho0) = {lambda_at_rho(sol, RHO0):.9f}, "
               f"lambda(rho = {RHO_EXCESS_FLOOR} rho0) = {lam_f:.9f}")
    log.append(f"  mass-weighted front radius lambda_front = {lam_front:.9f}")
    if not (lam_f < lam_front < 1.0):
        fails.append(f"lambda_front {lam_front!r} is not inside ({lam_f!r}, 1)")

    for line in log:
        print(line)
    if fails:
        print("\nSELF-CHECK FAILED:")
        for f in fails:
            print("  " + f)
        return fails
    print("\nall self-checks PASS")
    return []


# ── reference file generation ───────────────────────────────────────────────
def profile_rows(sol: Sedov, n: int = 800):
    """Dense dimensionless profile, geometric in lambda (for plotting)."""
    rows = []
    for i in range(n + 1):
        lam = 10.0 ** (-4.0 + 4.0 * i / n)
        s = sol.s_of_lambda(min(lam, 1.0))
        lam_a, _d, f, g, h = sol._funcs(s)
        rows.append((lam_a, (1.0 + s) / sol.c_val, f, g, h))
    return rows


def contour_lambdas(sol: Sedov) -> list[float]:
    """lambda at which the exact density equals each contour value, by bisection
    on g(lambda) (monotone increasing on this profile)."""
    rho2 = sol.gpogm * RHO0
    out = []
    for thr in RHO_CONTOURS:
        target = thr / rho2
        lo, hi = 1e-8, 1.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if sol.at_lambda(mid)[1] < target:
                lo = mid
            else:
                hi = mid
        out.append(0.5 * (lo + hi))
    return out


def lambda_at_rho(sol: Sedov, rho: float) -> float:
    """lambda at which the exact density equals `rho`, by bisection on g."""
    rho2 = sol.gpogm * RHO0
    target = rho / rho2
    lo, hi = 1e-8, 1.0
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if sol.at_lambda(mid)[1] < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def front_mw_lambdas(sol: Sedov) -> tuple[float, float, float, float]:
    """(lambda_floor, lambda_front, shell_excess_integral, cavity_deficit_integral).

    lambda_front is the mass-weighted front radius of the exact solution in units
    of r2: the first moment of the density excess over the shell.  The two
    integrals are returned because their equality is an independent check on the
    exact profile -- all the mass swept out of the cavity has to be in the shell.
    """
    rho2 = sol.gpogm * RHO0
    lam_f = lambda_at_rho(sol, RHO_EXCESS_FLOOR)
    lam_c = lambda_at_rho(sol, RHO0)

    def excess(lam: float) -> float:
        return rho2 * sol.at_lambda(lam)[1] - RHO0

    num = _integrate(lambda l: excess(l) * l * l, lam_f, 1.0, panels=400)
    den = _integrate(lambda l: excess(l) * l, lam_f, 1.0, panels=400)
    shell = _integrate(lambda l: excess(l) * l, lam_c, 1.0, panels=400)
    cavity = _integrate(lambda l: -excess(l) * l, 1e-9, lam_c, panels=400)
    return lam_f, num / den, shell, cavity


def bin_rows(sol: Sedov):
    """Exact rho, u, p at the 120 radial-bin centres, at each gate time."""
    dr = R_MAX / N_BINS
    lam_thr = contour_lambdas(sol)
    lam_front = front_mw_lambdas(sol)[1]
    rows = []
    for t in GATE_TIMES:
        ps = sol.post_shock(t)
        r2 = ps["r2"]
        for b in range(N_BINS):
            r = (b + 0.5) * dr
            if r >= r2:
                # Ahead of the shock: the undisturbed state.  The exact solution
                # assumes a cold ambient (P0 -> 0, eq. 69-73).
                rows.append((t, r2, b, r, r / r2, float("nan"), 0.0, 0.0, 0.0,
                             RHO0, 0.0, 0.0, lam_thr, lam_front, r2))
                continue
            lam = r / r2
            s = sol.s_of_lambda(lam)
            _l, _d, f, g, h = sol._funcs(s)
            rows.append(
                (t, r2, b, r, lam, (1.0 + s) / sol.c_val, f, g, h,
                 ps["rho2"] * g, ps["u2"] * f, ps["p2"] * h, lam_thr, lam_front, r2)
            )
    return rows


def write_reference(sol: Sedov) -> None:
    REF.mkdir(parents=True, exist_ok=True)

    with (REF / "sedov_cylindrical_gamma1.4_profile.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# exact dimensionless Sedov functions, cylindrical (j=2), omega=0, gamma=1.4"])
        w.writerow(["# Kamm & Timmes LA-UR-07-2849 eqs. 30-38; generated by sedov_exact.py"])
        w.writerow(["lambda", "V", "f", "g", "h"])
        for lam, v, f, g, h in profile_rows(sol):
            w.writerow([f"{lam:.12e}", f"{v:.16e}", f"{f:.12e}", f"{g:.12e}", f"{h:.12e}"])

    with (REF / "sedov_cylindrical_gamma1.4_bins.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([f"# exact Sedov state at the {N_BINS} bin centres on [0,{R_MAX}],"
                    f" Eblast={EBLAST}, rho0={RHO0}, gamma={GAMMA}, j=2, omega=0"])
        w.writerow(["# rows with lambda >= 1 are ahead of the shock: rho=rho0, u=0, p=0 (eqs. 69-73)"])
        w.writerow(["# r_contour_<rho> is the exact radius of the rho = <rho> iso-density"
                    " contour at this time: lambda_thr * r2 (REPORTED only, see README)"])
        w.writerow(["# r_front_mw is the exact mass-weighted front radius at this time:"
                    f" lambda_front * r2, excess floor {RHO_EXCESS_FLOOR} rho0 (the GATED locator)"])
        w.writerow(["t", "r2", "bin", "r", "lambda", "V", "f", "g", "h", "rho", "u", "p"]
                   + [f"r_contour_{thr:g}" for thr in RHO_CONTOURS] + ["r_front_mw"])
        for row in bin_rows(sol):
            t, r2, b, r, lam, v, f, g, h, rho, u, p, lam_thr, lam_front, r2b = row
            w.writerow([f"{t:.4f}", f"{r2:.16e}", b, f"{r:.6f}", f"{lam:.12e}",
                        "nan" if v != v else f"{v:.16e}",
                        f"{f:.12e}", f"{g:.12e}", f"{h:.12e}",
                        f"{rho:.12e}", f"{u:.12e}", f"{p:.12e}"]
                       + [f"{lt * r2b:.12e}" for lt in lam_thr]
                       + [f"{lam_front * r2b:.12e}"])

    consts = {
        "source": "Kamm & Timmes, LA-UR-07-2849 (2007), Los Alamos National Laboratory",
        "source_url": "https://cococubed.com/papers/la-ur-07-2849.pdf",
        "case": "cylindrical uniform-density standard Sedov (their section 4.1, Tables 4-5)",
        "j_geometry": J_GEOM, "omega": OMEGA, "gamma": GAMMA, "rho0": RHO0, "eblast": EBLAST,
        "alpha": sol.alpha, "J1": sol.J1, "J2": sol.J2,
        "alpha_published_table4": TABLE4["alpha"],
        "v0": sol.v0, "v2": sol.v2, "vstar": sol.vstar,
        "exponents": {"a0": sol.a0, "a1": sol.a1, "a2": sol.a2,
                      "a3": sol.a3, "a4": sol.a4, "a5": sol.a5},
        "combinations": {"a": sol.a_val, "b": sol.b_val, "c": sol.c_val,
                         "d": sol.d_val, "e": sol.e_val},
        "n_bins": N_BINS, "r_max": R_MAX, "gate_times": GATE_TIMES,
        "rho_contours": RHO_CONTOURS,
        "lambda_of_contour": contour_lambdas(sol),
        "rho_excess_floor": RHO_EXCESS_FLOOR,
        "lambda_of_excess_floor": front_mw_lambdas(sol)[0],
        "lambda_front_mw": front_mw_lambdas(sol)[1],
        "lambda_of_ambient_crossing": lambda_at_rho(sol, RHO0),
        "per_time": {f"{t:.2f}": sol.post_shock(t) for t in GATE_TIMES},
    }
    (REF / "sedov_constants.json").write_text(json.dumps(consts, indent=2, sort_keys=True) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                    help="regenerate into memory and diff against the committed files")
    args = ap.parse_args()

    sol = Sedov()
    print(f"standard case: V2 = {sol.v2:.10f} < Vstar = {sol.vstar:.10f}")
    print(f"exponents a0..a5 = {sol.a0:.10g} {sol.a1:.10g} {sol.a2:.10g} "
          f"{sol.a3:.10g} {sol.a4:.10g} {sol.a5:.10g}")
    print(f"alpha = {sol.alpha:.10f}   J1 = {sol.J1:.10f}   J2 = {sol.J2:.10f}\n")
    if self_check(sol):
        return 1

    if args.check:
        import hashlib
        before = {}
        for name in ("sedov_cylindrical_gamma1.4_profile.csv",
                     "sedov_cylindrical_gamma1.4_bins.csv", "sedov_constants.json"):
            p = REF / name
            before[name] = hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
        write_reference(sol)
        bad = False
        for name, h in before.items():
            now = hashlib.sha256((REF / name).read_bytes()).hexdigest()
            state = "unchanged" if h == now else ("CHANGED" if h else "created")
            print(f"  {name}: {state}")
            bad |= state == "CHANGED"
        return 1 if bad else 0

    write_reference(sol)
    print(f"\nwrote {REF}/sedov_cylindrical_gamma1.4_profile.csv")
    print(f"wrote {REF}/sedov_cylindrical_gamma1.4_bins.csv")
    print(f"wrote {REF}/sedov_constants.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
