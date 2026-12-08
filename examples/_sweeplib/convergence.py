#!/usr/bin/env python3
"""Did it converge, and at what order? -- the sweep-side half.

Every ``examples/bench_*/sweep.py`` that fits a refinement ladder was asking
the same three questions, and answering them in its own hand-written code:

1. **Compare a fine field against a coarse one** with no interpolation error of
   its own -- :func:`restrict`.
2. **Reduce the difference to one number** -- :func:`l1_error` (``sum|a-b|*dx``,
   an L1 norm over the domain) or :func:`frac_error` (``(1/N) sum|a-b|``,
   Woodward & Colella's fractional error, which is the same thing divided by the
   domain length).
3. **Fit an exponent through the ladder** -- :func:`log_log_slope`, and
   :func:`fitted_order` which is the same fit against cell count ``N`` with the
   sign flipped so a converging ladder reports a positive order.

And one question only ``bench_stokes_first`` was asking, whose absence was the
documented cause of that benchmark's gate-2 FAIL:

4. **Is the ladder still measuring the scheme at all?** -- :func:`screen_rungs`.

Provenance
----------
========================  =====================================================
here                      harvested from
========================  =====================================================
:func:`restrict`          ``bench_shu_osher``'s ``restrict`` and
                          ``bench_blast_waves``'s ``block_average`` -- the same
                          three lines under two names, in both Rust and Python
:func:`l1_error`          ``bench_shu_osher.sweep``
:func:`frac_error`        ``bench_blast_waves.sweep``
:func:`fitted_order`      ``bench_shu_osher.sweep``, ``bench_blast_waves.sweep``,
                          ``bench_cfl_consistency.sweep``,
                          ``bench_riemann_suite.sweep`` -- four copies
:func:`log_log_slope`     ``bench_low_mach``'s Rust ``log_log_slope``, with its
                          planted-exponent unit test
:func:`fit_slope`         ``bench_stokes_first.sweep`` (an alias for
                          :func:`log_log_slope`; the name is kept so the
                          switch-over is a one-line import)
:func:`screen_rungs`      ``bench_stokes_first.sweep``, with its three
                          ``BAND_TIME_*`` constants
========================  =====================================================

The Rust mirror is ``crates/field_efvm_diag/src/convergence.rs``, called by the
benchmark binaries themselves. The two are deliberately **separate
implementations of one written-down rule** -- that independence is the
cross-check ``bench_shu_osher`` ("independent Python recomputation agrees with
the Rust gate") and ``bench_stokes_first`` both rely on, and merging them into
one would delete the cross-check rather than strengthen it. They must still
stay in step, so each ships the same three ladder tests: a planted exponent, a
saturated ladder that is discarded, and a stalled ladder above the floor that
FAILs.

No dependencies
---------------
Pure standard library, on purpose. Every function takes any sequence of floats
-- a ``list``, a ``numpy`` array, a ``tuple`` -- and returns plain ``float`` or
``list[float]``, so a sweep that has numpy and a unit test that does not can
both call it. (``~/.venvs/bench`` has numpy; the system ``python3`` on
elizabeth-hpc does not.) :func:`restrict` returns a list rather than an
ndarray; wrap it in ``np.asarray`` if you need array arithmetic downstream.

The one numerical choice made here
----------------------------------
The harvested fits were written three ways: the normal-equation form
``(m*Sxy - Sx*Sy)/(m*Sxx - Sx*Sx)`` (``bench_cfl_consistency``, and the Rust
side of ``bench_shu_osher``, ``bench_blast_waves``, ``bench_low_mach``),
``numpy.polyfit`` (the Python side of ``bench_shu_osher``,
``bench_blast_waves``, ``bench_riemann_suite``), and the mean-centred form
(``bench_stokes_first``'s ``fit_slope``). They are one estimator and differ only
in round-off, but the centred form is the conditioned one: the normal-equation
numerator is a difference of two large nearly-equal products, and ``log N``
over a ladder is a short span far from zero -- exactly where that cancellation
bites.

This module uses the **centred** form, as does the Rust side. The affected
benchmarks' committed orders were re-derived from their committed records with
it and agree to every published digit; see
``docs/migrations/verification-convergence-2026-12-05.md``.

One further difference from the Rust mirror is deliberate: every reduction here
uses :func:`math.fsum` (exactly rounded) where the Rust side uses a naive
running sum. That makes the Python recomputation strictly the more accurate of
the two, which is the right asymmetry for a cross-check -- the independent
check should not be the noisier instrument. It also means the two mirrors agree
to round-off rather than bit for bit, which is all a cross-check can honestly
claim of two implementations.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Iterable, Sequence

__all__ = [
    "restrict",
    "l1_error",
    "frac_error",
    "log_log_slope",
    "fit_slope",
    "fitted_order",
    "NOISE_FLOOR",
    "RATIO_MIN",
    "MIN_RUNGS",
    "RungScreen",
    "RungScan",
    "screen_rungs",
]


# ── 1. exact conservative restriction ────────────────────────────────────────
def restrict(fine: Sequence[float], n_coarse: int) -> list[float]:
    """Conservative block average of a fine uniform field onto a coarse one.

    Coarse cell ``i`` is the arithmetic mean of the ``k = len(fine)//n_coarse``
    fine cells it contains.

    **The divisibility precondition is the point, not an inconvenience.**
    ``len(fine)`` must be an exact multiple of ``n_coarse``. On uniform grids
    with an integer refinement ratio the block average *is* the cell average of
    the fine solution over the coarse cell, so comparing a ladder level against
    a restricted reference introduces **no interpolation error at all** -- and
    any interpolating restriction would inject an error of its own order into a
    measurement whose entire purpose is to resolve the order. It is also
    conservative: the coarse field carries the same total as the fine one, to
    round-off.

    That is why ``bench_shu_osher`` and ``bench_blast_waves`` both choose
    ladders that are powers of two times a base (200, 400, 800, 1600, 3200,
    6400), and it is Woodward & Colella's own "appropriate average over values
    from the special 3096-zone run" (JCP 54 (1984) 115, p. 143).

    Raises
    ------
    ValueError
        If ``n_coarse`` is not positive, or does not divide ``len(fine)``. A
        silent fallback here would turn a grid-setup mistake into a convergence
        result.
    """
    f = [float(v) for v in fine]
    if n_coarse <= 0:
        raise ValueError(f"cannot restrict {len(f)} fine cells onto {n_coarse} coarse cells")
    if len(f) % n_coarse != 0:
        raise ValueError(
            f"reference grid {len(f)} is not an integer multiple of the coarse grid "
            f"{n_coarse} (remainder {len(f) % n_coarse}); an exact block average is the "
            f"only restriction that adds no error of its own to an order measurement, "
            f"so pick ladder levels that divide the reference"
        )
    k = len(f) // n_coarse
    return [math.fsum(f[i * k:(i + 1) * k]) / k for i in range(n_coarse)]


# ── 2. the two error norms ───────────────────────────────────────────────────
def l1_error(a: Sequence[float], b: Sequence[float], dx: float) -> float:
    """L1 error between two fields on the same grid: ``sum_i |a_i - b_i| * dx``.

    A norm over the domain, so it is comparable between resolutions without
    rescaling -- which is what makes its ladder slope an order.

    Raises
    ------
    ValueError
        If the fields have different lengths. Comparing a ladder level against
        a reference of a different size is the mistake :func:`restrict` exists
        to prevent, and truncating to the shorter one would hide it.
    """
    pa, pb = [float(v) for v in a], [float(v) for v in b]
    if len(pa) != len(pb):
        raise ValueError(f"l1_error on fields of different length: {len(pa)} vs {len(pb)}")
    return math.fsum(abs(p - q) for p, q in zip(pa, pb)) * dx


def frac_error(a: Sequence[float], b: Sequence[float]) -> float:
    """Woodward & Colella's fractional error ``eps = (1/N) sum_i |a_i - b_i|``.

    JCP 54 (1984) 115, p. 143. This is :func:`l1_error` divided by the domain
    length; it is written as ``sum / N`` rather than as ``l1_error(a, b, 1/N)``
    because on a unit domain those differ in the last bit, and
    ``bench_blast_waves`` compares its epsilon against digits transcribed from
    the paper's Table I.
    """
    pa, pb = [float(v) for v in a], [float(v) for v in b]
    if len(pa) != len(pb):
        raise ValueError(f"frac_error on fields of different length: {len(pa)} vs {len(pb)}")
    if not pa:
        raise ValueError("frac_error on an empty field")
    return math.fsum(abs(p - q) for p, q in zip(pa, pb)) / len(pa)


# ── 3. the log-log fit ───────────────────────────────────────────────────────
def log_log_slope(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Least-squares slope of ``log y`` against ``log x`` -- the ``p`` in ``y ~ C x^p``.

    Mean-centred; see the module docstring for why that form rather than the
    normal equations.

    Raises
    ------
    ValueError
        If the series differ in length, if there are fewer than two points, if
        any value is not strictly positive and finite, or if every ``x`` is the
        same. A non-positive error is not a small error -- it is a measurement
        that did not happen (two identical fields, a sign bug, a zero ``dx``) --
        and ``log`` of it would poison the fit with a value that reads
        downstream as a spectacular order.
    """
    px, py = [float(v) for v in xs], [float(v) for v in ys]
    if len(px) != len(py):
        raise ValueError(f"log_log_slope on series of different length: {len(px)} vs {len(py)}")
    if len(px) < 2:
        raise ValueError(f"log_log_slope needs at least two points, got {len(px)}")
    for v in px + py:
        if not (v > 0.0) or not math.isfinite(v):
            raise ValueError(
                f"log_log_slope needs strictly positive finite values, got {v!r}; a zero "
                f"or negative entry means the measurement failed, not that it was very "
                f"accurate"
            )
    lx = [math.log(v) for v in px]
    ly = [math.log(v) for v in py]
    n = len(lx)
    mx = math.fsum(lx) / n
    my = math.fsum(ly) / n
    num = math.fsum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = math.fsum((a - mx) * (a - mx) for a in lx)
    if not den > 0.0:
        raise ValueError("log_log_slope needs at least two distinct x values")
    return num / den


#: ``bench_stokes_first``'s name for :func:`log_log_slope`. Kept so switching
#: that benchmark over is an import rather than a rewrite.
fit_slope = log_log_slope


def fitted_order(ns: Iterable[float], errs: Sequence[float]) -> float:
    """Observed order from a refinement ladder: the slope of ``-log(err)`` against ``log(N)``.

    Sign convention: a ladder whose error falls as the grid refines reports a
    **positive** order, so this is exactly ``-log_log_slope(ns, errs)``. Use
    :func:`log_log_slope` directly when the abscissa is a mesh *spacing* or a
    time step (the error falls as it shrinks, so the slope is already positive)
    or a physical parameter such as a Mach number.
    """
    return -log_log_slope([float(n) for n in ns], errs)


# ── 4. the per-rung ladder screen ────────────────────────────────────────────
#: Default per-rung noise floor: every retained consecutive difference must
#: exceed this. ``bench_stokes_first``'s declared value (its README 4.2), for a
#: field normalised to O(1) in f64.
NOISE_FLOOR = 1.0e-12

#: Default minimum decay per rung. **Re-derive this for your own band** -- see
#: :class:`RungScreen`.
RATIO_MIN = 4.0

#: Default minimum number of surviving rungs before an order is reported at all.
MIN_RUNGS = 3


@dataclass(frozen=True)
class RungScreen:
    """The declared thresholds of the per-rung screen.

    ``ratio_min`` is not a universal constant. ``bench_stokes_first`` uses
    ``4.0`` because its ladder refines ``dt`` by a factor of two and its pass
    band for SSP-RK3 is ``[2.70, 3.30]``: ``2**2 = 4`` is a *local order 2*,
    strictly outside that band, so a rung can survive the screen and still fail
    the gate. That is the property that makes the screen honest -- it cannot
    manufacture a pass. A benchmark with a different refinement factor, or a
    band that reaches below order 2, must re-derive its own ``ratio_min`` the
    same way. Inheriting ``4.0`` into a ladder whose band is ``[1.70, 2.30]``
    would discard rungs that are passing.
    """

    noise_floor: float = NOISE_FLOOR
    ratio_min: float = RATIO_MIN
    min_rungs: int = MIN_RUNGS


@dataclass
class RungScan:
    """What :func:`screen_rungs` found.

    ``verdict`` is one of three *different instructions to the caller*, and
    keeping them apart is the entire purpose of this type:

    ``"fit"``
        ``n_kept >= min_rungs`` rungs survive. Fit the order over
        ``diffs[:n_kept]``.
    ``"stall"``
        The ladder stopped converging while still **above** the floor. A real
        failure of the scheme: **FAIL** the gate. ``stall`` holds the message.
    ``"too-few-rungs"``
        Too few rungs survive the floor for an order to mean anything.
        **WITHHOLD**, do not fail: nothing was measured, so nothing was
        disproved. Widen the ladder or raise the signal and re-run.

    For the switch-over, the object unpacks as ``bench_stokes_first``'s original
    three-tuple ``(n_kept, notes, stall)``, so existing call sites keep working
    unchanged while they move over.
    """

    verdict: str
    n_kept: int
    n_total: int
    notes: list[str] = field(default_factory=list)
    stall: str | None = None

    def __iter__(self):
        """``n_keep, notes, stall = screen_rungs(diffs)`` -- the harvested shape."""
        return iter((self.n_kept, self.notes, self.stall))

    @property
    def is_fit(self) -> bool:
        return self.verdict == "fit"


def screen_rungs(diffs: Sequence[float], screen: RungScreen | None = None) -> RungScan:
    """Apply the per-rung screen to one self-convergence ladder.

    ``diffs[i]`` is the normalised difference between ladder levels ``i`` and
    ``i+1``, ordered **coarsest first**, so a converging ladder has ``diffs``
    decreasing by about ``r**p`` per rung for a refinement factor ``r``.

    Why this exists
    ---------------
    Two completely different things end a self-convergence ladder, and
    ``bench_stokes_first``'s gate 2 FAILed because its predecessor rule could
    not tell them apart -- it tested only the *largest* difference against the
    floor, so a rung already sitting in round-off was fitted along with the real
    ones and dragged the slope out of the band.

    * **Round-off saturation.** Once consecutive levels differ by a few ulp of
      the field, the difference stops shrinking: that rung measures f64
      arithmetic, not the scheme. It is *discarded*, and so is every finer rung
      -- the step count only grows from there, so a ladder cannot climb back
      off the floor.
    * **A genuine convergence stall.** A rung that stops decaying while still
      well above the floor is a real defect. It is *not* discarded; the caller
      fails the gate. Discarding it would be exactly the band-widening this
      repository forbids.

    The order of the two tests matters: the floor is checked first, so a rung
    below the floor ends the ladder quietly even if its ratio is also poor --
    which it almost always is, because a saturated difference stops decaying by
    construction.
    """
    s = screen or RungScreen()
    d = [float(v) for v in diffs]
    notes: list[str] = []
    n_total = len(d)
    for i, di in enumerate(d):
        if math.isnan(di):
            notes.append(
                f"rung {i + 1} discarded: difference is NaN, so neither it nor any "
                f"finer rung measures anything"
            )
            return _finish(i, n_total, notes, s)
        if di <= 0.0 or di < s.noise_floor:
            notes.append(
                f"rung {i + 1} discarded: difference {di:.4e} is below the "
                f"{s.noise_floor:.0e} round-off floor, so it and every finer rung "
                f"measure arithmetic, not the scheme"
            )
            return _finish(i, n_total, notes, s)
        if i == 0:
            continue
        ratio = d[i - 1] / di
        if ratio < s.ratio_min:
            return RungScan(
                verdict="stall",
                n_kept=i,
                n_total=n_total,
                notes=notes,
                stall=(
                    f"the ladder stopped converging ABOVE the floor: rung {i + 1} is "
                    f"{di:.4e} against rung {i}'s {d[i - 1]:.4e}, a decay ratio of "
                    f"{ratio:.3f} < {s.ratio_min} (local order {math.log2(ratio):.3f}) "
                    f"while both are above the {s.noise_floor:.0e} floor. That is a "
                    f"convergence failure, not round-off, and is not discarded"
                ),
            )
    return _finish(n_total, n_total, notes, s)


def _finish(n_kept: int, n_total: int, notes: list[str], s: RungScreen) -> RungScan:
    verdict = "too-few-rungs" if n_kept < s.min_rungs else "fit"
    return RungScan(verdict=verdict, n_kept=n_kept, n_total=n_total, notes=notes)
