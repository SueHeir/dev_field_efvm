#!/usr/bin/env python3
"""Re-derive every affected benchmark's committed order and error numbers from
its committed records, using the shared `_sweeplib.convergence` reduction, and
print them beside the committed digits.

This is the proof obligation of goal `cfd-plugin-efvm-convergence-diag`: the
shared code replaces nine hand-written copies, so before any benchmark is
switched over, the shared code must be shown to reproduce what those copies
produced -- from the *committed records*, not from a re-run, so the comparison
is against the exact digits in the repository.

    python3 -I docs/migrations/rederive-convergence.py

Standard library only (so does `_sweeplib.convergence`). Exit 0 if every
re-derived number matches its committed digits, 1 otherwise. A mismatch is a
finding, not a reason to adjust a tolerance here.

Record sources
--------------
Two of the four benchmarks are not on `main`; their records are read straight
out of the remote branch with `git show`, and nothing from those branches is
copied into this worktree. Each `Bench.ref` below names exactly where its
numbers came from.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "examples"))
from _sweeplib import convergence as cv  # noqa: E402

FAILURES: list[str] = []
MOVED: list[str] = []


# ── reading committed records, on this branch or on another ─────────────────
def read(ref: str | None, path: str) -> str:
    """Committed text of `path`, from `ref` or from this worktree."""
    if ref is None:
        return (ROOT / path).read_text()
    p = subprocess.run(["git", "show", f"{ref}:{path}"], cwd=str(ROOT),
                       text=True, capture_output=True)
    if p.returncode != 0:
        raise SystemExit(f"cannot read {ref}:{path}: {p.stderr.strip()}")
    return p.stdout


def read_json(ref: str | None, path: str) -> dict:
    return json.loads(read(ref, path))


def read_jsonl(ref: str | None, path: str) -> list[dict]:
    return [json.loads(l) for l in read(ref, path).splitlines() if l.strip()]


# ── comparing ───────────────────────────────────────────────────────────────
def fmt_value(got: float, fmt: str) -> str:
    """Format as the benchmark formatted it, including which language did it.

    A `rust:` prefix means Rust's `{:.Ne}`, which writes the exponent bare
    (`4.631186e-1`) where Python's `%e` zero-pads and signs it
    (`4.631186e-01`). Comparing digit strings is the point of this script, so
    the formatting has to match the source of the committed digits too.
    """
    if fmt.startswith("rust:"):
        mant, _, exp = format(got, fmt[len("rust:"):]).partition("e")
        return f"{mant}e{int(exp)}"
    return format(got, fmt)


def cmp(label: str, committed: str, got: float, fmt: str) -> None:
    """Format `got` exactly as the benchmark formatted it, and compare strings."""
    shown = fmt_value(got, fmt)
    ok = shown == committed
    print(f"  {'OK  ' if ok else 'MOVED'}  {label:<52} committed {committed:>14}"
          f"   re-derived {shown:>14}")
    if not ok:
        MOVED.append(f"{label}: committed {committed}, re-derived {shown}")


def note(text: str) -> None:
    print(f"         {text}")


def head(title: str, ref: str, how: str) -> None:
    print()
    print("=" * 100)
    print(title)
    print(f"  records: {ref}")
    print(f"  shared code exercised: {how}")
    print("=" * 100)


# ── 1. bench_shu_osher ──────────────────────────────────────────────────────
def shu_osher() -> None:
    ref = "origin/auto/cfd-efvm-shu-osher-minimal"
    head("bench_shu_osher -- L1 density error vs a restricted self-generated reference",
         f"{ref}:examples/bench_shu_osher/out/*.json (full rho arrays, 11 sig. digits)",
         "cv.restrict, cv.l1_error, cv.fitted_order")
    base = "examples/bench_shu_osher/out"
    lo, hi = -5.0, 5.0

    def rho(scheme: str, n: int) -> list[float]:
        d = read_json(ref, f"{base}/{scheme}_N{n}.json")
        assert d["n"] == n and d["scheme"] == scheme
        return d["rho"]

    reference = rho("muscl_mc", 6400)

    # G1: is the self-generated reference converged? Committed:
    #   "muscl_mc N=3200 vs N=6400 (restricted): relative L1 in rho = 4.6169e-4"
    coarse = rho("muscl_mc", 3200)
    restricted = cv.restrict(reference, 3200)
    dx = (hi - lo) / 3200
    rel = cv.l1_error(coarse, restricted, dx) / cv.l1_error(restricted, [0.0] * 3200, dx)
    cmp("G1 relative L1, muscl_mc N=3200 vs N=6400", "4.6169e-4", rel, "rust:.4e")

    # G2: the L1 ladder and the three-level fitted order, per scheme.
    # Committed (out/gate.log, G2):
    committed = {
        "muscl_minmod": (["4.631186e-1", "3.706505e-1", "2.415918e-1"],
                         ["0.321", "0.617"], "0.469", "1.036373e-1"),
        "muscl_mc": (["4.027390e-1", "3.081171e-1", "1.224028e-1"],
                     ["0.386", "1.332"], None, "4.677837e-2"),
        "hllc1": (["6.194115e-1", "4.847878e-1", "4.019701e-1"],
                  ["0.354", "0.270"], None, "3.184802e-1"),
    }
    ladder = [200, 400, 800]
    for scheme, (l1s, pairwise, three_level, l1_1600) in committed.items():
        errs = []
        for n in ladder:
            e = cv.l1_error(rho(scheme, n), cv.restrict(reference, n), (hi - lo) / n)
            errs.append(e)
        for n, e, c in zip(ladder, errs, l1s):
            cmp(f"G2 {scheme} N={n} L1", c, e, "rust:.6e")
        # The per-rung pairwise orders the gate log prints next to each level.
        for i, c in enumerate(pairwise):
            p = cv.fitted_order(ladder[i:i + 2], errs[i:i + 2])
            cmp(f"G2 {scheme} pairwise order N={ladder[i]}->{ladder[i + 1]}", c, p, ".3f")
        if three_level is not None:
            cmp(f"G2 {scheme} three-level fitted order", three_level,
                cv.fitted_order(ladder, errs), ".3f")
        # The ungated extra rung.
        e = cv.l1_error(rho(scheme, 1600), cv.restrict(reference, 1600), (hi - lo) / 1600)
        cmp(f"ungated {scheme} N=1600 L1", l1_1600, e, "rust:.6e")
    note("restrict() is load-bearing here: 6400 -> 200/400/800/1600/3200 are all exact,")
    note("so the comparison carries no interpolation error. The gate log's own")
    note("divisibility precondition is the same one cv.restrict() enforces.")


# ── 2. bench_blast_waves ────────────────────────────────────────────────────
def blast_waves() -> None:
    head("bench_blast_waves -- fitted order over the W&C fractional-error ladder",
         "examples/bench_blast_waves/README.md (committed eps table; out/ is gitignored)",
         "cv.fitted_order")
    # README "Results" table, eps column, N = 200/400/800/1600.
    ladder = [200, 400, 800, 1600]
    eps = {
        "hllc1": [3.2731e-01, 2.7112e-01, 2.0957e-01, 1.5329e-01],
        "muscl_rk3": [2.1509e-01, 1.4229e-01, 8.4018e-02, 4.6926e-02],
        "rusanov1": [3.8261e-01, 3.3922e-01, 2.7827e-01, 2.1724e-01],
    }
    # README: "Fitted orders over the ladder: hllc1 0.365; muscl_rk3 0.735;
    # rusanov1 0.274."
    for scheme, c in (("hllc1", "0.365"), ("muscl_rk3", "0.735"), ("rusanov1", "0.274")):
        cmp(f"fitted order, {scheme}", c, cv.fitted_order(ladder, eps[scheme]), ".3f")
    note("INCOMPLETE, and deliberately so. This benchmark gitignores out/, so the")
    note("eps values themselves cannot be re-derived from committed records -- only")
    note("the orders fitted through them. cv.restrict() and cv.frac_error() are")
    note("therefore proved here only by transcription review plus their own unit")
    note("tests; the switch-over FOLLOWUP has to re-run the ladder to close that.")


# ── 3. bench_low_mach ───────────────────────────────────────────────────────
def low_mach() -> None:
    ref = "origin/auto/cfd-efvm-low-mach-asymptotic-only"
    head("bench_low_mach -- asymptotic exponents q and s in M",
         f"{ref}:examples/bench_low_mach/results/asymptotic-*.jsonl",
         "cv.log_log_slope")
    base = "examples/bench_low_mach/results"
    machs = [0.3, 0.1, 0.03, 0.01, 0.003]

    def rows(group: str, n: int) -> list[dict]:
        out = []
        for m in machs:
            tag = f"{m:g}"
            recs = read_jsonl(ref, f"{base}/asymptotic-{group}-m{tag}-n{n}.jsonl")
            assert len(recs) == 1, f"{group} m={tag} n={n}: {len(recs)} records"
            out.append(recs[0])
        return out

    g = rows("gated", 64)
    assert [r["mach"] for r in g] == machs, [r["mach"] for r in g]
    assert not any(r["truncated"] for r in g)
    # README "Gate results": A1 q = 2.0169, A2 s = 0.0112, A3 worst L2 = 1.3688e-2.
    cmp("A1 pressure exponent q (gated, N=64)", "2.0169",
        cv.log_log_slope(machs, [r["dp_rel"] for r in g]), ".4f")
    cmp("A2 velocity exponent s (gated, N=64)", "0.0112",
        cv.log_log_slope(machs, [r["vel_l2_err"] for r in g]), ".4f")
    cmp("A3 worst relative L2 velocity error", "1.3688e-2",
        max(r["vel_l2_err"] for r in g), "rust:.4e")
    # README: "at all three resolutions (q = 1.97 / 2.02 / 2.00 at N = 32/64/128)".
    for n, c in ((32, "1.97"), (128, "2.00")):
        r = rows("robustness", n)
        cmp(f"q at N={n} (robustness group)", c,
            cv.log_log_slope(machs, [x["dp_rel"] for x in r]), ".2f")
    note("log_log_slope() with a PHYSICAL abscissa, not a mesh one: the sign")
    note("convention matters here, which is why fitted_order() is a separate name.")


# ── 4. bench_stokes_first ───────────────────────────────────────────────────
def stokes_first() -> None:
    head("bench_stokes_first -- gate 2, temporal order with the per-rung screen",
         "examples/bench_stokes_first/out/json/time_ny16_k*.json (on this branch)",
         "cv.screen_rungs, cv.fit_slope (= cv.log_log_slope)")
    ks = [60, 120, 240, 480, 960, 1920]
    runs = {k: read_json(None, f"examples/bench_stokes_first/out/json/time_ny16_k{k:05d}.json")
            for k in ks}
    dts = [runs[k]["dt_s"] for k in ks]
    u_w = runs[ks[0]]["constants"]["U_wall_m_s"]
    n_t = min(len(runs[k]["profiles"]) for k in ks)

    def rms(v: list[float]) -> float:
        return math.sqrt(math.fsum(x * x for x in v) / len(v))

    # Committed (out/recheck.txt, gate 2): per sample time, the diff ladder, the
    # number of retained rungs, and the fitted order.
    committed = {
        0: (["1.1678e-07", "1.4206e-08", "1.7517e-09", "2.1749e-10", "2.7096e-11"],
            5, "3.0176", None),
        1: (["1.4116e-08", "1.7397e-09", "2.1593e-10", "2.6894e-11", "3.3474e-12"],
            5, "3.0099", None),
        2: (["1.9209e-09", "2.3848e-10", "2.9706e-11", "3.6962e-12", "4.2088e-13"],
            4, "3.0070", "rung 5 discarded"),
    }
    for j in range(n_t):
        t = runs[ks[-1]]["profiles"][j]["t_s"]
        prof = {k: runs[k]["profiles"][j]["u"] for k in ks}
        diffs = [rms([(a - b) / u_w for a, b in zip(prof[ks[i]], prof[ks[i + 1]])])
                 for i in range(len(ks) - 1)]
        c_diffs, c_keep, c_order, c_discard = committed[j]
        print(f"  -- sample time t = {t:.4e} s")
        for i, (d, c) in enumerate(zip(diffs, c_diffs)):
            cmp(f"||u_k - u_(k+1)||/U, rung {i + 1}", c, d, ".4e")
        scan = cv.screen_rungs(diffs)
        ok = scan.n_kept == c_keep and scan.verdict == "fit"
        print(f"  {'OK  ' if ok else 'MOVED'}  "
              f"{'screen verdict / retained rungs':<52} committed "
              f"{'fit, ' + str(c_keep):>14}   re-derived "
              f"{scan.verdict + ', ' + str(scan.n_kept):>14}")
        if not ok:
            MOVED.append(f"t={t:.4e} screen: committed fit/{c_keep}, "
                         f"re-derived {scan.verdict}/{scan.n_kept}")
        if c_discard is None:
            if scan.notes:
                MOVED.append(f"t={t:.4e}: unexpected discard {scan.notes}")
                print(f"  MOVED  unexpected discard: {scan.notes}")
        else:
            if len(scan.notes) == 1 and scan.notes[0].startswith(c_discard):
                note(f"discard note reproduced: {scan.notes[0]}")
            else:
                MOVED.append(f"t={t:.4e}: discard note changed: {scan.notes}")
                print(f"  MOVED  discard note: {scan.notes}")
        cmp("fitted temporal order", c_order,
            cv.fit_slope(dts[:scan.n_kept], diffs[:scan.n_kept]), ".4f")
    note("This is the only one of the four that exercises screen_rungs on real data,")
    note("and it reproduces the real saturated rung: at t = 2e-2 s the fifth")
    note("consecutive difference is 4.2088e-13, below the 1e-12 floor, so it and")
    note("every finer rung are discarded and the order is fitted over 4 of 5.")


def main() -> int:
    print("Re-deriving committed convergence numbers with the shared reduction")
    print("(crates/cfd_diag/src/convergence.rs <-> examples/_sweeplib/convergence.py)")
    for f in (shu_osher, blast_waves, low_mach, stokes_first):
        try:
            f()
        except Exception as e:  # a benchmark whose records cannot be read is a failure
            print(f"\n!! {f.__name__} could not be re-derived: {e!r}")
            FAILURES.append(f"{f.__name__}: {e!r}")
    print()
    print("=" * 100)
    if MOVED or FAILURES:
        print(f"RESULT: {len(MOVED)} number(s) moved, {len(FAILURES)} bench(es) unreadable")
        for m in MOVED + FAILURES:
            print(f"  - {m}")
        return 1
    print("RESULT: every re-derived number is identical to the committed digits")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
