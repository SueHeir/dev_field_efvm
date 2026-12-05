#!/usr/bin/env python3
"""`bench_vortex_order` sweep driver — fan the matrix across both Macs, then
apply the pre-stated bands and regenerate the committed plots.

Four stages, each a separate invocation so nothing can lose a finished case:

    sweep.py --plan     # print the case matrix and exit; no compute
    sweep.py --build    # cargo build --release, once per Mac host
    sweep.py --run      # launch every case concurrently, split across the Macs
    sweep.py --verdict  # apply the bands in config.toml to results/*.csv
    sweep.py --tables   # regenerate the README's equal-crossing tables (no compute)
    sweep.py --plot     # regenerate plots/ from results/*.csv (no compute)

Why it is shaped this way
-------------------------
1. **One job per case, and each job's CSVs come back through stdout.**
   `mac-run`'s *upload* rsync uses `--delete`, so a job that starts on a host
   while another job is still running there would wipe anything the running job
   had written into the synced worktree. Every case therefore writes to a
   host-local `/tmp/vx-<tag>/` and `cat`s its CSVs at the end; this driver
   splits them back out of the log. `--pull` is deliberately not used.
2. **The cross-case comparisons live here, not in the binary.** A single
   `bench_vortex_order` process sees exactly one rank count and (for gate 2) one
   resolution, because that is what makes the sweep parallel. The three
   comparisons that need more than one case — the decay-rate ratio between
   resolutions, and the L1 agreement between rank counts — are therefore made
   in `--verdict`, against the bands declared in `config.toml`.
3. **Plots read only committed CSVs.** `--plot` touches no compute and no Mac,
   so the figures regenerate from a fresh clone.

Gate 3's verdict comes from the CSVs, not from an exit status: one process sees
one rank count, so nothing inside the binary can compare rank counts. (The
binary itself exits cleanly -- it calls `grass_mpi::finalize_mpi()` on every
rank, and `mpirun` returns 0 at np = 1, 2, 4 and 8.)
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import threading
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
RESULTS = HERE / "results"
PLOTS = HERE / "plots"
LOGS = HERE / "results" / "log"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
BIN = "./target/release/bench_vortex_order"
CFG = "examples/bench_vortex_order/config.toml"
FEATURES = "--features mpi_uniform"

# ── The case matrix ──────────────────────────────────────────────────────────
# (tag, gate args, wall-clock cap in seconds). Longest first: mac-run hands out
# slots in request order, so the 256^2 long-time run must ask first.
#
# The two 256^2 long-time caps are the measured cost of a COMPLETE 50-crossing
# run, not a budget: 256^2 costs ~273 s/crossing for MUSCL and ~150 s/crossing
# for 1st order on a Mac mini (single-threaded), so 50 crossings is ~3.8 h and
# ~2.1 h of wall clock. The committed 256^2 CSVs were produced under a SHORTER
# cap than these, because this benchmark's goal had a 3 h budget for everything;
# the cap each run actually used is echoed as `CAP=` in the first lines of its
# log under results/log/, and the shortfall is recorded as WITHHELD in the
# README rather than averaged away. Use `--only <tag> --cap <s>` to finish one.
CASES: list[tuple[str, str, int]] = [
    ("g2-muscl256", f"longtime {CFG} --case muscl-mc-hllc@256", 16000),
    ("g2-first256", f"longtime {CFG} --case first-hllc@256", 9000),
    ("g1-musclmchllc", f"order {CFG} --combo muscl-mc-hllc", 2700),
    ("g1-musclmcrus", f"order {CFG} --combo muscl-mc-rusanov", 2700),
    ("g1-musclminmod", f"order {CFG} --combo muscl-minmod-hllc", 2700),
    ("g1-firsthllc", f"order {CFG} --combo first-hllc", 2700),
    ("g1-firstrus", f"order {CFG} --combo first-rusanov", 2700),
    ("g2-muscl128", f"longtime {CFG} --case muscl-mc-hllc@128", 2700),
    ("g2-first128", f"longtime {CFG} --case first-hllc@128", 2400),
    ("g2-muscl64", f"longtime {CFG} --case muscl-mc-hllc@64", 1200),
    ("g2-first64", f"longtime {CFG} --case first-hllc@64", 1200),
    # Diagnostic, not gated: the SAME ladder at a tenth of a domain crossing.
    # It is what distinguishes "this scheme is not 1st-order accurate" from
    # "over a full crossing this scheme has already destroyed the vortex, so
    # there is nothing left for refinement to converge". Ingested with the
    # `-short` suffix because the binary names its CSV per combination.
    ("g1-short", f"order {CFG} --combo first-hllc --crossings 0.1", 900),
    ("g1-short-rus", f"order {CFG} --combo first-rusanov --crossings 0.1", 900),
    ("g1-short-muscl", f"order {CFG} --combo muscl-mc-hllc --crossings 0.1", 900),
]
# Cases whose CSVs are ingested with a filename suffix (see CASES above).
SUFFIX = {"g1-short": "-short", "g1-short-rus": "-short", "g1-short-muscl": "-short"}
RANK_COUNTS = [1, 2, 4, 8]


def plan() -> None:
    print("bench_vortex_order case matrix")
    print(f"  {'tag':<18} {'cap(s)':>7}  args")
    for tag, args, cap in CASES:
        print(f"  {tag:<18} {cap:>7}  {args}")
    print(f"  {'g3':<18} {'300':>7}  ranks {CFG} at np = {RANK_COUNTS}")
    print(f"\n{len(CASES) + 1} jobs. MAC_RUN_SLOTS=6 is set by --run so both Macs "
          "work at once;\nthe runs are single-threaded, so slots are not cores.")


def mac(cmd: str, log: Path, host: str = "auto") -> int:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as fh:
        return subprocess.call(
            [str(MAC_RUN), "--host", host, "--", cmd],
            cwd=REPO, stdout=fh, stderr=subprocess.STDOUT,
        )


def build() -> int:
    """One release build per Mac: each has its own persistent remote target/."""
    rcs = {}
    threads = []
    for host in ("mini-1", "mini-2"):
        def go(h=host):
            rcs[h] = mac(f"cargo build --release --bin bench_vortex_order {FEATURES}",
                         LOGS / f"build-{h}.log", host=h)
        t = threading.Thread(target=go)
        t.start()
        threads.append(t)
    for t in threads:
        t.join()
    for h, rc in sorted(rcs.items()):
        print(f"build {h}: rc={rc}  (log {LOGS / f'build-{h}.log'})")
    return 0 if all(rc == 0 for rc in rcs.values()) else 1


def _longtime_name(rows: list[str]) -> str | None:
    """Canonical `longtime_<combo>-<N>.csv` name, derived from the rows.

    The filename is derived from the CONTENT rather than trusted from the
    producing binary, because a `longtime` CSV must be unique per (combination,
    resolution) and an older binary on one host named it per combination only --
    which silently collided `muscl-mc-hllc@64` with `muscl-mc-hllc@256`. The
    data always carries both fields, so deriving the name here makes the
    ingestion correct regardless of which binary wrote it.
    """
    for r in rows[1:]:
        f = r.split(",")
        if len(f) > 2 and f[0] not in ("", "SUMMARY"):
            return f"longtime_{f[0]}-{f[1]}.csv"
    return None


def split_csvs(log: Path, suffix: str = "") -> list[str]:
    """Pull `===CSVFILE <name>` blocks out of a job log into results/.

    `suffix` is inserted before `.csv`. It exists for cases that run the SAME
    combination as a gated case with a different parameter (the 0.1-crossing
    diagnostic ladder), which the binary would otherwise name identically.
    """
    RESULTS.mkdir(parents=True, exist_ok=True)
    written = []

    def flush(name: str | None, buf: list[str]) -> None:
        if not name or not buf:
            return
        if name.startswith("longtime_"):
            name = _longtime_name(buf) or name
        if suffix:
            name = name[: -len(".csv")] + suffix + ".csv"
        (RESULTS / name).write_text("\n".join(buf) + "\n")
        written.append(name)

    name, buf = None, []
    for line in log.read_text(errors="replace").splitlines():
        if line.startswith("===CSVFILE "):
            flush(name, buf)
            name, buf = line.split(None, 1)[1].strip(), []
        elif line.startswith("===RC "):
            flush(name, buf)
            name, buf = None, []
        elif name is not None:
            buf.append(line)
    flush(name, buf)
    return written


def run(only: list[str] | None = None, cap_override: int | None = None) -> int:
    """Dispatch the case matrix across both Macs.

    `only` restricts the matrix to the named tags and `cap_override` replaces
    every selected case's wall-clock cap. Together they are how a single
    expensive case is re-run or carried further without re-running the other
    thirteen -- which matters here because the two 256^2 long-time cases cost
    hours while everything else costs minutes.
    """
    cases = [c for c in CASES if only is None or c[0] in only]
    want_g3 = only is None or "g3" in only
    if only is not None:
        known = {c[0] for c in CASES} | {"g3"}
        unknown = [t for t in only if t not in known]
        if unknown:
            print(f"unknown tag(s): {unknown}; known: {sorted(known)}", file=sys.stderr)
            return 64
    # 6 by default -- two Macs x 3 single-threaded jobs, which is what the whole
    # matrix wants. Overridable from the environment because the slot count is a
    # property of how busy the Macs are, not of this benchmark: with one Mac
    # wedged and other agents already holding slots, the only way to get the two
    # hours-long 256^2 cases started at all is to raise it. The runs are
    # single-threaded, so a slot is not a core and a Mac mini has 12.
    env = dict(os.environ, MAC_RUN_SLOTS=os.environ.get("MAC_RUN_SLOTS", "6"))
    rcs: dict[str, int] = {}
    threads = []

    def job(tag: str, cmd: str):
        log = LOGS / f"{tag}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open("w") as fh:
            rcs[tag] = subprocess.call(
                [str(MAC_RUN), "--host", "auto", "--", cmd],
                cwd=REPO, env=env, stdout=fh, stderr=subprocess.STDOUT,
            )
        got = split_csvs(log, SUFFIX.get(tag, ""))
        print(f"  {tag}: rc={rcs[tag]} csv={got}")

    for tag, args, cap in cases:
        cap = cap_override or cap
        cmd = (f'echo HOST=$MAC_RUN_HOST ARCH=$(uname -m)-$(uname -s); echo CAP={cap}; '
               f'O=/tmp/vx-{tag}; rm -rf $O; {BIN} {args} --max-secs {cap} --out $O; rc=$?; '
               f'for f in $O/*.csv; do echo "===CSVFILE $(basename $f)"; cat $f; done; '
               f'echo "===RC $rc"; exit $rc')
        t = threading.Thread(target=job, args=(tag, cmd))
        t.start()
        threads.append(t)

    nps = " ".join(str(n) for n in RANK_COUNTS)
    g3 = (f'echo HOST=$MAC_RUN_HOST ARCH=$(uname -m)-$(uname -s); '
          f'O=/tmp/vx-g3; rm -rf $O; st=0; '
          f'for np in {nps}; do echo "--- np=$np"; mpirun -np $np {BIN} ranks {CFG} --out $O || st=1; done; '
          f'for f in $O/*.csv; do echo "===CSVFILE $(basename $f)"; cat $f; done; echo "===RC $st"')
    if want_g3:
        t = threading.Thread(target=job, args=("g3", g3))
        t.start()
        threads.append(t)

    for t in threads:
        t.join()
    print("\nall jobs finished; now run --verdict")
    return 0


# ── Verdict: apply the pre-stated bands ──────────────────────────────────────

def read_toml(path: Path) -> dict:
    try:
        import tomllib
        return tomllib.loads(path.read_text())
    except ModuleNotFoundError:  # py<3.11
        import toml  # type: ignore
        return toml.loads(path.read_text())


def read_csv(path: Path) -> list[dict]:
    import csv
    with path.open() as fh:
        rows = list(csv.reader(fh))
    header = rows[0]
    out = []
    for r in rows[1:]:
        if not r:
            continue
        # Repair rows written by a binary that emitted the band as `[lo,hi]`:
        # the comma inside that field shifted every column after it. Current
        # binaries write `lo..hi`. Detected structurally (one extra field, and
        # the surplus pair looks like a bracketed interval) rather than by
        # version, so a correct row is never touched.
        if len(r) == len(header) + 1 and r[-3].startswith("[") and r[-2].endswith("]"):
            r = r[:-3] + [r[-3].lstrip("[") + ".." + r[-2].rstrip("]"), r[-1]]
        out.append(dict(zip(header, r)))
    return out


def lsq_order(ns: list[int], errs: list[float]) -> tuple[float, float]:
    """Least-squares slope of ln(err) vs ln(N), as (order, RMS residual).

    A deliberate second implementation of the fit the Rust binary already did:
    `--verdict` recomputes it from the per-level errors and cross-checks the
    binary's value, so a bug in either one shows up as a disagreement rather
    than as a plausible number nobody re-derived.
    """
    import math
    xs = [math.log(n) for n in ns]
    ys = [math.log(e) for e in errs]
    m = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    slope = (m * sxy - sx * sy) / (m * sxx - sx * sx)
    icept = (sy - slope * sx) / m
    ss = sum((y - (slope * x + icept)) ** 2 for x, y in zip(xs, ys))
    return -slope, math.sqrt(ss / m)


# Filename marker for the ungated 0.1-crossing diagnostic ladder. Those files
# hold the SAME combinations as the gated ones, so every reader of the gated
# data must exclude them or it will silently judge one ladder with the other's
# fit.
SHORT_TAG = "-short"


def load_levels(short: bool = False) -> dict[str, dict[int, dict]]:
    out: dict[str, dict[int, dict]] = {}
    for p in sorted(RESULTS.glob("order_levels_*.csv")):
        if (SHORT_TAG in p.name) != short:
            continue
        for r in read_csv(p):
            out.setdefault(r["combo"], {})[int(r["n"])] = r
    return out


def verdict_body() -> int:
    cfg = read_toml(HERE / "config.toml")
    fails: list[str] = []

    print("# ── Gate 1: observed order of accuracy ──")
    print(f"  {'combo':<18} {'metric':<8} {'order':>8} {'lsq_resid':>10} "
          f"{'band':<13} {'pair orders (coarse->fine)':<34} status")
    levels = load_levels()
    for p in sorted(RESULTS.glob("order_fit_*.csv")):
        if SHORT_TAG in p.name:
            continue
        for r in read_csv(p):
            combo, metric = r["combo"], r["metric"]
            lv = levels.get(combo, {})
            ns = sorted(lv)
            pair = ""
            if len(ns) > 1:
                import math
                pair = " ".join(
                    f"{math.log2(float(lv[a][metric]) / float(lv[b][metric])):.2f}"
                    for a, b in zip(ns, ns[1:])
                )
            status = r["status"]
            if len(ns) >= 3:
                o2, res2 = lsq_order(ns, [float(lv[n][metric]) for n in ns])
                if abs(o2 - float(r["order"])) > 1e-9 or abs(res2 - float(r["lsq_resid"])) > 1e-9:
                    print(f"  !! fit disagreement for {combo} {metric}: "
                          f"binary {float(r['order']):.6f}/{float(r['lsq_resid']):.6f} "
                          f"vs driver {o2:.6f}/{res2:.6f}")
                    fails.append(f"gate1 {combo} {metric} fit disagreement")
            print(f"  {combo:<18} {metric:<8} {float(r['order']):>8.4f} "
                  f"{float(r['lsq_resid']):>10.4f} {r['band'] or '-':<13} {pair:<34} {status}")
            if status == "FAIL":
                fails.append(f"gate1 {combo} {metric}")

    short = load_levels(short=True)
    if short:
        print("\n# ── Gate 1 diagnostic, NOT gated: the same ladder at 0.1 crossings ──")
        for p in sorted(RESULTS.glob("order_fit_*.csv")):
            if SHORT_TAG not in p.name:
                continue
            for r in read_csv(p):
                lv = short.get(r["combo"], {})
                ns = sorted(lv)
                pair = ""
                if len(ns) > 1:
                    import math
                    pair = " ".join(
                        f"{math.log2(float(lv[a][r['metric']]) / float(lv[b][r['metric']])):.2f}"
                        for a, b in zip(ns, ns[1:])
                    )
                print(f"  {r['combo']:<18} {r['metric']:<8} {float(r['order']):>8.4f} "
                      f"{float(r['lsq_resid']):>10.4f} {'(0.1 crossing)':<13} {pair:<34} "
                      f"{r['status']}")

    print("\n# ── Gate 2: long-time dissipation ──")
    print(f"  {'combo':<18} {'N':>5} {'crossings':>10} {'lambda_w/cross':>15} "
          f"{'lambda_def/cross':>17} {'entropy prod':>14} {'|w| kept':>9}")
    summ: dict[tuple[str, int], dict] = {}
    for p in sorted(RESULTS.glob("longtime_*.csv")):
        for r in read_csv(p):
            if r["combo"] == "SUMMARY":
                # SUMMARY rows reuse the generic header: n=combo key, crossing=N,
                # t=crossings reached, peak_vorticity=lambda_w,
                # peak_density_deficit=lambda_deficit, mean_rho_s=entropy prod,
                # min_rho / min_p = fractions of t=0 kept, l1_rho=blew_up flag.
                key = (r["n"], int(float(r["crossing"])))
                summ[key] = r
    for (combo, n), r in sorted(summ.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        print(f"  {combo:<18} {n:>5} {float(r['t']):>10.0f} "
              f"{float(r['peak_vorticity']):>15.4e} "
              f"{float(r['peak_density_deficit']):>17.4e} "
              f"{float(r['mean_rho_s']):>14.4e} {float(r['min_rho']):>8.2%}")
        if float(r["mean_rho_s"]) < 0.0:
            fails.append(f"gate2 {combo}@{n} negative entropy production")
        if float(r["l1_rho"]) != 0.0:
            fails.append(f"gate2 {combo}@{n} went non-physical")
        if int(float(r["t"])) < cfg["longtime"]["crossings"]:
            print(f"      WITHHELD: reached {float(r['t']):.0f} of "
                  f"{cfg['longtime']['crossings']} crossings (wall-clock cap)")

    # Per-crossing decay rates, recomputed at a crossing count the two
    # resolutions in a pair BOTH reached. A capped run reports its rate over
    # fewer crossings than a complete one, and comparing lambda(50) with
    # lambda(7) would not be comparing the same thing.
    series: dict[tuple[str, int], dict[int, dict]] = {}
    for p in sorted(RESULTS.glob("longtime_*.csv")):
        for r in read_csv(p):
            if r["combo"] == "SUMMARY":
                continue
            series.setdefault((r["combo"], int(r["n"])), {})[int(r["crossing"])] = r

    def rate_at(combo: str, n: int, c: int, field: str) -> float | None:
        import math
        rows = series.get((combo, n), {})
        if 0 not in rows or c not in rows:
            return None
        v0, vc = float(rows[0][field]), float(rows[c][field])
        if v0 <= 0.0 or vc <= 0.0:
            return None
        return -math.log(vc / v0) / c

    ratio_band = cfg["longtime"]["min_decay_rate_ratio"]
    for combo in sorted({c for c, _ in summ}):
        ns = sorted(n for c, n in summ if c == combo)
        for a, b in zip(ns, ns[1:]):
            if b != 2 * a:
                continue
            common = min(int(float(summ[(combo, a)]["t"])), int(float(summ[(combo, b)]["t"])))
            for field, label in (("peak_vorticity", "lambda_w"),
                                 ("peak_density_deficit", "lambda_deficit")):
                ra, rb = rate_at(combo, a, common, field), rate_at(combo, b, common, field)
                if ra is None or rb is None:
                    continue
                shown = (f"{ra / rb:.3f}" if rb > 0
                         else f"inf ({label}({b}) = {rb:.2e} <= 0, no measurable decay)")
                print(f"  {combo}: at {common} crossings, {label}({a}) / {label}({b}) = {shown}")
            la = float(summ[(combo, a)]["peak_vorticity"])
            lb = float(summ[(combo, b)]["peak_vorticity"])
            # A non-positive lambda at the finer grid means the peak |omega|
            # measured by centred differences did not decay at all over the run
            # (it can even sit a few per cent ABOVE its t=0 discrete value, a
            # projection artefact of the diagnostic, not a second-law problem).
            # That is "decay fell below what this diagnostic can measure", which
            # satisfies the band; it is printed as such rather than as a number.
            ratio = la / lb if lb > 0 else float("inf")
            ok = ratio >= ratio_band
            shown = f"{ratio:.3f}" if lb > 0 else f"inf (lambda_w({b}) = {lb:.2e} <= 0, no measurable decay)"
            print(f"  {combo}: GATED lambda_w({a}) / lambda_w({b}) = {shown} "
                  f"(each over its own crossing count; band >= {ratio_band})  "
                  f"{'PASS' if ok else 'FAIL'}")
            if not ok:
                fails.append(f"gate2 {combo} decay-rate ratio {a}->{b}")

    print("\n# ── Gate 3: MPI rank-count invariance ──")
    per: dict[str, dict[int, tuple[float, str]]] = {}
    for p in sorted(RESULTS.glob("ranks_np*.csv")):
        for r in read_csv(p):
            per.setdefault(r["combo"], {})[int(r["np"])] = (float(r["l1_rho"]), r["l1_bits"])
    tol = cfg["ranks"]["rel_tol"]
    for combo, by_np in sorted(per.items()):
        vals = [v for _, (v, _) in sorted(by_np.items())]
        bits = {b for _, (_, b) in sorted(by_np.items())}
        ref = vals[0]
        rel = max(abs(v - ref) / abs(ref) for v in vals)
        bitwise = len(bits) == 1
        ok = rel <= tol
        print(f"  {combo:<18} np={sorted(by_np)}  max rel dev {rel:.3e} "
              f"(band <= {tol:.0e})  bitwise={bitwise}  {'PASS' if ok else 'FAIL'}")
        for np_, (v, b) in sorted(by_np.items()):
            print(f"      np={np_:<2} L1={v:.17e}  bits={b}")
        if not ok:
            fails.append(f"gate3 {combo} rank-count dependent (rel {rel:.3e})")

    print("\n" + ("ALL GATES PASS" if not fails else
                  "FAIL (" + str(len(fails)) + "):\n  " + "\n  ".join(fails)))
    # A single machine-readable word, so the registry fragment (and anything
    # else) reads this gate's own verdict instead of re-deriving it.
    print(f"\nOVERALL {'PASS' if not fails else 'FAIL'}")
    return 0 if not fails else 1



VERDICT_LOG = LOGS / "verdict.txt"


class _Tee:
    """Write to both a stream and a file, so one run produces both."""

    def __init__(self, stream, fh):
        self._stream, self._fh = stream, fh

    def write(self, text: str) -> int:
        self._fh.write(text)
        return self._stream.write(text)

    def flush(self) -> None:
        self._fh.flush()
        self._stream.flush()


def verdict() -> int:
    """`verdict_body()`, with its output committed to results/log/verdict.txt.

    The verdict log is a result file in the same sense the CSVs are: it is the
    only place the bands, the measured numbers and the PASS/FAIL words appear
    side by side, and `bench.toml` reads this benchmark's index row out of it.
    Writing it here rather than by a shell redirection is what makes that read
    honest -- `sweep.py --verdict` cannot leave a stale log behind, and a gate
    that stops printing a quantity turns the index row red instead of keeping
    the old number.
    """
    LOGS.mkdir(parents=True, exist_ok=True)
    with VERDICT_LOG.open("w") as fh:
        real = sys.stdout
        sys.stdout = _Tee(real, fh)
        try:
            rc = verdict_body()
        finally:
            sys.stdout = real
    print(f"\nwrote {VERDICT_LOG}")
    return rc


def tables() -> int:
    """README section 4's two equal-crossing gate-2 tables, from the CSVs.

    These tables were hand-transcribed until 2026-12-05, which made them the one
    place in this benchmark where a number could drift from the data without
    anything noticing -- every other number in the write-up is either in a CSV,
    in the verdict log, or derived from one of those at generate time by
    `bench.toml`. They are regenerated here, with exactly the definitions
    `--verdict` gates on:

        lambda_X(n) = -ln(X(n)/X(0)) / n      per crossing, over n crossings
        kept        = X(n)/X(0)
        entropy     = <rho s>(n) - <rho s>(0)

    A per-crossing decay rate is only comparable between two grids at the SAME
    crossing count, because the decay is not exponential: lambda over 50
    crossings and lambda over 26 are different quantities. So each combination's
    table is built at the largest crossing count EVERY resolution in it reached,
    which is what makes a capped 256^2 run usable rather than misleading.

    No compute and no Mac: it reads results/*.csv only.
    """
    import math
    series: dict[tuple[str, int], dict[int, dict]] = {}
    for p in sorted(RESULTS.glob("longtime_*.csv")):
        for r in read_csv(p):
            if r["combo"] == "SUMMARY":
                continue
            series.setdefault((r["combo"], int(r["n"])), {})[int(r["crossing"])] = r
    if not series:
        print("no longtime_*.csv in results/", file=sys.stderr)
        return 1
    for combo in sorted({c for c, _ in series}):
        ns = sorted(n for c, n in series if c == combo)
        common = min(max(series[(combo, n)]) for n in ns)
        print(f"\n### `{combo}`, compared at a common {common} crossings "
              f"(resolutions {ns})\n")
        print(r"| N | peak \|ω\| kept | core depth kept | λ_ω / crossing | "
              r"λ_deficit / crossing | cumulative entropy production |")
        print("|---|---|---|---|---|---|")
        lam = {}
        for n in ns:
            row, zero = series[(combo, n)][common], series[(combo, n)][0]
            kw = float(row["peak_vorticity"]) / float(zero["peak_vorticity"])
            kd = float(row["peak_density_deficit"]) / float(zero["peak_density_deficit"])
            ds = float(row["mean_rho_s"]) - float(zero["mean_rho_s"])
            lw, ld = -math.log(kw) / common, -math.log(kd) / common
            lam[n] = (lw, ld, ds)
            print(f"| {n} | {kw:.2%} | {kd:.2%} | {lw:.4e} | {ld:.4e} | {ds:.4e} |")
        for a, b in zip(ns, ns[1:]):
            deg = lam[b][0] <= 0.0
            rw = "inf (no measurable decay)" if deg else f"{lam[a][0] / lam[b][0]:.3f}"
            rd = f"{lam[a][1] / lam[b][1]:.3f}"
            re_ = f"{lam[a][2] / lam[b][2]:.3f}" if lam[b][2] else "inf"
            print(f"\nratio {a} -> {b}: lambda_w {rw}, lambda_deficit {rd}, "
                  f"entropy production {re_}")
        print("\nover each run's OWN crossing count (the summary table):")
        for n in ns:
            s_ = series[(combo, n)]
            last = max(s_)
            row, zero = s_[last], s_[0]
            kw = float(row["peak_vorticity"]) / float(zero["peak_vorticity"])
            kd = float(row["peak_density_deficit"]) / float(zero["peak_density_deficit"])
            ds = float(row["mean_rho_s"]) - float(zero["mean_rho_s"])
            print(f"| `{combo}` | {n} | {last} | {kw:.2%} | {kd:.2%} | "
                  f"{-math.log(kw) / last:.4e} | {-math.log(kd) / last:.4e} | {ds:.4e} |")
    return 0


# ── Plots ────────────────────────────────────────────────────────────────────

def signal_norms(cfg: dict) -> dict[str, float]:
    """L1 and L2 of the exact vortex's own density perturbation over the box.

    This is the **saturation level** of the density error: a scheme that has
    destroyed the vortex has an L1 error of roughly this size, and cannot reduce
    it further by refining, because what is left to converge is gone. Computed
    from the Yee1999 formulas on a 4096^2 quadrature of the same box, not
    measured and not taken from any table.
    """
    import numpy as np
    v = cfg["vortex"]
    g, beta, l, rc = v["gamma"], v["beta"], v["domain"], v["core_radius"]
    n = 4096
    x = (np.arange(n) + 0.5) * l / n
    X, Y = np.meshgrid(x - 0.5 * l, x - 0.5 * l, indexing="ij")
    r2 = ((X / rc) ** 2 + (Y / rc) ** 2)
    rho = (1.0 - (g - 1.0) * beta ** 2 / (8.0 * g * np.pi ** 2) * np.exp(1.0 - r2)) ** (1.0 / (g - 1.0))
    return {"rho_l1": float(np.abs(rho - 1.0).mean()),
            "rho_l2": float(np.sqrt(((rho - 1.0) ** 2).mean()))}


def plot() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(parents=True, exist_ok=True)
    cfg = read_toml(HERE / "config.toml")

    # (1) Convergence: L1(rho) and L1(s) vs N, with h and h^2 guides.
    levels = load_levels()
    if levels:
        sig = signal_norms(cfg)
        print(f"  exact-vortex signal norms (saturation level): "
              f"L1 {sig['rho_l1']:.6e}  L2 {sig['rho_l2']:.6e}")
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
        for ax, metric, label in ((axes[0], "rho_l1", r"$L_1(\rho-\rho_{exact})$"),
                                  (axes[1], "s_l1", r"$L_1(s)$,  $s=\ln(p/\rho^\gamma)$")):
            for combo, lv in sorted(levels.items()):
                ns = sorted(lv)
                ax.loglog(ns, [float(lv[n][metric]) for n in ns], "o-", label=combo)
            if levels:
                any_lv = next(iter(levels.values()))
                n0 = min(any_lv)
                e0 = float(any_lv[n0][metric])
                ns = sorted(any_lv)
                ax.loglog(ns, [e0 * (n0 / n) for n in ns], "k--", lw=0.8, label=r"$h^1$")
                ax.loglog(ns, [e0 * (n0 / n) ** 2 for n in ns], "k:", lw=0.8, label=r"$h^2$")
            if metric in sig:
                ax.axhline(sig[metric], color="crimson", ls="-.", lw=1.0,
                           label="the exact vortex itself\n(error saturation level)")
            ax.set_xlabel("cells per side $N$")
            ax.set_ylabel(label)
            ax.grid(True, which="both", alpha=0.3)
            # Label the rungs themselves; the default log decades put
            # "3 x 10^1 4 x 10^1" on top of each other on a 32..512 range.
            all_ns = sorted({n for lv in levels.values() for n in lv})
            ax.set_xticks(all_ns)
            ax.set_xticklabels([str(n) for n in all_ns])
            ax.minorticks_off()
        axes[0].set_title("Gate 1: density error, one domain crossing")
        axes[1].set_title("Gate 1: entropy error (exact value is 0)")
        axes[0].legend(fontsize=7, ncol=2, loc="lower left")
        axes[1].legend(fontsize=7, ncol=2, loc="lower left")
        fig.savefig(PLOTS / "order_convergence.png", dpi=130)
        plt.close(fig)
        print(f"wrote {PLOTS / 'order_convergence.png'}")

    # (2) Long-time decay: peak vorticity and density deficit vs crossing.
    series: dict[tuple[str, int], list[dict]] = {}
    for p in sorted(RESULTS.glob("longtime_*.csv")):
        for r in read_csv(p):
            if r["combo"] == "SUMMARY":
                continue
            series.setdefault((r["combo"], int(r["n"])), []).append(r)
    if series:
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
        for (combo, n), rows in sorted(series.items()):
            rows.sort(key=lambda r: int(r["crossing"]))
            xs = [int(r["crossing"]) for r in rows]
            w0 = float(rows[0]["peak_vorticity"])
            d0 = float(rows[0]["peak_density_deficit"])
            lab = f"{combo} N={n}"
            axes[0].plot(xs, [float(r["peak_vorticity"]) / w0 for r in rows], label=lab)
            axes[1].plot(xs, [float(r["peak_density_deficit"]) / d0 for r in rows], label=lab)
            axes[2].plot(xs, [float(r["mean_rho_s"]) for r in rows], label=lab)
        axes[0].set_ylabel(r"peak $|\omega|$ / its value at $t=0$")
        axes[1].set_ylabel(r"peak density deficit / its value at $t=0$")
        axes[2].set_ylabel(r"$\langle \rho s \rangle$  (0 for the exact solution)")
        for ax in axes:
            ax.set_xlabel("domain crossings")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=7)
        axes[0].set_title("Gate 2: vortex strength retained")
        axes[1].set_title("Gate 2: core depth retained")
        axes[2].set_title("Gate 2: entropy production")
        fig.savefig(PLOTS / "longtime_dissipation.png", dpi=130)
        plt.close(fig)
        print(f"wrote {PLOTS / 'longtime_dissipation.png'}")

    # (3) Rank invariance.
    per: dict[str, dict[int, float]] = {}
    for p in sorted(RESULTS.glob("ranks_np*.csv")):
        for r in read_csv(p):
            per.setdefault(r["combo"], {})[int(r["np"])] = float(r["l1_rho"])
    if per:
        fig, ax = plt.subplots(figsize=(6.4, 4.4), constrained_layout=True)
        for combo, by_np in sorted(per.items()):
            nps = sorted(by_np)
            ref = by_np[nps[0]]
            ax.semilogy(nps, [max(abs(by_np[n] - ref) / abs(ref), 1e-18) for n in nps],
                        "o-", label=combo)
        ax.axhline(cfg["ranks"]["rel_tol"], color="k", ls="--", lw=0.9,
                   label=f"band {cfg['ranks']['rel_tol']:.0e}")
        ax.set_xlabel("MPI ranks")
        ax.set_ylabel(r"$|L_1(np) - L_1(1)| / L_1(1)$")
        ax.set_title(f"Gate 3: rank-count invariance at {cfg['ranks']['level']}$^2$")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
        fig.savefig(PLOTS / "rank_invariance.png", dpi=130)
        plt.close(fig)
        print(f"wrote {PLOTS / 'rank_invariance.png'}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--only", metavar="TAG", action="append",
                    help="with --run, dispatch only this case tag (repeatable); "
                         "see --plan for the tags")
    ap.add_argument("--cap", type=int, metavar="SECS",
                    help="with --run, override every selected case's wall-clock cap")
    ap.add_argument("--verdict", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--tables", action="store_true",
                    help="regenerate README section 4's equal-crossing gate-2 "
                         "tables from results/*.csv; no compute")
    a = ap.parse_args()
    if a.plan:
        plan(); return 0
    if a.build:
        return build()
    if a.run:
        return run(a.only, a.cap)
    rc = 0
    if a.verdict:
        rc |= verdict()
    if a.tables:
        rc |= tables()
    if a.plot:
        rc |= plot()
    if not (a.verdict or a.plot or a.tables):
        ap.print_help(); return 64
    return rc


if __name__ == "__main__":
    sys.exit(main())
