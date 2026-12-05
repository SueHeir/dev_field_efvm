#!/usr/bin/env python3
"""Cross-architecture check: aarch64 record set vs one x86_64 run of the same set.

Weakness 12 of this benchmark's README used to read "one architecture": every
reproduction of the committed digits was `aarch64-apple-darwin` on the two Mac
minis, so nothing separated a property of the *scheme* from a property of that
target's `libm` — the initial condition is built from `sin`/`cos`, which are not
bit-specified across platforms, and the two builds differ in FMA contraction.
This script is what retires that, and it is deliberately **not** a bit-for-bit
comparison, because a bit-for-bit comparison across targets would be expected to
fail and would tell you nothing when it did.

What it does instead:

  * matches the two record sets on `(group, mach, n)` and asserts the key sets
    agree, so a run or a field present on one target and not the other is an
    error rather than a silent skip;
  * prints the worst RELATIVE difference in each recorded quantity, so the
    agreement is quantified rather than asserted;
  * compares the RK3 step counts, which are integer and should be identical
    because the CFL path is the same arithmetic on the same grid;
  * re-derives A1, A2 and A3 on EACH target independently and prints both
    verdicts, so what is being compared is the gate's decision and not just
    digits.

A run carrying `"truncated": true` hit the binary's `--max-secs` cap and reached
a different physical time, so it is excluded from the field comparison and named
in the output. It is not a measurement and must not be averaged in.

Usage
-----
  examples/bench_low_mach/x86_compare.py                     # committed sets
  examples/bench_low_mach/x86_compare.py <x86.jsonl>         # against another run

Producing the x86_64 side (one serial process, the binary's own self-gating
invocation, on elizabeth-hpc through the queue — never in the foreground):

  qsub -N lowmach-x86 -q build -- bash -lc "source ~/projects/.build-env && \
      cd <worktree> && cargo build --release -p dev_field_efvm --bin bench_low_mach && \
      ./target/release/bench_low_mach examples/bench_low_mach/asymptotic.toml \
          --out <scratch>/x86-all.jsonl --max-secs 1800"
"""

from __future__ import annotations

import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ARM_DIR = os.path.join(HERE, "results")
X86_DEFAULT = os.path.join(ARM_DIR, "x86", "asymptotic-all-x86_64-linux.jsonl")

# Compared field by field. `dp_rel_initial` is in here on purpose: it is a pure
# function of the initial condition, so if sin/cos differed materially between
# the targets it would show up here first and in isolation.
FIELDS = [
    "dp_rel",
    "dp_rel_initial",
    "vel_l2_err",
    "ke_ratio",
    "umax_ratio",
    "rho_min",
    "rho_max",
    "t_reached",
]


def load_jsonl(path: str) -> list[dict]:
    with open(path) as f:
        return [json.loads(line) for line in f if line.strip()]


def load_arm() -> list[dict]:
    out: list[dict] = []
    for path in sorted(glob.glob(os.path.join(ARM_DIR, "*.jsonl"))):
        out.extend(load_jsonl(path))
    return out


def key(r: dict) -> tuple[str, float, int]:
    return (r["group"], r["mach"], r["n"])


def log_log_slope(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    lx = [math.log(v) for v in xs]
    ly = [math.log(v) for v in ys]
    mx = sum(lx) / n
    my = sum(ly) / n
    return sum((p - mx) * (q - my) for p, q in zip(lx, ly)) / sum((p - mx) ** 2 for p in lx)


def gates(recs: dict) -> tuple[float, float, float, list[float]]:
    row = sorted((r for r in recs.values() if r["group"] == "gated"), key=lambda r: r["mach"])
    if any(r["truncated"] for r in row):
        raise SystemExit(
            "a GATED run is truncated; the asymptotic fit needs every Mach number "
            "at the same t_final, so there is no verdict to report"
        )
    machs = [r["mach"] for r in row]
    q = log_log_slope(machs, [r["dp_rel"] for r in row])
    s = log_log_slope(machs, [r["vel_l2_err"] for r in row])
    return q, s, max(r["vel_l2_err"] for r in row), machs


def main() -> int:
    x86_path = sys.argv[1] if len(sys.argv) > 1 else X86_DEFAULT
    arm = {key(r): r for r in load_arm()}
    x86 = {key(r): r for r in load_jsonl(x86_path)}
    if set(arm) != set(x86):
        raise SystemExit(f"record sets differ on {sorted(set(arm) ^ set(x86))}")
    print(f"{len(arm)} runs matched on (group, mach, n)")

    trunc = sorted(k for k in x86 if x86[k]["truncated"] or arm[k]["truncated"])
    if trunc:
        print(f"EXCLUDED as truncated on at least one target (not measurements): {trunc}")
    compared = [k for k in sorted(arm) if k not in trunc]

    for k in compared:
        if set(arm[k]) != set(x86[k]):
            raise SystemExit(f"{k}: record key sets differ: {set(arm[k]) ^ set(x86[k])}")

    print(f"\nworst RELATIVE difference per field over the {len(compared)} comparable runs:")
    for f in FIELDS:
        worst, at = 0.0, None
        for k in compared:
            va, vx = arm[k][f], x86[k][f]
            rel = abs(va - vx) / abs(va) if va else abs(vx)
            if rel > worst:
                worst, at = rel, k
        print(f"  {f:18s} {worst:.3e}" + (f"  at {at}" if at else "  (exact everywhere)"))

    mism = [(k, arm[k]["steps"], x86[k]["steps"]) for k in compared
            if arm[k]["steps"] != x86[k]["steps"]]
    print(f"\nRK3 step-count mismatches: {len(mism)}"
          + (f" {mism}" if mism else " (integer-identical in every comparable run)"))

    for label, recs in (("aarch64 (committed)", arm), (f"x86_64 ({os.path.basename(x86_path)})", x86)):
        q, s, a3, machs = gates(recs)
        print(f"\n{label} — gated row, M = {machs}:")
        print(f"  A1 q        = {q:.4f}    band [1.8, 2.2]  -> {'PASS' if 1.8 <= q <= 2.2 else 'FAIL'}")
        print(f"  A2 s        = {s:+.4f}    requires >= -0.2 -> {'PASS' if s >= -0.2 else 'FAIL'}")
        print(f"  A3 worst L2 = {a3:.4e}  limit 0.5        -> {'PASS' if a3 <= 0.5 else 'FAIL'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
