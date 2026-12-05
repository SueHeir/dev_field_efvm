#!/usr/bin/env python3
"""Compare the x86_64-unknown-linux-gnu re-run in ``out/x86/`` against the
aarch64-apple-darwin records this benchmark gates.

Why this exists: every committed number of this benchmark came from the two Mac
minis, and the number that made its predecessor FAIL (a self-convergence
difference of 3.9e-13 of U) sat on the f64 round-off floor — exactly the kind of
value that an FMA-contracting target reproduces differently. This script answers
"does it?" with digits instead of an assumption. Nothing here is gated;
``sweep.py`` scores ``out/json/`` only.

    python3 examples/bench_stokes_first/x86_crosscheck.sh      # produce out/x86/
    python3 examples/bench_stokes_first/x86_compare.py         # this table
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

CASE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sweepmod", CASE / "sweep.py")
sw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sw)

X86 = CASE / "out" / "x86"
ARM = CASE / "out" / "json"
OLD = CASE / "out" / "superseded_ny32"


def rel(a: float, b: float) -> float:
    return abs(a - b) / abs(b) if b else float("inf")


def ladder(d: Path, ks: list[int], pref: str) -> tuple[list[float], list[float], list[list[float]]]:
    runs = {k: json.loads((d / f"{pref}{k:05d}.json").read_text()) for k in ks}
    uw = runs[ks[0]]["constants"]["U_wall_m_s"]
    dts = [runs[k]["dt_s"] for k in ks]
    out = []
    for j in range(len(runs[ks[-1]]["profiles"])):
        pr = {k: runs[k]["profiles"][j]["u"] for k in ks}
        out.append([sw.rms([(a - b) / uw for a, b in zip(pr[ks[i]], pr[ks[i + 1]])])
                    for i in range(len(ks) - 1)])
    ts = [p["t_s"] for p in runs[ks[-1]]["profiles"]]
    return dts, ts, out


def main() -> int:
    if not X86.exists():
        print(f"no {X86}; run x86_crosscheck.sh first")
        return 2
    print("=" * 78)
    print("bench_stokes_first — x86_64-unknown-linux-gnu against aarch64-apple-darwin")
    print("=" * 78)

    print("\nGATE 1, relative L2 of u against U erfc(eta) [T1, T2, T3]")
    l2 = {"x86_64": [], "aarch64": []}
    for ny in sw.SPACE_NY:
        x = json.loads((X86 / f"profile_ny{ny}.json").read_text())
        a = json.loads((ARM / f"profile_ny{ny}.json").read_text())
        xs = [s["l2_rel"] for s in x["samples"]]
        as_ = [s["l2_rel"] for s in a["samples"]]
        l2["x86_64"].append(xs)
        l2["aarch64"].append(as_)
        print(f"  ny={ny:4d}  x86_64  " + ", ".join(f"{v:.6e}" for v in xs))
        print(f"           {a['arch']:7s}  " + ", ".join(f"{v:.6e}" for v in as_))
        print(f"           worst relative difference {max(rel(u, v) for u, v in zip(xs, as_)):.2e}")
    for arch in ("x86_64", "aarch64"):
        ords = [sw.fit_slope([1.0 / n for n in sw.SPACE_NY],
                             [l2[arch][i][j] for i in range(len(sw.SPACE_NY))])
                for j in range(3)]
        print(f"  fitted spatial order, {arch:8s}: " + ", ".join(f"{o:.4f}" for o in ords))

    for label, d_x86, d_ref, ks, pref in [
        ("GATE 2, the ladder this PR gates (ny = 16)",
         X86, ARM, sw.TIME_K, f"time_ny{sw.TIME_NY}_k"),
        ("GATE 2, the SUPERSEDED ladder (ny = 32) that produced the FAIL",
         X86, OLD, [120, 240, 480, 960, 1920, 3840], "time_ny32_k"),
    ]:
        print(f"\n{label}")
        print("  d_k = ||u_k - u_(k+1)||_2 / U, coarsest dt first")
        try:
            dts, ts, dx = ladder(d_x86, ks, pref)
            _, _, da = ladder(d_ref, ks, pref)
        except FileNotFoundError as exc:
            print(f"  skipped: {exc}")
            continue
        for j, t in enumerate(ts):
            print(f"  t = {t:.4e} s")
            print("    x86_64   " + ", ".join(f"{v:.4e}" for v in dx[j]))
            print("    aarch64  " + ", ".join(f"{v:.4e}" for v in da[j]))
            print("    rel diff " + ", ".join(f"{rel(u, v):8.1e}" for u, v in zip(dx[j], da[j])))
            for arch, dd in (("x86_64", dx[j]), ("aarch64", da[j])):
                nk, _, stall = sw.screen_rungs(dd)
                fit5 = sw.fit_slope(dts[:-1], dd)
                fitk = sw.fit_slope(dts[:nk], dd[:nk]) if nk >= 3 else float("nan")
                print(f"    {arch:8s} per-rung rule keeps {nk}/{len(dd)} -> {fitk:.4f}"
                      f"   (all {len(dd)} rungs, the superseded rule -> {fit5:.4f})"
                      + (f"  STALL: {stall}" if stall else ""))

    print("\nGATE 3, momentum and displacement thickness (ny = 512)")
    for p, arch in ((X86 / "thickness_ny512.json", "x86_64"),
                    (ARM / "thickness_ny512.json", None)):
        d = json.loads(p.read_text())
        print(f"  {arch or d['arch']:8s} theta exponent {d['theta_t_exponent']:.6f}, "
              f"worst |theta/theta_exact - 1| "
              f"{max(abs(s['theta_ratio'] - 1.0) for s in d['samples']):.4e}; "
              f"delta_1 exponent {d['delta1_t_exponent']:.6f}")

    hc = CASE / "out" / "hostcmp"
    if hc.exists():
        print("\nHOST-TO-HOST: the same superseded ny = 32 ladder re-run per machine")
        print("  (committed = the predecessor's records, made on Elizabeths-Mac-Mini-2)")
        ks = [120, 240, 480, 960, 1920, 3840]
        sets = {}
        for d in sorted(hc.iterdir()):
            if d.is_dir() and (d / f"time_ny32_k{ks[0]:05d}.json").exists():
                sets[d.name] = d
        sets["committed(mini-2)"] = OLD
        sets["x86_64-linux"] = X86
        got = {}
        for name, d in sets.items():
            try:
                dts, ts, dd = ladder(d, ks, "time_ny32_k")
            except FileNotFoundError:
                continue
            got[name] = (dts, ts, dd)
        for j in range(3):
            t = next(iter(got.values()))[1][j]
            print(f"  t = {t:.4e} s")
            for name, (dts, ts, dd) in got.items():
                nk, _, _ = sw.screen_rungs(dd[j])
                fitk = sw.fit_slope(dts[:nk], dd[j][:nk]) if nk >= 3 else float("nan")
                print(f"    {name:22s} " + ", ".join(f"{v:.6e}" for v in dd[j])
                      + f"   all-5 {sw.fit_slope(dts[:-1], dd[j]):.4f}"
                      + f"   per-rung({nk}) {fitk:.4f}")
        for d in sorted(hc.iterdir()):
            r = d / "rustc.txt"
            if r.is_file():
                print(f"  {d.name}: " + " | ".join(r.read_text().split()))

    print("\nNON-GATED round-off diagnostics (max over every run of each set)")
    for name, paths in (
        ("x86_64  ny=16 ladder", sorted(X86.glob("time_ny16_k*.json"))),
        ("aarch64 ny=16 ladder", sorted(ARM.glob("time_ny16_k*.json"))),
        ("x86_64  ny=32 ladder", sorted(X86.glob("time_ny32_k*.json"))),
        ("aarch64 ny=32 ladder", sorted(OLD.glob("time_ny32_k*.json"))),
    ):
        if not paths:
            continue
        ss = [s for p in paths for s in json.loads(p.read_text())["samples"]]
        print(f"  {name}: max u_top/U {max(s['u_top_over_U'] for s in ss):.4e}, "
              f"max Mach {max(s['mach_max'] for s in ss):.4e}, "
              f"max |dT| {max(abs(s['dT_max_K']) for s in ss):.3e} K, "
              f"max |drho|/rho0 {max(s['drho_rel_max'] for s in ss):.3e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
