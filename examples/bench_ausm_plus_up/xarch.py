#!/usr/bin/env python3
"""Cross-architecture verdict comparison for `bench_ausm_plus_up`.

Every number in this benchmark's README was produced on `x86_64-linux`.
`sweep.py --tag arm64 --run` measures the same matrix on `aarch64-apple-darwin`
into `out/json_arm64/`. This script puts the two side by side **verdict by
verdict** and flags every one that differs.

The aarch64 cylinders have a no-slip wall, so the x86_64 cylinders come from
`out/json_no_slip/`, which has the same wall, and not from `out/json/`.

It does not recompute any physics and it does not decide anything: the verdicts
it compares are produced by `sweep.py`'s own table builders (arms A and D) and
by each case's own JSON (`verdict`, `grade`, `stop_reason` for arms B and C), so
a disagreement here is a disagreement between the two runs, not between this
script and `sweep.py`.

    examples/bench_ausm_plus_up/xarch.py > examples/bench_ausm_plus_up/XARCH.md

Exit status is 0 whether or not verdicts differ -- a difference is a finding to
record, not a harness failure. It is 2 if one of the JSON sets is missing, or if
`out/json_no_slip/` does not hold every cylinder record of the aarch64 set.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAG = "arm64"

spec = importlib.util.spec_from_file_location("ausm_sweep", HERE / "sweep.py")
sweep = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(sweep)


def no_slip_records() -> list[dict]:
    """The x86_64 cylinder records with a no-slip wall; stops if one is missing."""
    names = {p.name for p in (HERE / "out" / f"json_{TAG}").glob("*cyl_*.json")}
    folder = HERE / "out" / "json_no_slip"
    missing = sorted(n for n in names if not (folder / n).is_file())
    if missing or not names:
        print(f"out/json_no_slip lacks {len(missing)} of {len(names)} cylinder records: "
              + ", ".join(missing), file=sys.stderr)
        sys.exit(2)
    recs = [json.loads((folder / n).read_text()) for n in sorted(names)]
    wrong = [r["id"] for r in recs if r.get("wall_velocity") != "no-slip"]
    if wrong:
        print("not a no-slip record: " + ", ".join(wrong), file=sys.stderr)
        sys.exit(2)
    return recs


def side(tag: str) -> dict:
    sweep.set_tag(tag)
    recs = sweep.load_json()
    if not recs:
        return {}
    if not tag:
        old = no_slip_records()
        ids = {r["id"] for r in old}
        recs = [r for r in recs if r.get("id") not in ids] + old
    _, info = sweep.vortex_table(recs)
    byid = {r.get("id"): r for r in recs}
    return dict(recs=recs, byid=byid, verdicts=info["verdicts"], l2=info["l2"],
                series=info["series"])


def ladder(byid: dict) -> dict[tuple[str, str], tuple[str, str]]:
    """Arm (D)'s three-rung fit, recomputed with `sweep.py`'s own usable() rule."""
    import math
    out = {}
    rungs = [sweep.CFLSWEEP_N, sweep.CFLREFINE_N, sweep.CFLREFINE2_N]
    pre = {40: "cfl", 80: "cfl80", 160: "cfl160"}
    for f in sweep.CFLSWEEP_FLUXES:
        for m in sweep.VORTEX_MACH:
            have, status = [], []
            for n in rungs:
                r = byid.get(f"{pre[n]}_{f}_m{m}_c{sweep.CFLREFINE_CFL}")
                ok = bool(r) and r.get("e_v_normalised") is not None \
                    and r.get("stop_reason") in (None, "t_final_reached")
                if ok:
                    have.append((n, float(r["e_v_normalised"])))
                    status.append(f"{n}:ok")
                else:
                    status.append(f"{n}:" + (str(r.get("stop_reason")) if r else "missing"))
            if len(have) >= 2:
                xs = [math.log(n) for n, _ in have]
                ys = [math.log(v) for _, v in have]
                xm, ym = sum(xs) / len(xs), sum(ys) / len(ys)
                den = sum((x - xm) ** 2 for x in xs)
                order = -sum((x - xm) * (y - ym) for x, y in zip(xs, ys)) / den
                out[(f, m)] = (f"{order:.3f} over {len(have)} rungs", ",".join(status))
            else:
                out[(f, m)] = ("—", ",".join(status))
    return out


def main() -> int:
    x86 = side("")
    arm = side(TAG)
    if not x86:
        print("no primary JSON in out/json", file=sys.stderr)
        return 2
    if not arm:
        print(f"no tagged JSON in out/json_{TAG}", file=sys.stderr)
        return 2

    rows: list[tuple[str, str, str, str]] = []   # (what, x86, arm, flag)

    def add(what: str, a: str, b: str) -> None:
        rows.append((what, a, b, "" if a == b else "**DIFFERS**"))

    # ── arms (A): the gated L1/L2/L3 verdicts, from sweep.py's own builder ────
    for k in sorted(set(x86["verdicts"]) | set(arm["verdicts"])):
        add(f"arm (A) {k}", x86["verdicts"].get(k, "absent"),
            arm["verdicts"].get(k, "absent"))
    # arm (A) L2 for the reported fluxes too -- not gated, but a verdict.
    for f in sweep.VORTEX_FLUXES:
        if f == "ausm":
            continue
        for m in sweep.VORTEX_MACH:
            add(f"arm (A) L2_m{m} ({f}, reported)",
                x86["l2"].get((f, m), "absent"), arm["l2"].get((f, m), "absent"))

    # ── arm (B): each case's own verdict, straight out of its JSON ───────────
    bcases = [c["id"] for c in sweep.cases() if c["arm"] in ("quirk_duct", "cylinder")]
    for cid in bcases:
        ra, rb = x86["byid"].get(cid), arm["byid"].get(cid)
        add(f"arm (B) {cid} verdict",
            (ra or {}).get("verdict", "absent"), (rb or {}).get("verdict", "absent"))
        if cid.startswith("cyl_"):
            add(f"arm (B) {cid} grade",
                str((ra or {}).get("grade", "absent")), str((rb or {}).get("grade", "absent")))

    # ── arm (C): within-band yes/no on Delta/R, from the sub-cell records ────
    for cid in [c for c in bcases if c.startswith("cyl_")]:
        def band(s: dict) -> str:
            r = s["byid"].get(f"standoff_{cid}")
            if not r or r.get("rel_err_gradmax") is None:
                return "absent"
            return "within 5%" if abs(r["rel_err_gradmax"]) <= sweep.BAND_STANDOFF_REL \
                else "outside 5%"
        add(f"arm (C) {cid} grad-max within band", band(x86), band(arm))

    # ── arm (D): reported-only, but the fitted order IS the finding ──────────
    la, lb = ladder(x86["byid"]), ladder(arm["byid"])
    for f in sweep.CFLSWEEP_FLUXES:
        for m in sweep.VORTEX_MACH:
            add(f"arm (D) fitted order {f} M={m}", la[(f, m)][0], lb[(f, m)][0])

    # ── every case: did it finish, or was it cut off / did it diverge? ───────
    for c in sweep.cases():
        def st(s: dict) -> str:
            r = s["byid"].get(c["id"])
            if not r:
                return "absent"
            if r.get("verdict") == "NO_RESULT":
                return "NO_RESULT"
            return str(r.get("stop_reason"))
        add(f"stop_reason {c['id']}", st(x86), st(arm))

    # ── how far apart are the NUMBERS, not just the verdicts? ───────────────
    # Verdict agreement is the question the goal asks, but it is a coarse
    # instrument: two runs could straddle the same side of a band and still
    # disagree in the fourth digit. So every scalar that is a *result* is also
    # compared directly. Wall clock, step count and anything naming a host are
    # excluded -- the Macs are several times faster, which is a throughput
    # statement and not a result.
    SKIP = {"wall_s", "wall_seconds", "steps", "steps_done", "steps_requested",
            "host", "arch", "arm", "id", "gated", "case", "verdict",
            "stop_reason", "note", "source_json", "source_host", "max_seconds",
            "flux_key", "grade", "target"}
    # A case that went non-physical on both sides is NOT compared digit by digit.
    # Both runs answered the same question the same way -- "it diverged" -- but
    # the state after a divergence is not a result and the two machines have no
    # reason to agree on it. Those cases are listed on their own below.
    worst: list[tuple[float, str, str, float, float]] = []
    nscalar = 0
    nonphys: list[str] = []
    for cid in sorted(set(x86["byid"]) & set(arm["byid"])):
        ra, rb = x86["byid"][cid], arm["byid"][cid]
        if ra.get("stop_reason") != rb.get("stop_reason"):
            continue
        if ra.get("stop_reason") == "nonphysical":
            nonphys.append(cid)
            continue
        for k in sorted(set(ra) & set(rb)):
            if k in SKIP:
                continue
            va, vb = ra[k], rb[k]
            if isinstance(va, bool) or isinstance(vb, bool):
                continue
            if not isinstance(va, (int, float)) or not isinstance(vb, (int, float)):
                continue
            nscalar += 1
            den = max(abs(float(va)), abs(float(vb)))
            rel = 0.0 if den == 0.0 else abs(float(va) - float(vb)) / den
            worst.append((rel, cid, k, float(va), float(vb)))
    worst.sort(reverse=True)

    diff = [r for r in rows if r[3]]
    print("<!-- generated by `examples/bench_ausm_plus_up/xarch.py`; do not edit by hand -->")
    print("# `bench_ausm_plus_up` — x86_64 against aarch64, verdict by verdict\n")
    print("* **x86_64**: `out/json/`, except the cylinders, which are in `out/json_no_slip/`")
    print(f"* **aarch64**: `out/json_{TAG}/`\n")
    print("**The cylinders in both columns have a no-slip wall.** The benchmark now uses a "
          "free-slip wall (`out/json/`), which was not run on aarch64.\n")
    print("Arm (C) runs no flow: `sweep.py --standoff` reads the stagnation line of each "
          "cylinder record and locates the shock on it, on x86_64 in both columns. So its "
          "columns differ only through the flow solution.\n")
    print(f"**{len(rows)} verdicts compared, {len(diff)} differ.**\n")
    if diff:
        print("Differing verdicts first:\n")
        print("| verdict | x86_64 | aarch64 | |")
        print("|---|---|---|---|")
        for w, a, b, fl in diff:
            print(f"| {w} | `{a}` | `{b}` | {fl} |")
        print()
    if worst:
        print(f"**{nscalar} scalar results compared directly** (every numeric field of "
              "every case that stopped for the same reason on both sides, minus wall "
              "clock, step count and host). Worst relative disagreements:\n")
        print("| case | field | x86_64 | aarch64 | rel. diff |")
        print("|---|---|---|---|---|")
        for rel, cid, k, va, vb in worst[:12]:
            print(f"| `{cid}` | `{k}` | `{va!r}` | `{vb!r}` | `{rel:.3e}` |")
        exact = sum(1 for r in worst if r[0] == 0.0)
        print(f"\n{exact} of {nscalar} are bit-identical; the largest disagreement is "
              f"`{worst[0][0]:.3e}` relative.\n")
    if nonphys:
        print(f"{len(nonphys)} case(s) went **non-physical on both architectures** and "
              "are deliberately excluded from the scalar comparison above — the post-"
              "divergence state is not a result and the two machines have no reason to "
              "agree on it. What matters is that the same cases diverged: "
              + ", ".join(f"`{c}`" for c in nonphys) + ".\n")

    print("Full comparison:\n")
    print("| verdict | x86_64 | aarch64 | |")
    print("|---|---|---|---|")
    for w, a, b, fl in rows:
        print(f"| {w} | `{a}` | `{b}` | {fl} |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
