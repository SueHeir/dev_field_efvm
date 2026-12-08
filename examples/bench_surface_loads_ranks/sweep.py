#!/usr/bin/env python3
"""Gate the field_efvm_surface cross-rank gather, and regenerate the committed plot.

The binary measures and writes one JSON record per (arm, rank count). This
script owns the *verdict*: every band below is declared here, in source, and
applied to committed records, so a reader can re-derive the PASS/FAIL without a
Mac, without MPI and without re-running anything.

    python3 sweep.py                      # gate the committed records in out/
    python3 sweep.py --out <dir>          # gate records elsewhere
    python3 sweep.py --no-plot            # gates only

Exit status is 0 only if every gate passes; 2 if a required record is missing
(a gate that never ran is not a gate that passed).
"""

import argparse
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# ── The bands, declared before the ladder was run ───────────────────────────
#
# 64 * DBL_EPSILON = 1.4211e-14. The reduction being gated is a sum of N
# same-signed contributions regrouped across ranks; the regrouping error is
# bounded by N * eps * sum|term|, and N = 128 stations on the gated wall at
# ny = 64. 64*eps is that bound to within a factor of 2 and was chosen as a
# round number above it, not fitted to a measurement.
EPS = sys.float_info.epsilon
BAND_REL = 64.0 * EPS

# A force or moment component that is zero by the case's symmetry cannot carry a
# relative band of its own, so each component's band is scaled by its own
# magnitude PLUS the largest component of the same vector. Declared here rather
# than chosen after seeing which components came out small.
def vec_band(serial_vec):
    scale = max(abs(c) for c in serial_vec)
    return [BAND_REL * (abs(c) + scale) for c in serial_vec]


# The negative control: how far the UN-gathered, rank-local total must be from
# the serial one for the ladder to have demonstrated anything. On an even x-split
# rank 0 holds 1/r of the wall, so the shortfall is ~(1 - 1/r); 0.25 is a floor
# that 2 ranks (0.5) and 4 ranks (0.75) both clear with room, and that a
# silently-correct gather could not produce.
BAND_CONTROL_MIN = 0.25

DEFAULT_RANKS = [1, 2, 4]
# The wall the gate is about: on nx = 2*ny the decomposition splits x first, so
# the YLo plane is cut by every seam.
GATED_SIDE = "YLo"
# The wall that exists on exactly one rank, which is the other failure mode.
SINGLE_RANK_SIDE = "XLo"


def load(out_dir):
    recs = {}
    for path in sorted(glob.glob(os.path.join(out_dir, "*.json"))):
        if os.path.basename(path) in ("gates.json",):
            continue
        with open(path) as f:
            r = json.load(f)
        recs[(r["arm"], r["ranks"])] = r
    return recs


def wall_of(rec, side):
    for w in rec["walls"]:
        if w["side"] == side:
            return w
    raise KeyError(f"{side} missing from record (arm={rec['arm']}, ranks={rec['ranks']})")


def rel(a, b):
    """|a - b| / |b|, with 0/0 = 0."""
    if b == 0.0:
        return 0.0 if a == 0.0 else math.inf
    return abs(a - b) / abs(b)


class Gates:
    def __init__(self):
        self.rows = []
        self.diags = []

    def diag(self, name, measured, note=""):
        """A recorded measurement with no band and no verdict."""
        self.diags.append({"name": name, "measured": measured, "note": note})

    def add(self, name, ok, measured, band, note=""):
        self.rows.append(
            {"gate": name, "pass": bool(ok), "measured": measured, "band": band, "note": note}
        )

    @property
    def ok(self):
        return all(r["pass"] for r in self.rows)


def gate_arm(g, arm, recs, bitwise, ranks):
    """Gate one arm's ladder.

    `bitwise` is the arm's *claim*, and it decides which comparisons are gates
    and which are diagnostics:

    * `exact` arm (`bitwise=True`): the fluid state is a closed-form function of
      position and the station geometry is bitwise rank-invariant, so the
      per-station load is too. Everything is gated, including a 0-ulp
      requirement on the re-integrated gathered station set.
    * `cfd` arm (`bitwise=False`): the fluid state is this repo's solver, whose
      viscous operator is documented as NOT bitwise rank-invariant
      (`examples/bench_viscous_periodic_shear`). A decomposed-vs-serial
      comparison there measures the gather PLUS that, so it is **recorded as a
      diagnostic with no band** rather than gated -- declaring a band for it
      after seeing it would be fitting the band to the measurement. What *is*
      gated on this arm is everything that does not depend on the flow being
      rank-invariant: the station bookkeeping, the non-vacuity rows, and the
      agreement of the two independent reduction routes over the SAME field.
    """
    ref = recs.get((arm, 1))
    if ref is None:
        g.add(f"{arm}:record_np1", False, None, None, "serial reference record missing")
        return
    for r in ranks:
        rec = recs.get((arm, r))
        if rec is None:
            g.add(f"{arm}:record_np{r}", False, None, None, "record missing")
            continue
        for side in (GATED_SIDE, SINGLE_RANK_SIDE):
            s = wall_of(ref, side)["gathered"]
            w = wall_of(rec, side)
            gg = w["gathered"]
            tag = f"{arm}:np{r}:{side}"

            # G1 station count conserved exactly. Gated on both arms: it is
            # pure bookkeeping and cannot depend on the flow.
            g.add(f"{tag}:n_stations", gg["n_stations"] == s["n_stations"],
                  gg["n_stations"], s["n_stations"])
            # G2 nothing unmeasured, and every station reported a heat flux.
            g.add(f"{tag}:n_missed", gg["n_missed"] == 0, gg["n_missed"], 0)
            g.add(f"{tag}:n_heat", gg["n_heat"] == gg["n_stations"],
                  gg["n_heat"], gg["n_stations"])
            # G3 area. Gated on both arms: the wetted area is geometry, and the
            # geometry IS bitwise rank-invariant whatever the flow does.
            g.add(f"{tag}:area_rel", rel(gg["area"], s["area"]) <= BAND_REL,
                  rel(gg["area"], s["area"]), BAND_REL)
            # G4/G5/G6 force, moment and heat load against the serial run.
            # Gated on the `exact` arm; a no-band diagnostic on `cfd`.
            for key in ("force", "moment"):
                bands = vec_band(s[key])
                for d, axis in enumerate("xyz"):
                    dev = abs(gg[key][d] - s[key][d])
                    if bitwise:
                        g.add(f"{tag}:{key}_{axis}", dev <= bands[d], dev, bands[d])
                    else:
                        g.diag(f"{tag}:{key}_{axis}_vs_serial", dev,
                               "solver rank-dependence + gather, not gated")
            hd = rel(gg["heat_load"], s["heat_load"])
            if bitwise:
                g.add(f"{tag}:heat_load_rel", hd <= BAND_REL, hd, BAND_REL)
            else:
                g.diag(f"{tag}:heat_load_rel_vs_serial", hd,
                       "solver rank-dependence + gather, not gated")

            # G7 bitwise: the canonically-sorted gathered station set,
            # re-integrated, must be the serial integral to the last bit.
            if bitwise:
                sr = wall_of(ref, side)["reintegrated"]
                rr = w["reintegrated"]
                for key in ("area", "heat_load"):
                    g.add(f"{tag}:bitwise_{key}", rr[key] == sr[key], rr[key], sr[key],
                          "0 ulp required")
                for key in ("force", "moment"):
                    for d, axis in enumerate("xyz"):
                        g.add(f"{tag}:bitwise_{key}_{axis}", rr[key][d] == sr[key][d],
                              rr[key][d], sr[key][d], "0 ulp required")
            else:
                # Not bitwise-gated against the serial run, but the two
                # independent routes to the same global total share the same
                # flow field and so must agree to round-off.
                rr = w["reintegrated"]
                for key in ("force", "moment"):
                    bands = vec_band(rr[key])
                    for d, axis in enumerate("xyz"):
                        dev = abs(gg[key][d] - rr[key][d])
                        g.add(f"{tag}:allreduce_vs_set_{key}_{axis}", dev <= bands[d],
                              dev, bands[d], "same field, two reduction routes")

        # ── Non-vacuity ────────────────────────────────────────────────────
        w = wall_of(rec, GATED_SIDE)
        x = wall_of(rec, SINGLE_RANK_SIDE)
        tag = f"{arm}:np{r}"
        if r == 1:
            g.add(f"{tag}:seam_stations_zero", w["seam_stations"] == 0,
                  w["seam_stations"], 0, "one rank has no seam")
        else:
            g.add(f"{tag}:seam_crossed", w["seam_stations"] > 0,
                  w["seam_stations"], ">0",
                  "stations whose owning cell touches a cross-rank seam")
            g.add(f"{tag}:wall_really_split",
                  w["rank0_local_stations"] < w["gathered"]["n_stations"],
                  w["rank0_local_stations"], f"< {w['gathered']['n_stations']}")
            # The defect, measured: what the un-gathered code reported.
            sref = wall_of(ref, GATED_SIDE)["gathered"]
            loc = w["rank0_local"]
            shortfall = rel(loc["area"], sref["area"])
            g.add(f"{tag}:control_ungathered_is_wrong", shortfall >= BAND_CONTROL_MIN,
                  shortfall, f">= {BAND_CONTROL_MIN}",
                  "rank-0-local area vs the global one -- the old, wrong answer")
        g.add(f"{tag}:ranks_with_gated_wall", w["ranks_with_wall"] == r,
              w["ranks_with_wall"], r, "every rank owns part of the split wall")
        g.add(f"{tag}:single_rank_wall", x["ranks_with_wall"] == 1,
              x["ranks_with_wall"], 1, "XLo is owned by exactly one rank")
        if r > 1:
            # Only meaningful above one rank: `UniformMeshPlugin::decompose_mesh`
            # returns early at `size == 1` and never records a grid, so a
            # 1-rank MPI backend reports its unset default.
            g.add(f"{tag}:decomposition_splits_x", rec["decomposition"][0] == r,
                  rec["decomposition"], f"[{r},1,1]",
                  "the split axis must be the one the gated wall lies in")


def table(g):
    w = max(len(r["gate"]) for r in g.rows) + 2
    out = ["| gate | measured | band | verdict |", "|---|---|---|---|"]
    for r in g.rows:
        def fmt(v):
            if isinstance(v, float):
                return f"{v:.6e}"
            return str(v)
        out.append(
            f"| `{r['gate']}` | {fmt(r['measured'])} | {fmt(r['band'])} | "
            f"{'PASS' if r['pass'] else 'FAIL'} |"
        )
    _ = w
    return "\n".join(out)


def plot(recs, out_dir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # pragma: no cover
        print(f"[sweep] no matplotlib ({e}); skipping plot", file=sys.stderr)
        return
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    FLOOR = 1e-18  # so an exact zero is drawable on a log axis

    def mag(v):
        return math.sqrt(sum(c * c for c in v))

    for ax, arm in zip(axes, ("exact", "cfd")):
        ref = recs.get((arm, 1))
        if ref is None:
            ax.set_title(f"{arm}: no record")
            continue
        s = wall_of(ref, GATED_SIDE)["gathered"]
        sr = wall_of(ref, GATED_SIDE)["reintegrated"]
        rs, g_area, g_force, g_set, ctrl = [], [], [], [], []
        for r in DEFAULT_RANKS:
            rec = recs.get((arm, r))
            if rec is None:
                continue
            w = wall_of(rec, GATED_SIDE)
            rs.append(r)
            g_area.append(max(rel(w["gathered"]["area"], s["area"]), FLOOR))
            g_force.append(max(rel(mag(w["gathered"]["force"]), mag(s["force"])), FLOOR))
            g_set.append(max(rel(mag(w["reintegrated"]["force"]), mag(sr["force"])), FLOOR))
            ctrl.append(max(rel(w["rank0_local"]["area"], s["area"]), FLOOR))
        ax.semilogy(rs, ctrl, "s--", color="tab:orange",
                    label="rank-0 local area (the defect)")
        ax.semilogy(rs, g_force, "o-", color="tab:blue", label="gathered |F| (allreduce)")
        ax.semilogy(rs, g_set, "^-", color="tab:green", label="gathered set, re-integrated |F|")
        ax.semilogy(rs, g_area, "d:", color="tab:purple", label="gathered area")
        ax.axhline(BAND_REL, color="k", ls=":", label=f"band {BAND_REL:.2e}")
        ax.set_ylim(FLOOR / 3, 3.0)
        ax.set_xticks(DEFAULT_RANKS)
        ax.set_xlabel("MPI ranks")
        ax.set_ylabel("relative deviation from the 1-rank run")
        ax.set_title(f"arm `{arm}`, {GATED_SIDE} wall")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7, loc="center right")
    fig.suptitle("field_efvm_surface: rank-count invariance of the gathered wall integral")
    fig.tight_layout()
    d = os.path.join(HERE, "plots")
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "rank_invariance.png")
    fig.savefig(p, dpi=130)
    print(f"[sweep] wrote {p}")
    _ = out_dir


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "out"))
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--ranks", default=",".join(str(r) for r in DEFAULT_RANKS),
                    help="rank counts expected in --out; a missing record is a FAIL")
    args = ap.parse_args()

    recs = load(args.out)
    if not recs:
        print(f"[sweep] no records in {args.out}", file=sys.stderr)
        return 2

    ranks = [int(x) for x in args.ranks.split(",")]
    g = Gates()
    gate_arm(g, "exact", recs, bitwise=True, ranks=ranks)
    if ("cfd", 1) in recs:
        gate_arm(g, "cfd", recs, bitwise=False, ranks=ranks)
    else:
        print("[sweep] cfd arm absent; gating the exact arm only", file=sys.stderr)

    md = ["# bench_surface_loads_ranks gates", ""]
    md.append(f"Records: {', '.join(f'{a}/np{r}' for a, r in sorted(recs))}")
    md.append("")
    md.append(table(g))
    md.append("")
    if g.diags:
        md.append("## Diagnostics (recorded, no band, no verdict)")
        md.append("")
        md.append("| quantity | measured | why not gated |")
        md.append("|---|---|---|")
        for d in g.diags:
            v = f"{d['measured']:.6e}" if isinstance(d["measured"], float) else d["measured"]
            md.append(f"| `{d['name']}` | {v} | {d['note']} |")
        md.append("")
    n_pass = sum(1 for r in g.rows if r["pass"])
    md.append(f"**{n_pass}/{len(g.rows)} gates pass.**")
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "summary.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    with open(os.path.join(args.out, "gates.json"), "w") as f:
        json.dump(
            {"band_rel": BAND_REL, "band_control_min": BAND_CONTROL_MIN,
             "gates": g.rows, "diagnostics": g.diags},
            f, indent=1,
        )

    for r in g.rows:
        if not r["pass"]:
            print(f"FAIL {r['gate']}: measured={r['measured']} band={r['band']} {r['note']}")
    print(f"[sweep] {n_pass}/{len(g.rows)} gates pass")

    if not args.no_plot:
        plot(recs, args.out)

    if g.ok:
        print("ALL CHECKS PASSED")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
