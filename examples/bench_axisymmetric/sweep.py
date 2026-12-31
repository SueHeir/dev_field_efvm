#!/usr/bin/env python3
"""Regenerate every result and plot in `bench_axisymmetric`, and print the
PASS/FAIL table.

Nothing here computes physics: the two Rust binaries own the gates and their own
verdicts, and this script only drives them, collects their JSON, and draws. A
plot that disagreed with a binary's verdict would be a bug in this script.

    python3 examples/bench_axisymmetric/sweep.py              # full ladder
    python3 examples/bench_axisymmetric/sweep.py --nr 40 80   # choose the ladder
    python3 examples/bench_axisymmetric/sweep.py --no-run     # re-plot only
"""
import argparse
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(HERE, "out")
PLOTS = os.path.join(HERE, "plots")
CONE = os.path.join(ROOT, "target", "release", "examples", "bench_axisym_cone")
FREE = os.path.join(ROOT, "target", "release", "examples", "bench_axisym_freestream")

MACHS = [2, 4, 8]
THETAS = [10, 20, 30]


def sh(cmd, log):
    # The logs are committed, so they take stdout only. Error output can hold home
    # paths and host names, also in a good run, and goes to the screen.
    with open(log, "w") as f:
        rc = subprocess.call(cmd, cwd=ROOT, stdout=f)
    return rc


def run_case(tag, cmd):
    """Run one case; return its tag, its exit code and whether it left a record.

    The record and the log go to temporary names and replace those of an earlier run only
    if the case finished (0 = PASS or WITHHELD, 1 = FAIL). A crash changes neither.
    """
    new = {ext: os.path.join(OUT, f"{tag}.{ext}.tmp") for ext in ("json", "log")}
    if os.path.exists(new["json"]):
        os.remove(new["json"])
    rc = sh([*cmd, "--json", new["json"]], new["log"])
    try:
        with open(new["json"]) as f:
            json.load(f)
    except (OSError, ValueError):
        return tag, rc, False
    if rc not in (0, 1):
        return tag, rc, False
    for ext, path in new.items():
        os.replace(path, os.path.join(OUT, f"{tag}.{ext}"))
    return tag, rc, True


def run_cone(m, t, nr, jobs_cap):
    return run_case(
        f"cone_m{m}_t{t}_n{nr}",
        [CONE, "--mach", str(m), "--theta-deg", str(t), "--nr", str(nr),
         "--flux", "muscl_hllc", "--max-seconds", str(jobs_cap)])


def load_record(path):
    """A record, with NaN for every value that the case did not measure."""
    with open(path) as f:
        return {k: math.nan if v is None else v for k, v in json.load(f).items()}


def ladder_title(col):
    """Title of the shock-angle ladder: what the records say about each `nr`.

    `col` is a list of `(nr, record)`, coarsest first.
    """
    err = [abs(c["beta_num_deg"] - c["beta_ref_deg"]) for _, c in col]
    converges = all(b < a for a, b in zip(err, err[1:]))
    by_verdict = {}
    for nr, c in col:
        by_verdict.setdefault(c["verdict"].split()[0], []).append(str(nr))
    said = ", ".join(
        f"{v} at {'nr=' if i == 0 else ''}{' and '.join([', '.join(n[:-1]), n[-1]] if n[1:] else n)}"
        for i, (v, n) in enumerate(by_verdict.items()))
    return (r"$M=2$, $\theta_c=10^\circ$: shock angle "
            + ("converges" if converges else "does not converge") + f"\n({said})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nr", nargs="+", type=int, default=[40, 80, 160])
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--max-seconds", type=int, default=900)
    ap.add_argument("--no-run", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(PLOTS, exist_ok=True)

    if not a.no_run:
        for b in (CONE, FREE):
            if not os.path.exists(b):
                sys.exit(f"missing {b}; cargo build --release --example "
                         f"bench_axisym_freestream --example bench_axisym_cone")
        print("# gate 1: free-stream / quiescent preservation")
        crashed = []
        tag, rc, finished = run_case("freestream", [FREE])
        if not finished:
            crashed.append((tag, rc))
        print("# Taylor-Maccoll reference self-check")
        log = os.path.join(OUT, "tm_self_check.log")
        rc = sh([CONE, "--self-check"], log + ".tmp")
        if rc == 0:
            os.replace(log + ".tmp", log)
        else:
            crashed.append(("tm_self_check", rc))
        print(f"# gate 2 ladder: nr = {a.nr}, {a.jobs} concurrent cases")
        work = [(m, t, nr) for nr in a.nr for m in MACHS for t in THETAS]
        with ThreadPoolExecutor(max_workers=a.jobs) as ex:
            for tag, rc, finished in ex.map(lambda w: run_cone(*w, a.max_seconds), work):
                print(f"  {tag}: rc={rc}")
                if not finished:
                    crashed.append((tag, rc))
        if crashed:
            for tag, rc in crashed:
                print(f"FAIL  {tag}: ended with code {rc} and no record, see out/{tag}.log.tmp "
                      "and the error output above")
            print(f"# {len(crashed)} case(s) crashed. Earlier records are kept and not graded.")
            return 1

    # ── collect ─────────────────────────────────────────────────────────────
    with open(os.path.join(OUT, "freestream.json")) as f:
        fsj = json.load(f)
    print()
    print(f"GATE 1 free-stream/quiescent preservation: "
          f"{'PASS' if fsj['pass'] else 'FAIL'}  "
          f"(band {fsj['band']:.1e}, {len(fsj['cases'])} cases, "
          f"worst E = {max((c['e_all'] for c in fsj['cases'] if c['finite']), default=math.nan):.2e})")

    cases = {}
    for nr in a.nr:
        for m in MACHS:
            for t in THETAS:
                p = os.path.join(OUT, f"cone_m{m}_t{t}_n{nr}.json")
                if os.path.exists(p):
                    cases[(m, t, nr)] = load_record(p)

    print()
    print("GATE 2 Taylor-Maccoll cone")
    hdr = (f"{'M':>3} {'th_c':>5} {'nr':>4} {'cells':>8} {'E_p':>9} "
           f"{'beta_num':>9} {'beta_ref':>9} {'d_beta':>8} {'L1_sm':>10} "
           f"{'order':>6}  verdict")
    print(hdr)
    n_pass = n_fail = n_held = n_not_run = 0
    p1_pass = p2_pass = 0
    p1_worst_abs_ep = 0.0
    p3_total_cols = p3_fail_cols = 0
    BAND_P = 0.02
    BAND_BETA_DEG = 0.5
    BAND_P3_ORDER = 0.8
    for m in MACHS:
        for t in THETAS:
            prev = None
            last_order = None
            for nr in sorted(a.nr):
                c = cases.get((m, t, nr))
                if c is None:
                    n_not_run += 1
                    continue
                v = c["verdict"]
                order = ""
                if not v.startswith("WITHHELD"):
                    if prev is not None and prev > 0 and c["l1_smooth"] > 0:
                        ord_val = math.log2(prev / c["l1_smooth"])
                        order = f"{ord_val:6.2f}"
                        last_order = ord_val
                    prev = c["l1_smooth"]  # NaN for a lost run, so the next rung has no order
                    p1_worst_abs_ep = max(p1_worst_abs_ep, abs(c["e_p"]))
                    if abs(c["e_p"]) <= c["band_p"]:
                        p1_pass += 1
                    if abs(c["beta_num_deg"] - c["beta_ref_deg"]) <= c["band_beta_deg"]:
                        p2_pass += 1
                n_pass += v == "PASS"
                n_fail += v.startswith("FAIL")
                n_held += v.startswith("WITHHELD")
                print(f"{m:>3} {t:>5} {nr:>4} {c['n_cells']:>8} "
                      f"{c['e_p']:>+9.4f} {c['beta_num_deg']:>9.4f} "
                      f"{c['beta_ref_deg']:>9.4f} "
                      f"{c['beta_num_deg'] - c['beta_ref_deg']:>+8.4f} "
                      f"{c['l1_smooth']:>10.3e} {order:>6}  {v}")
            if last_order is not None:
                p3_total_cols += 1
                if last_order < BAND_P3_ORDER:
                    p3_fail_cols += 1
    n_completed = n_pass + n_fail
    n_held_total = n_held + n_not_run
    print(f"# gate 2: {n_pass} PASS, {n_fail} FAIL, {n_held_total} WITHHELD "
          f"({n_held} wall_clock, {n_not_run} not run)")
    print("# gate 3 (r-z vs 3-D jet Mach-disk cross-check): WITHHELD - not run, "
          "see README")

    # Emit machine-readable summary for tools/registry.py (derived solely from
    # the committed JSONs above).
    nohoop = {}
    for tag in ("nohoop_m2_t20_n40", "nohoop_m2_t20_n160",
                "nohoop_m4_t20_n40", "nohoop_m8_t30_n40"):
        np_path = os.path.join(OUT, tag + ".json")
        if os.path.exists(np_path):
            with open(np_path) as f:
                nohoop[tag] = json.load(f)
    m2_t10_n40 = cases.get((2, 10, 40), {})
    m2_t10_n80 = cases.get((2, 10, 80), {})
    m2_t10_n160 = cases.get((2, 10, 160), {})
    summary = {
        "gate": "axisym_cone_summary",
        "band_p": BAND_P,
        "band_beta_deg": BAND_BETA_DEG,
        "band_p3_order": BAND_P3_ORDER,
        "total_matrix": len(MACHS) * len(THETAS) * len(a.nr),
        "completed": n_completed,
        "pass_count": n_pass,
        "fail_count": n_fail,
        "withheld_wall_clock": n_held,
        "withheld_not_run": n_not_run,
        "withheld_total": n_held_total,
        "p1_pass": p1_pass,
        "p1_worst_abs_ep": p1_worst_abs_ep,
        "p2_pass": p2_pass,
        "p3_total_cols": p3_total_cols,
        "p3_fail_cols": p3_fail_cols,
        "m2_t10_n40_dbeta": (m2_t10_n40["beta_num_deg"] - m2_t10_n40["beta_ref_deg"])
        if m2_t10_n40 else None,
        "m2_t10_n80_dbeta": (m2_t10_n80["beta_num_deg"] - m2_t10_n80["beta_ref_deg"])
        if m2_t10_n80 else None,
        "m2_t10_n160_dbeta": (m2_t10_n160["beta_num_deg"] - m2_t10_n160["beta_ref_deg"])
        if m2_t10_n160 else None,
        "m2_t10_n40_spread": m2_t10_n40.get("beta_spread_deg"),
        "m2_t10_n160_spread": m2_t10_n160.get("beta_spread_deg"),
        "nohoop_m2_t20_n160_psurf": nohoop.get("nohoop_m2_t20_n160", {}).get("p_surf_num"),
        "nohoop_m4_t20_n40_psurf": nohoop.get("nohoop_m4_t20_n40", {}).get("p_surf_num"),
        "nohoop_m8_t30_n40_psurf": nohoop.get("nohoop_m8_t30_n40", {}).get("p_surf_num"),
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")

    lost = int(not fsj["pass"] or any(not c["finite"] for c in cases.values()))

    # ── plot ────────────────────────────────────────────────────────────────
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("# matplotlib unavailable; plots skipped")
        return lost

    # Each (M, theta_c) column is plotted at its OWN finest completed rung, not
    # at the globally finest one: with the M = 4 and M = 8 nr = 160 cases
    # WITHHELD on cost, keying every panel off max(nr) would silently drop two
    # thirds of the matrix from the figure. The rung actually used is annotated.
    def finest(m, t):
        for nr in sorted(a.nr, reverse=True):
            c = cases.get((m, t, nr))
            if c is not None and c["finite"] and not c["verdict"].startswith("WITHHELD"):
                return nr, c
        return None, None

    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.4))
    for m, mk in zip(MACHS, "os^"):
        pts = [(t,) + finest(m, t) for t in THETAS]
        pts = [q for q in pts if q[2] is not None]
        if not pts:
            continue
        ax[0].plot([q[0] for q in pts], [q[2]["beta_ref_deg"] for q in pts],
                   "k-", lw=1, alpha=.4)
        ax[0].plot([q[0] for q in pts], [q[2]["beta_num_deg"] for q in pts],
                   mk, label=f"M={m}")
        ax[1].plot([q[0] for q in pts], [100 * q[2]["e_p"] for q in pts],
                   mk + "-", label=f"M={m}")
        for t, nr, c in pts:
            ax[1].annotate(f"n{nr}", (t, 100 * c["e_p"]), fontsize=6,
                           xytext=(2, 3), textcoords="offset points")
    ax[0].set(xlabel=r"cone half-angle $\theta_c$ [deg]",
              ylabel=r"shock angle $\beta$ [deg]",
              title="shock angle vs Taylor-Maccoll\n(lines = reference; finest completed rung)")
    ax[0].legend()
    ax[1].axhspan(-2, 2, color="g", alpha=.12)
    ax[1].set(xlabel=r"cone half-angle $\theta_c$ [deg]",
              ylabel=r"$E_p$ [%]",
              title="surface pressure error at matched $\\theta$\n(band $\\pm$2 %)")
    ax[1].legend()

    # Panel 3: the grid ladder. The M = 2 / theta_c = 10 column -- the one this
    # run existed to settle -- is drawn heavy, because its |d_beta| is what the
    # resolution question turns on.
    ref = None
    for m, mk in zip(MACHS, "os^"):
        for t in THETAS:
            pts = [(cases[(m, t, nr)]["d"], cases[(m, t, nr)]["l1_smooth"])
                   for nr in sorted(a.nr)
                   if (m, t, nr) in cases and cases[(m, t, nr)]["finite"]
                   and not cases[(m, t, nr)]["verdict"].startswith("WITHHELD")]
            if len(pts) > 1:
                hi = (m, t) == (2, 10)
                ax[2].loglog([q[0] for q in pts], [q[1] for q in pts],
                             mk + "-", alpha=1.0 if hi else .55,
                             lw=2.4 if hi else 1.2, ms=7 if hi else 4,
                             label=f"M={m}, {t}deg" + (" (P2 question)" if hi else ""))
                ref = ref or pts
    if ref:
        h0, e0 = ref[0]
        hs = [q[0] for q in ref]
        ax[2].loglog(hs, [e0 * (h / h0) for h in hs], "k--", lw=1,
                     label="1st order")
    ax[2].set(xlabel="logical cell size $h$",
              ylabel=r"$L_1(p)/p_\infty$, smooth",
              title="grid ladder (completed rungs only)")
    ax[2].legend(fontsize=6, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "cone_taylor_maccoll.png"), dpi=130)

    # A second figure the first one cannot carry: the M = 2 / theta_c = 10
    # shock-angle convergence, which is the whole question this gate was re-run
    # to answer. |d_beta| and the locator's own spread on one pair of axes, so a
    # reader can see that the error is three to four spreads at nr = 40 and that
    # both fall at the same rate.
    col = [(nr, cases[(2, 10, nr)]) for nr in sorted(a.nr) if (2, 10, nr) in cases]
    if len(col) > 1:
        f2, b = plt.subplots(1, 2, figsize=(10.5, 4.2))
        hs = [c["d"] for _, c in col]
        db = [abs(c["beta_num_deg"] - c["beta_ref_deg"]) for _, c in col]
        sp = [c["beta_spread_deg"] for _, c in col]
        b[0].loglog(hs, db, "o-", label=r"$|\Delta\beta|$")
        b[0].loglog(hs, sp, "s--", label="locator column spread")
        b[0].loglog(hs, [db[0] * (h / hs[0]) for h in hs], "k:", lw=1,
                    label="1st order")
        b[0].loglog(hs, [db[0] * (h / hs[0]) ** 2 for h in hs], "k-.", lw=1,
                    label="2nd order")
        b[0].axhline(0.5, color="r", lw=1)
        b[0].annotate("P2 band 0.5 deg", (hs[-1], 0.5), fontsize=7,
                      xytext=(2, 3), textcoords="offset points", color="r")
        b[0].set(xlabel="logical cell size $h$", ylabel="deg",
                 title=ladder_title(col))
        b[0].legend(fontsize=7)
        for nr, c in col:
            b[1].plot([nr], [c["beta_num_deg"]], "o",
                      color="tab:red" if c["verdict"].startswith("FAIL") else "tab:green")
            b[1].annotate(f"nr={nr}", (nr, c["beta_num_deg"]), fontsize=7,
                          xytext=(4, -2), textcoords="offset points")
        br = col[0][1]["beta_ref_deg"]
        b[1].axhline(br, color="k", lw=1, label=f"reference {br:.4f} deg")
        b[1].axhspan(br - 0.5, br + 0.5, color="g", alpha=.12,
                     label="P2 band $\\pm 0.5^\\circ$")
        b[1].set(xscale="log", xlabel="radial cells $nr$",
                 ylabel=r"$\beta$ [deg]", title="green = PASS, red = FAIL")
        b[1].legend(fontsize=7)
        f2.tight_layout()
        f2.savefig(os.path.join(PLOTS, "cone_m2_t10_shock_angle_ladder.png"), dpi=130)
        print(f"# wrote {os.path.join(PLOTS, 'cone_m2_t10_shock_angle_ladder.png')}")
    print(f"# wrote {os.path.join(PLOTS, 'cone_taylor_maccoll.png')}")
    return lost


if __name__ == "__main__":
    sys.exit(main())
