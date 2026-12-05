#!/usr/bin/env python3
"""Mesh-refinement ladder + plots for the Blasius flat-plate viscous gate.

    $BENCH_PYTHON examples/bench_blasius_plate/sweep.py              # run + plot
    $BENCH_PYTHON examples/bench_blasius_plate/sweep.py --stage run  # run only (stdlib)
    $BENCH_PYTHON examples/bench_blasius_plate/sweep.py --stage plot # plot committed JSON

The `run` stage is **pure stdlib** so it can execute on a machine without
numpy/matplotlib (the Mac fleet); the `plot` stage needs numpy + matplotlib and is
meant to run on elizabeth-hpc under `$BENCH_PYTHON`.  The two talk only through
`results/*.json`, which the Rust binary writes.

The ladder holds the wall-normal grading function fixed (`height`, `stretch`) and
scales `(nx, ny)` together, so every level is the same stretching function sampled
more finely: `dy_wall ∝ 1/ny` and `dx ∝ 1/nx`.  That makes it a self-similar mesh
family, which is what an observed-order fit needs.

`LEVELS` is the ladder; `PROBES` are extra single runs used to *measure* a
systematic instead of asserting it (currently: the same mesh at half the Mach
number, which isolates the compressible-solver-vs-incompressible-reference error).
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RESULTS = os.path.join(HERE, "results")
PLOTS = os.path.join(HERE, "plots")
BIN = os.path.join(REPO, "target", "release", "bench_blasius_plate")

# (nx, ny), coarse -> fine.  nx/ny held at ~4.5 so dx/dy_wall is level-independent;
# `height` and `stretch` come from config.toml unchanged, so the whole ladder is one
# stretching function sampled more finely.
#
# Every nx is a multiple of 29, and that is load-bearing, not cosmetic: the plate's
# leading edge is the cell FACE where `leading_edge_slip_system` stops reflecting v,
# and the Blasius scaling measures x from there.  x_le = 0.3 L lands exactly on a
# face iff x_le/dx = 0.3 nx / 1.45 = 6 nx / 29 is an integer.  With nx = 204 it does
# not: the real origin sits 0.207 cells (1.47 mm) upstream of the nominal 0.3 L,
# which at the first station (x ~ 0.1 m) is a +1.45 % error in x and so a +0.72 %
# bias in every sqrt(Re_x)-scaled thickness and a -0.72 % bias in Cf sqrt(Re_x) —
# large enough, and mesh-dependent enough, to have been the whole of delta*'s
# "negative observed order".  nx in {145, 203, 290, 406} puts the origin exactly on
# a face, identically, on every rung.  (main.rs snaps x_le to a face regardless and
# reports the offset, so an off-grid nx is visible rather than silent.)
LEVELS = [(145, 32), (203, 45), (290, 64), (406, 90)]

# Extra diagnostic runs: (label, {toml overrides}).
# Probes run on LEVELS[PROBE_LEVEL] rather than on the gated rung: the point is to
# isolate a *modelling* difference at fixed mesh, which any fixed mesh does, and the
# coarsest rung makes it cheap.
PROBE_LEVEL = 0
PROBES = [
    # Halving M at fixed Re_L and fixed mesh changes nothing in the incompressible
    # reference, so whatever it moves is the compressibility systematic.
    ("mach010", {"flow.mach": 0.1}),
]

# Station-range variants: the SAME gate, same bands, reported at a different band
# of Re_x.  Doubling Re_L and doubling every station keeps the decade and keeps the
# stations at the same x/L, but doubles sqrt(Re_x) at the first station, so the
# first station sits 28.8 delta_99 from the leading edge instead of 20.4 and the
# O(Re_x^-1/2) error in the *reference* at that station falls from ~1.0 % to ~0.7 %.
# This is the "move the first station out of the leading-edge region" experiment,
# not a band change: tol_theta stays at 0.05.
SHIFT_LEVELS = [2, 3]
SHIFT = ("shift2e5", {
    "flow.reynolds_l": 200000.0,
    "validation.re_x": [20000.0, 40000.0, 70000.0, 120000.0, 200000.0],
})

PALETTE = ["#4477aa", "#ee6677", "#228833", "#ccbb44", "#66ccee", "#aa3377"]
REF_COLOR = "#000000"


# ── config generation ────────────────────────────────────────────────────────

def read_config():
    with open(os.path.join(HERE, "config.toml")) as fh:
        return fh.read()


def gated_level():
    """The ladder rung that `config.toml` itself defines — the gated case.

    Keeping this derived from `config.toml` (rather than hard-coded) means
    `validation/run.sh`, which runs `config.toml` directly, and `sweep.py` can
    never disagree about which rung carries the PASS/FAIL.
    """
    src = read_config()
    got = {}
    cur = None
    for line in src.splitlines():
        m = re.match(r"^\s*\[([A-Za-z_][\w]*)\]\s*$", line)
        if m:
            cur = m.group(1)
            continue
        if cur == "grid":
            m = re.match(r"^\s*(nx|ny)\s*=\s*(\d+)", line)
            if m:
                got[m.group(1)] = int(m.group(2))
    if "nx" not in got or "ny" not in got:
        raise SystemExit("sweep.py: could not read grid.nx/grid.ny from config.toml")
    level = (got["nx"], got["ny"])
    if level not in LEVELS:
        raise SystemExit(
            f"sweep.py: config.toml is {level[0]}x{level[1]}, which is not one of the "
            f"ladder levels {LEVELS}. Add it, or point config.toml at a rung."
        )
    return level


def override(src, key, value):
    """Set `section.key = value` in a flat TOML body (one value per line)."""
    section, field = key.split(".")
    out, cur, done = [], None, False
    for line in src.splitlines():
        m = re.match(r"^\s*\[([A-Za-z_][\w]*)\]\s*$", line)
        if m:
            cur = m.group(1)
        elif cur == section and re.match(rf"^\s*{field}\s*=", line):
            rendered = "true" if value is True else "false" if value is False else repr(value)
            comment = line.split("#", 1)
            tail = ("  # " + comment[1].strip()) if len(comment) > 1 else ""
            line = f"{field} = {rendered}{tail}"
            done = True
        out.append(line)
    if not done:
        raise SystemExit(f"sweep.py: could not find {key} in config.toml")
    return "\n".join(out) + "\n"


def case_config(label, overrides):
    src = read_config()
    for k, v in overrides.items():
        src = override(src, k, v)
    src = override(src, "output.json", f"examples/bench_blasius_plate/results/{label}.json")
    src = override(src, "output.label", label)
    return src


# ── run stage ────────────────────────────────────────────────────────────────

def cases():
    gated = gated_level()
    out = []
    for nx, ny in LEVELS:
        # The label names the MESH and nothing else.  It deliberately does not
        # encode which rung is gated: which rung config.toml points at is a policy
        # choice that can move (it moved once already, 290x64 -> 406x90), and if the
        # artifact filename carried it, moving it would orphan a committed result
        # and force a re-run of a rung whose numbers had not changed.  "Which rung
        # is gated" is carried as the third element here and as `_gated` on the
        # loaded dict, read straight from config.toml by gated_level().
        out.append((f"ny{ny}", {"grid.nx": nx, "grid.ny": ny}, (nx, ny) == gated))
    pnx, pny = LEVELS[PROBE_LEVEL]
    for label, ov in PROBES:
        o = {"grid.nx": pnx, "grid.ny": pny}
        o.update(ov)
        out.append((label, o, False))
    for li in SHIFT_LEVELS:
        nx, ny = LEVELS[li]
        o = {"grid.nx": nx, "grid.ny": ny}
        o.update(SHIFT[1])
        out.append((f"{SHIFT[0]}_ny{ny}", o, False))
    return out


def shift_labels():
    return [f"{SHIFT[0]}_ny{LEVELS[li][1]}" for li in SHIFT_LEVELS]


def run_stage(jobs, keep_configs):
    if not os.path.exists(BIN):
        raise SystemExit(
            f"sweep.py: {BIN} not found.\n"
            "  build it first:  cargo build --release -p dev_field_efvm "
            "--bin bench_blasius_plate\n"
            "  (on the Mac fleet: mac-run -- cargo build --release "
            "--bin bench_blasius_plate)"
        )
    os.makedirs(RESULTS, exist_ok=True)
    cfg_dir = os.path.join(HERE, "generated")
    os.makedirs(cfg_dir, exist_ok=True)

    todo = [c for c in cases() if not jobs or c[0] in jobs]
    paths = []
    for label, ov, _ in todo:
        p = os.path.join(cfg_dir, f"{label}.toml")
        with open(p, "w") as fh:
            fh.write(
                "# GENERATED by sweep.py from config.toml — do not edit.\n"
                f"# overrides: {ov}\n"
            )
            fh.write(case_config(label, ov))
        paths.append((label, p))

    def one(item):
        label, path = item
        log = os.path.join(RESULTS, f"{label}.log")
        with open(log, "w") as fh:
            rc = subprocess.call([BIN, os.path.relpath(path, REPO)], cwd=REPO,
                                 stdout=fh, stderr=subprocess.STDOUT)
        verdict = "?"
        with open(log) as fh:
            for line in fh:
                if line.startswith("VALIDATION:"):
                    verdict = line.strip()
        print(f"[run] {label:<16} rc={rc}  {verdict}", flush=True)
        return label, rc

    # One OS process per case, all concurrent: the solver is single-threaded, so
    # the ladder is embarrassingly parallel across cores.
    with ThreadPoolExecutor(max_workers=min(len(paths), os.cpu_count() or 4)) as ex:
        results = list(ex.map(one, paths))

    if not keep_configs:
        shutil.rmtree(cfg_dir, ignore_errors=True)
    return results


# ── analysis helpers (stdlib) ────────────────────────────────────────────────

def load(label):
    p = os.path.join(RESULTS, f"{label}.json")
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)


def all_results():
    out = []
    for label, _, gated in cases():
        d = load(label)
        if d is not None:
            d["_label"] = label
            d["_gated"] = gated
            out.append(d)
    return out


def ladder(results):
    """Ladder levels only (excludes the probes), coarse -> fine."""
    want = {f"ny{ny}" for _, ny in LEVELS}
    return sorted([r for r in results if r["_label"] in want], key=lambda r: r["ny"])


def summary(results):
    lines = []
    lad = ladder(results)
    lines.append("## Mesh-refinement ladder")
    lines.append("")
    lines.append("| level | nx x ny | dy_wall [m] | cells in d99 (lo..hi Re_x) | "
                 "max |Cf err| | max |d* err| | max |theta err| | max |d99 err| | "
                 "max profile L2 | max |u_e/U-1| | steps | wall s | verdict |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in lad:
        st = r["stations"]
        lines.append(
            "| {label} | {nx} x {ny} | {dyw:.3e} | {clo}..{chi} | {ecf:.2f}% | {eds:.2f}% | "
            "{eth:.2f}% | {ed:.2f}% | {l2:.4f} | {ee:.2f}% | {steps} | {wall:.0f} | {verdict} |".format(
                label=r["_label"], nx=r["nx"], ny=r["ny"], dyw=r["dy_wall"],
                clo=st[0]["cells_in_delta"], chi=st[-1]["cells_in_delta"],
                ecf=100 * max(s["cf_rel_err"] for s in st),
                eds=100 * max(s["dstar_rel_err"] for s in st),
                eth=100 * max(s["theta_rel_err"] for s in st),
                ed=100 * max(s["eta99_rel_err"] for s in st),
                l2=max(s["profile_l2"] for s in st),
                ee=100 * max(abs(s["u_edge_ratio"] - 1.0) for s in st),
                steps=r["steps"], wall=r["wall_seconds"],
                verdict="PASS" if r["pass"] else "FAIL",
            )
        )
    lines.append("")
    gated = [r for r in results if r["_gated"]]
    if gated:
        g = gated[0]
        lines.append(f"## Gated level ({g['_label']}: {g['nx']} x {g['ny']})")
        lines.append("")
        lines.append("| Re_x | x [m] | cells in d99 | Cf*sqrt(Re_x) | err | eta_99 | err | "
                     "d* coef | err | theta coef | err | profile L2 | neg. control | "
                     "u_e/U | rho_e/rho |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for s in g["stations"]:
            lines.append(
                "| {rex:.0f} | {x:.4f} | {n} | {cf:.5f} | {ecf:.2f}% | {e99:.4f} | {e99e:.2f}% | "
                "{ds:.4f} | {dse:.2f}% | {th:.4f} | {the:.2f}% | {l2:.4f} | {neg:.4f} | "
                "{ue:.4f} | {re:.4f} |".format(
                    rex=s["re_x"], x=s["x"], n=s["cells_in_delta"], cf=s["cf_scaled"],
                    ecf=100 * s["cf_rel_err"], e99=s["eta99"], e99e=100 * s["eta99_rel_err"],
                    ds=s["dstar_scaled"], dse=100 * s["dstar_rel_err"],
                    th=s["theta_scaled"], the=100 * s["theta_rel_err"],
                    l2=s["profile_l2"], neg=s["profile_l2_wrong_nu"],
                    ue=s["u_edge_ratio"], re=s["rho_edge_ratio"],
                )
            )
        lines.append("")
        lines.append(f"Reference: `Cf*sqrt(Re_x)` = {g['cf_ref']:.6f}, "
                     f"`eta_99` = {g['eta99_ref']:.6f}, "
                     f"`d*` = {g['dstar_ref']:.6f}, `theta` = {g['theta_ref']:.6f}.")
        lines.append("")

    # Probe comparison: same mesh, different Mach.
    probe_labels = [p[0] for p in PROBES]
    probes = [r for r in results if r["_label"] in probe_labels]
    if probes and gated:
        lines.append("## Probes (same mesh as ladder level %d x %d)"
                     % LEVELS[PROBE_LEVEL])
        lines.append("")
        lines.append("| run | M | max |Cf err| | max |d* err| | max |theta err| | "
                     "max |d99 err| | max profile L2 | max |u_e/U-1| | rho_e/rho_inf span |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        base = [r for r in results if r["_label"] == f"ny{LEVELS[PROBE_LEVEL][1]}"]
        for r in base + probes:
            st = r["stations"]
            lines.append(
                "| {l} | {m} | {ecf:.2f}% | {eds:.2f}% | {eth:.2f}% | {ed:.2f}% | "
                "{l2:.4f} | {ee:.2f}% | {rlo:.5f}..{rhi:.5f} |".format(
                    l=r["_label"], m=r["mach"],
                    ecf=100 * max(s["cf_rel_err"] for s in st),
                    eds=100 * max(s["dstar_rel_err"] for s in st),
                    eth=100 * max(s["theta_rel_err"] for s in st),
                    ed=100 * max(s["eta99_rel_err"] for s in st),
                    l2=max(s["profile_l2"] for s in st),
                    ee=100 * max(abs(s["u_edge_ratio"] - 1.0) for s in st),
                    rlo=min(s["rho_edge_ratio"] for s in st),
                    rhi=max(s["rho_edge_ratio"] for s in st),
                )
            )
        lines.append("")

    # ── Richardson extrapolation of the two integral thicknesses ────────────
    lad = ladder(results)
    if len(lad) >= 3:
        lines.append("## Richardson extrapolation across the ladder (%s)"
                     % ", ".join("%dx%d" % (r["nx"], r["ny"]) for r in lad))
        lines.append("")
        lines.append("Fit `q(h) = q_0 + C h^p` in `h = dy_wall` over every rung, per station "
                     "(`p` scanned, `q_0`/`C` least-squares). `q_0` is the mesh-converged "
                     "value: the error left at `q_0` is **not** discretization error.")
        lines.append("")
        for key, ref_key, name, tol_key in (
            ("theta_scaled", "theta_ref", "theta", "tol_theta"),
            ("dstar_scaled", "dstar_ref", "d*", "tol_dstar"),
            ("cf_scaled", "cf_ref", "Cf*sqrt(Re_x)", "tol_cf"),
        ):
            rows = richardson(results, key, ref_key)
            if not rows or any(x is None for x in rows):
                continue
            tol = lad[-1][tol_key]
            lines.append(f"### {name}  (reference {rows[0]['ref']:.6f}, band {100*tol:.0f} %)")
            lines.append("")
            lines.append("| Re_x | " + " | ".join(
                "%dx%d" % (r["nx"], r["ny"]) for r in lad)
                + " | extrapolated q_0 | fitted p | fit rms | err(finest) | err(q_0) |")
            lines.append("|---" * (len(lad) + 6) + "|")
            pegged = False
            for row in rows:
                peg = row["order"] <= 0.21 or row["order"] >= 3.99
                pegged = pegged or peg
                lines.append("| {rex:.0f} | {vals} | {f0:.5f} | {p:.2f}{flag} | {rms:.2e} | "
                             "{ef:.2f}% | {e0:.2f}% |".format(
                    rex=row["re_x"],
                    vals=" | ".join(f"{v:.5f}" for v in row["values"]),
                    f0=row["f0"], p=row["order"], flag=" (!)" if peg else "",
                    rms=row["rms"],
                    ef=100 * row["err_finest"], e0=100 * row["err_extrap"]))
            if pegged:
                lines.append("")
                lines.append("`(!)` = the fitted `p` ran into the scan bound [0.2, 4.0]: "
                             "`q_0 + C h^p` does not describe that station's rungs. Pegged **low** "
                             "with a large `fit rms` means the sequence is not monotone in `h`, so "
                             "the station is not in the asymptotic range and its `q_0` extrapolates "
                             "nothing; pegged **high** with a tiny `fit rms` means the rungs have "
                             "already stopped moving and `q_0` is just the finest value. Either way, "
                             "read the row as a diagnosis, not a result.")
            lines.append("")
            # Does the mesh-converged residual scale like the reference's own
            # truncation error?  Blasius is the leading term of an Re_x^(-1/2)
            # expansion, so a residual going as Re_x^(-1/2) is consistent with
            # REFERENCE error; one that does not is the solver's.
            m = _loglog_slope([r["re_x"] for r in rows],
                              [r["err_extrap"] for r in rows])
            if m is not None:
                lines.append(
                    "Extrapolated error vs `Re_x`, fitted: `err ~ Re_x^%.2f` "
                    "(the reference's own neglected second-order boundary-layer term "
                    "is `O(Re_x^-0.50)`).\n" % m)

    # ── the station-range variant ───────────────────────────────────────────
    shifts = [r for r in results if r["_label"] in shift_labels()]
    if shifts:
        lines.append("## Station range moved out of the leading-edge region")
        lines.append("")
        lines.append("Same gate, same bands, `Re_L` and every station doubled: `Re_x` "
                     "2e4..2e5 instead of 1e4..1e5. Still exactly a decade, still the same "
                     "`x/L`, but the first station sits `sqrt(Re_x)/eta_99` = 28.8 `delta_99` "
                     "from the leading edge instead of 20.4, and the reference's own "
                     "`O(Re_x^-1/2)` error there falls from about 1.0 % to 0.7 %.")
        lines.append("")
        lines.append("| run | nx x ny | Re_L | Re_x range | cells in d99 (lo..hi) | "
                     "max |Cf err| | max |d* err| | max |theta err| | theta err @ lowest station | "
                     "max |d99 err| | max profile L2 | max |u_e/U-1| | verdict |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in shifts:
            st = r["stations"]
            lines.append(
                "| {l} | {nx} x {ny} | {rel:.0f} | {r0:.0f}..{r1:.0f} | {clo}..{chi} | "
                "{ecf:.2f}% | {eds:.2f}% | {eth:.2f}% | {eth0:.2f}% | {ed:.2f}% | {l2:.4f} | "
                "{ee:.2f}% | {v} |".format(
                    l=r["_label"], nx=r["nx"], ny=r["ny"], rel=r["reynolds_l"],
                    r0=st[0]["re_x"], r1=st[-1]["re_x"],
                    clo=st[0]["cells_in_delta"], chi=st[-1]["cells_in_delta"],
                    ecf=100 * max(s["cf_rel_err"] for s in st),
                    eds=100 * max(s["dstar_rel_err"] for s in st),
                    eth=100 * max(s["theta_rel_err"] for s in st),
                    eth0=100 * st[0]["theta_rel_err"],
                    ed=100 * max(s["eta99_rel_err"] for s in st),
                    l2=max(s["profile_l2"] for s in st),
                    ee=100 * max(abs(s["u_edge_ratio"] - 1.0) for s in st),
                    v="PASS" if r["pass"] else "FAIL"))
        lines.append("")

    # ── leading edge, or resolution? ────────────────────────────────────────
    pool = [r for r in results if r["_label"] in
            {f"ny{ny}"
             for nx, ny in LEVELS} | set(shift_labels())]
    if len(pool) >= 4:
        lines.append("## Is `theta`'s error the leading edge, or the resolution?")
        lines.append("")
        lines.append("Every station of every run, pooled and sorted by how many cells lie "
                     "inside `delta_99`. `Re_x` and `N(delta_99)` are independent here because "
                     "the `Re_L = 2e5` variant halves `nu`, which shrinks `delta_99` by "
                     "`sqrt(2)` at fixed mesh: it moves a station *downstream in Re_x* while "
                     "making it *less resolved*. If `theta`'s error tracks `Re_x` (distance "
                     "from the singular leading edge, in `delta_99`), it should fall along "
                     "this table only where `Re_x` is large. If it tracks `N(delta_99)`, it "
                     "should fall monotonically down the table regardless of `Re_x`.")
        lines.append("")
        lines.append("| N(delta_99) | run | Re_x | x/delta_99 | theta err | d* err | Cf err | d99 err |")
        lines.append("|---|---|---|---|---|---|---|---|")
        rows = []
        for r in pool:
            for st in r["stations"]:
                rows.append((st["cells_in_delta"], r["_label"], st))
        for n, label, st in sorted(rows, key=lambda t: (t[0], t[2]["re_x"])):
            lines.append("| {n} | {l} | {rex:.0f} | {xd:.1f} | {th:.2f}% | {ds:.2f}% | "
                         "{cf:.2f}% | {d9:.2f}% |".format(
                n=n, l=label, rex=st["re_x"],
                xd=st["re_x"] ** 0.5 / 4.909989596654,
                th=100 * st["theta_rel_err"], ds=100 * st["dstar_rel_err"],
                cf=100 * st["cf_rel_err"], d9=100 * st["eta99_rel_err"]))
        lines.append("")

    # ── what delta*'s and theta's error is made of ──────────────────────────
    if lad:
        lines.append("## Integral-thickness error budget (lowest-Re_x station)")
        lines.append("")
        lines.append("`quad` = the midpoint rule's own quadrature error as % of the "
                     "reference, estimated as (midpoint - trapezoid)/3 on the *same* "
                     "discrete profile (midpoint is `I - h^2 g''/24`, trapezoid is "
                     "`I + h^2 g''/12`, so their difference is 3x the midpoint error): "
                     "the share of the reported error that is quadrature, not solution. "
                     "`outer` = the `eta` in [`eta_99`, `eta_max`] part of the integral "
                     "(Blasius: `d*` 0.004889, `theta` 0.004864) — the cut region. "
                     "`n_win`/`eta_cen` = cells in the edge-average window and their "
                     "`dy`-weighted `eta` centroid; `fb` = nearest-cell fallback fired. "
                     "`u_far` = max `u/U_inf` over `eta` in [5, 12], which does not depend on "
                     "the window convention at all. `x_le off` = how far the snapped "
                     "leading-edge face sits from the requested `x_le`, in cells.")
        lines.append("")
        lines.append("| level | dy_wall | x_le off [dx] | d* err | d* quad | d* outer | "
                     "theta err | theta quad | theta outer | n_win | eta_cen | fb | u_far/U |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in lad:
            st = r["stations"][0]
            dx = r["dx"]
            lines.append(
                "| {l} | {h:.3e} | {off:+.3f} | {eds:+.2f}% | {q:+.2f}% | {o:.5f} | "
                "{eth:+.2f}% | {qt:+.2f}% | {ot:.5f} | {n} | {cen:.3f} | {fb} | {uf:.5f} |".format(
                    l=r["_label"], h=r["dy_wall"],
                    off=r.get("x_le_offset", 0.0) / dx,
                    eds=100 * (st["dstar_scaled"] / r["dstar_ref"] - 1.0),
                    q=100 * (st["dstar_scaled"] - st.get("dstar_pwl_scaled", st["dstar_scaled"])) / (3 * r["dstar_ref"]),
                    o=st.get("dstar_outer_scaled", float("nan")),
                    eth=100 * (st["theta_scaled"] / r["theta_ref"] - 1.0),
                    qt=100 * (st["theta_scaled"] - st.get("theta_pwl_scaled", st["theta_scaled"])) / (3 * r["theta_ref"]),
                    ot=st.get("theta_outer_scaled", float("nan")),
                    n=st.get("n_edge_cells", "?"), cen=st.get("eta_edge_sample", float("nan")),
                    fb="yes" if st.get("edge_fallback") else "no",
                    uf=st.get("u_far_ratio", float("nan"))))
        lines.append("")
        lines.append("Same station, `d*`/`theta` recomputed from the committed per-cell "
                     "profiles with `u_e` taken at a **fixed** `eta` instead of the "
                     "mesh-dependent window average — if the ladder is still non-monotone "
                     "here, the window convention is not the cause:")
        lines.append("")
        hdrs = [("window, cut 8 (as gated)", "cur", None),
                ("u_e at eta = 6", 6.0, None),
                ("u_e at eta = 7", 7.0, None),
                ("u_e at eta = 8", 8.0, None),
                ("u_e = max, eta 5..12", None, None),
                ("window, cut at eta = 6", "window", 6.0),
                ("window, cut at eta = 7", "window", 7.0)]
        lines.append("| level | " + " | ".join("d* / theta err: " + h[0] for h in hdrs) + " |")
        lines.append("|---" * (len(hdrs) + 1) + "|")
        for r in lad:
            st = r["stations"][0]
            cells = []
            for _, mode, cut in hdrs:
                if mode == "cur":
                    cells.append("%+.2f%% / %+.2f%%" % (
                        100 * (st["dstar_scaled"] / r["dstar_ref"] - 1.0),
                        100 * (st["theta_scaled"] / r["theta_ref"] - 1.0)))
                    continue
                got = renormalised_thicknesses(r, st, mode, cut)
                if got is None:
                    cells.append("-")
                    continue
                ds, th, _ue = got
                # A shorter cut truncates the reference integral too: compare like
                # with like by integrating f'(eta) over the same window.
                dsr, thr = _reference_window(r, 8.0 if cut is None else cut)
                cells.append("%+.2f%% / %+.2f%%" % (
                    100 * (ds / dsr - 1.0), 100 * (th / thr - 1.0)))
            lines.append("| %s | %s |" % (r["_label"], " | ".join(cells)))
        lines.append("")
    return "\n".join(lines)


def _fit_power(h, f):
    """Least-squares fit f(h) = f0 + C h^p over >= 3 rungs; returns (f0, C, p, rms).

    This is Richardson extrapolation done over the whole ladder instead of a
    three-point formula: the ladder's refinement ratio is not exactly constant
    (ny 32 -> 45 -> 64 -> 90 gives 1.406, 1.422, 1.406), so a three-point formula
    would silently assume one.  `p` is scanned; `f0` and `C` are linear given `p`.
    """
    import math
    best = None
    steps = 2000
    lo_p, hi_p = 0.2, 4.0
    for k in range(steps + 1):
        pw = lo_p + (hi_p - lo_p) * k / steps
        x = [hi ** pw for hi in h]
        n = len(x)
        sx = sum(x); sy = sum(f); sxx = sum(xi * xi for xi in x)
        sxy = sum(xi * fi for xi, fi in zip(x, f))
        den = n * sxx - sx * sx
        if abs(den) < 1e-300:
            continue
        c = (n * sxy - sx * sy) / den
        f0 = (sy - c * sx) / n
        rms = math.sqrt(sum((f0 + c * xi - fi) ** 2 for xi, fi in zip(x, f)) / n)
        if best is None or rms < best[3]:
            best = (f0, c, pw, rms)
    return best


def richardson(results, key, ref_key):
    """Per-station Richardson extrapolation of `key` across the whole ladder.

    Returns a list of dicts, one per station index, with the extrapolated value,
    the fitted order, the fit residual, and the extrapolated error against the
    reference.  The point of this is to split the raw error into
    "discretization, which refinement removes" and "whatever is left", which for
    this case is the O(Re_x^-1/2) reference error plus the solver's far-field
    over-speed.  A raw 5.16 % cannot tell those apart; this can.
    """
    lad = ladder(results)
    if len(lad) < 3:
        return []
    h = [r["dy_wall"] for r in lad]
    ref = lad[-1][ref_key]
    nst = min(len(r["stations"]) for r in lad)
    out = []
    for k in range(nst):
        f = [r["stations"][k][key] for r in lad]
        fit = _fit_power(h, f)
        if fit is None:
            out.append(None)
            continue
        f0, c, pw, rms = fit
        out.append(dict(
            re_x=lad[-1]["stations"][k]["re_x"],
            levels=[r["_label"] for r in lad],
            values=f,
            f0=f0, order=pw, rms=rms, ref=ref,
            err_finest=abs(f[-1] - ref) / ref,
            err_extrap=abs(f0 - ref) / ref,
        ))
    return out


def _loglog_slope(x, y):
    """Least-squares slope of log y vs log x; None if any value is non-positive."""
    import math
    if len(x) < 3 or any(v <= 0 for v in x) or any(v <= 0 for v in y):
        return None
    lx = [math.log(v) for v in x]
    ly = [math.log(v) for v in y]
    n = len(lx)
    mx = sum(lx) / n
    my = sum(ly) / n
    den = sum((v - mx) ** 2 for v in lx)
    if den <= 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / den


def _interp(xs, ys, x):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        m = (lo + hi) // 2
        if xs[m] <= x:
            lo = m
        else:
            hi = m
    t = (x - xs[lo]) / (xs[hi] - xs[lo])
    return ys[lo] + t * (ys[hi] - ys[lo])


def renormalised_thicknesses(r, st, eta_fixed, eta_cut=None):
    """Recompute (d*, theta) coefficients for one station with `u_e` redefined as
    the profile value at a FIXED eta, interpolated — i.e. a sample height that does
    not move with the mesh.

    This is the test that rules the edge-window convention in or out as the cause of
    delta*'s non-monotone ladder.  It needs no new solver run: the committed JSON
    carries eta and u/u_e per cell, and the wall-normal mesh is reproduced exactly
    from (ny, height, stretch).
    """
    import math
    ny, H, a = r["ny"], r["height"], r["stretch"]
    d = math.exp(a) - 1.0
    ye = [H * (math.exp(a * j / ny) - 1.0) / d for j in range(ny + 1)]
    yc = [0.5 * (ye[j] + ye[j + 1]) for j in range(ny)]
    dy = [ye[j + 1] - ye[j] for j in range(ny)]
    eta, rr = st["eta"], st["u_over_ue"]
    n = len(eta)
    if n < 3:
        return None
    sc = eta[0] / yc[0]                      # eta per metre, as the solver built it
    uU = [v * st["u_edge_ratio"] for v in rr]  # u / U_inf
    if eta_fixed == "window":
        ue = st["u_edge_ratio"]
    elif eta_fixed is None:
        ue = max(v for e, v in zip(eta, uU) if 5.0 <= e <= 12.0)
    else:
        ue = _interp(eta, uU, eta_fixed)
    y_cut = (r["eta_max"] if eta_cut is None else eta_cut) / sc
    ds = th = 0.0
    for j in range(n):
        lo, hi = yc[j] - 0.5 * dy[j], yc[j] + 0.5 * dy[j]
        if lo >= y_cut:
            break
        w = min(hi, y_cut) - lo
        g = uU[j] / ue
        ds += (1.0 - g) * w
        th += g * (1.0 - g) * w
    return ds * sc, th * sc, ue


_REF_CACHE = {}


def _reference_window(r, eta_cut):
    """Blasius `d*` and `theta` integrated over `eta` in [0, eta_cut].

    Needed because the cut-sensitivity test below shortens the window, and the
    reference integral has to be shortened with it or the comparison is rigged.
    `eta_cut = 8` reproduces the committed `dstar_ref`/`theta_ref` to 5 decimals.
    """
    key = round(eta_cut, 6)
    if key in _REF_CACHE:
        return _REF_CACHE[key]
    eta, fp = [], []
    with open(os.path.join(HERE, "blasius_reference.csv")) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.replace(",", " ").split()
            try:
                vals = [float(x) for x in parts[:3]]
            except ValueError:
                continue
            eta.append(vals[0])
            fp.append(vals[2])
    n = 20000
    h = eta_cut / n
    ds = th = 0.0
    for k in range(n):
        v = _interp(eta, fp, (k + 0.5) * h)
        ds += (1.0 - v) * h
        th += v * (1.0 - v) * h
    _REF_CACHE[key] = (ds, th)
    return ds, th


def observed_orders(results):
    """Least-squares slope of log(error) vs log(dy_wall) across the ladder."""
    import math
    lad = ladder(results)
    if len(lad) < 3:
        return {}
    h = [math.log(r["dy_wall"]) for r in lad]
    orders = {}
    for name, pick in (
        ("Cf", lambda st: max(s["cf_rel_err"] for s in st)),
        ("delta99", lambda st: max(s["eta99_rel_err"] for s in st)),
        ("profile_L2", lambda st: max(s["profile_l2"] for s in st)),
        ("dstar", lambda st: max(s["dstar_rel_err"] for s in st)),
        ("theta", lambda st: max(s["theta_rel_err"] for s in st)),
    ):
        e = [math.log(pick(r["stations"])) for r in lad]
        n = len(h)
        hm = sum(h) / n
        em = sum(e) / n
        num = sum((hi - hm) * (ei - em) for hi, ei in zip(h, e))
        den = sum((hi - hm) ** 2 for hi in h)
        orders[name] = num / den
    return orders


# ── plot stage ───────────────────────────────────────────────────────────────

def plot_stage(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    os.makedirs(PLOTS, exist_ok=True)
    lad = ladder(results)
    gated = next((r for r in results if r["_gated"]), None)
    if gated is None:
        raise SystemExit("sweep.py: no gated-level result in results/ — run the run stage first")

    ref = np.loadtxt(os.path.join(HERE, "blasius_reference.csv"), delimiter=",", comments="#")
    r_eta, r_fp = ref[:, 0], ref[:, 2]

    # ---- 1. profiles at every station, gated mesh -------------------------
    fig, ax = plt.subplots(figsize=(6.0, 4.4), dpi=150)
    ax.plot(r_fp, r_eta, "-", color=REF_COLOR, lw=2.0, zorder=1,
            label="Blasius $f'(\\eta)$ (ODE shooting)")
    # negative control: the same reference, but with nu wrong by the configured
    # factor. For nu -> f*nu the profile drawn in the TRUE eta coordinate is
    # f'(eta/sqrt(f)), i.e. the same curve stretched by sqrt(f) in eta.
    wf = gated.get("wrong_nu_factor", 2.0)
    ax.plot(r_fp, r_eta * wf ** 0.5, "--", color="#999999", lw=1.2, zorder=1,
            label=f"negative control ($\\nu \\times {wf:g}$)")
    for k, s in enumerate(gated["stations"]):
        ax.plot(s["u_over_ue"], s["eta"], "o", ms=3.4, mfc="none",
                color=PALETTE[k % len(PALETTE)], zorder=2,
                label=f"$Re_x$ = {s['re_x']:.3g}")
    ax.axhline(gated["eta99_ref"], color="#bbbbbb", lw=0.8, ls=":")
    ax.text(0.02, gated["eta99_ref"] + 0.08, "$\\eta_{99}$ = %.3f" % gated["eta99_ref"],
            fontsize=7, color="#666666")
    ax.set_xlabel("$u / u_e$")
    ax.set_ylabel("$\\eta = y\\,\\sqrt{u_e/(\\nu_e x)}$")
    ax.set_xlim(0, 1.08)
    ax.set_ylim(0, gated["eta_max"])
    ax.set_title("Blasius similarity profile, %d x %d mesh" % (gated["nx"], gated["ny"]))
    ax.legend(fontsize=7, loc="lower right")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "profiles.png"))
    plt.close(fig)

    # ---- 2. skin friction vs Re_x, all levels ----------------------------
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.0, 5.4), dpi=150, sharex=True,
                                 gridspec_kw={"height_ratios": [2, 1]})
    rex = np.array([s["re_x"] for s in gated["stations"]])
    grid = np.logspace(np.log10(rex.min() * 0.8), np.log10(rex.max() * 1.25), 100)
    a1.loglog(grid, gated["cf_ref"] / np.sqrt(grid), "-", color=REF_COLOR, lw=2.0,
              label="Blasius $C_f = %.6f/\\sqrt{Re_x}$" % gated["cf_ref"])
    for k, r in enumerate(lad):
        x = [s["re_x"] for s in r["stations"]]
        y = [s["cf"] for s in r["stations"]]
        a1.loglog(x, y, "o--", ms=4, lw=0.9, color=PALETTE[k % len(PALETTE)],
                  label="%d x %d" % (r["nx"], r["ny"]))
    a1.set_ylabel("$C_f$")
    a1.set_title("Skin friction over a decade of $Re_x$")
    a1.legend(fontsize=7)
    a1.grid(True, which="both", alpha=0.25)

    tol = gated["tol_cf"]
    a2.axhspan(-100 * tol, 100 * tol, color="#ddcc77", alpha=0.30,
               label="pass band $\\pm$%.0f%%" % (100 * tol))
    a2.axhline(0.0, color=REF_COLOR, lw=1.0)
    for k, r in enumerate(lad):
        x = [s["re_x"] for s in r["stations"]]
        y = [100 * (s["cf_scaled"] / r["cf_ref"] - 1.0) for s in r["stations"]]
        a2.semilogx(x, y, "o--", ms=4, lw=0.9, color=PALETTE[k % len(PALETTE)])
    a2.set_xlabel("$Re_x$")
    a2.set_ylabel("$C_f$ error [%]")
    a2.legend(fontsize=7, loc="best")
    a2.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "skin_friction.png"))
    plt.close(fig)

    # ---- 3. thicknesses -------------------------------------------------
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.2, 3.6), dpi=150)
    a1.axhline(gated["eta99_ref"], color=REF_COLOR, lw=2.0,
               label="Blasius $\\eta_{99}$ = %.4f" % gated["eta99_ref"])
    t = gated["tol_delta99"]
    a1.axhspan(gated["eta99_ref"] * (1 - t), gated["eta99_ref"] * (1 + t),
               color="#ddcc77", alpha=0.30, label="pass band $\\pm$%.0f%%" % (100 * t))
    for k, r in enumerate(lad):
        a1.semilogx([s["re_x"] for s in r["stations"]],
                    [s["eta99"] for s in r["stations"]], "o--", ms=4, lw=0.9,
                    color=PALETTE[k % len(PALETTE)], label="%d x %d" % (r["nx"], r["ny"]))
    a1.set_xlabel("$Re_x$")
    a1.set_ylabel("$\\delta_{99}\\sqrt{Re_x}/x$")
    a1.set_title("99 % thickness")
    a1.legend(fontsize=6.5)
    a1.grid(True, which="both", alpha=0.25)

    for name, key, ref_key, col in (
        ("$\\delta^*$", "dstar_scaled", "dstar_ref", PALETTE[0]),
        ("$\\theta$", "theta_scaled", "theta_ref", PALETTE[1]),
    ):
        a2.semilogx([s["re_x"] for s in gated["stations"]],
                    [100 * (s[key] / gated[ref_key] - 1.0) for s in gated["stations"]],
                    "o-", ms=4, color=col, label=f"{name} (ref {gated[ref_key]:.4f})")
    a2.axhline(0.0, color=REF_COLOR, lw=1.0)
    a2.set_xlabel("$Re_x$")
    a2.set_ylabel("error [%]")
    for name, key, ref_key, col, tol in (
        ("$\\delta^*$ band", "dstar_scaled", "dstar_ref", PALETTE[0], gated["tol_dstar"]),
        ("$\\theta$ band", "theta_scaled", "theta_ref", PALETTE[1], gated["tol_theta"]),
    ):
        a2.axhline(100 * tol, color=col, lw=0.8, ls="--")
        a2.text(rex.min(), 100 * tol, " %s %.0f%%" % (name, 100 * tol),
                fontsize=6, color=col, va="bottom")
    a2.set_title("Integral thicknesses (both gated), %d x %d" % (gated["nx"], gated["ny"]))
    a2.legend(fontsize=7)
    a2.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "thicknesses.png"))
    plt.close(fig)

    # ---- 4. mesh convergence -------------------------------------------
    orders = observed_orders(results)
    fig, ax = plt.subplots(figsize=(5.6, 4.0), dpi=150)
    h = np.array([r["dy_wall"] for r in lad])
    series = (
        ("max $|C_f$ err$|$", lambda st: max(s["cf_rel_err"] for s in st), "Cf"),
        ("max $|\\delta_{99}$ err$|$", lambda st: max(s["eta99_rel_err"] for s in st), "delta99"),
        ("max profile L2", lambda st: max(s["profile_l2"] for s in st), "profile_L2"),
        ("max $|\\delta^*$ err$|$", lambda st: max(s["dstar_rel_err"] for s in st), "dstar"),
        ("max $|\\theta$ err$|$", lambda st: max(s["theta_rel_err"] for s in st), "theta"),
    )
    anchor = None
    for k, (name, pick, okey) in enumerate(series):
        e = np.array([pick(r["stations"]) for r in lad])
        if anchor is None:
            anchor = e[-1]
        ax.loglog(h, e, "o-", ms=5, color=PALETTE[k % len(PALETTE)],
                  label=f"{name}  (order {orders.get(okey, float('nan')):.2f})")
    # The Richardson-extrapolated residual at the worst (lowest-Re_x) station: the
    # error that is left when the mesh is taken to zero, i.e. the part refinement
    # cannot remove. Drawn so the asymptote is visible next to the band, because
    # that is the whole question this ladder was run to answer.
    for key, ref_key, label, col in (
        ("theta_scaled", "theta_ref", "$\\theta$", PALETTE[4]),
        ("dstar_scaled", "dstar_ref", "$\\delta^*$", PALETTE[3]),
    ):
        rows = richardson(results, key, ref_key)
        if rows and rows[0] is not None:
            ax.axhline(rows[0]["err_extrap"], color=col, lw=1.0, ls="-.")
            ax.text(h[0], rows[0]["err_extrap"],
                    " %s extrapolated residual %.2f%%" % (label, 100 * rows[0]["err_extrap"]),
                    fontsize=6, color=col, va="bottom")
    for key, tol in (("tol_theta", lad[-1]["tol_theta"]), ("tol_dstar", lad[-1]["tol_dstar"])):
        ax.axhline(tol, color="#bbbbbb", lw=0.7, ls=":")
    ax.loglog(h, anchor * (h / h[-1]), ":", color="#888888", lw=1.2, label="first order")
    ax.loglog(h, anchor * (h / h[-1]) ** 2, "--", color="#888888", lw=1.2,
              label="second order")
    ax.set_xlabel("$\\Delta y_{wall}$ [m]   ($\\Delta x \\propto \\Delta y_{wall}$)")
    ax.set_ylabel("relative error (worst station)")
    ax.set_title("Mesh-refinement ladder")
    ax.legend(fontsize=7)
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "convergence.png"))
    plt.close(fig)

    # ---- 5. approach to steady state -----------------------------------
    fig, ax = plt.subplots(figsize=(6.0, 3.8), dpi=150)
    t = gated["history"]["t_over_ft"]
    for k, (s, series) in enumerate(zip(gated["stations"], gated["history"]["cf_scaled"])):
        ax.plot(t, series, "-", lw=1.3, color=PALETTE[k % len(PALETTE)],
                label=f"$Re_x$ = {s['re_x']:.3g}")
    ax.axhline(gated["cf_ref"], color=REF_COLOR, lw=1.6,
               label="Blasius $2f''(0)$ = %.5f" % gated["cf_ref"])
    ax.set_xlabel("$t\\,U_\\infty/L$ (flow-throughs)")
    ax.set_ylabel("$C_f\\sqrt{Re_x}$")
    ax.set_ylim(0.5 * gated["cf_ref"], 3.0 * gated["cf_ref"])
    ax.set_title("Approach to steady state (impulsive start), %d x %d"
                 % (gated["nx"], gated["ny"]))
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "history.png"))
    plt.close(fig)

    print(f"[plot] wrote 5 figures to {PLOTS}")


# ── README splice ────────────────────────────────────────────────────────────

BEGIN = "<!-- BEGIN sweep summary (generated by sweep.py --update-readme) -->"
END = "<!-- END sweep summary -->"


def update_readme(body):
    """Replace the block between the two markers in README.md with `body`.

    The README's result tables are therefore not transcribed by hand: they are
    exactly what the binary printed, and `sweep.py --update-readme` re-derives them
    from `results/*.json`.  Everything outside the markers is prose and is left
    alone.
    """
    path = os.path.join(HERE, "README.md")
    with open(path) as fh:
        src = fh.read()
    if BEGIN not in src or END not in src:
        raise SystemExit(
            f"sweep.py: README.md is missing the {BEGIN!r} / {END!r} markers")
    head, rest = src.split(BEGIN, 1)
    _, tail = rest.split(END, 1)
    with open(path, "w") as fh:
        fh.write(head + BEGIN + "\n\n" + body.rstrip() + "\n\n" + END + tail)
    print(f"[readme] spliced {len(body.splitlines())} lines into {path}")


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", choices=("run", "plot", "all"), default="all")
    ap.add_argument("--only", nargs="*", default=[],
                    help="run only these case labels (see LEVELS/PROBES)")
    ap.add_argument("--keep-configs", action="store_true",
                    help="leave the generated TOMLs in generated/ for inspection")
    ap.add_argument("--update-readme", action="store_true",
                    help="splice the printed summary tables into README.md between "
                         "its sweep-summary markers")
    args = ap.parse_args()

    rc = 0
    if args.stage in ("run", "all"):
        for label, code in run_stage(args.only, args.keep_configs):
            if code != 0:
                rc = 1

    results = all_results()
    if not results:
        raise SystemExit("sweep.py: no results in results/")

    if args.stage in ("plot", "all"):
        plot_stage(results)

    body = summary(results)
    orders = observed_orders(results)
    if orders:
        body += ("\nObserved order of the worst-station error vs `dy_wall` "
                 "(and `dx`, refined together), fitted across every rung: "
                 + ", ".join(f"`{k}` **{v:.2f}**" for k, v in orders.items()) + ".\n")
    print()
    print(body)
    print()

    gated = [r for r in results if r["_gated"]]
    verdict = None
    if gated:
        verdict = "PASS" if gated[0]["pass"] else "FAIL"
        line = (f"SWEEP VERDICT (gated level {gated[0]['_label']}, "
                f"{gated[0]['nx']} x {gated[0]['ny']}): {verdict}")
        print(line)
        body += "\n" + line + "\n"
        if verdict == "FAIL":
            rc = 1
    if args.update_readme:
        update_readme(body)
    return rc


if __name__ == "__main__":
    sys.exit(main())
