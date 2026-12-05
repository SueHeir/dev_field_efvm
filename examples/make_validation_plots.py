#!/usr/bin/env python3
"""Regenerate the README-embedded figures and per-example READMEs for the
top-level dev_field_efvm examples.

This script OWNS and OVERWRITES ``examples/<case>/README.md`` for the cases it
lists, so it is also where those READMEs' claims have to be true. Three rules,
after the 2026-11-28 inventory reconciliation:

1. Every case carries an explicit ``status``. ``validation`` means it compares
   against a reference this repo did not produce and exits non-zero outside its
   band; ``verification`` means it is a real gate but only against itself;
   ``demo`` means it compares against nothing and prints no verdict. A demo's
   README must say so and must not carry a plot captioned "validation".
2. Every number plotted or quoted here is a number some executable in this repo
   actually printed, on the case it is attached to. (The previous version of
   this script captioned the *demo* ``sod_shock_tube`` with the exact-Riemann
   convergence data from ``crates/cfd_solver/tests/sod_exact_convergence.rs``
   and captioned the *multi-rank ghost-exchange* binary ``p4est_multirank``
   with the AMR order data from ``crates/test_cfd/tests/
   p4est_isentropic_vortex_order.rs``. Both sets of numbers were real; both were
   attached to a case that does not produce them.)
3. Bands are quoted from the example's own config/source. Nothing here widens a
   band. (2026-12-05: the cylinder band here used to say only "relative Cd error
   and a flat steady plateau, with lift as a diagnostic". The two real gates are
   Cd within 5% and Cd peak-to-peak within 2%; lift is printed and not gated, as
   ``main.rs`` shows. The band is now stated numerically, as the others are.)

``periodic_advected_pulse`` is deliberately absent: that case has its own
``sweep.py``, which RUNS the gate, parses the real output, reads the thresholds
out of ``config.toml`` and independently recomputes the fitted order before
drawing. That is the standard the rest of these cases should reach (see the
follow-up in the PR); until they do, this script holds the last measured values
so the READMEs at least state them honestly. Re-running this script would
clobber the better artifact, so it does not touch that case.

Measurements below were taken on 2026-11-28 (elizabeth-hpc, x86_64, release
build) and re-run on 2026-12-05, when every one of them reproduced to the digits
quoted here. The 2026-12-05 run of the CPU gates was on the Mac minis
(aarch64-apple-darwin) and of the p4est/MPI gates on elizabeth-hpc, which is the
only host here with p4est; see the provenance note in validation/manifest.toml.
cylinder_drag_validation no longer carries a "not re-run" caveat: it was re-run
(mini-1, 456 s) and printed Cd 5.6312 / 0.93% / ptp 0.19% again.

4. **2026-12-05, later the same day: the viscous-operator revalidation.** The
   conservative viscous energy flux (commit eabf27d) replaced the momentum stress
   `tau_ij = mu du_i/dx_j` with the full Newtonian stress under Stokes' hypothesis,
   `tau_ij = mu(du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij`, and was scoped
   to unit tests: it touched no example. That invalidates every committed number
   here whose flow has `div(u) != 0` or a surviving tangential derivative. The four
   affected cases were re-run from scratch on the Macs and the values below are the
   NEW ones; the old value is quoted beside each so the move is visible. Nothing
   was re-banded and no reference was swapped -- same `cd_ref`, same `tol_rel`,
   same `steady_ptp_tol`, same DKT thresholds. All four still PASS.

   `sphere_drag_resolved` is in that list only because the goal named it; it has
   no flow solve at all (two static analytic pressure fields), so the stress model
   cannot reach it. It was re-run anyway and reproduced its committed digits
   exactly, which is the evidence for that claim rather than an argument for it.
   Poiseuille, Couette and plane shear are likewise untouched, for the algebraic
   reason recorded in eabf27d: for those fields `div(u) = 0` and the transpose does
   not survive the divergence.

    python3 examples/make_validation_plots.py
"""

from pathlib import Path

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# Measured values. Each is the output of the named executable, run on
# 2026-11-28 unless noted. Nothing here is a design target or a gate threshold
# dressed up as a measurement.
# ---------------------------------------------------------------------------

# `cargo run --release --bin sphere_drag_validation -- examples/sphere_drag_validation/config.toml`
#   2026-12-05, under the full Newtonian stress (mini-1, aarch64-apple-darwin,
#   2983 s): Cd (marker, averaged over last 20%) 2.5413 vs correlation 2.6095
#   -> 2.61% (tol 5.0%); Cd peak-to-peak over the window 2.57% (steady gate
#   3.0%). Was 2.5402 / 2.66% / 2.65% under tau_ij = mu du_i/dx_j.
SPHERE_CD = 2.5413
SPHERE_RESULT = (
    "A live 3-D Navier-Stokes solve past a `cfd_ibm::Sphere` at Re = 20 on a "
    "D/dx = 12 grid, with the marker-integrated drag averaged over a converged "
    "window. Re-run 2026-12-05 under the full Newtonian viscous stress "
    "(mini-1, aarch64-apple-darwin, 2983 s). Measured **Cd 2.5413 vs the "
    "Schiller-Naumann correlation 2.6095, 2.61% error (tolerance 5.0%), and a "
    "Cd peak-to-peak of 2.57% over the averaging window (steady gate 3.0%) — "
    "PASS**, plus a reported-but-not-gated steady-state density residual of "
    "1.31 orders of RMS d(rho) reduction over 59 samples (1.8254e-3 at step "
    "100 -> 8.8677e-5 at step 3000) — the same 1.31 `main`'s index row "
    "already quoted, so unlike the cylinder's residual this one had not gone "
    "stale. An independent run on `main` reported exactly these three drag "
    "digits "
    "(2.5413 / 2.61% / 2.57%) before this one and asked for whoever re-ran the "
    "`full` set next to land them with evidence; this is that evidence, and it "
    "means the value is reproduced rather than single-sourced. The previous "
    "operator `tau_ij = mu du_i/dx_j` gave Cd 2.5402 / "
    "2.66% / ptp 2.65% against the same reference and the same bands, so the "
    "stress model moved this gate by **+0.0011 in Cd (+0.04%)** — one "
    "sixtieth of its own 2.57% window ripple. On this case the number is "
    "therefore unchanged *within the gate\'s own steadiness*, and this run is "
    "not evidence that the operator change is invisible, only that this gate "
    "cannot see something that small."
)
SPHERE_INDEX = (
    "PASS - Cd 2.5413 vs 2.6095 (2.61%), ptp 2.57% "
    "(was 2.5402 / 2.66% / 2.65% pre-stress-fix; shift 0.04%, under the ripple; "
    "an independent run on main had already reported 2.5413 / 2.61% / 2.57% "
    "before this one, so these digits are reproduced, not single-sourced); "
    "density residual 1.31 orders (reported, not gated; re-measured here, "
    "and unlike the cylinder's it had NOT gone stale)"
)

# `cargo run --release --bin dkt_sedimentation -- examples/dkt_sedimentation/config.toml`
#   2026-12-05, under the full Newtonian stress (mini-2, aarch64-apple-darwin,
#   1164 s): DRAFTING 50.6% (gate >= 40%); KISSING min gap 3.53 cells
#   (gate <= 5.0) at t.u_g/d = 10.24; TUMBLING 5.463 d (gate >= 0.50); max Mach
#   0.269 (gate <= 0.30). Was 51.7 / 3.47 / 5.754 / 0.286.
DKT_VALUES = [50.6, 3.53, 5.463]
DKT_RESULT = (
    "Two circular particles settling in a viscous fluid, resolved by the "
    "sharp-interface ghost-cell IBM at D/dx = 10, with the published "
    "dimensionless groups (density ratio 1.5, Galileo number 40). Re-run "
    "2026-12-05 under the full Newtonian viscous stress (mini-2, "
    "aarch64-apple-darwin, 1164 s). Measured: **drafting closes 50.6% of the "
    "maximum approach gap (gate >= 40%) with the trailing particle catching up; "
    "kissing reaches a minimum gap of 0.353d = 3.53 cells (gate <= 5.0) at "
    "t.u_g/d = 10.24; tumbling reaches 5.463d of post-kiss lateral separation "
    "(gate >= 0.50d) with the trailing particle overtaking; maximum Mach 0.269 "
    "(gate <= 0.30) — PASS**. The previous operator `tau_ij = mu du_i/dx_j` "
    "gave 51.7% / 3.47 cells / 5.754d / Mach 0.286 against the same four "
    "thresholds. Every phase still occurs in order; the kiss is 0.06 cells "
    "looser and 2% later in `t.u_g/d`, and the tumble separation is 5% smaller, "
    "which is the largest relative move the stress change produced anywhere in "
    "this set."
)
DKT_INDEX = (
    "PASS — draft 50.6%, kiss 3.53 cells, tumble 5.463d, Mach 0.269 "
    "(was 51.7 / 3.47 / 5.754 / 0.286 pre-stress-fix)"
)

# `cargo run --release --bin cylinder_drag_validation -- examples/cylinder_drag_validation/config.toml`
#   2026-12-05, under the full Newtonian stress (mini-2, aarch64-apple-darwin,
#   725 s): Cd 5.6564 vs 5.5795 -> 1.38% (tol 5.0%); ptp 0.16% (steady gate
#   2.0%); Cl diagnostic 0.0129 (not gated). Was 5.6312 / 0.93% / 0.19% / 0.0124.
CYLINDER_INDEX = (
    "PASS — Cd 5.6564 vs 5.5795 (1.38%), ptp 0.16% "
    "(was 5.6312 / 0.93% / 0.19% pre-stress-fix); "
    "density residual 1.77 orders (reported, not gated; was 1.88 pre-stress-fix)"
)

# `cargo run --release --bin sphere_drag_resolved -- examples/sphere_drag_resolved/config.toml`
#   Unchanged by the viscous-stress fix: this case runs no flow solve. Re-run
#   2026-12-05 (mini-1, 0.22 s) and reproduced every digit.
RESOLVED_INDEX = "PASS — 0.10% / 4.3e-12 / 0.58% (unchanged by the viscous-stress fix: no flow solve)"

STATUS_LABEL = {
    "validation": "VALIDATION — gated against an independent reference",
    "verification": "VERIFICATION — self-consistency gate, not physical validation",
    "demo": "DEMO — not a validation",
}


def ensure(case: str) -> Path:
    plot_dir = ROOT / case / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    return plot_dir


def write_readme(case, title, status, result, *, tier=None, band=None,
                 weakness=None, command=None, image=True):
    """Write examples/<case>/README.md in the shared house layout."""
    parts = [f"# {title}", ""]
    head = f"**Status:** {STATUS_LABEL[status]}"
    if tier:
        head += f"  \n**Evidence tier:** {tier}"
    parts += [head, ""]
    if image:
        parts += ["![validation comparison](plots/validation.png)", ""]
    parts += [result, ""]
    if band:
        parts += ["## Pass band", "", band, ""]
    if weakness:
        parts += ["## Where this is weak", "", weakness, ""]
    if command:
        parts += ["## Run it", "", "```bash", command, "```", ""]
    parts += [
        "Membership, references and bands for the whole set are declared in "
        "[`validation/manifest.toml`](../../validation/manifest.toml); "
        "[`examples/VALIDATION.md`](../VALIDATION.md) is the index.",
        "",
    ]
    (ROOT / case / "README.md").write_text("\n".join(parts), encoding="utf-8")


def bar_plot(case, title, ylabel, labels, measured, refs, tol=None):
    plot_dir = ensure(case)
    fig, ax = plt.subplots(figsize=(5.2, 3.4), dpi=150)
    x = range(len(labels))
    width = 0.36
    ax.bar([i - width / 2 for i in x], measured, width, label="measured", color="#4477aa")
    ax.bar([i + width / 2 for i in x], refs, width, label="reference", color="#66aa55")
    if tol is not None and len(labels) == 1:
        lo = refs[0] * (1.0 - tol)
        hi = refs[0] * (1.0 + tol)
        ax.axhspan(lo, hi, color="#ddcc77", alpha=0.28, label=f"tolerance +/-{tol*100:.0f}%")
    ax.set_title(title)
    ax.set_ylabel(ylabel)
    ax.set_xticks(list(x), labels)
    ax.legend(loc="best", fontsize=8)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)


def convergence_plot(case, title, ns, errs, design_order, ylabel="L1 density error",
                     xlabel="grid resolution N"):
    plot_dir = ensure(case)
    fig, ax = plt.subplots(figsize=(5.2, 3.4), dpi=150)
    ax.loglog(ns, errs, "o-", label="measured error", color="#4477aa")
    ref = [errs[0] * (ns[0] / n) ** design_order for n in ns]
    ax.loglog(ns, ref, "--", label=f"O(N^-{design_order:g}) reference", color="#66aa55")
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)


def threshold_plot(case, title, labels, values, gates):
    plot_dir = ensure(case)
    fig, ax = plt.subplots(figsize=(5.2, 3.4), dpi=150)
    x = range(len(labels))
    ax.bar(x, values, color="#4477aa", label="measured")
    ax.plot(list(x), gates, "s--", color="#aa5544", label="pass threshold")
    ax.set_title(title)
    ax.set_xticks(list(x), labels, rotation=15, ha="right")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)


def count_plot(case, title, labels, counts, booleans):
    """Counts that must be non-zero (non-vacuity), plus boolean verdicts."""
    plot_dir = ensure(case)
    fig, ax = plt.subplots(figsize=(5.6, 3.4), dpi=150)
    x = range(len(labels))
    ax.bar(x, counts, color="#4477aa", label="measured count")
    ax.axhline(0.5, color="#aa5544", ls="--", label="non-vacuity gate (> 0)")
    ax.set_title(title)
    ax.set_ylabel("cells / faces")
    ax.set_xticks(list(x), labels, rotation=10, ha="right")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", fontsize=8)
    ax.text(
        0.98, 0.04, "\n".join(f"{k}: {'PASS' if v else 'FAIL'}" for k, v in booleans),
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8,
    )
    fig.tight_layout()
    fig.savefig(plot_dir / "validation.png")
    plt.close(fig)


def main():
    # ---- VALIDATIONS ------------------------------------------------------
    convergence_plot(
        "isentropic_vortex",
        "Isentropic Vortex Order",
        [40, 80, 160, 320],
        [5.029291e-3, 2.774181e-3, 1.467073e-3, 7.577411e-4],
        1.0,
    )
    write_readme(
        "isentropic_vortex",
        "Isentropic Vortex Order",
        "validation",
        "The smooth Shu vortex is an exact solution of the 2-D compressible Euler "
        "equations that simply advects with the mean flow, so the discretization "
        "error is known pointwise. Measured L1 density error 5.029e-3 / 2.774e-3 / "
        "1.467e-3 / 7.577e-4 at N = 40 / 80 / 160 / 320, **fitted order 0.911, "
        "PASS**. The first-order HLLC/Godunov path is the one under test here.",
        tier="analytical (Shu, ICASE Report 97-65, 1998, sec. 4.1)",
        band="Monotone error decrease under refinement, and fitted order inside "
             "`1.0 +/- 0.2` (`design_order` / `order_tol` in `config.toml`). The "
             "binary exits non-zero otherwise.",
        weakness="Smooth, inviscid, serial, uniform mesh. It gates reconstruction "
                 "and flux wiring in the smooth regime only — it says nothing about "
                 "shocks (see the `sod_exact_convergence` test), turbulence, or "
                 "viscous walls. Runs ~2 min, so it is a `full`-mode gate; the same "
                 "physics is covered in `smoke` by "
                 "`cargo test -p cfd_solver --test isentropic_vortex_convergence`.",
        command="cargo run --release -p dev_field_efvm --bin isentropic_vortex -- \\\n"
                "  examples/isentropic_vortex/config.toml",
    )

    convergence_plot(
        "poisson_mms",
        "Poisson MMS",
        [16, 32, 64],
        [1.609482e-3, 4.017888e-4, 1.004109e-4],
        2.0,
        ylabel="L2 error in u",
    )
    write_readme(
        "poisson_mms",
        "Poisson MMS",
        "validation",
        "FIELD's global solve (PCG + geometric-multigrid preconditioner) against "
        "the manufactured solution `u = sin(pi x/L) sin(pi y/L)`, for which "
        "`-lap u = 2 (pi/L)^2 u` exactly. Measured L2 error 1.609e-3 / 4.018e-4 / "
        "1.004e-4 at N = 16 / 32 / 64, **fitted order 2.001, finest L2 1.004e-4, "
        "PASS**.",
        tier="analytical (closed-form manufactured solution)",
        band="Monotone error decrease, fitted order inside `2.0 +/- 0.2`, and "
             "finest-grid L2 `<= 2.0e-4` (`[convergence]` in `config.toml`).",
        weakness="Scalar Poisson on a square with homogeneous Dirichlet data. It "
                 "verifies the elliptic solve and its multigrid preconditioner, not "
                 "the compressible CFD path, and not curved or non-trivial boundary "
                 "data.",
        command="cargo run --release -p dev_field_efvm --bin poisson_mms -- \\\n"
                "  examples/poisson_mms/config.toml",
    )

    bar_plot(
        "cylinder_drag_validation",
        "Cylinder Drag Re=20",
        "Cd",
        ["Re=20"],
        [5.6564],
        [5.5795],
        0.05,
    )
    write_readme(
        "cylinder_drag_validation",
        "Cylinder Drag Re=20",
        "validation",
        "Schaefer-Turek DFG 2D-1 flow around a cylinder at Re = 20, ghost-cell IBM, "
        "marker-integrated drag. Re-run 2026-12-05 under the full Newtonian viscous "
        "stress (mini-2, aarch64-apple-darwin, 725 s). Measured **Cd 5.6564 vs "
        "reference 5.5795, 1.38% error, peak-to-peak 0.16% over the averaging "
        "window, PASS**, plus a reported-but-not-gated steady-state density "
        "residual of 1.77 orders of RMS d(rho) reduction over 145 samples "
        "(1.1076e-2 at step 200 -> 1.8828e-4 at step 14600). That residual "
        "diagnostic landed on `main` while this revalidation was running, "
        "quoting 1.88 orders beside the pre-fix Cd; re-measuring it under the "
        "current stress gives 1.77, so it was stale for the same reason the "
        "drag numbers were. The previous operator `tau_ij = mu du_i/dx_j` "
        "gave Cd "
        "5.6312 / 0.93% / ptp 0.19% against the same benchmark value and the same "
        "bands, so the full stress moved Cd by **+0.0252 (+0.45%)** and the error "
        "away from the benchmark, from 0.93% to 1.38% of a 5% band. That move is "
        "about 2.8x the plateau ripple (0.16% of 5.65 = 0.009), so unlike the "
        "sphere it is resolved by this gate rather than buried in it. The "
        "non-gated lift diagnostic moved with it, 0.0124 -> 0.0129 against "
        "`cl_ref = 0.0106`.",
        tier="published benchmark (Schaefer & Turek DFG 2D-1)",
        band="Relative Cd error `<= 5%` against `cd_ref = 5.5795` and Cd "
             "peak-to-peak over the averaging window `<= 2%` (`tol_rel` / "
             "`steady_ptp_tol` in `config.toml`). Both must hold or the binary "
             "exits non-zero; the binary waits for the drag to plateau, so a "
             "transient pass-through value is not accepted. The lift coefficient "
             "is printed against the DFG `cl_ref = 0.0106` but is **not** gated — "
             "the published 2D-1 lift series is not a converged reference at this "
             "resolution.",
        weakness="One steady, low-Re, 2-D immersed-boundary drag point with a "
                 "first-order staircase/ghost-cell geometry error. It does not prove "
                 "moving-body FSI, high-Re shedding, wall modelling, or general "
                 "industrial IBM accuracy.\n\nTwo weaknesses the 2026-12-05 "
                 "viscous revalidation exposed, neither of them new to this run:\n\n"
                 "1. **The gate does not test the new stress tensor on the surface "
                 "it integrates.** `cfd_ibm::compute_marker_loadings` builds the "
                 "viscous traction as `mu * u_tangential / sample_offset * A` — a "
                 "one-sided wall-shear estimate from a single trilinear probe one "
                 "cell out along the normal. It never forms `tau . n` and so never "
                 "sees the transpose or the `-2/3 mu div(u)` term. The stress model "
                 "reaches Cd only indirectly, through the flow field, which is part "
                 "of why the move here is sub-percent. A gate that integrated the "
                 "solver's own face stresses would be a sharper test of the "
                 "operator and is not what this is.\n"
                 "2. **Serial only, and the operator is no longer bitwise "
                 "rank-count invariant.** `assemble_viscous` takes a face's "
                 "tangential velocity gradients one-sided wherever a side is a "
                 "ghost, because FIELD's halo moves only the six axis-face slabs "
                 "and the tangential neighbours of a ghost are corner ghosts. At a "
                 "physical wall that is decomposition-independent; at a subdomain "
                 "boundary it is not. This case runs on one rank, so it cannot "
                 "detect that, and a multi-rank Cd for this geometry is not "
                 "established anywhere in this repo.",
        command="cargo run --release -p dev_field_efvm --bin cylinder_drag_validation -- \\\n"
                "  examples/cylinder_drag_validation/config.toml",
    )

    bar_plot(
        "sphere_drag_resolved",
        "Sphere Surface-Load Handoff",
        "relative error",
        ["volume", "buoyancy"],
        [0.0010, 0.0058],
        [0.0, 0.0],
        None,
    )
    write_readme(
        "sphere_drag_resolved",
        "Sphere Surface-Load Handoff",
        "validation",
        "The cut-cell embedded-boundary integrator turns an analytic pressure field "
        "into the net force on a `cfd_ibm::Sphere`, checked against two closed-form "
        "answers at D/dx = 16. Measured **solid volume error 0.10%, uniform-pressure "
        "null-force residual 4.3e-12, Archimedes buoyancy error 0.58% — all PASS**. "
        "Re-run 2026-12-05 under the full Newtonian viscous stress (mini-1, "
        "aarch64-apple-darwin, 0.22 s) and **every digit reproduced**: this case "
        "performs no flow solve, so the momentum stress model cannot reach it, and "
        "the re-run is the evidence for that rather than an argument for it.",
        tier="analytical (exact sphere volume, Archimedes' principle)",
        band="`tol_volume = 2%`, `tol_uniform_ratio = 2.0e-2`, "
             "`tol_buoyancy = 5%` (`[validation]` in `config.toml`), set from the "
             "8^3-quadrature cut-cell metrics at D/dx = 16.",
        weakness="No flow solve: this gates geometry, quadrature and the "
                 "pressure-to-force handoff on static analytic fields. The Cd(Re) "
                 "line it prints is explicitly informational and is NOT gated here — "
                 "the live 3-D drag gate is `sphere_drag_validation`.\n\nSaid the "
                 "other way round, which is the way that matters: because this case "
                 "never calls `assemble_viscous`, it gives the viscous operator "
                 "**zero coverage**. Its immunity to the 2026-12-05 stress fix is a "
                 "statement about its coverage, not about the fix being safe.",
        command="cargo run --release -p dev_field_efvm --bin sphere_drag_resolved -- \\\n"
                "  examples/sphere_drag_resolved/config.toml",
    )

    bar_plot(
        "sphere_drag_validation",
        "Sphere Drag Re=20",
        "Cd",
        ["Re=20"],
        [SPHERE_CD],
        [2.6095],
        0.05,
    )
    write_readme(
        "sphere_drag_validation",
        "Sphere Drag Re=20",
        "validation",
        SPHERE_RESULT,
        tier="empirical correlation (Schiller & Naumann 1935; cross-checked against "
             "Clift, Grace & Weber 1978 = 2.735)",
        band="`tol_rel = 5%` on Cd against 2.6095, and `steady_ptp_tol = 3%` on the "
             "Cd peak-to-peak over the last 20% of the run (the anti-transient "
             "gate). Both in `[validation]` in `config.toml`.",
        weakness="A first-order staircase/ghost-cell IBM: Cd converges toward the "
                 "correlation monotonically FROM BELOW with resolution (2.154 at "
                 "D/dx = 8, 2.316 at 10, 2.540 at 12, 2.600 at 14 — the ladder is in "
                 "the config header), so the committed D/dx = 12 point is on a "
                 "converging-but-unconverged grid. The reference is an empirical fit, "
                 "not an experiment. Heavy: ~9000 explicit steps on 144x72x72 "
                 "(2983 s on mini-1).\n\nThree further weaknesses, named by the "
                 "2026-12-05 viscous revalidation:\n\n"
                 "1. **The 2.57% window ripple is coarser than the effect under "
                 "test.** The stress change moved Cd by 0.04%. Any conclusion "
                 "about the viscous operator drawn from THIS gate is therefore "
                 "below its own noise floor; a sharper test needs a longer or "
                 "better-absorbed plateau, not a tighter tolerance on the same run.\n"
                 "2. **The drag integrand is not the solver's stress tensor.** "
                 "`cfd_ibm::compute_marker_loadings` uses "
                 "`mu * u_tangential / sample_offset * A`, a one-sided wall-shear "
                 "estimate from one trilinear probe a cell off the wall. It never "
                 "forms `tau . n`, so neither the transpose nor the "
                 "`-2/3 mu div(u)` term appears in the force; they enter only "
                 "through the flow field.\n"
                 "3. **Serial only.** `assemble_viscous` takes tangential face "
                 "gradients one-sided wherever a side is a ghost (FIELD's halo "
                 "carries only the six axis-face slabs), so the operator is no "
                 "longer bitwise rank-count invariant. This gate runs on one rank "
                 "and cannot see that; no multi-rank Cd is established here.",
        command="cargo run --release -p dev_field_efvm --bin sphere_drag_validation -- \\\n"
                "  examples/sphere_drag_validation/config.toml",
    )

    threshold_plot(
        "dkt_sedimentation",
        "Drafting-Kissing-Tumbling",
        ["draft %", "kiss cells", "tumble d"],
        DKT_VALUES,
        [40.0, 5.0, 0.5],
    )
    write_readme(
        "dkt_sedimentation",
        "Drafting-Kissing-Tumbling",
        "validation",
        DKT_RESULT,
        tier="qualitative (phase sequence of Glowinski et al. 2001 / Feng & "
             "Michaelides 2004; experiment Fortes, Joseph & Lundgren 1987)",
        band="`draft_close_frac = 0.4`, `kiss_gap_cells = 5.0` (= 0.5d at "
             "D/dx = 10), `tumble_lateral_d = 0.5`, `max_mach = 0.30` "
             "(`[validation]` in `config.toml`).",
        weakness="QUALITATIVE. The gate checks that the three DKT phases occur, in "
                 "order, at the published density ratio (1.5) and Galileo number "
                 "(40). It does NOT compare trajectories, settling velocities or "
                 "kiss timing against the cited references, and the four thresholds "
                 "are repo-chosen scales documented in the config, not bands quoted "
                 "from a paper. Without a sub-grid lubrication model the approach "
                 "halts near 0.35d, so the 0.5d kissing threshold is the "
                 "near-contact film scale rather than true contact. Longest case in "
                 "the set: 62000 steps on 120x390 (1164 s on mini-2).\n\nTwo "
                 "further weaknesses, named by the 2026-12-05 viscous "
                 "revalidation:\n\n"
                 "1. **The thresholds are loose enough to hide the physics they "
                 "are supposed to sense.** The stress change moved tumbling "
                 "separation from 5.754d to 5.463d against a `>= 0.50d` gate, and "
                 "the kiss gap from 3.47 to 3.53 cells against a `<= 5.0` gate. "
                 "Both margins are an order of magnitude wider than the move, so "
                 "this gate would have passed identically under either operator. "
                 "It gates the phase SEQUENCE, which is what the qualitative "
                 "evidence tier claims, and nothing about the quantitative "
                 "trajectory — and that is precisely the gap a trajectory "
                 "comparison against Feng & Michaelides would close.\n"
                 "2. **The two-way coupling inherits the same traction model as "
                 "the drag cases.** `compute_marker_loadings_per_body` builds each "
                 "particle's viscous load from `mu * u_tangential / "
                 "sample_offset`, not from the solver's `tau . n`, so the new "
                 "stress tensor reaches the particle motion only through the "
                 "fluid field.",
        command="cargo run --release -p dev_field_efvm --bin dkt_sedimentation -- \\\n"
                "  examples/dkt_sedimentation/config.toml",
    )

    # ---- VERIFICATIONS ----------------------------------------------------
    count_plot(
        "p4est_multirank",
        "p4est Cross-Rank Ghost Exchange (np=2)",
        ["cross-rank ghost cells", "cross-rank coarse/fine faces"],
        [40, 64],
        [
            ("uniform flow preserved", True),
            ("global mass conserved", True),
            ("coarse/fine seam closed", True),
        ],
    )
    write_readme(
        "p4est_multirank",
        "p4est Cross-Rank Ghost Exchange",
        "verification",
        "Exercises the real p4est partition, ghost layer and halo exchange on two "
        "MPI ranks. Measured at np = 2: **40 cross-rank ghost cells exchanged, 64 "
        "cross-rank coarse/fine faces, uniform flow preserved exactly, closed-box "
        "global mass conserved, coarse/fine seam geometrically closed — PASS**. "
        "The two counts are the non-vacuity gate: a multi-rank run that exchanged "
        "nothing would make the other checks meaningless, so zero exits non-zero.\n\n"
        "This binary does NOT measure order of accuracy. The AMR order-of-accuracy "
        "gate on a p4est forest is a separate cargo test, "
        "`crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` (fitted order "
        "0.848, finest L1 1.933e-3 < 4e-3, PASS). An earlier version of this README "
        "carried that test's numbers, which was wrong.",
        tier="self-consistency (no external reference)",
        band="Exact: uniform flow must stay bit-for-bit uniform, global mass must be "
             "conserved, the seam must close, and both cross-rank counts must be "
             "greater than zero.",
        weakness="Self-consistency only, on 2 ranks on one node. These are "
                 "partition/exchange invariants, not an accuracy claim against any "
                 "external CFD result. Needs `--features mpi_backend`, an MPI "
                 "launcher, and a p4est install (`P4EST_PREFIX`).",
        command="cargo build --release -p dev_field_efvm --bin p4est_multirank "
                "--features mpi_backend\n"
                "mpirun -np 2 target/release/p4est_multirank",
    )

    bar_plot(
        "restart_determinism",
        "Restart Determinism",
        "digest delta",
        ["restart", "rank count"],
        [0.0, 0.0],
        [0.0, 0.0],
        None,
    )
    write_readme(
        "restart_determinism",
        "Restart Determinism",
        "verification",
        "Two exact-equality gates. The restart check writes a rank-local checkpoint "
        "after a completed step, rebuilds the app, reloads, continues, and requires "
        "the final state to be **bitwise identical** to an uninterrupted run. The "
        "rank-count check advances a fixed smooth Euler problem and compares a "
        "coordinate-keyed digest against the single-rank reference. Measured: "
        "**digest (21398001286, 21099935807) identical at np = 1 and np = 2; both "
        "gates PASS, zero delta**.",
        tier="self-consistency (no external reference)",
        band="Exact equality — zero digest delta. There is no tolerance.",
        weakness="Self-consistency only, and only up to 2 ranks on one node. Bitwise "
                 "agreement is a strong statement about halo/ownership bookkeeping "
                 "and about reproducibility, but it says nothing about whether the "
                 "physics is right. Needs `--features mpi_backend`, which pulls "
                 "`field_p4est` and therefore a p4est install.",
        command="cargo build --release -p dev_field_efvm --bin restart_determinism "
                "--features mpi_backend\n"
                "mpirun -np 1 target/release/restart_determinism\n"
                "mpirun -np 2 target/release/restart_determinism",
    )

    # ---- DEMOS (no plot, no verdict) --------------------------------------
    write_readme(
        "sod_shock_tube",
        "Sod Shock Tube (demo)",
        "demo",
        "Runs the classic Sod shock tube end to end on the FIELD substrate, prints a "
        "sampled 1-D density/velocity/pressure profile, and writes "
        "`sod_shock_tube.vtk`. It computes **no exact Riemann solution and prints no "
        "PASS/FAIL verdict** — `main.rs` says so on its first line, and nothing here "
        "may be cited as validation.\n\n"
        "The real exact-Riemann gate for this same initial state is a cargo test:\n\n"
        "```bash\n"
        "cargo test -p cfd_solver --test sod_exact_convergence -- --nocapture\n"
        "```\n\n"
        "It compares L1 density against a self-contained exact Riemann solution "
        "(Newton solve for the star state + self-similar sampling, Toro Ch. 4), "
        "requires every grid under `0.25/sqrt(N)`, and carries a wrong-gamma "
        "negative control that must fail the same bound without converging away. "
        "An earlier version of this README claimed that gate for this example; it "
        "did not have one.",
        image=False,
        command="cargo run --release -p dev_field_efvm --bin sod_shock_tube",
    )

    write_readme(
        "config_driven",
        "Config-Driven Sod Case (demo)",
        "demo",
        "The same Sod state, but with the grid, solver settings and run length read "
        "from TOML through `grass_io`'s `InputPlugin` / `RunPlugin`. It demonstrates "
        "the declarative input path and writes `config_driven.vtk`. It compares "
        "against **nothing** and prints **no PASS/FAIL verdict**.\n\n"
        "An earlier version of this README claimed it \"resolves to the same "
        "exact-Riemann validation family\" with a finest-grid error below a gate. "
        "There is no such comparison in this binary. The exact-Riemann gate is "
        "`cargo test -p cfd_solver --test sod_exact_convergence`.",
        image=False,
        command="cargo run --release -p dev_field_efvm --bin config_driven -- \\\n"
                "  examples/config_driven/config.toml",
    )

    update_index()


# The index rows this script owns, i.e. the ones whose numbers are measured
# constants above. Everything else in VALIDATION.md belongs to whoever landed it.
INDEX_ROWS = {
    "cylinder_drag_validation": CYLINDER_INDEX,
    "sphere_drag_resolved": RESOLVED_INDEX,
    "sphere_drag_validation": SPHERE_INDEX,
    "dkt_sedimentation": DKT_INDEX,
}


def update_index():
    """Rewrite ONLY the result cell of the rows this script owns.

    This used to regenerate the whole of ``examples/VALIDATION.md`` from a
    literal held here. That literal went stale the moment anyone else landed a
    row, and re-running the script then DELETED their entry without saying so.
    Measured 2026-12-05: running the previous version against today's main
    dropped the ``bench_stokes_first`` and ``bench_cfl_consistency`` rows (the
    latter from both tables), dropped the pointer to ``VERIFICATION.md``, and
    reverted the ``p4est_isentropic_vortex_order`` row to pre-CFL-fix numbers --
    four silent regressions in a file three other benchmarks had just edited.

    So it now reads the file, replaces the fourth cell of each row it owns, and
    refuses to run if a row it expects is missing. It never adds, removes or
    reorders a row, which is also what the fleet's shared-registry rule asks
    for. A new case here must get its row added to VALIDATION.md by hand once,
    the same as a new entry in validation/manifest.toml.
    """
    path = ROOT / "VALIDATION.md"
    lines = path.read_text(encoding="utf-8").split("\n")
    seen = set()
    for n, line in enumerate(lines):
        for case, result in INDEX_ROWS.items():
            if not line.startswith(f"| [{case}]("):
                continue
            cells = line.split("|")
            # "| <case> | tier | mode | result |" -> ['', case, tier, mode, result, '']
            if len(cells) != 6:
                raise SystemExit(
                    f"VALIDATION.md row for {case} has {len(cells) - 2} cells, "
                    f"expected 4; refusing to edit it:\n  {line}"
                )
            cells[4] = f" {result} "
            lines[n] = "|".join(cells)
            seen.add(case)
            break
    missing = sorted(set(INDEX_ROWS) - seen)
    if missing:
        raise SystemExit(
            f"VALIDATION.md has no row for {missing}; add it by hand (this "
            "script only updates rows that already exist)."
        )
    path.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
