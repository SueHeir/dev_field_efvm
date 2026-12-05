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
#   Cd (marker, averaged over last 20%) 2.5402 vs correlation 2.6095 -> 2.66%
#   (tol 5.0%); Cd peak-to-peak over the window 2.65% (steady gate 3.0%).
SPHERE_CD = 2.5402
SPHERE_RESULT = (
    "A live 3-D Navier-Stokes solve past a `cfd_ibm::Sphere` at Re = 20 on a "
    "D/dx = 12 grid, with the marker-integrated drag averaged over a converged "
    "window. Measured **Cd 2.5402 vs the Schiller-Naumann correlation 2.6095, "
    "2.66% error (tolerance 5.0%), and a Cd peak-to-peak of 2.65% over the "
    "averaging window (steady gate 3.0%) — PASS**."
)
SPHERE_INDEX = "PASS - Cd 2.5402 vs 2.6095 (2.66%), ptp 2.65%"

# `cargo run --release --bin dkt_sedimentation -- examples/dkt_sedimentation/config.toml`
#   DRAFTING 51.7% (gate >= 40%); KISSING min gap 3.47 cells (gate <= 5.0);
#   TUMBLING 5.754 d (gate >= 0.50); max Mach 0.286 (gate <= 0.30).
DKT_VALUES = [51.7, 3.47, 5.754]
DKT_RESULT = (
    "Two circular particles settling in a viscous fluid, resolved by the "
    "sharp-interface ghost-cell IBM at D/dx = 10, with the published "
    "dimensionless groups (density ratio 1.5, Galileo number 40). Measured: "
    "**drafting closes 51.7% of the maximum approach gap (gate >= 40%) with the "
    "trailing particle catching up; kissing reaches a minimum gap of 0.347d = "
    "3.47 cells (gate <= 5.0) at t.u_g/d = 10.02; tumbling reaches 5.754d of "
    "post-kiss lateral separation (gate >= 0.50d) with the trailing particle "
    "overtaking; maximum Mach 0.286 (gate <= 0.30) — PASS**."
)
DKT_INDEX = (
    "PASS — draft 51.7%, kiss 3.47 cells, tumble 5.754d, Mach 0.286"
)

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
        [5.6312],
        [5.5795],
        0.05,
    )
    write_readme(
        "cylinder_drag_validation",
        "Cylinder Drag Re=20",
        "validation",
        "Schaefer-Turek DFG 2D-1 flow around a cylinder at Re = 20, ghost-cell IBM, "
        "marker-integrated drag. Measured **Cd 5.6312 vs reference 5.5795, 0.93% "
        "error, peak-to-peak 0.19% over the averaging window, PASS**.",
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
                 "industrial IBM accuracy.",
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
        "null-force residual 4.3e-12, Archimedes buoyancy error 0.58% — all PASS**.",
        tier="analytical (exact sphere volume, Archimedes' principle)",
        band="`tol_volume = 2%`, `tol_uniform_ratio = 2.0e-2`, "
             "`tol_buoyancy = 5%` (`[validation]` in `config.toml`), set from the "
             "8^3-quadrature cut-cell metrics at D/dx = 16.",
        weakness="No flow solve: this gates geometry, quadrature and the "
                 "pressure-to-force handoff on static analytic fields. The Cd(Re) "
                 "line it prints is explicitly informational and is NOT gated here — "
                 "the live 3-D drag gate is `sphere_drag_validation`.",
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
                 "not an experiment. Heavy: ~9000 explicit steps on 144x72x72.",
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
                 "the set: 62000 steps on 120x390.",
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

    write_index()


def write_index():
    lines = [
        "# dev_field_efvm Validation Examples",
        "",
        "Status of every top-level example and gate, decided from what the code "
        "actually checks. The declarative source of truth — references, bands, "
        "measured values and known weaknesses — is "
        "[`validation/manifest.toml`](../validation/manifest.toml); "
        "[`validation/run.sh`](../validation/run.sh) runs the set "
        "(`smoke` by default, `full` for the heavy, MPI and p4est gates).",
        "",
        "Following DIRT's split: a **validation** compares against something this "
        "repo did not produce, a **verification** is a real gate but only against "
        "the code itself, and a **demo** compares against nothing and gates nothing.",
        "",
        "## Validations",
        "",
        "| case | evidence tier | mode | result |",
        "|---|---|---|---|",
        "| `crates/cfd_solver/tests/isentropic_vortex_convergence.rs` | analytical (Shu vortex) | smoke | PASS — fitted order 0.889, finest L1 1.467e-3 |",
        "| `crates/cfd_solver/tests/isentropic_vortex_muscl_convergence.rs` | analytical (Shu vortex, MUSCL) | smoke | PASS — fitted order 2.064 (gate >= 1.8), finest L1 4.820e-5 |",
        "| `crates/cfd_solver/tests/poiseuille_channel_validation.rs` | analytical (plane Poiseuille) | smoke | PASS — relative L2 7.610e-4 (tol 5e-3), wrong-mu control rejected |",
        "| `crates/cfd_solver/tests/sod_exact_convergence.rs` | analytical (exact Riemann, Sod 1978 / Toro Ch. 4) | smoke | PASS — L1 1.734e-2 / 1.071e-2 / 6.782e-3, each under 0.25/sqrt(N); wrong-gamma control correctly rejected |",
        "| [periodic_advected_pulse](periodic_advected_pulse/README.md) | analytical (exact contact wave) | smoke | PASS — order 0.791, mass drift 3.035e-14 |",
        "| [poisson_mms](poisson_mms/README.md) | analytical (manufactured solution) | smoke | PASS — order 2.001, finest L2 1.004e-4 |",
        "| [sphere_drag_resolved](sphere_drag_resolved/README.md) | analytical (volume, Archimedes) | smoke | PASS — 0.10% / 4.3e-12 / 0.58% |",
        "| [isentropic_vortex](isentropic_vortex/README.md) | analytical (Shu vortex, declarative path) | full | PASS — fitted order 0.911 |",
        "| `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` | analytical (Shu vortex on a p4est forest) | full, needs p4est | PASS — fitted order 0.848, finest L1 1.933e-3 |",
        "| [cylinder_drag_validation](cylinder_drag_validation/README.md) | published benchmark (Schaefer-Turek DFG 2D-1) | full | PASS — Cd 5.6312 vs 5.5795 (0.93%), ptp 0.19% |",
        "| [sphere_drag_validation](sphere_drag_validation/README.md) | empirical correlation (Schiller-Naumann) | full | " + SPHERE_INDEX + " |",
        "| [dkt_sedimentation](dkt_sedimentation/README.md) | qualitative (DKT phase sequence) | full | " + DKT_INDEX + " |",
        # bench_riemann_suite owns its own README and plots
        # (examples/bench_riemann_suite/sweep.py generates both, and refuses to write
        # the README unless an independent Python recomputation agrees with the Rust
        # gate), so this script carries only its index row. Keep the row in step with
        # validation/manifest.toml. This row records a FAIL that is the deliverable: a
        # band declared before the run was falsified and is left on the record instead
        # of being widened -- see the manifest entry for why a known-FAIL gate is not
        # in validation/run.sh.
        "| [bench_riemann_suite](bench_riemann_suite/README.md) | analytical (exact Riemann "
        "solution, Toro 2009 Ch. 4 tests + Lax) | full | **FAIL** (band defect, not widened) "
        "\u2014 15 of 40 cases break the declared L1 band, all first-order HLLC (1.04-1.53x); "
        "all 20 MUSCL cases pass; positivity, shock position (worst 2.07 of 3 cells), monotone "
        "refinement and achieved time all PASS. One constant in units of the exact density range "
        "does not transfer across the five tests \u2014 see the manifest weakness |",
        # bench_blast_waves owns its own README and plots (examples/bench_blast_waves/sweep.py
        # generates both, the way periodic_advected_pulse does), so this script only
        # carries its index row. Keep the row in step with validation/manifest.toml.
        "| [bench_blast_waves](bench_blast_waves/README.md) | cross-code + published simulation "
        "(Woodward & Colella 1984, Table I + Fig. 2h) | full | PASS \u2014 L1 0.99x/0.99x/0.98x "
        "their Godunov (HLLC 1st) and 1.33x/1.43x/1.52x their MUSCL; shocks within 0.0028 of "
        "the published positions at N=1600; no positivity violation |",
        # bench_carbuncle likewise owns its own README and plots
        # (examples/bench_carbuncle/sweep.py --plot generates both from the committed
        # out/json/*.json), so this script carries only its index row. Keep the row in
        # step with validation/manifest.toml. This row records a deliberate FAIL: see
        # the manifest entry for why a known-FAIL benchmark is not in validation/run.sh.
        "| [bench_carbuncle](bench_carbuncle/README.md) | analytical + qualitative-structure (Quirk 1992/94 odd-even duct; Quirk \u00a72.4 carbuncle; Kitamura 2/1/0 grade) | full (17 cases, both Macs) | **FAIL recorded, by design** \u2014 Rusanov PASSes all 5 of its gated points (1 duct + 4 cylinder); HLLC FAILs the duct (Dmax 4.86e-1 vs band 1e-2) and carbuncles at 40 cells/D at M=10 and M=20 (P = 3.24 / 4.02 cells vs band 1.0); MUSCL-HLLC FAILs the duct and goes non-physical on all 4 cylinder points. 15 gated, 8 not PASS. |",
        # bench_oblique_shock likewise owns its README and plots via its own
        # sweep.py; only the index row lives here. Keep it in step with
        # validation/manifest.toml.
        '| [bench_oblique_shock](bench_oblique_shock/README.md) | analytical (Anderson2006 2nd ed. Eqs. (2.16), (2.1), (2.3), (2.6)/(2.8), by equation number) | full (ONE case, one coarse grid, fixed step budget) | PASS — 8/8 bands; M=3, θ=20°, n_x=64, 8000 fixed RK3 steps: Δβ +0.0228° (band 0.25°), p₂/p₁ +0.006%, ρ₂/ρ₁ +0.038%, M₂ +0.029% (band 2%). The β extraction spread, 0.175°, EXCEEDS Δβ and is the honest bar. ONE UNREFINED GRID — no grid-convergence claim. |',
        # bench_billig_standoff owns its own README, tables and figures
        # (examples/bench_billig_standoff/sweep.py graph generates all three from
        # the committed data/case_*.{csv,json}), so this script carries only its
        # index row. Keep the row in step with validation/manifest.toml. This row
        # records a WITHHELD: the benchmark reported no standoff value because
        # the front carbuncles. A WITHHELD IS NOT A PASS and must never be
        # summarised as one.
        "| [bench_billig_standoff](bench_billig_standoff/README.md) | empirical correlation (Billig 1967 Eq. (3), read from the primary PDF; the standoff fit is Ambrosio \u0026 Wortman's, reprinted by Billig) | full (6 cases, ONE Mac mini) | **WITHHELD, no value reportable** \u2014 the M = 6 ladder is non-monotone (\u0394/R 0.6369/0.5532/0.6067/0.5827 vs Billig 0.4395) because the front carbuncles: roughness over each case's OWN measured locator floor goes 1.27x/3.61x/4.26x/32.49x and front asymmetry 1.2e-6/0.043/2.762/7.016 cells (tol 0.5) at R/\u0394x = 10/20/40/80, onset between 40 and 80 cells/D. R/\u0394x = 80 also hit its 3600 s cap at 9.9 of 10 flow-throughs; that is not the load-bearing reason. MUSCL-HLLC went non-physical; Rusanov ran clean. |",
        "",
        "## Verifications (self-consistency, not physical validation)",
        "",
        "| case | what it pins | mode | result |",
        "|---|---|---|---|",
        "| [restart_determinism](restart_determinism/README.md) | bitwise checkpoint replay; rank-count-invariant digest | full, needs MPI + p4est | PASS at np = 1 and np = 2 |",
        "| [p4est_multirank](p4est_multirank/README.md) | cross-rank ghost exchange, uniform-flow preservation, global mass, closed coarse/fine seam | full, needs MPI + p4est | PASS — 40 ghost cells, 64 C/F faces |",
        "",
        "## Demos (not validations)",
        "",
        "| case | what it shows | why it is not a validation |",
        "|---|---|---|",
        "| [sod_shock_tube](sod_shock_tube/README.md) | end-to-end FIELD/CFD path and VTK output for the classic Sod problem | no reference comparison, no verdict; the gate is `cargo test -p cfd_solver --test sod_exact_convergence` |",
        "| [config_driven](config_driven/README.md) | the same Sod state driven entirely from TOML via `grass_io` | no reference comparison, no verdict |",
        "",
    ]
    (ROOT / "VALIDATION.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
