#!/usr/bin/env python3
"""Run the dev_field_efvm validation and verification gates.

Usage:
    python3 examples/ci_validation.py              # smoke (default, every push/PR)
    python3 examples/ci_validation.py full         # smoke + heavy, MPI and p4est gates
    python3 examples/ci_validation.py --suite full # equivalent DIRT-style flag
    python3 examples/ci_validation.py --list       # list gates and documented exclusions

Membership is declared in examples/manifest.toml, which is the reviewer-facing
source of truth for "what is a gate, against what reference, to what band". This
script runs the [[validation]] and [[verification]] entries there, in the same
modes. The [[demo]] entries (sod_shock_tube, config_driven,
cfl_diffusive_limit_bisection) are deliberately NOT run here: they compare
against nothing and print no verdict, so a green validation run must not depend
on them.

Every gate below exits non-zero when its number leaves its declared band, so
stopping on the first non-zero exit is what makes this script a gate and not a
report.

Documented exclusions from ci_validation.py (manifest `run_by_run_sh = false`):
    grep -c '^run_by_run_sh = false' examples/manifest.toml   # -> 27

The 27 manifest entries skipped by design are listed in DOCUMENTED_EXCLUSIONS
below; `examples/_sweeplib/registry.py check` enforces that the count above
matches `examples/manifest.toml` and that every flagged manifest id is named
here.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

# Manifest entries carrying `run_by_run_sh = false` in examples/manifest.toml.
# Each is excluded by design (recorded honest FAIL/WITHHELD deliverable, or
# host-load-sensitive timing gate) rather than oversight.
DOCUMENTED_EXCLUSIONS: dict[str, str] = {
    "riemann_suite": (
        "15 of 40 cases break the pre-declared first-order L1 band (honest FAIL "
        "left on the record); exits non-zero. Run on demand: "
        "python3 examples/bench_riemann_suite/sweep.py --mac"
    ),
    "carbuncle": (
        "records deliberate HLLC carbuncle FAILs at 40 cells/D and exits 0 on FAIL; "
        "re-plot from committed JSON: python3 examples/bench_carbuncle/sweep.py --plot"
    ),
    "stokes_first": (
        "records honest FAIL/WITHHELD findings and exits 0 on them; "
        "re-gate from committed JSON: python3 examples/bench_stokes_first/sweep.py --run-local"
    ),
    "bench_sedov_blast": (
        "records honest FAIL/WITHHELD findings across 36 cases; "
        "re-gate from committed JSON: python3 examples/bench_sedov_blast/sweep.py --gate-only"
    ),
    "billig_standoff_m6": (
        "declared WITHHELD (front carbuncles from 80 cells/D upward); ~1 h on one Mac. "
        "Re-graph from committed JSON: examples/bench_billig_standoff/sweep.py graph"
    ),
    "ausm_plus_up": (
        "inherits carbuncle Quirk-duct and low-Mach vortex FAILs and exits 0 on FAIL. "
        "Run on demand: python3 examples/bench_ausm_plus_up/sweep.py --plot"
    ),
    "local_time_stepping_equivalence": (
        "G3 timing ratio is host-load sensitive (would flake on a loaded CI runner); "
        "equivalence is gated host-independently by `cargo test -p field_efvm_steady`. "
        "Run standalone: cargo run --release --example bench_local_time_stepping -- --case all"
    ),
    "shu_osher_entropy_wave": (
        "G4 entropy-wave amplitude misses its pre-declared band (honest FAIL, exits 1); "
        "re-gate from committed data: $BENCH_PYTHON examples/bench_shu_osher/sweep.py"
    ),
    "shock_position": (
        "Part (b) K-B1 fails across all non-H-preserving fluxes (honest FAIL, exits 1) "
        "and Part (c) is WITHHELD; re-gate from committed CSV/JSON: "
        "$BENCH_PYTHON examples/bench_shock_position/sweep.py --plot --check"
    ),
    "ausm_entropy_fix_sound_speed": (
        "one a_1/2 variant is designed to FAIL arm 2 (Liou 2006 Fig. 5) and Quirk duct "
        "carries bench_carbuncle's FAIL; re-gate: "
        "python3 examples/bench_ausm_entropy_fix/sweep.py --plot"
    ),
    "curved_ibm_heatflux": (
        "records honest 6/11 PASS (5/11 FAIL): Arm A is unresolved (Re_cell=1568), Arm B "
        "fails on face-flux ripple and on shoulder pressure against Newtonian theory; re-gate from committed JSON/CSV: "
        "python3 examples/bench_curved_ibm_heatflux/sweep.py --plot"
    ),
    "wieting_cylinder_m647": (
        "14-case M=6.47 cylinder sweep (~30 min on Macs) with honest Arm A heat-flux "
        "FAILs (UniformMesh IBM resolution); re-gate from committed JSONs: "
        "examples/bench_wieting_cylinder/sweep.py --plot"
    ),
    "axisym_viscous_mms": (
        "standalone axisymmetric (r, z) viscous/conductive MMS verification suite "
        "(35/35 PASS); run: python3 examples/bench_axisym_viscous_mms/sweep.py --run"
    ),
    "equilibrium_air": (
        "standalone NASA RP-1181 equilibrium-air EOS and Mach 4-15 normal-shock driver "
        "(9/9 PASS); run: cargo run --release -p dev_field_efvm --example bench_equilibrium_air"
    ),
    "impinging_jet": (
        "14-case axisymmetric r-z Mac mini sweep with honest inviscid far-field FAILs "
        "(8 PASS, 15 FAIL, 6 N/A); re-gate: python3 examples/bench_impinging_jet/sweep.py --plot"
    ),
    "moving_ibm_nozzle": (
        "long Re=40 cylinder and descending-jet demo (7/7 PASS on the recorded grids; gate 6 "
        "fails on finer ones); gates 3 and 6 run in cargo test --examples; run: see the "
        "command in examples/manifest.toml"
    ),
    "noneq_5sp_0d_bath": (
        "multi-case 0-D 5-species 2-T thermochemical nonequilibrium sweep (18/18 PASS); "
        "run: python3 examples/bench_noneq_5sp_0d_bath/sweep.py --run"
    ),
    "noneq_5sp_sphere_standoff": (
        "21-case Mac mini + OpenMPI sweep (12 PASS, 4 honest FAIL of 16 gates); "
        "run: python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --run"
    ),
    "radiative_eq_wall": (
        "standalone radiative-equilibrium wall BC + ghost-cell IBM verification sweep "
        "(69/69 PASS); run: python3 examples/bench_radiative_eq_wall/sweep.py --run"
    ),
    "rodrigues2024_mars_plate": (
        "18-case axisymmetric r-z Mac mini sweep with honest uniform-inflow FAILs "
        "(6 PASS, 10 FAIL); re-gate: python3 examples/bench_rodrigues2024_mars_plate/sweep.py --plot"
    ),
    "sutherland_couette": (
        "standalone variable-property Sutherland viscosity/conductivity 10-case sweep "
        "(16/16 PASS); re-gate: python3 examples/bench_sutherland_couette/sweep.py --gate"
    ),
    "thermally_perfect_air": (
        "standalone NASA/TP-2002-211556 thermally-perfect air validation driver (9/9 PASS); "
        "run: cargo run --release -p dev_field_efvm --example bench_thermally_perfect_air"
    ),
    "thermally_perfect_cylinder": (
        "10-case Mac mini hypersonic cylinder sweep (5 PASS, 2 honest FAIL: G1 wall_cap, "
        "G6 UniformMesh BL resolution); re-gate: python3 examples/bench_thermally_perfect_cylinder/sweep.py --plot"
    ),
    "turbulence_sst": (
        "multi-case Menter k-omega SST RANS sweep (NASA TMR 2DZP, mixing layer, MMS, "
        "Pope round-jet; 15/15 PASS); run: python3 examples/bench_turbulence_sst/sweep.py --plot"
    ),
    "underexpanded_jet": (
        "16-case uniform + p4est AMR sweep (9 PASS, 3 FAIL, 2 N/A, 2 WITHHELD); "
        "re-gate: python3 examples/bench_underexpanded_jet/sweep.py --plot"
    ),
    "viscous_periodic_shear": (
        "1/2/4/8-rank MPI triply-periodic viscous shear conservation gate recording "
        "15/108 honest energy-conservation FAILs; run: python3 examples/bench_viscous_periodic_shear/sweep.py"
    ),
    "axisym_subsonic_jet": (
        "6-case cylindrical r-z Menter SST-Vm + Pope (1978) NASA TMR Axisymmetric "
        "Subsonic Jet (jetsubsonic_val.html) Mac mini sweep (12 PASS, 2 FAIL on "
        "quasi-steady shear-layer breathing per TMR Note 1); re-gate from committed "
        "JSONs: python3 examples/bench_axisym_subsonic_jet/sweep.py --gate"
    ),
}


def bench_python() -> str:
    return os.environ.get("BENCH_PYTHON") or sys.executable


def have_mpirun() -> bool:
    return shutil.which("mpirun") is not None


def have_p4est() -> bool:
    prefix = os.environ.get("P4EST_PREFIX", "")
    if prefix and (Path(prefix) / "include").is_dir():
        return True
    if (REPO_ROOT.parent / "toy-cfd" / "third_party" / "p4est-install" / "include").is_dir():
        return True
    return False


def smoke_gates() -> list[tuple[str, list[str]]]:
    py = sys.executable
    return [
        (
            "isentropic_vortex_convergence",
            ["cargo", "test", "-p", "field_efvm_solver", "--test", "isentropic_vortex_convergence", "--", "--nocapture"],
        ),
        (
            "isentropic_vortex_muscl_convergence",
            ["cargo", "test", "-p", "field_efvm_solver", "--test", "isentropic_vortex_muscl_convergence", "--", "--nocapture"],
        ),
        (
            "poiseuille_channel_validation",
            ["cargo", "test", "-p", "field_efvm_solver", "--test", "poiseuille_channel_validation", "--", "--nocapture"],
        ),
        (
            "sod_exact_convergence",
            ["cargo", "test", "-p", "field_efvm_solver", "--test", "sod_exact_convergence", "--", "--nocapture"],
        ),
        (
            "periodic_advected_pulse",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "periodic_advected_pulse", "--",
                "examples/periodic_advected_pulse/config.toml",
            ],
        ),
        (
            "poisson_mms",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "poisson_mms", "--",
                "examples/poisson_mms/config.toml",
            ],
        ),
        (
            "sphere_drag_resolved",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "sphere_drag_resolved", "--",
                "examples/sphere_drag_resolved/config.toml",
            ],
        ),
        (
            "bench_viscous_analytic (committed JSON gate)",
            [py, "examples/bench_viscous_analytic/sweep.py", "--gate"],
        ),
        (
            "bench_surface_loads",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "bench_surface_loads", "--",
                "all", "--out", "examples/bench_surface_loads/out",
            ],
        ),
        (
            "bench_verification freestream-uniform",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "bench_verification", "--", "freestream-uniform",
            ],
        ),
        (
            "bench_verification conservation",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "bench_verification", "--", "conservation",
            ],
        ),
        (
            "bench_verification conservation-control",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "bench_verification", "--", "conservation-control",
            ],
        ),
        (
            "bench_cfl_dt_agreement",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "bench_cfl_dt_agreement", "--",
                "examples/bench_cfl_consistency/results_dt.json",
            ],
        ),
        (
            "bench_cfl_diffusive_gate",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "bench_cfl_diffusive_gate", "--",
                "examples/bench_cfl_diffusive_limit/results_gate.json",
            ],
        ),
        (
            "bench_wall_heatflux (committed JSON gate)",
            [py, "examples/bench_wall_heatflux/sweep.py", "--gate"],
        ),
    ]


def full_serial_gates() -> list[tuple[str, list[str]]]:
    py = sys.executable
    bpy = bench_python()
    return [
        (
            "isentropic_vortex",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "isentropic_vortex", "--",
                "examples/isentropic_vortex/config.toml",
            ],
        ),
        (
            "cylinder_drag_validation",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "cylinder_drag_validation", "--",
                "examples/cylinder_drag_validation/config.toml",
            ],
        ),
        (
            "sphere_drag_validation",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "sphere_drag_validation", "--",
                "examples/sphere_drag_validation/config.toml",
            ],
        ),
        (
            "dkt_sedimentation",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "dkt_sedimentation", "--",
                "examples/dkt_sedimentation/config.toml",
            ],
        ),
        (
            "blast_waves",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "blast_waves", "--",
                "examples/bench_blast_waves/config.toml", "--all",
            ],
        ),
        (
            "bench_oblique_shock (committed JSON judge)",
            [bpy, "examples/bench_oblique_shock/sweep.py"],
        ),
        (
            "bench_prandtl_meyer unit tests",
            ["cargo", "test", "--release", "-p", "dev_field_efvm", "--example", "bench_prandtl_meyer"],
        ),
        (
            "bench_prandtl_meyer (committed JSON judge)",
            [py, "examples/bench_prandtl_meyer/sweep.py", "--judge-only"],
        ),
        (
            "bench_mms_viscous_operator",
            [
                "cargo", "run", "--release", "-p", "dev_field_efvm",
                "--example", "bench_mms_viscous_operator", "--",
                "--out", "examples/bench_mms_viscous_operator/out", "--tag", "ci",
            ],
        ),
        (
            "bench_wall_heatflux (committed JSON gate)",
            [py, "examples/bench_wall_heatflux/sweep.py", "--gate"],
        ),
    ]


def run_cmd(label: str, cmd: list[str]) -> None:
    print(f"==> RUN {label}: {' '.join(cmd)}", flush=True)
    proc = subprocess.run(cmd, cwd=REPO_ROOT, check=False)
    if proc.returncode != 0:
        print(f"FAIL {label} (exit={proc.returncode})", file=sys.stderr, flush=True)
        raise SystemExit(proc.returncode)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode",
        nargs="?",
        choices=("smoke", "full"),
        default=None,
        help="validation mode (smoke | full)",
    )
    parser.add_argument(
        "--suite",
        choices=("smoke", "full"),
        default=None,
        help="validation suite to run (alias for positional mode; default: smoke)",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="list selected gates and documented exclusions without running",
    )
    args = parser.parse_args()
    if args.mode and args.suite and args.mode != args.suite:
        parser.error(f"conflicting mode {args.mode!r} and --suite {args.suite!r}")
    args.effective_mode = args.suite or args.mode or "smoke"
    return args


def main() -> int:
    args = parse_args()
    mode = args.effective_mode

    if args.list:
        print(f"dev_field_efvm CI validation gates ({mode}):")
        for label, cmd in smoke_gates():
            print(f"  [smoke] {label}: {' '.join(cmd)}")
        if mode == "full":
            for label, cmd in full_serial_gates():
                print(f"  [full]  {label}: {' '.join(cmd)}")
            print("  [full+p4est] p4est_isentropic_vortex_order")
            print("  [full+p4est] cfl_consistency_vortex_order")
            print("  [full+p4est] amr_interface_order")
            print("  [full+p4est+mpi] restart_determinism, p4est_multirank, verification_mpi_rank_invariance")
            print("  [full+mpi] surface_loads_ranks")
        print(f"\nDocumented exclusions ({len(DOCUMENTED_EXCLUSIONS)} manifest entries with run_by_run_sh = false):")
        for mid, reason in DOCUMENTED_EXCLUSIONS.items():
            print(f"  SKIP {mid}: {reason}")
        return 0

    print(f"=== dev_field_efvm validation set (mode={mode}) ===", flush=True)
    skipped: list[str] = []

    for label, cmd in smoke_gates():
        run_cmd(label, cmd)

    if mode == "full":
        for label, cmd in full_serial_gates():
            run_cmd(label, cmd)

        p4est = have_p4est()
        mpi = have_mpirun()

        if p4est:
            run_cmd(
                "p4est_isentropic_vortex_order",
                [
                    "cargo", "test", "-p", "test_cfd", "--features", "mpi_backend",
                    "--test", "p4est_isentropic_vortex_order", "--", "--nocapture",
                ],
            )
            run_cmd(
                "cfl_consistency_vortex_order",
                [
                    "cargo", "run", "--release", "-p", "dev_field_efvm",
                    "--features", "mpi_backend", "--example", "bench_cfl_consistency", "--",
                    "examples/bench_cfl_consistency/results.json",
                ],
            )
            run_cmd(
                "amr_interface_order",
                [
                    "cargo", "run", "--release", "-p", "dev_field_efvm",
                    "--features", "mpi_backend", "--example", "bench_amr_interface_order", "--",
                    "--fo-extra", "--max-secs", "1800",
                ],
            )
        else:
            for name, kind in (
                ("p4est_isentropic_vortex_order", "validation"),
                ("cfl_consistency_vortex_order", "validation"),
                ("amr_interface_order", "verification"),
            ):
                print(
                    f"SKIPPED {kind} {name} (no p4est install; set P4EST_PREFIX to a dir with include/ and lib/)",
                    flush=True,
                )
                skipped.append(name)

        if mpi and p4est:
            run_cmd(
                "build restart_determinism + p4est_multirank",
                [
                    "cargo", "build", "--release", "-p", "dev_field_efvm",
                    "--example", "restart_determinism", "--example", "p4est_multirank",
                    "--features", "mpi_backend",
                ],
            )
            run_cmd("restart_determinism (np=1)", ["mpirun", "--oversubscribe", "-np", "1", "target/release/examples/restart_determinism"])
            run_cmd("restart_determinism (np=2)", ["mpirun", "--oversubscribe", "-np", "2", "target/release/examples/restart_determinism"])
            run_cmd("p4est_multirank (np=2)", ["mpirun", "--oversubscribe", "-np", "2", "target/release/examples/p4est_multirank"])
            run_cmd("bench_verification MPI/p4est sweep", [bench_python(), "examples/bench_verification/sweep.py"])
        else:
            reasons = []
            if not mpi:
                reasons.append("no mpirun on PATH")
            if not p4est:
                reasons.append("no p4est install (set P4EST_PREFIX to a dir with include/ and lib/)")
            reason = "; ".join(reasons)
            for name in ("restart_determinism", "p4est_multirank", "verification_mpi_rank_invariance"):
                print(f"SKIPPED verification {name} ({reason})", flush=True)
                skipped.append(name)

        if mpi:
            run_cmd(
                "build bench_surface_loads_ranks",
                [
                    "cargo", "build", "--release", "-p", "dev_field_efvm",
                    "--example", "bench_surface_loads_ranks", "--features", "mpi_uniform",
                ],
            )
            out_dir = REPO_ROOT / "target" / "surface_loads_ranks_ci"
            if out_dir.exists():
                shutil.rmtree(out_dir)
            out_dir.mkdir(parents=True, exist_ok=True)
            for np in ("1", "2", "4"):
                run_cmd(
                    f"bench_surface_loads_ranks exact (np={np})",
                    [
                        "mpirun", "--oversubscribe", "-np", np, "target/release/examples/bench_surface_loads_ranks",
                        "--mode", "exact", "--ny", "64", "--out", "target/surface_loads_ranks_ci",
                    ],
                )
                run_cmd(
                    f"bench_surface_loads_ranks cfd (np={np})",
                    [
                        "mpirun", "--oversubscribe", "-np", np, "target/release/examples/bench_surface_loads_ranks",
                        "--mode", "cfd", "--ny", "64", "--steps", "300", "--out", "target/surface_loads_ranks_ci",
                    ],
                )
            run_cmd(
                "bench_surface_loads_ranks sweep check",
                [
                    bench_python(), "examples/bench_surface_loads_ranks/sweep.py",
                    "--out", "target/surface_loads_ranks_ci", "--no-plot",
                ],
            )
        else:
            print("SKIPPED verification surface_loads_ranks (no mpirun on PATH)", flush=True)
            skipped.append("surface_loads_ranks")

    if skipped:
        print(f"ALL EXECUTED VALIDATIONS PASSED (mode={mode}); SKIPPED (not run, not passed): {' '.join(skipped)}")
    else:
        print(f"ALL VALIDATIONS PASSED (mode={mode})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
