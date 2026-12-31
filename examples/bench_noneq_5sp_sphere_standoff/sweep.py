#!/usr/bin/env python3
"""
N03 5-species two-temperature air axisymmetric blunt-body sphere shock-standoff
validation sweep, gate evaluator, and plot generator.

Primary literature sources:
- Nonaka, Mizuno, Takayama & Park (2000), JTHT 14(2):225-229, Table 1 & Figs. 1, 6
- Lobb (1964), in "The High Temperature Aspects of Hypersonic Flow", pp. 519-527
  (plotted in Nonaka et al. 2000 Fig. 1, p. 226)
- Billig (1967), JSR 4(6):822-823 (ideal-gas sphere standoff correlation)
"""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BENCH_DIR = Path(__file__).resolve().parent
OUT_DIR = BENCH_DIR / "out"
PLOTS_DIR = BENCH_DIR / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
REL_OUT = "examples/bench_noneq_5sp_sphere_standoff/out"

# ─── Verbatim experimental data from Nonaka et al. (2000) Table 1 (p. 227) ───
NONAKA_TABLE1 = [
    # (rho_r [kg/m2], vel [m/s], radius_mm, delta_over_r, err_pct)
    (1.0e-4, 2470.0, 15.0, 0.1408, 1.15),
    (1.0e-4, 2630.0, 14.0, 0.1350, 3.15),
    (1.0e-4, 2670.0, 14.0, 0.1345, 2.68),
    (1.0e-4, 2930.0, 15.0, 0.1372, 1.10),
    (1.0e-4, 3570.0, 7.0,  0.1251, 3.96),
    (1.0e-4, 3850.0, 7.0,  0.1212, 1.82),
    (2.0e-4, 2540.0, 15.0, 0.1383, 1.58),
    (2.0e-4, 2560.0, 14.0, 0.1370, 1.90),
    (2.0e-4, 2630.0, 14.0, 0.1332, 1.84),
    (2.0e-4, 3150.0, 15.0, 0.1287, 4.97),
    (2.0e-4, 3250.0, 7.0,  0.1277, 2.58),
    (2.0e-4, 3360.0, 7.0,  0.1285, 2.53),
    (2.0e-4, 3640.0, 7.0,  0.1137, 2.99),
    (4.0e-4, 2500.0, 15.0, 0.1324, 2.57),
    (4.0e-4, 2610.0, 15.0, 0.1328, 1.05),
    (4.0e-4, 3190.0, 7.0,  0.1187, 3.79),
    (4.0e-4, 3370.0, 7.0,  0.1163, 1.63),
    (4.0e-4, 3490.0, 7.0,  0.1129, 1.33),
    (1.7e-3, 2440.0, 15.0, 0.1278, 2.19),
    (1.7e-3, 2560.0, 14.0, 0.1243, 2.09),
    (1.7e-3, 3160.0, 7.0,  0.1040, 4.31),
]

# Representative Lobb (1964) points digitized from Nonaka et al. (2000) Fig. 1 (p. 226)
# for p = 10 mmHg (rho*R = 1.0e-4 kg/m2, R = 6.35 mm, triangles in Fig. 1).
# Note Nonaka et al. (2000) p. 228 reports 7-15% lower standoff in Lobb due to oil-pump vapor.
LOBB_FIG1_RHOR1E4 = [
    (3800.0, 0.102),
    (4000.0, 0.102),
    (4800.0, 0.088),
    (5150.0, 0.086),
    (5550.0, 0.082),
]

# ─── Sweep Case Matrix ───────────────────────────────────────────────────────
SERIAL_CASES = [
    # Nonaka Table 1 reacting cases (64x64 AUSM+-up + shock-damped VanLeer, SSP-RK2)
    dict(name="nonaka_3160_rhoR17e4", vel=3160.0, rho_r=1.7e-3, radius=0.007,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    dict(name="nonaka_3190_rhoR4e4",  vel=3190.0, rho_r=4.0e-4, radius=0.007,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    dict(name="nonaka_3490_rhoR4e4",  vel=3490.0, rho_r=4.0e-4, radius=0.007,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    dict(name="nonaka_3850_rhoR1e4",  vel=3850.0, rho_r=1.0e-4, radius=0.007,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    # High-velocity Lobb regime reacting cases (64x64 AUSM+-up + shock-damped VanLeer, SSP-RK2)
    dict(name="lobb_4500_rhoR1e4",    vel=4500.0, rho_r=1.0e-4, radius=0.00635, ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    dict(name="lobb_5000_rhoR1e4",    vel=5000.0, rho_r=1.0e-4, radius=0.00635, ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    dict(name="lobb_6000_rhoR1e4",    vel=6000.0, rho_r=1.0e-4, radius=0.00635, ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    # Frozen / ideal-gas controls (same mesh and flux, sources disabled)
    dict(name="frozen_3160",          vel=3160.0, rho_r=1.7e-3, radius=0.007,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=True,  max_steps=9000),
    dict(name="frozen_3490",          vel=3490.0, rho_r=4.0e-4, radius=0.007,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=True,  max_steps=9000),
    dict(name="frozen_3850",          vel=3850.0, rho_r=1.0e-4, radius=0.007,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=True,  max_steps=9000),
    dict(name="frozen_4500",          vel=4500.0, rho_r=1.0e-4, radius=0.00635, ni=64,  nj=64,  flux="ausm_plus_up", frozen=True,  max_steps=9000),
    dict(name="frozen_5000",          vel=5000.0, rho_r=1.0e-4, radius=0.00635, ni=64,  nj=64,  flux="ausm_plus_up", frozen=True,  max_steps=9000),
    dict(name="frozen_6000",          vel=6000.0, rho_r=1.0e-4, radius=0.00635, ni=64,  nj=64,  flux="ausm_plus_up", frozen=True,  max_steps=9000),
    # Binary scaling pair (2x larger radius, 0.5x density, identical rho_inf*R = 4.0e-4 kg/m2)
    dict(name="binary_3490_r14mm",    vel=3490.0, rho_r=4.0e-4, radius=0.014,   ni=64,  nj=64,  flux="ausm_plus_up", frozen=False, max_steps=9000),
    # 3-level grid convergence ladder (32x32, 64x64 [=nonaka_3490_rhoR4e4], 128x128 on 4 MPI ranks)
    dict(name="grid_32",              vel=3490.0, rho_r=4.0e-4, radius=0.007,   ni=32,  nj=32,  flux="ausm_plus_up", frozen=False, max_steps=5000),
    dict(name="grid_128",             vel=3490.0, rho_r=4.0e-4, radius=0.007,   ni=128, nj=128, flux="ausm_plus_up", frozen=False, max_steps=16000, np=4, max_secs=900.0),
    # Multi-species flux cross-check (HLLC and Rusanov vs AUSM+-up on 64x64)
    dict(name="flux_hllc_64",         vel=3490.0, rho_r=4.0e-4, radius=0.007,   ni=64,  nj=64,  flux="hllc",         frozen=False, max_steps=9000),
    dict(name="flux_rusanov_64",      vel=3490.0, rho_r=4.0e-4, radius=0.007,   ni=64,  nj=64,  flux="rusanov",      frozen=False, max_steps=9000),
]

MPI_CASES = [
    dict(name="mpi_np1", np=1, vel=3490.0, rho_r=4.0e-4, radius=0.007, ni=64, nj=64, flux="ausm_plus_up", fixed_steps=600),
    dict(name="mpi_np2", np=2, vel=3490.0, rho_r=4.0e-4, radius=0.007, ni=64, nj=64, flux="ausm_plus_up", fixed_steps=600),
    dict(name="mpi_np4", np=4, vel=3490.0, rho_r=4.0e-4, radius=0.007, ni=64, nj=64, flux="ausm_plus_up", fixed_steps=600),
]


def run_mac(cmd: str, pull_paths=None, host="auto"):
    argv = [str(MAC_RUN), "--host", mac_host(host)]
    for p in (pull_paths or []):
        argv += ["--pull", p]
    argv += ["--", cmd]
    proc = subprocess.run(argv, cwd=ROOT, text=True, capture_output=True)
    return proc.returncode, proc.stdout, proc.stderr


def build_mac():
    print("Building release binary (with --features mpi_uniform) on macos-arm64-a and macos-arm64-b in parallel...")
    cmd = "cargo build --release --example bench_noneq_5sp_sphere_standoff --features mpi_uniform"
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(run_mac, cmd, None, h): h for h in ("macos-arm64-a", "macos-arm64-b")}
        for fut in as_completed(futs):
            h = futs[fut]
            rc, out, err = fut.result()
            print(f"=== build on {h}: rc={rc} ===")
            if rc != 0:
                print(out)
                print(err)
                sys.exit(rc)


def run_case_batch(batch, is_mpi=False, host="auto"):
    cmds = []
    pulls = []
    for c in batch:
        flags = [
            f"--case {c['name']}",
            f"--vel {c['vel']}",
            f"--rho-r {c['rho_r']}",
            f"--radius {c['radius']}",
            f"--ni {c['ni']}",
            f"--nj {c['nj']}",
            f"--flux {c['flux']}",
            f"--out {REL_OUT}",
        ]
        if c.get("frozen"):
            flags.append("--frozen")
        if "fixed_steps" in c:
            flags.append(f"--fixed-steps {c['fixed_steps']}")
        else:
            flags.append(f"--max-steps {c['max_steps']}")
        if "max_secs" in c:
            flags.append(f"--max-secs {c['max_secs']}")
        bin_path = "./target/release/examples/bench_noneq_5sp_sphere_standoff"
        np_run = c.get("np", 1)
        if is_mpi or np_run > 1:
            cmds.append(f"mpirun -np {np_run} {bin_path} " + " ".join(flags))
        else:
            cmds.append(f"{bin_path} " + " ".join(flags))
        pulls.append(f"{REL_OUT}/{c['name']}.json")
        pulls.append(f"{REL_OUT}/{c['name']}_profile.csv")
    full_cmd = " && ".join(cmds)
    rc, out, err = run_mac(full_cmd, pull_paths=pulls, host=host)
    return rc, out, err


def run_sweep():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # Run exactly 1 mac-run job per Mac mini (macos-arm64-a and macos-arm64-b concurrently) so
    # both Macs work at full speed with zero rsync collision on remote out/.
    batch_a = SERIAL_CASES[0:10]                  # 7 reacting + 3 frozen
    batch_b = SERIAL_CASES[10:18] + MPI_CASES     # 3 frozen + binary + grid_32/128 + HLLC/Rusanov + MPI np=1,2,4
    jobs = [
        ("macos-arm64-a", batch_a, False),
        ("macos-arm64-b", batch_b, False),
    ]
    print(f"Launching 2 parallel Mac host batches (macos-arm64-a: {len(batch_a)} cases, macos-arm64-b: {len(batch_b)} cases)...")
    failed = False
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(run_case_batch, b, is_mpi, host): host for (host, b, is_mpi) in jobs}
        for fut in as_completed(futs):
            host = futs[fut]
            rc, out, err = fut.result()
            print(f"--- Host {host} finished (rc={rc}) ---")
            print(out.strip())
            if rc != 0:
                print(err.strip())
                failed = True
    if failed:
        sys.exit(1)


def load_case(name):
    p = OUT_DIR / f"{name}.json"
    with open(p) as f:
        return json.load(f)


def evaluate_gates():
    all_names = [c["name"] for c in SERIAL_CASES] + [c["name"] for c in MPI_CASES]
    data = {n: load_case(n) for n in all_names}
    gates = []

    def add_gate(gid, passed, measured, band):
        gates.append(dict(id=gid, verdict="PASS" if passed else "FAIL", measured=measured, band=band))

    # ── Gate 1a: Nonaka et al. (2000) Table 1 uncontaminated dry-air standoff (3 velocities) ──
    nonaka_checks = [
        ("G01_nonaka_3160_standoff", "nonaka_3160_rhoR17e4", 0.1040, 0.08),
        ("G02_nonaka_3490_standoff", "nonaka_3490_rhoR4e4",  0.1129, 0.08),
        ("G03_nonaka_3850_standoff", "nonaka_3850_rhoR1e4",  0.1212, 0.08),
    ]
    for gid, cname, exp_dr, tol in nonaka_checks:
        dr = data[cname]["delta_over_r_p50"]
        rel = abs(dr - exp_dr) / exp_dr
        add_gate(gid, rel <= tol, f"d/R={dr:.5f} vs exp={exp_dr:.4f} (rel={100*rel:.2f}%)", f"|rel| <= {100*tol:.1f}%")

    # ── Gate 1b: Lobb (1964) high-velocity standoff (5.0 & 6.0 km/s) + clear departure from frozen ──
    # Asymmetric band [-10%, +20%] pre-declared for Nonaka's measured 7-15% oil-vapor shift in Lobb
    lobb_checks = [
        ("G04_lobb_5000_standoff", "lobb_5000_rhoR1e4", "frozen_5000", 0.087, 0.15),
        ("G05_lobb_6000_standoff", "lobb_6000_rhoR1e4", "frozen_6000", 0.080, 0.20),
    ]
    for gid, cname, fname, lobb_dr, min_dep in lobb_checks:
        dr = data[cname]["delta_over_r_p50"]
        dr_frz = data[fname]["delta_over_r_p50"]
        rel_lobb = (dr - lobb_dr) / lobb_dr
        dep = (dr_frz - dr) / dr_frz
        ok = (-0.10 <= rel_lobb <= 0.20) and (dep >= min_dep)
        add_gate(
            gid,
            ok,
            f"d/R={dr:.5f} vs Lobb~{lobb_dr:.3f} ({100*rel_lobb:+.1f}%), frozen={dr_frz:.5f} (dep={100*dep:.1f}%)",
            f"Lobb in [-10%,+20%] and dep >= {100*min_dep:.0f}%",
        )

    # ── Gate 1c: Clear departure from frozen/ideal-gas standoff across Nonaka high-rhoR point ──
    dr_3160 = data["nonaka_3160_rhoR17e4"]["delta_over_r_p50"]
    frz_3160 = data["frozen_3160"]["delta_over_r_p50"]
    dep_3160 = (frz_3160 - dr_3160) / frz_3160
    dr_3490 = data["nonaka_3490_rhoR4e4"]["delta_over_r_p50"]
    frz_3490 = data["frozen_3490"]["delta_over_r_p50"]
    dep_3490 = (frz_3490 - dr_3490) / frz_3490
    add_gate(
        "G06_departure_from_frozen",
        dep_3160 >= 0.10 and dep_3490 >= 0.08,
        f"3.16km/s dep={100*dep_3160:.2f}%, 3.49km/s dep={100*dep_3490:.2f}%",
        "dep(3.16)>=10% and dep(3.49)>=8%",
    )

    # ── Gate 1d: Binary scaling (R=7 mm vs R=14 mm at fixed rho*R = 4.0e-4 kg/m2, V=3490 m/s) ──
    dr_r7 = data["nonaka_3490_rhoR4e4"]["delta_over_r_p50"]
    dr_r14 = data["binary_3490_r14mm"]["delta_over_r_p50"]
    bin_diff = abs(dr_r14 - dr_r7) / dr_r7
    add_gate(
        "G07_binary_scaling_2x_radius",
        bin_diff <= 0.02,
        f"R=7mm:{dr_r7:.5f}, R=14mm:{dr_r14:.5f} (diff={100*bin_diff:.3f}%)",
        "|diff| <= 2.0%",
    )

    # ── Gate 1e: Frozen/ideal-gas control vs Billig (1967) sphere correlation ──
    max_frz_billig = 0.0
    for fname in ("frozen_3160", "frozen_3490", "frozen_3850", "frozen_5000", "frozen_6000"):
        d = data[fname]
        rel = abs(d["delta_over_r_p50"] - d["billig_sphere_delta_r"]) / d["billig_sphere_delta_r"]
        max_frz_billig = max(max_frz_billig, rel)
    add_gate(
        "G08_frozen_vs_billig_sphere",
        max_frz_billig <= 0.09,
        f"max |frozen - Billig|/Billig = {100*max_frz_billig:.2f}%",
        "<= 9.0%",
    )

    # ── Gate 2a: 3-level grid convergence (32x32 -> 64x64 -> 128x128 at V=3490 m/s) ──
    d32 = data["grid_32"]["delta_over_r_p50"]
    d64 = data["nonaka_3490_rhoR4e4"]["delta_over_r_p50"]
    d128 = data["grid_128"]["delta_over_r_p50"]
    e_cm = abs(d64 - d32)
    e_mf = abs(d128 - d64)
    rel_mf = e_mf / d128
    obs_order = math.log2(e_cm / e_mf) if e_mf > 1e-12 and e_cm > 1e-12 else float("nan")
    add_gate(
        "G09_grid_convergence_3level",
        (rel_mf <= 0.02) and (e_mf < e_cm),
        f"32:{d32:.5f}, 64:{d64:.5f}, 128:{d128:.5f} (|d128-d64|/d128={100*rel_mf:.2f}%, p={obs_order:.2f})",
        "|d128-d64|/d128 <= 2.0% and shrinking",
    )

    # ── Gate 2b: Multi-species flux cross-check (AUSM+-up vs HLLC vs Rusanov at 64x64) ──
    d_ausm = data["nonaka_3490_rhoR4e4"]["delta_over_r_p50"]
    d_hllc = data["flux_hllc_64"]["delta_over_r_p50"]
    d_rus = data["flux_rusanov_64"]["delta_over_r_p50"]
    spread = max(abs(d_hllc - d_ausm), abs(d_rus - d_ausm)) / d_ausm
    add_gate(
        "G10_flux_scheme_crosscheck",
        spread <= 0.06,
        f"AUSM:{d_ausm:.5f}, HLLC:{d_hllc:.5f}, Rusanov:{d_rus:.5f} (max diff={100*spread:.2f}%)",
        "max diff <= 6.0%",
    )

    # ── Gate 3a: Strict species positivity & zero NaNs across ALL cases ──
    min_rho_s = min(d["min_rho_s"] for d in data.values())
    min_t = min(d["min_t"] for d in data.values())
    min_tv = min(d["min_tv"] for d in data.values())
    any_nf = any(d["any_nonfinite"] for d in data.values())
    add_gate(
        "G11_species_positivity_all_cases",
        (not any_nf) and (min_rho_s >= 0.0) and (min_t > 50.0) and (min_tv > 50.0),
        f"min_rho_s={min_rho_s:.2e}, min_T={min_t:.1f}K, min_Tv={min_tv:.1f}K, nonfinite={any_nf}",
        "min_rho_s >= 0, T/Tv > 50K, zero NaN",
    )

    # ── Gate 3b: Point-implicit source invariant conservation (mass, elem N, elem O, energy) ──
    max_src_m = max(d["max_src_mass_drift"] for d in data.values())
    max_src_n = max(d["max_src_elem_n_drift"] for d in data.values())
    max_src_o = max(d["max_src_elem_o_drift"] for d in data.values())
    max_src_e = max(d["max_src_energy_drift"] for d in data.values())
    add_gate(
        "G12_source_invariant_conservation",
        max(max_src_m, max_src_n, max_src_o) <= 1e-11 and max_src_e <= 1e-10,
        f"mass={max_src_m:.2e}, N={max_src_n:.2e}, O={max_src_o:.2e}, E={max_src_e:.2e}",
        "mass/N/O <= 1e-11, E <= 1e-10",
    )

    # ── Gate 3c: Global steady-state boundary flux conservation (mass, elem N, elem O, energy) ──
    steady_names = [c["name"] for c in SERIAL_CASES]
    max_bm = max(data[n]["bdry_mass_balance"] for n in steady_names)
    max_bn = max(data[n]["bdry_elem_n_balance"] for n in steady_names)
    max_bo = max(data[n]["bdry_elem_o_balance"] for n in steady_names)
    max_be = max(data[n]["bdry_energy_balance"] for n in steady_names)
    add_gate(
        "G13_global_boundary_conservation",
        max(max_bm, max_bn, max_bo, max_be) <= 2e-3,
        f"mass={max_bm:.2e}, N={max_bn:.2e}, O={max_bo:.2e}, E={max_be:.2e}",
        "all <= 2.0e-3 at steady state",
    )

    # ── Gate 4: MPI rank invariance (np = 1, 2, 4 under --features mpi_uniform) ──
    m1, m2, m4 = data["mpi_np1"], data["mpi_np2"], data["mpi_np4"]
    d_dr = max(
        abs(m2["delta_over_r_p50"] - m1["delta_over_r_p50"]),
        abs(m4["delta_over_r_p50"] - m1["delta_over_r_p50"]),
    ) / max(m1["delta_over_r_p50"], 1e-12)
    d_l2 = max(
        abs(m2["global_rho_l2"] - m1["global_rho_l2"]),
        abs(m4["global_rho_l2"] - m1["global_rho_l2"]),
    ) / max(m1["global_rho_l2"], 1e-12)
    d_t = max(
        abs(m2["t_stag_k"] - m1["t_stag_k"]),
        abs(m4["t_stag_k"] - m1["t_stag_k"]),
    ) / max(m1["t_stag_k"], 1.0)
    add_gate(
        "G14_mpi_rank_invariance_1_2_4",
        max(d_dr, d_l2, d_t) <= 1e-12,
        f"rel_diff(d/R)={d_dr:.2e}, rel_diff(rho_L2)={d_l2:.2e}, rel_diff(Tstag)={d_t:.2e}",
        "all <= 1.0e-12 across np=1,2,4",
    )

    # ── Additional experimental velocity points (same bands, never relaxed) ──
    dr_3190 = data["nonaka_3190_rhoR4e4"]["delta_over_r_p50"]
    rel_3190 = abs(dr_3190 - 0.1187) / 0.1187
    add_gate(
        "G15_nonaka_3190_standoff",
        rel_3190 <= 0.08,
        f"d/R={dr_3190:.5f} vs exp=0.1187 (rel={100*rel_3190:.2f}%)",
        "|rel| <= 8.0%",
    )
    dr_4500 = data["lobb_4500_rhoR1e4"]["delta_over_r_p50"]
    frz_4500 = data["frozen_4500"]["delta_over_r_p50"]
    rel_4500 = (dr_4500 - 0.094) / 0.094
    dep_4500 = (frz_4500 - dr_4500) / frz_4500
    add_gate(
        "G16_lobb_4500_standoff",
        (-0.10 <= rel_4500 <= 0.20) and (dep_4500 >= 0.15),
        f"d/R={dr_4500:.5f} vs Lobb~0.094 ({100*rel_4500:+.1f}%), frozen={frz_4500:.5f} (dep={100*dep_4500:.1f}%)",
        "Lobb in [-10%,+20%] and dep >= 15%",
    )

    n_pass = sum(1 for g in gates if g["verdict"] == "PASS")
    n_fail = len(gates) - n_pass
    summary = dict(
        total=len(gates),
        passed=n_pass,
        failed=n_fail,
        gates=gates,
        cases=data,
    )
    with open(OUT_DIR / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== GATE LEDGER: {n_pass} PASS, {n_fail} FAIL of {len(gates)} ===")
    for g in gates:
        print(f"  [{g['verdict']:4s}] {g['id']:34s} | {g['measured']} | band: {g['band']}")
    if n_fail > 0:
        sys.exit(1)


def make_plots():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    with open(OUT_DIR / "summary.json") as f:
        summary = json.load(f)
    data = summary["cases"]

    # ── Plot 1: Standoff Delta/R vs Velocity (Nonaka Table 1 + Lobb Fig. 1 + Frozen + 5-sp 2T) ──
    fig, ax = plt.subplots(figsize=(9.5, 5.8), dpi=160)
    # Billig (1967) ideal-gas sphere curve (T_inf = 293 K, a_inf = 343.1 m/s)
    v_grid = np.linspace(2400.0, 6500.0, 200)
    m_grid = v_grid / 343.1
    billig = 0.143 * np.exp(3.24 / (m_grid ** 2))
    ax.plot(v_grid / 1000.0, billig, "k--", lw=1.4, label=r"Billig (1967) sphere ($\gamma=1.4$)")

    # Nonaka Table 1 by rho*R
    styles = {
        1.0e-4: ("^", "#1f77b4", r"Nonaka (2000) Table 1, $\rho_\infty R=1.0\times10^{-4}$"),
        2.0e-4: ("s", "#2ca02c", r"Nonaka (2000) Table 1, $\rho_\infty R=2.0\times10^{-4}$"),
        4.0e-4: ("o", "#d62728", r"Nonaka (2000) Table 1, $\rho_\infty R=4.0\times10^{-4}$"),
        1.7e-3: ("v", "#9467bd", r"Nonaka (2000) Table 1, $\rho_\infty R=1.7\times10^{-3}$"),
    }
    for rhor, (mk, col, lbl) in styles.items():
        pts = [p for p in NONAKA_TABLE1 if abs(p[0] - rhor) < 1e-12]
        vs = [p[1] / 1000.0 for p in pts]
        drs = [p[3] for p in pts]
        errs = [p[3] * p[4] / 100.0 for p in pts]
        ax.errorbar(vs, drs, yerr=errs, fmt=mk, color=col, mfc="none", ms=6.5, capsize=2.5, lw=1.0, label=lbl)

    # Lobb (1964) Fig. 1 (rho*R = 1e-4)
    ax.scatter(
        [p[0] / 1000.0 for p in LOBB_FIG1_RHOR1E4],
        [p[1] for p in LOBB_FIG1_RHOR1E4],
        marker="D", facecolors="none", edgecolors="#555555", s=45, linewidths=1.2,
        label=r"Lobb (1964) Fig. 1, $\rho_\infty R=1.0\times10^{-4}$ (oil-pump)",
    )

    # Our Frozen/Ideal-Gas CFD controls
    frz_names = ["frozen_3160", "frozen_3490", "frozen_3850", "frozen_4500", "frozen_5000", "frozen_6000"]
    ax.plot(
        [data[n]["vel_m_s"] / 1000.0 for n in frz_names],
        [data[n]["delta_over_r_p50"] for n in frz_names],
        "k-o", ms=5.5, lw=1.5, label="EFVM Frozen/Ideal-Gas Control (64x64)",
    )

    # Our 5-species 2-T reacting CFD points
    react_pts = [
        ("nonaka_3160_rhoR17e4", "v", "#9467bd"),
        ("nonaka_3190_rhoR4e4",  "o", "#d62728"),
        ("nonaka_3490_rhoR4e4",  "o", "#d62728"),
        ("nonaka_3850_rhoR1e4",  "^", "#1f77b4"),
        ("lobb_4500_rhoR1e4",    "^", "#1f77b4"),
        ("lobb_5000_rhoR1e4",    "^", "#1f77b4"),
        ("lobb_6000_rhoR1e4",    "^", "#1f77b4"),
    ]
    for idx, (n, mk, col) in enumerate(react_pts):
        d = data[n]
        ax.scatter(
            [d["vel_m_s"] / 1000.0],
            [d["delta_over_r_p50"]],
            marker=mk, color=col, edgecolors="k", s=95, zorder=6,
            label="EFVM 5-Species 2-T Noneq (64x64, filled)" if idx == 0 else None,
        )

    ax.set_xlabel(r"Flight Velocity $V_\infty$ [km/s]", fontsize=11)
    ax.set_ylabel(r"Normalized Shock Standoff $\Delta_s / R$", fontsize=11)
    ax.set_title("N03: Blunt-Body Sphere Shock Standoff in 5-Species 2-T Reacting Air", fontsize=12)
    ax.set_xlim(2.3, 6.4)
    ax.set_ylim(0.065, 0.160)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.2, loc="lower left", ncol=2)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "n03_standoff_vs_velocity.png")
    plt.close(fig)

    # ── Plot 2: Stagnation-line T, Tv and Species Mass Fractions at 3.49 and 6.0 km/s ──
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6), dpi=160)
    for row, (cname, title_lbl) in enumerate([
        ("nonaka_3490_rhoR4e4", r"Nonaka (2000): $V_\infty = 3.49$ km/s, $\rho_\infty R = 4.0\times10^{-4}$ kg/m$^2$"),
        ("lobb_6000_rhoR1e4",   r"Lobb (1964) regime: $V_\infty = 6.00$ km/s, $\rho_\infty R = 1.0\times10^{-4}$ kg/m$^2$"),
    ]):
        prof = list(csv.DictReader(open(OUT_DIR / f"{cname}_profile.csv")))
        s = [float(r["s_over_r"]) for r in prof]
        t = [float(r["t"]) for r in prof]
        tv = [float(r["tv"]) for r in prof]
        ax_t = axes[row, 0]
        ax_t.plot(s, t, "r-", lw=2.0, label=r"$T$ (trans-rot)")
        ax_t.plot(s, tv, "b--", lw=2.0, label=r"$T_v$ (vibrational)")
        ax_t.set_xlabel(r"Distance from Sphere Nose $s / R$")
        ax_t.set_ylabel("Temperature [K]")
        ax_t.set_title(title_lbl, fontsize=10)
        ax_t.set_xlim(0.0, 0.20)
        ax_t.grid(True, alpha=0.3)
        ax_t.legend(fontsize=9)

        ax_y = axes[row, 1]
        for sp, col, lbl in [
            ("y_n2", "#1f77b4", r"$\mathrm{N_2}$"),
            ("y_o2", "#d62728", r"$\mathrm{O_2}$"),
            ("y_no", "#2ca02c", r"$\mathrm{NO}$"),
            ("y_n",  "#9467bd", r"$\mathrm{N}$"),
            ("y_o",  "#ff7f0e", r"$\mathrm{O}$"),
        ]:
            ax_y.plot(s, [float(r[sp]) for r in prof], color=col, lw=1.8, label=lbl)
        ax_y.set_xlabel(r"Distance from Sphere Nose $s / R$")
        ax_y.set_ylabel("Mass Fraction $Y_s$")
        ax_y.set_title("Stagnation-Line Species Composition", fontsize=10)
        ax_y.set_xlim(0.0, 0.20)
        ax_y.set_ylim(-0.02, 0.85)
        ax_y.grid(True, alpha=0.3)
        ax_y.legend(fontsize=8.5, ncol=2)

    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "n03_stagnation_profiles.png")
    plt.close(fig)

    # ── Plot 3: 3-Level Grid Convergence, Flux Cross-Check, Binary Scaling, MPI Rank Invariance ──
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4), dpi=160)

    # Panel A: Grid convergence & flux cross-check
    ax0 = axes[0]
    grids = [32, 64, 128]
    drs_g = [data["grid_32"]["delta_over_r_p50"], data["nonaka_3490_rhoR4e4"]["delta_over_r_p50"], data["grid_128"]["delta_over_r_p50"]]
    ax0.plot([1.0 / g for g in grids], drs_g, "o-", color="#1f77b4", lw=2.0, ms=7, label="AUSM+-up (32/64/128)")
    ax0.scatter([1.0 / 64.0], [data["flux_hllc_64"]["delta_over_r_p50"]], marker="s", color="#2ca02c", s=65, label="HLLC (64x64)")
    ax0.scatter([1.0 / 64.0], [data["flux_rusanov_64"]["delta_over_r_p50"]], marker="^", color="#ff7f0e", s=65, label="Rusanov (64x64)")
    ax0.axhspan(0.1129 * (1 - 0.0133), 0.1129 * (1 + 0.0133), color="#d62728", alpha=0.18, label=r"Nonaka exp ($\pm 1.33\%$)")
    ax0.axhline(0.1129, color="#d62728", ls="--", lw=1.2)
    ax0.set_xlabel(r"Normalized Grid Spacing $1 / N_\xi$")
    ax0.set_ylabel(r"$\Delta_s / R$")
    ax0.set_title("(a) 3-Level Grid & Flux Convergence")
    ax0.grid(True, alpha=0.3)
    ax0.legend(fontsize=7.8)

    # Panel B: Binary scaling collapse
    ax1 = axes[1]
    labels_b = ["Frozen\n(ideal gas)", "R=7 mm\n(4e-4)", "R=14 mm\n(4e-4)", "Nonaka\nExp."]
    vals_b = [
        data["frozen_3490"]["delta_over_r_p50"],
        data["nonaka_3490_rhoR4e4"]["delta_over_r_p50"],
        data["binary_3490_r14mm"]["delta_over_r_p50"],
        0.1129,
    ]
    cols_b = ["#7f7f7f", "#1f77b4", "#17becf", "#d62728"]
    bars = ax1.bar(labels_b, vals_b, color=cols_b, edgecolor="k", width=0.58)
    for b, v in zip(bars, vals_b):
        ax1.text(b.get_x() + b.get_width() / 2, v + 0.002, f"{v:.4f}", ha="center", va="bottom", fontsize=8.5)
    ax1.set_ylim(0.0, 0.155)
    ax1.set_ylabel(r"$\Delta_s / R$ at $V_\infty = 3.49$ km/s")
    ax1.set_title(r"(b) Binary Scaling ($\rho_\infty R = 4\times10^{-4}$)")
    ax1.grid(True, axis="y", alpha=0.3)

    # Panel C: MPI Rank Invariance (np=1, 2, 4)
    ax2 = axes[2]
    nps = [1, 2, 4]
    m1 = data["mpi_np1"]
    rel_diffs = []
    for np_i, cname in zip(nps, ["mpi_np1", "mpi_np2", "mpi_np4"]):
        d = data[cname]
        r_dr = abs(d["delta_over_r_p50"] - m1["delta_over_r_p50"]) / max(m1["delta_over_r_p50"], 1e-12)
        r_l2 = abs(d["global_rho_l2"] - m1["global_rho_l2"]) / max(m1["global_rho_l2"], 1e-12)
        rel_diffs.append(max(r_dr, r_l2, 1e-16))
    ax2.semilogy(nps, rel_diffs, "o-", color="#9467bd", lw=2.0, ms=8, label="Max rel. diff vs np=1")
    ax2.axhline(1e-12, color="r", ls="--", lw=1.2, label="Gate threshold (1e-12)")
    ax2.set_xticks(nps)
    ax2.set_xlabel("MPI Ranks (np)")
    ax2.set_ylabel("Relative Difference vs np=1")
    ax2.set_ylim(1e-17, 1e-10)
    ax2.set_title("(c) MPI Rank Invariance")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "n03_grid_binary_mpi.png")
    plt.close(fig)
    print(f"Plots written to {PLOTS_DIR}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args()

    if args.plan:
        print(f"Serial cases: {len(SERIAL_CASES)}, MPI cases: {len(MPI_CASES)}")
        for c in SERIAL_CASES:
            print("  SERIAL:", c)
        for c in MPI_CASES:
            print("  MPI:   ", c)
    if args.build:
        build_mac()
    if args.run:
        run_sweep()
    if args.gate:
        evaluate_gates()
    if args.plot:
        make_plots()


if __name__ == "__main__":
    main()
