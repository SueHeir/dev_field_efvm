#!/usr/bin/env python3
"""Run, re-check and plot `bench_shu_osher` (Shu & Osher 1989, Example 8).

Two uses:

* ``--run`` dispatches the two cases to the Mac minis through
  ``~/projects/fleet/bin/mac-run``, concurrently and as ``--host auto`` so
  they spread over whichever Macs are healthy, pulls the raw CSVs back,
  reduces them into ``reference/`` and re-derives every gate verdict.
* with no flags it reads the committed ``reference/`` data and re-derives every
  gate verdict and the plot, so the figure and the PASS/FAIL rebuild on any box
  with no Mac and no simulation.

The arithmetic here is deliberately a second, independent implementation of the
arithmetic in ``main.rs``. The Rust binary writes raw per-cell numbers and no
verdict; this script writes verdicts. A bug in one reduction cannot pass a gate
by also writing its own pass. The bands come from ``config.toml``, which was
committed before the first case was ever run.

Usage:
    python3 examples/bench_shu_osher/sweep.py --run   # on linux-x86_64
    python3 examples/bench_shu_osher/sweep.py         # re-check + plot
"""

from __future__ import annotations

import argparse
import json
import math
import re
import shlex
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "bench_shu_osher"
OUT = CASE / "out"
REF = CASE / "reference"
DATA = CASE / "data"
PLOTS = CASE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
BIN = "bench_shu_osher"
CFG = CASE / "config.toml"

# Per-case wall-clock caps [s]. A run that hits its cap exits 3, records
# stop_reason = "wall_clock_cap", and is INCOMPLETE -- never a PASS.
CAP_GATED = 300.0
CAP_REFERENCE = 1200.0


# ── exact relations (independent re-implementation of Exact in main.rs) ──────

class Exact:
    def __init__(self, cfg: dict):
        p = cfg["problem"]
        self.gamma = p["gamma"]
        self.rho1 = p["rho_right_mean"]
        self.p1 = p["p_right"]
        self.eps = p["rho_right_eps"]
        self.k_up = p["rho_right_k"]
        self.mach = p["shock_mach"]
        self.x0 = p["x_shock_initial"]
        self.t = p["t_reference"]
        self.lo, self.hi = p["domain_lo"], p["domain_hi"]

        g, M2 = self.gamma, self.mach ** 2
        a1 = math.sqrt(g * self.p1 / self.rho1)
        self.s = self.mach * a1
        self.rho2 = self.rho1 * ((g + 1.0) * M2) / ((g - 1.0) * M2 + 2.0)
        self.p2 = self.p1 * (2.0 * g * M2 - (g - 1.0)) / (g + 1.0)
        self.u2 = self.s * (1.0 - self.rho1 / self.rho2)
        self.a2 = math.sqrt(g * self.p2 / self.rho2)
        # The shock leaves two wave families behind it: entropy, advecting at u2,
        # and backward-running acoustic, at u2 - a2. Both are emitted at the same
        # temporal period T = lambda_up/s, and a train emitted by a source moving
        # at s and travelling at c has wavelength |c - s|*T, so k = k_up*s/(s-c).
        self.c_a = self.u2 - self.a2
        self.k2 = self.k_up * self.rho2 / self.rho1
        self.k_a = self.k_up * self.s / (self.s - self.c_a)

    def rho_upstream(self, x: float) -> float:
        return self.rho1 + self.eps * math.sin(self.k_up * x)

    def x_planar(self) -> float:
        return self.x0 + self.s * self.t

    def x_contact(self) -> float:
        return self.x0 + self.u2 * self.t

    def x_frozen(self) -> float:
        """Constant-shock-Mach-number trajectory under the exact jump relations;
        RK4. See README section 5 for the assumption this makes."""
        f = lambda x: self.mach * math.sqrt(self.gamma * self.p1 / self.rho_upstream(x))
        n = 2_000_000
        h = self.t / n
        x = self.x0
        for _ in range(n):
            k1 = f(x)
            k2 = f(x + 0.5 * h * k1)
            k3 = f(x + 0.5 * h * k2)
            k4 = f(x + h * k3)
            x += h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        return x


# ── data ────────────────────────────────────────────────────────────────────

def load_csv(path: Path):
    xs, rho, u, p = [], [], [], []
    with path.open() as f:
        next(f)
        for line in f:
            if not line.strip():
                continue
            a, b, c, d = (float(v) for v in line.split(","))
            xs.append(a); rho.append(b); u.append(c); p.append(d)
    return xs, rho, u, p


def fit_waves(xs, rho, ke, ka, lo, hi):
    """Least squares over [lo, hi] onto BOTH post-shock wave families:

        rho ~ c0 + c1*(x-xm) + Ae cos(ke x) + Be sin(ke x)
                             + Aa cos(ka x) + Ba sin(ka x)

    Both wavenumbers come from the exact jump relations; neither is fitted. The
    acoustic term is not optional -- the two families overlap over the whole
    window, so a one-mode fit leaves a residual as large as the entropy
    amplitude and does not measure the entropy wave at all (README section 6).

    Returns (amp_entropy, phase_entropy, amp_acoustic, n, rms)."""
    N = 6
    idx = [i for i, x in enumerate(xs) if lo <= x <= hi]
    if len(idx) < 4 * N:
        raise SystemExit(f"wave-fit window holds only {len(idx)} cells")
    xm = 0.5 * (lo + hi)
    basis = lambda x: (1.0, x - xm, math.cos(ke * x), math.sin(ke * x),
                       math.cos(ka * x), math.sin(ka * x))
    M = [[0.0] * (N + 1) for _ in range(N)]
    for i in idx:
        g = basis(xs[i])
        for r in range(N):
            for c in range(N):
                M[r][c] += g[r] * g[c]
            M[r][N] += g[r] * rho[i]
    for col in range(N):  # Gauss-Jordan with partial pivoting
        piv = max(range(col, N), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        for r in range(N):
            if r == col:
                continue
            f = M[r][col] / M[col][col]
            for c in range(col, N + 1):
                M[r][c] -= f * M[col][c]
    co = [M[r][N] / M[r][r] for r in range(N)]
    ss = 0.0
    for i in idx:
        g = basis(xs[i])
        ss += (rho[i] - sum(co[r] * g[r] for r in range(N))) ** 2
    return (math.hypot(co[2], co[3]), math.atan2(co[3], co[2]),
            math.hypot(co[4], co[5]), len(idx), math.sqrt(ss / len(idx)))


def wrap_pi(d: float) -> float:
    while d > math.pi:
        d -= 2 * math.pi
    while d <= -math.pi:
        d += 2 * math.pi
    return d


def shock_position(xs, p, p_half):
    for i in range(len(xs) - 1, 0, -1):
        if p[i - 1] >= p_half > p[i]:
            t = (p[i - 1] - p_half) / (p[i - 1] - p[i])
            return xs[i - 1] + t * (xs[i] - xs[i - 1])
    raise SystemExit("no pressure crossing: the shock is not in the domain")


# ── dispatch ────────────────────────────────────────────────────────────────

def remote(n: int, cap: float) -> str:
    rel = OUT.relative_to(ROOT)
    return "\n".join([
        "set -u",
        f"mkdir -p {shlex.quote(str(rel))}",
        f"cargo build --release --example {BIN} || exit 1",
        f"./target/release/examples/{BIN} examples/bench_shu_osher/config.toml "
        f"--case muscl_rk3:{n} --max-secs {cap}",
    ])


def dispatch() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    # Both cases go out as `--host auto`, not as a hard-coded macos-arm64-a/macos-arm64-b
    # pair: the two jobs are independent, so `auto` spreads them over whichever
    # Macs are healthy and has them share one Mac when the other is down. The
    # earlier hard-coded version failed outright whenever macos-arm64-a was wedged,
    # which is a state the fleet is routinely in.
    jobs = [(cfg["run"]["n_gated"], CAP_GATED),
            (cfg["run"]["n_reference"], CAP_REFERENCE)]
    procs = []
    for n, cap in jobs:
        log = OUT / f"mac_N{n}.log"
        cmd = [str(MAC_RUN), "--host", "auto",
               "--pull", str(OUT.relative_to(ROOT)), "--", remote(n, cap)]
        print(f"[dispatch] auto: N={n} cap={cap}s", flush=True)
        procs.append((n, log, subprocess.Popen(
            cmd, cwd=ROOT, stdout=log.open("w"), stderr=subprocess.STDOUT)))
    bad = 0
    for n, log, p in procs:
        rc = p.wait()
        print(f"[dispatch] N={n} exit={rc} (log {log})", flush=True)
        if rc != 0:
            bad += 1
    if bad:
        return bad
    return reduce_()


def reduce_() -> int:
    """Block-average the fine case into ``reference/``.

    Prefers a local release build; linux-x86_64 usually has none, because the
    builds go to the Macs, so fall back to reducing on a Mac. A missing local
    binary raises ``FileNotFoundError`` rather than returning non-zero, so the
    fallback has to catch that, not just a bad exit code.
    """
    local = ROOT / "target" / "release" / "examples" / BIN
    try:
        rc = subprocess.run([str(local), str(CFG), "--reduce"], cwd=ROOT).returncode
    except OSError as e:
        print(f"[reduce] no local release build ({e}); reducing on a Mac", flush=True)
        rc = 1
    if rc != 0:
        rc = subprocess.run([str(MAC_RUN), "--host", "auto",
                             "--pull", str(REF.relative_to(ROOT)), "--",
                             f"cargo build --release --example {BIN} && "
                             f"./target/release/examples/{BIN} examples/bench_shu_osher/config.toml --reduce"],
                            cwd=ROOT).returncode
    return rc


# ── re-checking ─────────────────────────────────────────────────────────────

def recheck(cfg: dict) -> int:
    ex = Exact(cfg)
    g = cfg["gate"]
    n_gated = cfg["run"]["n_gated"]
    n_ref = cfg["run"]["n_reference"]
    dx = (ex.hi - ex.lo) / n_gated

    cx, crho, cu, cp = load_csv(REF / f"case_muscl_rk3_N{n_gated}.csv")
    fx, frho, fu, fp = load_csv(REF / f"fine_N{n_ref}_avg{n_gated}.csv")
    cmeta = json.loads((REF / f"case_muscl_rk3_N{n_gated}.json").read_text())
    fmeta = json.loads((REF / f"fine_N{n_ref}.json").read_text())

    rows, fails = [], 0

    def add(name, quantity, value, band, ok, verdict=None):
        nonlocal fails
        v = verdict or ("PASS" if ok else "FAIL")
        if v != "PASS":
            fails += 1
        rows.append((name, v, value, band, quantity))

    # G7 completeness
    for tag, m in (("gated", cmeta), ("reference", fmeta)):
        sr = m.get("stop_reason", "missing")
        add("G7", f"{tag} run reached t = {ex.t}", sr, "reached_t_final",
            sr == "reached_t_final", None if sr == "reached_t_final" else "INCOMPLETE")

    # G1 paper's left state vs exact RH
    p = cfg["problem"]
    worst_name, worst = max(
        (("rho", abs(p["rho_left"] / ex.rho2 - 1.0)),
         ("u", abs(p["u_left"] / ex.u2 - 1.0)),
         ("p", abs(p["p_left"] / ex.p2 - 1.0))), key=lambda t: t[1])
    tol = g["rh_rel_tol"]
    add("G1", f"paper (5.11) left state vs exact RH, M = {ex.mach} (worst: {worst_name})",
        f"{worst:.3e}", f"<= {tol:.1e}", worst <= tol)

    x_frozen, x_planar = ex.x_frozen(), ex.x_planar()
    x_meas = shock_position(cx, cp, 0.5 * (ex.p1 + ex.p2))

    # G2 pre-shock stationarity
    w_lo = x_meas + g["preshock_margin_shock"]
    w_hi = ex.hi - g["preshock_margin_right"]
    e_rho = e_u = e_p = 0.0
    n_pre = 0
    for i, x in enumerate(cx):
        if not (w_lo <= x <= w_hi):
            continue
        n_pre += 1
        e_rho = max(e_rho, abs(crho[i] - ex.rho_upstream(x)))
        e_u = max(e_u, abs(cu[i]))
        e_p = max(e_p, abs(cp[i] - ex.p1))
    tol2 = g["preshock_tol"]
    add("G2", f"pre-shock field frozen on [{w_lo:.3f}, {w_hi:.3f}] ({n_pre} cells); "
              "max|drho|, |u|, |dp|",
        f"{e_rho:.2e}, {e_u:.2e}, {e_p:.2e}", f"<= {tol2:.1e}",
        max(e_rho, e_u, e_p) <= tol2)

    # G3 shock position vs exact jump relations
    band3 = abs(x_frozen - x_planar) + g["shock_smear_cells"] * dx
    d3 = abs(x_meas - x_frozen)
    add("G3", f"shock x at t = {ex.t}: measured {x_meas:.5f} vs exact-RH {x_frozen:.5f} "
              f"(planar {x_planar:.5f})",
        f"{d3:.5f}", f"<= {band3:.5f}", d3 <= band3)

    # G4/G5 entropy-wave amplitude and phase
    f_lo = ex.x_contact() + g["wave_window_margin_contact"]
    f_hi = x_frozen - g["wave_window_margin_shock"]
    amp_c, ph_c, aco_c, n_fit, rms_c = fit_waves(cx, crho, ex.k2, ex.k_a, f_lo, f_hi)
    amp_r, ph_r, aco_r, _, rms_r = fit_waves(fx, frho, ex.k2, ex.k_a, f_lo, f_hi)
    ratio = amp_c / amp_r
    add("G4", f"entropy-wave amplitude on [{f_lo:.3f}, {f_hi:.3f}] ({n_fit} cells, "
              f"k2 = {ex.k2:.4f}): {amp_c:.5f} vs ref {amp_r:.5f}",
        f"{ratio:.4f}", f"[{g['amp_ratio_min']:.2f}, {g['amp_ratio_max']:.2f}]",
        g["amp_ratio_min"] <= ratio <= g["amp_ratio_max"])
    dphi = abs(wrap_pi(ph_c - ph_r))
    add("G5", f"entropy-wave phase: {ph_c:.5f} vs ref {ph_r:.5f} rad "
              f"({dphi / ex.k2 / dx:.3f} coarse cells of shift)",
        f"{dphi:.5f}", f"<= {g['phase_tol_rad']:.2f} rad", dphi <= g["phase_tol_rad"])

    # REPORTED, NOT GATED: the same fit on each half of the window. The
    # reference amplitude is near-uniform across it (the wave train is
    # converged), so this is not a property of the window; the gated amplitude
    # is not, because an entropy wave decays as it ages and the left edge of
    # the window is the OLDEST wave in the train. It is reported to close off
    # the obvious objection to G4 -- that the ratio only looks bad because the
    # window mixes old and young waves. It does not: see README section 7.
    f_mid = 0.5 * (f_lo + f_hi)
    halves = []
    for h_lo, h_hi in ((f_lo, f_mid), (f_mid, f_hi)):
        a_c, _, _, n_h, _ = fit_waves(cx, crho, ex.k2, ex.k_a, h_lo, h_hi)
        a_r, _, _, _, _ = fit_waves(fx, frho, ex.k2, ex.k_a, h_lo, h_hi)
        halves.append((h_lo, h_hi, n_h, a_c, a_r, a_c / a_r))

    # G6 positivity
    for tag, m in (("gated", cmeta), ("reference", fmeta)):
        v = m.get("positivity_violation", "missing")
        add("G6", f"{tag} run positivity tripwire", str(v).lower(), "false", v is False)

    print("# bench_shu_osher -- Shu & Osher (1989) Example 8   [python re-check]")
    print(f"# gated grid N = {n_gated} (dx = {dx:.6f}) on {cmeta.get('host')} "
          f"in {cmeta.get('wall_seconds')} s")
    print(f"# reference grid N = {n_ref} on {fmeta.get('host')} "
          f"in {fmeta.get('wall_seconds')} s")
    print(f"# exact RH: rho2 = {ex.rho2:.9f}, u2 = {ex.u2:.9f}, p2 = {ex.p2:.9f}, "
          f"a2 = {ex.a2:.9f}, s = {ex.s:.9f}")
    print(f"# post-shock wave families: entropy c = {ex.u2:.9f}, k = {ex.k2:.9f}; "
          f"acoustic c = {ex.c_a:.9f}, k = {ex.k_a:.9f}")
    print(f"# contact (left edge of the wave train) at x = {ex.x_contact():.6f}")
    print(f"# wave-fit rms residual: gated {rms_c:.3e}, reference {rms_r:.3e}")
    print(f"# acoustic family (NOT gated): gated amplitude {aco_c:.5f}, "
          f"reference {aco_r:.5f}")
    for tag, (h_lo, h_hi, n_h, a_c, a_r, r_h) in zip(("older", "younger"), halves):
        print(f"# half-window entropy amplitude, {tag} half "
              f"[{h_lo:.3f}, {h_hi:.3f}] ({n_h} cells, NOT gated): "
              f"gated {a_c:.5f}, reference {a_r:.5f}, ratio {r_h:.4f}")
    print()
    print(f"{'gate':<4} {'verdict':<10} {'value':<22} {'band':<20} quantity")
    for r in rows:
        print(f"{r[0]:<4} {r[1]:<10} {r[2]:<22} {r[3]:<20} {r[4]}")
    print()
    print(f"OVERALL: {'PASS' if fails == 0 else 'FAIL'} ({fails} of {len(rows)} checks failed)")

    plot(cfg, ex, (cx, crho), (fx, frho), x_meas, x_frozen, f_lo, f_hi, amp_c, amp_r)
    return 0 if fails == 0 else 1


def plot(cfg, ex, coarse, fine, x_meas, x_frozen, f_lo, f_hi, amp_c, amp_r):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("[plot] matplotlib unavailable; skipping", file=sys.stderr)
        return
    PLOTS.mkdir(parents=True, exist_ok=True)
    n_ref = cfg["run"]["n_reference"]
    n_plot = cfg["run"]["n_reference_plot"]
    px, prho, *_ = load_csv(REF / f"fine_N{n_ref}_avg{n_plot}.csv")

    fig, ax = plt.subplots(2, 1, figsize=(10, 8), height_ratios=[2, 1.4])
    a = ax[0]
    a.plot(px, prho, "-", lw=1.0, color="0.25",
           label=f"reference, N={n_ref} block-averaged to {n_plot}")
    a.plot(coarse[0], coarse[1], ".", ms=3.2, color="tab:red",
           label=f"gated, N={cfg['run']['n_gated']}")
    a.axvspan(f_lo, f_hi, color="tab:blue", alpha=0.10,
              label="entropy-wave fit window")
    a.axvline(x_frozen, color="tab:green", ls="--", lw=1.0,
              label=f"exact-RH shock x = {x_frozen:.4f}")
    a.set_xlim(ex.lo, ex.hi)
    a.set_ylabel(r"$\rho$")
    a.set_title("Shu & Osher (1989) Example 8: Mach 3 shock into "
                r"$\rho = 1 + 0.2\sin 5x$, $t = 1.8$")
    a.legend(loc="upper left", fontsize=8)
    a.grid(alpha=0.25)

    b = ax[1]
    b.plot(px, prho, "-", lw=1.1, color="0.25")
    b.plot(coarse[0], coarse[1], ".-", ms=4, lw=0.6, color="tab:red")
    b.axvspan(f_lo, f_hi, color="tab:blue", alpha=0.10)
    b.set_xlim(f_lo - 0.15, min(ex.hi, x_meas + 0.35))
    b.set_xlabel("x")
    b.set_ylabel(r"$\rho$")
    b.set_title(f"post-shock entropy waves: fitted amplitude {amp_c:.4f} "
                f"vs reference {amp_r:.4f} (ratio {amp_c / amp_r:.3f})", fontsize=10)
    b.grid(alpha=0.25)
    fig.tight_layout()
    out = PLOTS / "shu_osher_density.png"
    fig.savefig(out, dpi=140)
    print(f"[plot] wrote {out}")


def write_gate_log() -> int:
    """Capture the RUST gate's stdout into the committed ``data/gate.log``.

    That log is not decoration: ``examples/bench_shu_osher/bench.toml`` reads
    the numbers it puts in `examples/VALIDATION.md` straight out of it, each one
    beside the band printed on the same line, so the index cannot quote a value
    this benchmark did not actually measure. It is the *Rust* gate rather than
    the Python re-check on purpose -- the Rust binary is the primary gate and
    the one whose exit code CI would read.

    Prefers a local release build and falls back to a Mac, exactly as
    ``reduce_()`` does, for the same reason: linux-x86_64 has no release build.

    Only a gate that finished replaces the committed log: exit 0 (PASS) or 1
    (FAIL), and the OVERALL line that it prints last. Its stderr goes to the screen.
    Returns 0 if the log was written, whatever the verdict.
    """
    DATA.mkdir(parents=True, exist_ok=True)
    rel = (DATA / "gate.log").relative_to(ROOT)
    local = ROOT / "target" / "release" / "examples" / BIN
    try:
        proc = subprocess.run([str(local), str(CFG), "--gate"],
                              cwd=ROOT, stdout=subprocess.PIPE, text=True)
    except OSError as e:
        print(f"[gate-log] no local release build ({e}); running the gate on a Mac",
              flush=True)
        # mac-run and cargo print on stderr, so stdout is the gate's alone.
        proc = subprocess.run(
            [str(MAC_RUN), "--host", "auto", "--",
             f"cargo build --release --example {BIN} && "
             f"./target/release/examples/{BIN} examples/bench_shu_osher/config.toml --gate"],
            cwd=ROOT, stdout=subprocess.PIPE, text=True)
    rc = proc.returncode
    if rc not in (0, 1) or not re.search(r"^OVERALL: ", proc.stdout, re.M):
        print(f"[gate-log] FAILED: the gate did not finish (exit {rc}); "
              f"{rel} is left as it is", file=sys.stderr)
        return rc or 1
    (DATA / "gate.log").write_text(proc.stdout)
    print(f"[gate-log] wrote {rel} (gate exit {rc})")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true",
                    help="dispatch both cases to the Macs, reduce, then re-check")
    ap.add_argument("--gate-log", action="store_true",
                    help="refresh the committed data/gate.log from the Rust gate "
                         "and stop (bench.toml reads VALIDATION.md's numbers out "
                         "of it)")
    args = ap.parse_args()
    cfg = tomllib.loads(CFG.read_text())
    if args.gate_log:
        raise SystemExit(write_gate_log())
    if args.run:
        rc = dispatch()
        if rc:
            raise SystemExit(rc)
        rc = write_gate_log()
        raise SystemExit(recheck(cfg) or rc)
    raise SystemExit(recheck(cfg))
