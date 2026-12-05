#!/usr/bin/env python3
"""Run, re-check and plot `bench_shu_osher` (Shu & Osher 1989, Example 8).

Two uses:

* ``--run`` dispatches every job of the ladder to the Mac minis through
  ``~/projects/fleet/bin/mac-run``, concurrently and as ``--host auto`` so they
  spread over whichever Macs are healthy, pulls the raw CSVs back, reduces them
  into ``reference/`` and re-derives every gate verdict. The jobs are: the four
  ladder rungs (N = 200/400/800/1600) of the scheme under test; the INDEPENDENT
  third-order ENO reference at N = 6400 and its two coarser grid-convergence
  runs; the ENO solver's formal order-of-accuracy test; the two extra
  capture-width arms at N = 400; and the shock-free ageing controls.
* with no flags it reads the committed ``reference/`` data and re-derives every
  gate verdict and the plot, so the figure and the PASS/FAIL rebuild on any box
  with no Mac and no simulation.

The arithmetic here is deliberately a second, independent implementation of the
arithmetic in ``main.rs``. The Rust binary writes raw per-cell numbers and no
verdict; this script writes verdicts. A bug in one reduction cannot pass a gate
by also writing its own pass. The bands come from ``config.toml``, which was
committed before the first case was ever run.

Usage:
    python3 examples/bench_shu_osher/sweep.py --run   # on elizabeth-hpc
    python3 examples/bench_shu_osher/sweep.py         # re-check + plot
"""

from __future__ import annotations

import argparse
import json
import math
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
ENO_BIN = "shu_osher_eno3"
CFG = CASE / "config.toml"

# Per-job wall-clock caps [s]. A run that hits its cap writes NOTHING, exits 3,
# records stop_reason = "wall_clock_cap", and is reported INCOMPLETE -- never a
# PASS. The caps are sized from the measured cost of the landed N = 400 rung
# (0.34 s on mini-2) and the measured N = 12800 self-reference (594 s on the
# same host), i.e. roughly N^2, with a factor of ~20 of headroom each, so the
# whole ladder fits a single agent's budget and a hung rung cannot eat it.
CAP_BY_N = {200: 120.0, 400: 180.0, 800: 300.0, 1600: 600.0}
CAP_ENO = {1600: 300.0, 3200: 600.0, 6400: 1200.0}
CAP_ADVECT = 120.0
CAP_ORDER_TEST = 300.0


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

def _remote(lines) -> str:
    rel = OUT.relative_to(ROOT)
    return "\n".join(["set -u", f"mkdir -p {shlex.quote(str(rel))}"] + list(lines))


def jobs_for(cfg: dict):
    """Every independent job of the ladder, as (label, remote script).

    One job per process so ``mac-run --host auto`` spreads them over both Macs.
    Each builds the binary it needs first; the remote ``target/`` persists
    between jobs on the same host, so only the first pays for the build.
    """
    run = cfg["run"]
    rel_out = shlex.quote(str(OUT.relative_to(ROOT)))
    jobs = []

    def case(arm, n, cap):
        return _remote([
            f"cargo build --release --bin {BIN} || exit 1",
            f"./target/release/{BIN} examples/bench_shu_osher/config.toml "
            f"--case {arm}:{n} --out-dir {rel_out} --max-secs {cap}",
        ])

    for n in run["ladder"]:
        jobs.append((f"rung_N{n}", case("muscl_minmod", n, CAP_BY_N.get(n, 600.0))))
    for arm in run["capture_arms"]:
        if arm in ("muscl_minmod", "muscl_rk3"):
            continue  # that arm IS the ladder's capture_arm_n rung
        n = run["capture_arm_n"]
        jobs.append((f"arm_{arm}_N{n}", case(arm, n, CAP_BY_N.get(n, 600.0))))

    # The ageing controls: all four points-per-wavelength for the scheme under
    # test (so f_age is reported at every rung), and the matching one only for
    # the other two arms (which exist to vary the capture width at one rung).
    idx = run["ladder"].index(run["capture_arm_n"])
    ctrl = [("muscl_minmod", c) for c in run["advect_cells"]]
    ctrl += [(a, run["advect_cells"][idx]) for a in run["capture_arms"]
             if a not in ("muscl_minmod", "muscl_rk3")]
    body = [f"cargo build --release --bin {BIN} || exit 1"]
    for arm, c in ctrl:
        body.append(
            f"./target/release/{BIN} examples/bench_shu_osher/config.toml "
            f"--advect {arm}:{c} --out-dir {rel_out} --max-secs {CAP_ADVECT} || exit 1")
    # All the controls in one job: each is a handful of cells and finishes in
    # well under a second, so splitting them would cost more in rsync than it
    # saves in wall clock.
    jobs.append(("advect_controls", _remote(body)))

    # The INDEPENDENT reference and its grid-convergence ladder, each its own
    # job: N = 6400 is the single most expensive thing in the sweep.
    for n in sorted({run["n_eno_reference"], *run["n_eno_converge"]}, reverse=True):
        jobs.append((f"eno_N{n}", _remote([
            f"cargo build --release --bin {ENO_BIN} || exit 1",
            f"./target/release/{ENO_BIN} examples/bench_shu_osher/config.toml "
            f"--case {n} --out-dir {rel_out} --max-secs {CAP_ENO.get(n, 1200.0)}",
        ])))
    rel_ref = shlex.quote(str(REF.relative_to(ROOT)))
    jobs.append(("eno_order_test", _remote([
        f"cargo build --release --bin {ENO_BIN} || exit 1",
        f"mkdir -p {rel_ref}",
        f"./target/release/{ENO_BIN} examples/bench_shu_osher/config.toml "
        f"--order-test --ref-dir {rel_ref}",
    ])))
    return jobs


def dispatch(cfg: dict) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    # Every job goes out as `--host auto`, not a hard-coded mini-1/mini-2 pair:
    # the jobs are independent, so `auto` spreads them over whichever Macs are
    # healthy and has them share one Mac when the other is down. The earlier
    # hard-coded version failed outright whenever mini-1 was wedged, which is a
    # state the fleet is routinely in.
    procs = []
    pulls = [str(OUT.relative_to(ROOT)), str(REF.relative_to(ROOT))]
    for label, script in jobs_for(cfg):
        log = OUT / f"mac_{label}.log"
        cmd = [str(MAC_RUN), "--host", "auto"]
        for pl in pulls:
            cmd += ["--pull", pl]
        cmd += ["--", script]
        print(f"[dispatch] auto: {label}", flush=True)
        procs.append((label, log, subprocess.Popen(
            cmd, cwd=ROOT, stdout=log.open("w"), stderr=subprocess.STDOUT)))
    bad = 0
    for label, log, pr in procs:
        rc = pr.wait()
        print(f"[dispatch] {label} exit={rc} (log {log})", flush=True)
        if rc != 0:
            bad += 1
    if bad:
        print(f"[dispatch] {bad} job(s) did not exit 0; reducing anyway so the "
              f"gate can report what is missing as INCOMPLETE", flush=True)
    return reduce_()


def reduce_() -> int:
    """Block-average the ENO reference onto every rung and collect every case.

    Prefers a local release build; elizabeth-hpc usually has none, because the
    builds go to the Macs, so fall back to reducing on a Mac. A missing local
    binary raises ``OSError`` rather than returning non-zero, so the fallback
    has to catch that, not just a bad exit code.
    """
    local = ROOT / "target" / "release" / BIN
    try:
        rc = subprocess.run([str(local), str(CFG), "--reduce"], cwd=ROOT).returncode
    except OSError as e:
        print(f"[reduce] no local release build ({e}); reducing on a Mac", flush=True)
        rc = 1
    if rc != 0:
        rc = subprocess.run([str(MAC_RUN), "--host", "auto",
                             "--pull", str(REF.relative_to(ROOT)), "--",
                             f"cargo build --release --bin {BIN} && "
                             f"./target/release/{BIN} examples/bench_shu_osher/config.toml --reduce"],
                            cwd=ROOT).returncode
    return rc


# ── re-checking ─────────────────────────────────────────────────────────────

def lsq(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sxx = sum((a - mx) ** 2 for a in xs)
    slope = sxy / sxx
    icpt = my - slope * mx
    rms = math.sqrt(sum((b - (slope * a + icpt)) ** 2 for a, b in zip(xs, ys)) / n)
    return slope, icpt, rms


def pressure_crossing(xs, p, lvl):
    for i in range(len(xs) - 1, 0, -1):
        if p[i - 1] >= lvl > p[i]:
            t = (p[i - 1] - lvl) / (p[i - 1] - p[i])
            return xs[i - 1] + t * (xs[i] - xs[i - 1])
    return None


def capture_width_cells(xs, p, p1, p2, dx):
    x_lo = pressure_crossing(xs, p, p1 + 0.10 * (p2 - p1))
    x_hi = pressure_crossing(xs, p, p1 + 0.90 * (p2 - p1))
    if x_lo is None or x_hi is None:
        return None
    return (x_lo - x_hi) / dx


def _meta(path: Path):
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def _csv(path: Path):
    return load_csv(path) if path.exists() else None


def age_loss(arm: str, cells: int, t_ref: float):
    """Log-decrement of the shock-free ageing control at t_ref, or None."""
    m = _meta(REF / f"advect_{arm}_C{cells}.json")
    if not m or m.get("stop_reason") != "reached_t_final":
        return None
    for t, a in zip(m["t"], m["amp"]):
        if t >= t_ref - 1e-9:
            r = a / m["amp"][0]
            return -math.log(r)
    return None


def recheck(cfg: dict) -> int:
    """Independent re-derivation of every verdict from the committed files.

    This is deliberately a SECOND implementation of the arithmetic in
    ``main.rs``: the Rust binary writes raw per-cell numbers and no verdict,
    this script writes verdicts, so a bug in one reduction cannot also write
    its own pass.
    """
    ex = Exact(cfg)
    g = cfg["gate"]
    run = cfg["run"]
    ladder = list(run["ladder"])
    n_eno = run["n_eno_reference"]
    arms = list(run["capture_arms"])
    n_arm = run["capture_arm_n"]
    advect_cells = list(run["advect_cells"])
    stem_of = {"muscl_minmod": "muscl_rk3", "muscl_rk3": "muscl_rk3"}

    rows, fails = [], 0

    def add(name, quantity, value, band, ok, verdict=None):
        nonlocal fails
        v = verdict or ("PASS" if ok else "FAIL")
        if v != "PASS":
            fails += 1
        rows.append((name, v, str(value), str(band), quantity))

    # ── the independent reference ───────────────────────────────────────────
    eno_meta = _meta(REF / f"eno3_N{n_eno}.json")
    eno = _csv(REF / f"eno3_N{n_eno}.csv")
    eno_sr = (eno_meta or {}).get("stop_reason", "missing")
    eno_ok = eno is not None and eno_sr == "reached_t_final"
    add("G7", f"independent ENO reference N = {n_eno} reached t = {ex.t}",
        eno_sr if eno is not None else "no output file", "reached_t_final",
        eno_ok, None if eno_ok else "INCOMPLETE")

    x_frozen, x_planar = ex.x_frozen(), ex.x_planar()
    f_lo = ex.x_contact() + g["wave_window_margin_contact"]
    f_hi = x_frozen - g["wave_window_margin_shock"]

    # ── G1 ──────────────────────────────────────────────────────────────────
    p = cfg["problem"]
    worst_name, worst = max(
        (("rho", abs(p["rho_left"] / ex.rho2 - 1.0)),
         ("u", abs(p["u_left"] / ex.u2 - 1.0)),
         ("p", abs(p["p_left"] / ex.p2 - 1.0))), key=lambda t: t[1])
    tol = g["rh_rel_tol"]
    add("G1", f"paper (5.11) left state vs exact RH, M = {ex.mach} (worst: {worst_name})",
        f"{worst:.3e}", f"<= {tol:.1e}", worst <= tol)

    # ── per-rung gates ──────────────────────────────────────────────────────
    L_cal, n_cal = g["amp_L_calibration"], g["amp_L_calibration_n"]
    p_min, p_max = g["amp_exp_min"], g["amp_exp_max"]
    t_lo, t_hi = g["amp_L_tol_lo"], g["amp_L_tol_hi"]
    table = []
    for n in ladder:
        dx = (ex.hi - ex.lo) / n
        stem = f"case_muscl_rk3_N{n}"
        meta = _meta(REF / f"{stem}.json")
        case = _csv(REF / f"{stem}.csv")
        sr = (meta or {}).get("stop_reason", "no output file")
        ok = case is not None and sr == "reached_t_final"
        add("G7", f"rung N = {n} reached t = {ex.t}", sr, "reached_t_final",
            ok, None if ok else "INCOMPLETE")
        if not ok:
            for gg in ("G2", "G3", "G4", "G5", "G6"):
                add(gg, f"rung N = {n}: not judged, the run is INCOMPLETE", "-", "-",
                    False, "INCOMPLETE")
            table.append(dict(n=n, ret=None, L=None, L_age=None, w=None))
            continue
        cx, crho, cu, cp = case
        x_meas = shock_position(cx, cp, 0.5 * (ex.p1 + ex.p2))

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
        add("G2", f"N = {n}: pre-shock frozen on [{w_lo:.3f}, {w_hi:.3f}] "
                  f"({n_pre} cells); max|drho|, |u|, |dp|",
            f"{e_rho:.2e}, {e_u:.2e}, {e_p:.2e}", f"<= {tol2:.1e}",
            max(e_rho, e_u, e_p) <= tol2)

        band3 = abs(x_frozen - x_planar) + g["shock_smear_cells"] * dx
        d3 = abs(x_meas - x_frozen)
        add("G3", f"N = {n}: shock x {x_meas:.5f} vs exact-RH {x_frozen:.5f} "
                  f"(planar {x_planar:.5f})",
            f"{d3:.5f}", f"<= {band3:.5f}", d3 <= band3)

        avg = _csv(REF / f"eno3_N{n_eno}_avg{n}.csv")
        ret = Lm = None
        if avg is not None and eno_ok:
            amp_c, ph_c, aco_c, n_fit, rms_c = fit_waves(cx, crho, ex.k2, ex.k_a, f_lo, f_hi)
            amp_r, ph_r, _, _, _ = fit_waves(avg[0], avg[1], ex.k2, ex.k_a, f_lo, f_hi)
            ret = amp_c / amp_r
            Lm = -math.log(ret)
            e1 = L_cal * (n_cal / n) ** p_min
            e2 = L_cal * (n_cal / n) ** p_max
            lb_lo, lb_hi = t_lo * min(e1, e2), t_hi * max(e1, e2)
            r_lo, r_hi = math.exp(-lb_hi), math.exp(-lb_lo)
            add("G4", f"N = {n}: entropy amplitude {amp_c:.5f} vs INDEPENDENT ENO ref "
                      f"{amp_r:.5f} on [{f_lo:.3f}, {f_hi:.3f}] ({n_fit} cells); "
                      f"L = {Lm:.4f}, fit rms {rms_c:.3e}, acoustic {aco_c:.5f}",
                f"{ret:.4f}", f"[{r_lo:.4f}, {r_hi:.4f}]", r_lo <= ret <= r_hi)
            dphi = abs(wrap_pi(ph_c - ph_r))
            cells_shift = dphi / ex.k2 / dx
            add("G5", f"N = {n}: entropy phase {ph_c:.5f} vs ref {ph_r:.5f} rad "
                      f"({dphi:.5f} rad)",
                f"{cells_shift:.4f} cells", f"<= {g['phase_tol_cells']:.2f} cells",
                cells_shift <= g["phase_tol_cells"])
        else:
            for gg in ("G4", "G5"):
                add(gg, f"N = {n}: not judged, the independent reference or its "
                        f"average onto this rung is missing", "-", "-", False, "INCOMPLETE")
        viol = (meta or {}).get("positivity_violation", "missing")
        add("G6", f"N = {n}: positivity tripwire", str(viol).lower(), "false", viol is False)
        cells = advect_cells[ladder.index(n)]
        table.append(dict(n=n, ret=ret, L=Lm,
                          L_age=age_loss("muscl_minmod", cells, ex.t),
                          w=capture_width_cells(cx, cp, ex.p1, ex.p2, dx)))

    # ── G6/G12 for the reference ────────────────────────────────────────────
    if eno_ok:
        dxe = (ex.hi - ex.lo) / n_eno
        viol = eno_meta.get("positivity_violation", "missing")
        add("G6", "independent ENO reference: positivity", str(viol).lower(), "false",
            viol is False)
        exs, erho, eu, ep = eno
        xe = shock_position(exs, ep, 0.5 * (ex.p1 + ex.p2))
        band = abs(x_frozen - x_planar) + g["shock_smear_cells"] * dxe
        add("G12", f"ENO reference shock x {xe:.5f} vs exact-RH {x_frozen:.5f}",
            f"{abs(xe - x_frozen):.5f}", f"<= {band:.5f}", abs(xe - x_frozen) <= band)
        w_lo, w_hi = xe + g["preshock_margin_shock"], ex.hi - g["preshock_margin_right"]
        e_rho = e_u = e_p = 0.0
        n_pre = 0
        for i, x in enumerate(exs):
            if not (w_lo <= x <= w_hi):
                continue
            n_pre += 1
            xl, xr = x - 0.5 * dxe, x + 0.5 * dxe
            bar = ex.rho1 - ex.eps * (math.cos(ex.k_up * xr) - math.cos(ex.k_up * xl)) \
                / (ex.k_up * dxe)
            e_rho = max(e_rho, abs(erho[i] - bar))
            e_u = max(e_u, abs(eu[i]))
            e_p = max(e_p, abs(ep[i] - ex.p1))
        tol12 = g["eno_preshock_tol"]
        add("G12", f"ENO reference pre-shock frozen on [{w_lo:.3f}, {w_hi:.3f}] "
                   f"({n_pre} cells) vs exact cell averages",
            f"{e_rho:.2e}, {e_u:.2e}, {e_p:.2e}", f"<= {tol12:.1e}",
            max(e_rho, e_u, e_p) <= tol12)

    # ── G8/G9 ───────────────────────────────────────────────────────────────
    good = [r for r in table if r["L"] is not None]
    if len(good) == len(ladder):
        slope, _, rms = lsq([math.log(r["n"]) for r in good],
                            [math.log(r["L"]) for r in good])
        p_fit = -slope
        add("G8", f"measured exponent of L(N) = L_cal (N_cal/N)^p over the "
                  f"{len(ladder)}-rung ladder",
            f"{p_fit:.4f}", f"[{p_min:.2f}, {p_max:.2f}]", p_min <= p_fit <= p_max)
        add("G8", "rms residual of the single power law in ln L",
            f"{rms:.4f}", f"<= {g['amp_fit_rms_max']:.2f}", rms <= g["amp_fit_rms_max"])
        rets = [r["ret"] for r in good]
        mono = all(b > a for a, b in zip(rets, rets[1:]))
        add("G9", "retention rises with N across the ladder: "
                  + " < ".join(f"{r:.4f}" for r in rets),
            "monotone" if mono else "not monotone", "strictly increasing", mono)
        base = g["amp_baseline_retention"]
        finer = [r for r in good if r["n"] > n_cal]
        add("G9", f"every rung finer than N = {n_cal} beats the landed baseline retention",
            ", ".join(f"N{r['n']}={r['ret']:.4f}" for r in finer), f"> {base}",
            all(r["ret"] > base for r in finer))
    else:
        for gg in ("G8", "G9"):
            add(gg, f"not judged: {len(good)} of {len(ladder)} rungs produced a retention",
                "-", "-", False, "INCOMPLETE")

    # ── G10 the reference's own grid convergence ────────────────────────────
    n_prev = max(run["n_eno_converge"])
    prev = _csv(REF / f"eno3_N{n_prev}.csv")
    prev_m = _meta(REF / f"eno3_N{n_prev}.json")
    if prev is not None and eno_ok and (prev_m or {}).get("stop_reason") == "reached_t_final":
        a_prev = fit_waves(prev[0], prev[1], ex.k2, ex.k_a, f_lo, f_hi)[0]
        a_ref = fit_waves(eno[0], eno[1], ex.k2, ex.k_a, f_lo, f_hi)[0]
        rel = abs((a_ref - a_prev) / a_ref)
        add("G10", f"ENO reference amplitude: N = {n_prev} gives {a_prev:.5f}, "
                   f"N = {n_eno} gives {a_ref:.5f}",
            f"{rel:.4f}", f"<= {g['eno_amp_converge_tol']:.2f}",
            rel <= g["eno_amp_converge_tol"])
    else:
        add("G10", f"not judged: the ENO N = {n_prev} convergence run is missing",
            "-", "-", False, "INCOMPLETE")

    # ── G11 the reference's formal order ───────────────────────────────────
    om = _meta(REF / "eno3_order_test.json")
    if om and len(om.get("n", [])) == len(om.get("l1", [])) >= 2:
        slope, _, rms = lsq([math.log(v) for v in om["n"]],
                            [math.log(v) for v in om["l1"]])
        order = -slope
        add("G11", "ENO reference formal L1 order on the smooth entropy wave, N = "
                   + "/".join(str(v) for v in om["n"]) + f" (fit rms {rms:.3f})",
            f"{order:.4f}", f">= {g['eno_order_min']:.2f}", order >= g["eno_order_min"])
    else:
        add("G11", "not judged: eno3_order_test.json is missing or malformed",
            "-", "-", False, "INCOMPLETE")

    # ── G13/G14 the two loss mechanisms ────────────────────────────────────
    cells_arm = advect_cells[ladder.index(n_arm)]
    aref = _csv(REF / f"eno3_N{n_eno}_avg{n_arm}.csv")
    dx_arm = (ex.hi - ex.lo) / n_arm
    arm_rows = []
    for arm in arms:
        st = stem_of.get(arm, arm)
        m = _meta(REF / f"case_{st}_N{n_arm}.json")
        c = _csv(REF / f"case_{st}_N{n_arm}.csv")
        la = age_loss(arm, cells_arm, ex.t)
        if c is None or aref is None or la is None \
                or (m or {}).get("stop_reason") != "reached_t_final":
            continue
        a_tot = fit_waves(c[0], c[1], ex.k2, ex.k_a, f_lo, f_hi)[0]
        a_ref = fit_waves(aref[0], aref[1], ex.k2, ex.k_a, f_lo, f_hi)[0]
        L_tot = -math.log(a_tot / a_ref)
        arm_rows.append(dict(arm=arm, w=capture_width_cells(c[0], c[3], ex.p1, ex.p2, dx_arm),
                             L_tot=L_tot, L_age=la, f_age=la / L_tot))
    if len(arm_rows) == len(arms) and arm_rows:
        base = next(r for r in arm_rows if r["arm"] in ("muscl_minmod", "muscl_rk3"))
        f_max = g["age_fraction_max"]
        add("G13", f"ageing fraction of the log-loss at N = {n_arm}, scheme under test: "
                   f"L_age = {base['L_age']:.4f} of L_tot = {base['L_tot']:.4f}",
            f"{base['f_age']:.4f}", f"[0, {f_max:.2f}]", 0.0 <= base["f_age"] <= f_max)
        ws = [r["w"] for r in arm_rows]
        span = max(ws) / min(ws)
        add("G13", "measured capture widths (10%-90% pressure rise, cells): "
                   + ", ".join(f"{r['arm']} {r['w']:.2f}" for r in arm_rows),
            f"{span:.3f}", f">= {g['capture_width_span_min']:.2f}",
            span >= g["capture_width_span_min"])
        srt = sorted(arm_rows, key=lambda r: r["w"])
        ltr = [r["L_tot"] - r["L_age"] for r in srt]
        mono = all(b > a for a, b in zip(ltr, ltr[1:]))
        add("G14", "transit log-loss L_tr = L_tot - L_age, ordered by capture width: "
                   + ", ".join(f"{r['arm']}(w={r['w']:.2f}) {r['L_tot'] - r['L_age']:.4f}"
                               for r in srt),
            "increasing" if mono else "not increasing",
            "strictly increasing with capture width", mono)
    else:
        for gg in ("G13", "G14"):
            add(gg, f"not judged: {len(arm_rows)} of {len(arms)} capture-width arms "
                    f"have both a case and an ageing control", "-", "-", False, "INCOMPLETE")

    # ── report ──────────────────────────────────────────────────────────────
    lam2 = 2.0 * math.pi / ex.k2
    print("# bench_shu_osher -- Shu & Osher (1989) Example 8, refinement ladder "
          "[python re-check]")
    print(f"# ladder N = {'/'.join(str(n) for n in ladder)}; INDEPENDENT reference: "
          f"third-order ENO, N = {n_eno}")
    if eno_meta:
        print(f"# reference run on {eno_meta.get('host')} in "
              f"{eno_meta.get('wall_seconds')} s, {eno_meta.get('steps')} steps")
    print(f"# exact RH: rho2 = {ex.rho2:.9f}, u2 = {ex.u2:.9f}, p2 = {ex.p2:.9f}, "
          f"a2 = {ex.a2:.9f}, s = {ex.s:.9f}")
    print(f"# post-shock wave families: entropy c = {ex.u2:.9f}, k = {ex.k2:.9f}; "
          f"acoustic c = {ex.c_a:.9f}, k = {ex.k_a:.9f}")
    print(f"# wave-fit window [{f_lo:.6f}, {f_hi:.6f}]; lambda2 = {lam2:.6f}")
    print()
    print("# REPORTED, NOT GATED -- the ladder, and the ageing control beside it")
    print(f"#  {'N':>5} {'ppw':>7} {'retention':>9} {'L_tot':>8} {'L_age':>8} "
          f"{'f_age':>8} {'width':>8}")
    for r in table:
        def f(v):
            return f"{v:8.4f}" if v is not None else "       -"
        fa = f(r["L_age"] / r["L"]) if (r["L"] and r["L_age"]) else "       -"
        ret = f"{r['ret']:9.4f}" if r["ret"] is not None else "        -"
        print(f"#  {r['n']:>5} {lam2 / ((ex.hi - ex.lo) / r['n']):>7.2f} {ret} "
              f"{f(r['L'])} {f(r['L_age'])} {fa} {f(r['w'])}")
    if arm_rows:
        print()
        print(f"# REPORTED, NOT GATED -- capture-width arm at N = {n_arm} "
              f"(ageing control at {cells_arm} cells):")
        for r in arm_rows:
            print(f"#   {r['arm']:<13} width {r['w']:>6.2f} cells   "
                  f"L_tot {r['L_tot']:>7.4f}   L_age {r['L_age']:>7.4f}   "
                  f"L_tr {r['L_tot'] - r['L_age']:>7.4f}   f_age {r['f_age']:>6.3f}")
    print()
    print(f"{'gate':<5} {'verdict':<11} {'value':<22} {'band':<34} quantity")
    for r in rows:
        print(f"{r[0]:<5} {r[1]:<11} {r[2]:<22} {r[3]:<34} {r[4]}")
    print()
    incomplete = sum(1 for r in rows if r[1] == "INCOMPLETE")
    if fails == 0:
        overall = "PASS"
    elif incomplete and not any(r[1] == "FAIL" for r in rows):
        overall = "INCOMPLETE"
    else:
        overall = "FAIL"
    print(f"OVERALL: {overall} ({fails} of {len(rows)} checks not PASS; "
          f"{incomplete} INCOMPLETE)")

    plot(cfg, ex, table, arm_rows, f_lo, f_hi)
    return 0 if fails == 0 else 1


def plot(cfg, ex, table, arm_rows, f_lo, f_hi):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("[plot] matplotlib unavailable; skipping", file=sys.stderr)
        return
    PLOTS.mkdir(parents=True, exist_ok=True)
    run = cfg["run"]
    ladder = list(run["ladder"])
    n_eno = run["n_eno_reference"]
    n_plot = run["n_reference_plot"]

    # ── figure 1: the density field, every rung against the reference ───────
    pref = _csv(REF / f"eno3_N{n_eno}_avg{n_plot}.csv")
    fig, ax = plt.subplots(2, 1, figsize=(10, 8.5), height_ratios=[2, 1.5])
    a = ax[0]
    if pref is not None:
        a.plot(pref[0], pref[1], "-", lw=1.0, color="0.2",
               label=f"INDEPENDENT ENO3 reference, N={n_eno} averaged to {n_plot}")
    colours = ["tab:red", "tab:orange", "tab:green", "tab:blue"]
    for n, col in zip(ladder, colours):
        c = _csv(REF / f"case_muscl_rk3_N{n}.csv")
        if c is None:
            continue
        a.plot(c[0], c[1], "-", lw=0.9, color=col, alpha=0.9, label=f"MUSCL-minmod N={n}")
    a.axvspan(f_lo, f_hi, color="tab:blue", alpha=0.08, label="entropy-wave fit window")
    a.set_xlim(ex.lo, ex.hi)
    a.set_ylabel(r"$\rho$")
    a.set_title("Shu & Osher (1989) Example 8: Mach 3 shock into "
                r"$\rho = 1 + 0.2\sin 5x$, $t = 1.8$")
    a.legend(loc="upper left", fontsize=7.5)
    a.grid(alpha=0.25)

    b = ax[1]
    if pref is not None:
        b.plot(pref[0], pref[1], "-", lw=1.2, color="0.2")
    for n, col in zip(ladder, colours):
        c = _csv(REF / f"case_muscl_rk3_N{n}.csv")
        if c is None:
            continue
        b.plot(c[0], c[1], "-", lw=1.0, color=col)
    b.axvspan(f_lo, f_hi, color="tab:blue", alpha=0.08)
    b.set_xlim(f_lo - 0.2, f_hi + 0.4)
    b.set_xlabel("x")
    b.set_ylabel(r"$\rho$")
    b.set_title("post-shock entropy wave train, zoomed on the gate window", fontsize=10)
    b.grid(alpha=0.25)
    fig.tight_layout()
    out = PLOTS / "shu_osher_density.png"
    fig.savefig(out, dpi=140)
    print(f"[plot] wrote {out}")
    plt.close(fig)

    # ── figure 2: the ladder, the band envelope, and the loss separation ────
    g = cfg["gate"]
    L_cal, n_cal = g["amp_L_calibration"], g["amp_L_calibration_n"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    lam2 = 2.0 * math.pi / ex.k2
    ns = [r["n"] for r in table if r["ret"] is not None]
    ppw = [lam2 / ((ex.hi - ex.lo) / n) for n in ns]
    rets = [r["ret"] for r in table if r["ret"] is not None]

    a = ax[0]
    grid = [min(ladder) * 0.9, max(ladder) * 1.1]
    for pexp, st in ((g["amp_exp_min"], "--"), (g["amp_exp_max"], ":")):
        yy = [math.exp(-L_cal * (n_cal / n) ** pexp) for n in grid]
        a.plot(grid, yy, st, color="0.5", lw=1.0, label=f"envelope p={pexp:g}")
    lo_env = [math.exp(-g["amp_L_tol_hi"] * max(L_cal * (n_cal / n) ** g["amp_exp_min"],
                                                L_cal * (n_cal / n) ** g["amp_exp_max"]))
              for n in grid]
    hi_env = [math.exp(-g["amp_L_tol_lo"] * min(L_cal * (n_cal / n) ** g["amp_exp_min"],
                                                L_cal * (n_cal / n) ** g["amp_exp_max"]))
              for n in grid]
    a.fill_between(grid, lo_env, hi_env, color="tab:green", alpha=0.12,
                   label="declared G4 band")
    if ns:
        a.plot(ns, rets, "o-", color="tab:red", label="measured retention")
    a.axhline(g["amp_baseline_retention"], color="tab:blue", ls="-.", lw=1.0,
              label=f"landed baseline {g['amp_baseline_retention']}")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("N")
    a.set_ylabel("entropy-wave amplitude retention")
    a.set_title("G4/G9: retention across the ladder", fontsize=10)
    a.legend(fontsize=7)
    a.grid(alpha=0.25, which="both")

    a = ax[1]
    Ls = [r["L"] for r in table if r["L"] is not None]
    if len(Ls) >= 2:
        slope, icpt, rms = lsq([math.log(n) for n in ns], [math.log(L) for L in Ls])
        a.plot(ns, Ls, "o", color="tab:red", label="measured $L=-\\ln$ retention")
        xs = [min(ns), max(ns)]
        a.plot(xs, [math.exp(icpt + slope * math.log(x)) for x in xs], "-",
               color="tab:red", lw=1.0, label=f"fit p={-slope:.2f}, rms={rms:.3f}")
    Lage = [r["L_age"] for r in table if r["L_age"] is not None]
    nage = [r["n"] for r in table if r["L_age"] is not None]
    if Lage:
        a.plot(nage, Lage, "s--", color="tab:purple",
               label="ageing only (shock-free control)")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("N")
    a.set_ylabel("log-decrement $L$")
    a.set_title("G8: the loss is a power law in the mesh", fontsize=10)
    a.legend(fontsize=7)
    a.grid(alpha=0.25, which="both")

    a = ax[2]
    if arm_rows:
        ws = [r["w"] for r in arm_rows]
        ltr = [r["L_tot"] - r["L_age"] for r in arm_rows]
        lag = [r["L_age"] for r in arm_rows]
        a.plot(ws, ltr, "o-", color="tab:red", label="$L_{tr}$ (shock transit)")
        a.plot(ws, lag, "s--", color="tab:purple", label="$L_{age}$ (post-shock ageing)")
        for r in arm_rows:
            a.annotate(r["arm"], (r["w"], r["L_tot"] - r["L_age"]),
                       fontsize=7, xytext=(3, 4), textcoords="offset points")
        a.set_xlabel("measured capture width [cells, 10%-90% pressure rise]")
        a.set_ylabel("log-decrement")
        a.set_title(f"G13/G14: the two mechanisms, at N = {cfg['run']['capture_arm_n']}",
                    fontsize=10)
        a.legend(fontsize=7)
    a.grid(alpha=0.25)
    fig.tight_layout()
    out = PLOTS / "shu_osher_ladder.png"
    fig.savefig(out, dpi=140)
    print(f"[plot] wrote {out}")
    plt.close(fig)


def write_gate_log() -> int:
    """Capture the RUST gate's stdout into the committed ``data/gate.log``.

    That log is not decoration: ``examples/bench_shu_osher/bench.toml`` reads
    the numbers it puts in `examples/VALIDATION.md` straight out of it, each one
    beside the band printed on the same line, so the index cannot quote a value
    this benchmark did not actually measure. It is the *Rust* gate rather than
    the Python re-check on purpose -- the Rust binary is the primary gate and
    the one whose exit code CI would read.

    Prefers a local release build and falls back to a Mac, exactly as
    ``reduce_()`` does, for the same reason: elizabeth-hpc has no release build.
    """
    DATA.mkdir(parents=True, exist_ok=True)
    rel = (DATA / "gate.log").relative_to(ROOT)
    local = ROOT / "target" / "release" / BIN
    try:
        proc = subprocess.run([str(local), str(CFG), "--gate"],
                              cwd=ROOT, capture_output=True, text=True)
        (DATA / "gate.log").write_text(proc.stdout)
        print(f"[gate-log] wrote {rel} from the local build (gate exit {proc.returncode})")
        return 0
    except OSError as e:
        print(f"[gate-log] no local release build ({e}); running the gate on a Mac",
              flush=True)
    rc = subprocess.run(
        [str(MAC_RUN), "--host", "auto", "--pull", str(rel), "--",
         f"mkdir -p {shlex.quote(str(DATA.relative_to(ROOT)))} && "
         f"cargo build --release --bin {BIN} && "
         f"./target/release/{BIN} examples/bench_shu_osher/config.toml --gate "
         f"> {shlex.quote(str(rel))}; echo \"gate exit $?\" >&2"],
        cwd=ROOT).returncode
    if rc != 0:
        print(f"[gate-log] WARNING: could not refresh {rel}; "
              f"the committed copy is left as it is", file=sys.stderr)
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
        rc = dispatch(cfg)
        if rc:
            raise SystemExit(rc)
        write_gate_log()
    raise SystemExit(recheck(cfg))
