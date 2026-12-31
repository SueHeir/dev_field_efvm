#!/usr/bin/env python3
"""`bench_amr_interface_order` sweep driver — build, run, plot.

Three explicit stages:

    sweep.py --plan     # print the case matrix and the declared bands; no compute
    sweep.py --build    # cargo build --release --features mpi_backend
    sweep.py --run      # run the full matrix (writes out/json/, out/run.log)
    sweep.py --gate     # re-apply the declared-failing-set contract, no compute
    sweep.py --plot     # regenerate plots/ and the README tables from out/json/

The exit status, and why it is not "non-zero on a FAIL"
------------------------------------------------------
This benchmark's recorded result CONTAINS a FAIL: the `first_order` CONTROL
ladder misses a band declared before the first production run, and that band was
deliberately not widened. `--run` and `--gate` therefore do NOT exit non-zero on
a FAIL. They exit on the *declared-failing-set contract*: the reproduced non-PASS
set of gated checks is diffed key for key against the committed
`expected_failures.txt`, and the status is 0 if and only if the two sets match
exactly — same keys, same verdict word. A key that APPEARS (a regression), one
that DISAPPEARS (a silent repair) or one that CHANGES VERDICT is non-zero.

Exit 0 from either stage means **"DECLARED FAIL, reproduced (not passed)"**, and
that is the phrase it prints. It never means PASS. `--gate` needs no solver, no
p4est and no Mac: it reads `out/json/results.json` and `expected_failures.txt`
and nothing else, so a clone can re-gate the committed result in milliseconds.

Where this runs
---------------
The whole benchmark is a `field_p4est` forest study, so it needs p4est.
`~/.claude/skills/mac-fleet/SKILL.md` used to record that the Macs had none,
which made this one of the named exceptions where `qsub` on linux-x86_64 was
correct and `mac-run` was not. **Both minis now have p4est 2.8.7**, with
`P4EST_PREFIX` exported from `~/compute/env.sh`, and this matrix HAS now been
run there (macos-arm64-a, 2026-12-05; README Sec. 4.0), so `mac-run` applies here --
but it needs two environment variables that nothing on the Macs sets, and
without them the build fails before any number appears:

    mac-run -- 'export CFLAGS="-I$HOME/compute/opt/openmpi/include"
                export LIBRARY_PATH="$HOME/compute/opt/openmpi/lib"
                cargo run --release -p dev_field_efvm --features mpi_backend \
                    --example bench_amr_interface_order -- --fo-extra --max-secs 1800'

Why: `field_p4est/build.rs` asks `pkg-config` for `ompi` and, when the probe
cannot run, falls back to a hard-coded `/opt/homebrew/Cellar/open-mpi/5.0.9`.
Neither mini has `pkg-config` installed at all (checked on both, 2026-12-05) and
neither has that Homebrew directory, so `csrc/shim.c` fails with `'mpi.h' file
not found` and cargo exits 101. The two variables hand the real OpenMPI prefix
to the shim compiler and the linker instead. That fallback is a FIELD defect and
is carried as a followup, not patched from this repo.

The committed `out/json/` and `plots/` stay the linux-x86_64 x86_64
measurement, deliberately: every reproduction of this matrix has been on that
host and keeping the committed artifact on one architecture is what makes its
bit-identity claims meaningful. On linux-x86_64, through the queue, never in the
foreground:

    qsub -N amr-order -q build -- bash -lc \\
      'source ~/projects/.build-env && cd <worktree> && \\
       examples/bench_amr_interface_order/sweep.py --run'

Why --run is a single process and not a fan-out
-----------------------------------------------
The entire 36-case matrix is quasi-1D: the biggest mesh in the gated ladder is
2304 cells, and the whole matrix finishes in ~65 s (plus ~4 min for the
`--fo-extra` diagnostic). Splitting that across hosts would cost more in rsync
and MPI start-up than it saves, and a single process keeps one results.json that
cannot half-exist. The binary carries its own `--max-secs` wall cap and records
anything it did not reach as WITHHELD.

`--plot` touches no compute: it reads `out/json/` and nothing else, so the
committed figures regenerate from a fresh clone that already has the JSON.
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import subprocess
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import not_rewritten, record_stamps  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent  # workspace root
OUT = HERE / "out"
JSON = OUT / "json"
PLOTS = HERE / "plots"

BIN = "bench_amr_interface_order"
FEATURES = "mpi_backend"

# The committed declared-failing-set. main.rs is the single source of truth for
# the contract's verdict; `--gate` below re-derives it from the same two files so
# the committed result can be re-judged without a solver.
EXPECTED = HERE / "expected_failures.txt"

CONFIGS = ["uniform_fine", "uniform_coarse", "interface"]
SCHEMES = ["first_order", "muscl_minmod", "muscl_mc"]
LADDER = [64, 128, 256, 512]
LADDER_FO_EXTRA = [1024, 2048]

# Mirrors `BANDS` in main.rs. Kept here only for --plan/--plot text; the Rust
# side is the single source of truth for the verdicts.
BANDS = {
    "first_order": (1.0, 0.80, 1.25),
    "muscl_mc": (2.0, 1.80, 2.30),
    "muscl_minmod": None,  # reported, not gated
}


def sh(cmd: list[str], **kw) -> int:
    print("+", " ".join(cmd), flush=True)
    return subprocess.call(cmd, cwd=str(ROOT), **kw)


def stage_plan() -> int:
    print(f"{len(SCHEMES) * len(CONFIGS) * len(LADDER)} gated-ladder cases:")
    for s in SCHEMES:
        for c in CONFIGS:
            print(f"  {s:<13} {c:<15} n = {LADDER}")
    print(f"\n+ {len(CONFIGS) * len(LADDER_FO_EXTRA)} diagnostic cases (--fo-extra):")
    for c in CONFIGS:
        print(f"  first_order   {c:<15} n = {LADDER_FO_EXTRA}")
    print("\ndeclared bands on the fitted L1 order (never widened):")
    for s in SCHEMES:
        b = BANDS[s]
        if b is None:
            print(f"  {s:<13} reported, NOT gated (minmod has no clean design order on smooth flow)")
        else:
            print(f"  {s:<13} design {b[0]}, band [{b[1]}, {b[2]}]")
    print("\nthe seam-local Linf order (mid-run) is reported, NOT gated — see main.rs")
    if EXPECTED.exists():
        decl = parse_expected(EXPECTED)
        print(f"\ndeclared failing set ({EXPECTED.relative_to(ROOT)}), the exit-status contract:")
        for k in sorted(decl):
            print(f"  {k:<28} {decl[k]}")
        print("  a run exits 0 only if the reproduced failing set is EXACTLY this set —")
        print("  0 means \"DECLARED FAIL, reproduced (not passed)\", never PASS")
    return 0


def stage_build() -> int:
    env = dict(os.environ)
    env.setdefault("P4EST_PREFIX", str(pathlib.Path.home() / ".local" / "p4est-validation"))
    return sh(
        ["cargo", "build", "--release", "-p", "dev_field_efvm", "--example", BIN, "--features", FEATURES],
        env=env,
    )


def stage_run(max_secs: float, fo_extra: bool) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    exe = ROOT / "target" / "release" / "examples" / BIN
    if not exe.exists():
        print(f"{exe} missing — run `sweep.py --build` first", file=sys.stderr)
        return 2
    cmd = [str(exe), "--max-secs", str(max_secs)]
    if fo_extra:
        cmd.append("--fo-extra")
    log = OUT / "run.log"
    with log.open("w") as fh:
        rc = subprocess.call(cmd, cwd=str(ROOT), stdout=fh, stderr=subprocess.STDOUT)
    print((OUT / "run.log").read_text())
    # PROPAGATED, deliberately. This used to `return 0` unconditionally on the
    # argument that "a FAIL is evidence, not a driver error" -- true of the old
    # exit rule, which went non-zero on the recorded FAIL, and the reason this
    # benchmark had to be kept out of validation/run.sh. The binary's status is
    # now the declared-failing-set contract, so non-zero means the reproduced
    # failing set does NOT match the committed declaration -- a key appeared,
    # disappeared or changed verdict. That is exactly a driver error, and
    # swallowing it would put the benchmark back where it started.
    print(f"exit {rc} (0 = DECLARED FAIL, reproduced (not passed); "
          f"non-zero = the failing set did not match expected_failures.txt)")
    return rc


def _load() -> dict:
    p = JSON / "results.json"
    if not p.exists():
        print(f"{p} missing — run `sweep.py --run` first", file=sys.stderr)
        sys.exit(2)
    return json.loads(p.read_text())


def parse_expected(path: pathlib.Path) -> dict:
    """Parse `<key> <verdict>` lines; mirrors `parse_expected_failures` in main.rs."""
    out: dict[str, str] = {}
    for lineno, raw in enumerate(path.read_text().splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) != 2:
            print(f"{path}:{lineno}: {line!r} is not `<key> <verdict>`", file=sys.stderr)
            sys.exit(2)
        key, verdict = parts
        if key in out:
            print(f"{path}:{lineno}: duplicate key {key!r}", file=sys.stderr)
            sys.exit(2)
        out[key] = verdict
    return out


def stage_gate() -> int:
    """Re-apply the declared-failing-set contract to the COMMITTED result.

    No solver, no p4est, no Mac: `out/json/results.json` plus
    `expected_failures.txt` and nothing else. It re-derives the diff rather than
    trusting the `declared_fail_contract.reproduced_exactly` flag the run wrote,
    so an edited results.json cannot assert its own innocence -- and it then
    checks that the flag it would have written AGREES, which catches a
    results.json whose recorded verdicts and recorded contract disagree.
    """
    res = _load()
    by = res.get("ladders_by_key")
    if by is None:
        print("out/json/results.json has no `ladders_by_key` block — re-run `sweep.py --run`",
              file=sys.stderr)
        return 2
    gated = {k: v["verdict"] for k, v in by.items() if v.get("gated")}
    expected = parse_expected(EXPECTED)
    reproduced = {k: v for k, v in gated.items() if v != "PASS"}

    unknown = sorted(k for k in expected if k not in gated)
    appeared = sorted(k for k in reproduced if k not in expected)
    disappeared = sorted(k for k in expected if k not in reproduced and k not in unknown)
    changed = sorted(k for k in expected if k in reproduced and reproduced[k] != expected[k])
    ok = not (unknown or appeared or disappeared or changed)

    print(f"declared-failing-set contract ({EXPECTED.relative_to(ROOT)})")
    print(f"  {len(gated)} gated check(s); {len(expected)} declared failing, "
          f"{len(reproduced)} reproduced failing")
    for k in sorted(gated):
        decl = expected.get(k)
        got = gated[k]
        if decl == got:
            note = "declared, reproduced"
        elif decl is not None and got == "PASS":
            note = "DECLARED FAILING BUT NOW PASSES — re-declare it"
        elif decl is not None:
            note = "VERDICT CHANGED — re-declare it"
        elif got == "PASS":
            note = "in band"
        else:
            note = "NOT DECLARED — a new failure"
        print(f"  {k:<28} {got:<9} {note}")

    for k in unknown:
        print(f"  UNKNOWN KEY {k}: declared but it names no gated check")
    for k in appeared:
        print(f"  APPEARED {k} ({reproduced[k]}): not declared — a regression")
    for k in disappeared:
        print(f"  DISAPPEARED {k}: declared {expected[k]}, now {gated.get(k, 'absent')}")
    for k in changed:
        print(f"  CHANGED {k}: declared {expected[k]}, reproduced {reproduced[k]}")

    recorded = res.get("declared_fail_contract", {}).get("reproduced_exactly")
    if recorded is not None and recorded != ok:
        print(f"  results.json records reproduced_exactly = {recorded!r} but its own per-check "
              f"verdicts re-derive to {ok!r}", file=sys.stderr)
        ok = False

    print()
    if ok and expected:
        print("DECLARED FAIL, reproduced (not passed) — "
              f"{len(reproduced)} of {len(gated)} gated check(s) outside their pre-declared "
              f"band, exactly the {len(expected)} declared")
        print("  exit 0 means REPRODUCED, not PASSED")
        return 0
    if ok:
        print(f"PASS — nothing declared failing, all {len(gated)} gated check(s) in band")
        return 0
    print("DECLARED FAIL, NOT reproduced — the failing set does not match the declaration",
          file=sys.stderr)
    return 1


def stage_plot() -> int:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    res = _load()
    cases = res["cases"]
    PLOTS.mkdir(parents=True, exist_ok=True)

    def pick(scheme, config, field="l1"):
        rows = [c for c in cases if c["scheme"] == scheme and c["config"] == config and c["n"] in LADDER]
        rows.sort(key=lambda r: r["n"])
        return np.array([r["n"] for r in rows], float), np.array([r[field] for r in rows], float)

    colour = {"uniform_fine": "#1f77b4", "uniform_coarse": "#ff7f0e", "interface": "#2ca02c"}
    marker = {"first_order": "s", "muscl_minmod": "^", "muscl_mc": "o"}

    # ── Figure 1: the convergence ladders ──────────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), sharey=True)
    for ax, scheme in zip(axes, SCHEMES):
        for config in CONFIGS:
            n, e = pick(scheme, config)
            if len(n) < 2:
                continue
            ax.loglog(n, e, marker=marker[scheme], color=colour[config], lw=1.6, ms=6, label=config)
        n0 = LADDER[0]
        e0 = max(
            (pick(scheme, c)[1][0] for c in CONFIGS if len(pick(scheme, c)[1])), default=1.0
        )
        ns = np.array(LADDER, float)
        ax.loglog(ns, e0 * (ns / n0) ** -1.0, "k--", lw=0.9, label="slope 1")
        ax.loglog(ns, e0 * (ns / n0) ** -2.0, "k:", lw=0.9, label="slope 2")
        band = BANDS[scheme]
        ttl = scheme if band is None else f"{scheme}  (design {band[0]}, band [{band[1]}, {band[2]}])"
        ax.set_title(ttl, fontsize=9)
        ax.set_xlabel("coarse-side base resolution $n$")
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel(r"mesh-average $L_1$ error in $\rho$")
    axes[0].legend(fontsize=7.5, loc="lower left")
    fig.suptitle(
        "MUSCL order across a 2:1 coarse/fine AMR seam — "
        "exact entropy wave on a p4est forest",
        fontsize=10.5,
    )
    fig.tight_layout()
    fig.savefig(PLOTS / "convergence.png", dpi=150)
    plt.close(fig)

    # ── Figure 2: where the error sits, at the finest rung ─────────────────
    fig, axes = plt.subplots(2, 1, figsize=(9.5, 6.6), sharex=True, height_ratios=[2, 1])
    for scheme in SCHEMES:
        p = JSON / f"profile_{scheme}_interface.csv"
        if not p.exists():
            continue
        d = np.genfromtxt(p, delimiter=",", names=True)
        # Several cells share an x in the refined half (2x2 in y,z); average them.
        xs = np.unique(np.round(d["x"], 12))
        err = np.array([np.mean(np.abs(d["err"][np.round(d["x"], 12) == x])) for x in xs])
        axes[0].semilogy(xs, np.maximum(err, 1e-16), lw=1.2, marker=marker[scheme], ms=2.5,
                         label=f"{scheme} (interface)")
        if scheme == "muscl_mc":
            rho = np.array([np.mean(d["rho_num"][np.round(d["x"], 12) == x]) for x in xs])
            exa = np.array([np.mean(d["rho_exact_avg"][np.round(d["x"], 12) == x]) for x in xs])
            axes[1].plot(xs, rho, lw=1.3, label="muscl_mc $\\rho$")
            axes[1].plot(xs, exa, "k--", lw=0.9, label="exact cell average")
    for ax in axes:
        ax.axvline(0.5, color="crimson", lw=1.1, ls="-.", label="2:1 seam")
        ax.grid(True, alpha=0.25)
    axes[0].set_ylabel(r"$|\rho - \bar\rho_{\rm exact}|$")
    axes[0].set_title(
        f"interface configuration, finest rung n = {LADDER[-1]}, at $t = t_{{\\rm final}}$ "
        "(pulse centre at x = 0.75; fine mesh for x < 0.5)",
        fontsize=9.5,
    )
    axes[0].legend(fontsize=8)
    axes[1].set_ylabel(r"$\rho$")
    axes[1].set_xlabel("x")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOTS / "error_profile.png", dpi=150)
    plt.close(fig)

    # ── Figure 3: the LOCAL order at the seam, pulse centred on it ─────────
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    for scheme in SCHEMES:
        for config in CONFIGS:
            n, e = pick(scheme, config, "linf_seam_mid")
            if len(n) < 2:
                continue
            ax.loglog(n, e, marker=marker[scheme], color=colour[config], lw=1.3, ms=5,
                      label=f"{scheme} / {config}")
    ns = np.array(LADDER, float)
    ref = pick("muscl_mc", "interface", "linf_seam_mid")[1]
    if len(ref):
        ax.loglog(ns, ref[0] * (ns / LADDER[0]) ** -1.0, "k--", lw=0.9, label="slope 1")
        ax.loglog(ns, ref[0] * (ns / LADDER[0]) ** -2.0, "k:", lw=0.9, label="slope 2")
    ax.set_xlabel("coarse-side base resolution $n$")
    ax.set_ylabel(r"$L_\infty$ in a $\pm 2$-coarse-cell band about the seam")
    ax.set_title("local accuracy AT the seam, with the pulse centre on it\n"
                 "(reported, not gated)", fontsize=9.5)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(PLOTS / "seam_local_order.png", dpi=150)
    plt.close(fig)

    # ── Markdown tables for the README ─────────────────────────────────────
    print("\n<!-- generated by sweep.py --plot; paste into README section 4 -->\n")
    print("| scheme | config | " + " | ".join(f"L1 (n={n})" for n in LADDER)
          + " | fitted order | finest pair | design | band | verdict |")
    print("|---|---|" + "---|" * (len(LADDER) + 5))
    by = {(l["scheme"], l["config"]): l for l in res["ladders"]}
    for s in SCHEMES:
        for c in CONFIGS:
            l = by.get((s, c))
            if l is None:
                continue
            errs = [r["l1"] for r in sorted(
                (r for r in cases if r["scheme"] == s and r["config"] == c and r["n"] in LADDER),
                key=lambda r: r["n"])]
            cells = " | ".join(f"{e:.4e}" for e in errs)
            band = ("—" if not l["gated"] else f"[{l['band_lo']}, {l['band_hi']}]")
            design = "—" if not l["gated"] else f"{l['design_order']}"
            print(f"| `{s}` | `{c}` | {cells} | **{l['fitted_order']:.3f}** | "
                  f"{l['finest_pair_order']:.3f} | {design} | {band} | **{l['verdict']}** |")

    print("\n| scheme | config | seam-local Linf order (mid-run, not gated) |")
    print("|---|---|---|")
    for r in res.get("seam_local_orders", []):
        print(f"| `{r['scheme']}` | `{r['config']}` | {r['linf_seam_mid_order']:.3f} |")

    fod = res.get("first_order_diagnostic", [])
    if fod:
        print("\n| config | n | L1 | fitted order over all rungs (diagnostic, not gated) |")
        print("|---|---|---|---|")
        for r in fod:
            print(f"| `{r['config']}` | {r['n']} | "
                  + ", ".join(f"{e:.3e}" for e in r["l1"])
                  + f" | {r['fitted_order_all_rungs']:.3f} |")

    dfc = res.get("declared_fail_contract")
    if dfc:
        print("\n| gated check | declared | reproduced | contract |")
        print("|---|---|---|---|")
        for k in sorted(dfc.get("gated_verdicts", {})):
            got = dfc["gated_verdicts"][k]
            decl = dfc.get("expected_failing", {}).get(k, "— (expected in band)")
            held = "match" if decl == got or (k not in dfc.get("expected_failing", {})
                                              and got == "PASS") else "**MISMATCH**"
            print(f"| `{k}` | {decl} | {got} | {held} |")
        print(f"\n**{dfc['result']}** "
              f"(`reproduced_exactly = {str(dfc['reproduced_exactly']).lower()}`)")

    print(f"\nwrote {PLOTS}/convergence.png, {PLOTS}/error_profile.png, "
          f"{PLOTS}/seam_local_order.png")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--gate", action="store_true",
                    help="re-apply the declared-failing-set contract to the committed "
                         "out/json/results.json; no compute, no p4est")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--max-secs", type=float, default=2100.0)
    ap.add_argument("--no-fo-extra", action="store_true",
                    help="skip the first_order diagnostic ladder extension")
    a = ap.parse_args()
    if not (a.plan or a.build or a.run or a.gate or a.plot):
        ap.print_help()
        return 2
    rc = 0
    if a.plan:
        rc |= stage_plan()
    if a.build:
        rc |= stage_build()
    if a.run:
        before = record_stamps([JSON / "results.json"])
        rc |= stage_run(a.max_secs, not a.no_fo_extra)
        if not_rewritten(before):
            return rc or 1
    if a.gate:
        rc |= stage_gate()
    if a.plot:
        rc |= stage_plot()
    return rc


if __name__ == "__main__":
    sys.exit(main())
