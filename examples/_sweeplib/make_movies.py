#!/usr/bin/env python3
"""Regenerate the committed movie gallery. Sweep-style stages, nothing implicit.

    examples/_sweeplib/make_movies.py --plan     # print the case list and the commands; no compute
    examples/_sweeplib/make_movies.py --run      # ONE mac-run job: build, run every case, gate
    examples/_sweeplib/make_movies.py --render    # local: .cfdmovie -> MP4 + GIF in examples/*/movies/

Three stages for the usual reason: the compute is on a Mac and the rendering is
not, so a failed render must not cost a re-run, and a finished `.cfdmovie` must
survive a killed render.

Why `--run` is a **single** `mac-run` invocation
------------------------------------------------
The other benches in this repo fan their sweeps out across both Macs, one job
per case, because their cases are tens of minutes each. These are not: the whole
set is a ~1 min build plus four runs of under a minute. Measured 2026-12-05
with 18 other fleet jobs queued, a *slot* was the scarce resource, not a core —
so this takes one slot, does everything on it in sequence, and pulls the streams
back once. `--slots`/`--host` are still exposed for when the Macs are idle.

Raw streams land in `examples/<bench>/out/movies/` (git-ignored, tens of MB).
Only the rendered MP4/GIF under `examples/<bench>/movies/` is committed.
"""

from __future__ import annotations

import argparse
import shlex
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sweeplib import mac_host  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

BLAST_CFG = "examples/bench_blast_waves/config.toml"
BLAST_STREAMS = "examples/bench_blast_waves/out/movies"
CARB_STREAMS = "examples/bench_carbuncle/out/movies"

# `--movie-dt 2e-4` over the paper's t = 0.038 is 190 frames; see the MovieOpts
# doc comment in examples/bench_blast_waves/main.rs for why physical time and
# not steps.
BLAST_DT = "2e-4"
# 12 000 steps / 50 = 240 frames, plus the initial condition and the final step.
CARB_EVERY = "50"

CASES: list[dict] = [
    dict(
        id="wc_muscl_rk3_N400",
        bench="bench_blast_waves",
        bin="blast_waves",
        stream=f"{BLAST_STREAMS}/wc_muscl_rk3_N400.cfdmovie",
        cmd=(
            f"./target/release/examples/blast_waves {BLAST_CFG} --case muscl_rk3:400"
            f" --out-dir {BLAST_STREAMS}/run_muscl_rk3_N400 --movie-dt {BLAST_DT}"
            f" --movie {BLAST_STREAMS}/wc_muscl_rk3_N400.cfdmovie"
        ),
    ),
    dict(
        id="wc_hllc1_N400",
        bench="bench_blast_waves",
        bin="blast_waves",
        stream=f"{BLAST_STREAMS}/wc_hllc1_N400.cfdmovie",
        cmd=(
            f"./target/release/examples/blast_waves {BLAST_CFG} --case hllc1:400"
            f" --out-dir {BLAST_STREAMS}/run_hllc1_N400 --movie-dt {BLAST_DT}"
            f" --movie {BLAST_STREAMS}/wc_hllc1_N400.cfdmovie"
        ),
    ),
    dict(
        id="cyl_m20_n40_hllc",
        bench="bench_carbuncle",
        bin="bench_carbuncle_cylinder",
        stream=f"{CARB_STREAMS}/cyl_m20_n40_hllc.cfdmovie",
        cmd=(
            "./target/release/examples/bench_carbuncle_cylinder --mach 20 --cells-per-d 40"
            f" --flux hllc --max-seconds 900 --movie-every {CARB_EVERY}"
            f" --movie {CARB_STREAMS}/cyl_m20_n40_hllc.cfdmovie"
            f" --json {CARB_STREAMS}/cyl_m20_n40_hllc.json"
        ),
    ),
    dict(
        id="cyl_m20_n40_rusanov",
        bench="bench_carbuncle",
        bin="bench_carbuncle_cylinder",
        stream=f"{CARB_STREAMS}/cyl_m20_n40_rusanov.cfdmovie",
        cmd=(
            "./target/release/examples/bench_carbuncle_cylinder --mach 20 --cells-per-d 40"
            f" --flux rusanov --max-seconds 900 --movie-every {CARB_EVERY}"
            f" --movie {CARB_STREAMS}/cyl_m20_n40_rusanov.cfdmovie"
            f" --json {CARB_STREAMS}/cyl_m20_n40_rusanov.json"
        ),
    ),
]

# The gate: same case twice, recorded and not, outputs compared byte for byte.
# One per bench, at the resolution the gallery actually uses.
GATES: list[dict] = [
    dict(
        name="blast_hllc1_400",
        workdir="examples/bench_blast_waves/out/gate",
        plain=(
            f"./target/release/examples/blast_waves {BLAST_CFG} --case hllc1:400 --out-dir {{out}}"
        ),
        movie=(
            f"./target/release/examples/blast_waves {BLAST_CFG} --case hllc1:400 --out-dir {{out}}"
            f" --movie-dt {BLAST_DT} --movie {{out}}/gate.cfdmovie"
        ),
        extra=[
            "--cfdmovie", "{out}/gate.cfdmovie",
            "--csv", "{out}/hllc1_N400.csv",
            "--movie-field", "density",
            "--csv-column", "rho",
        ],
    ),
    dict(
        name="carbuncle_m20_n40_hllc",
        workdir="examples/bench_carbuncle/out/gate",
        plain=(
            "./target/release/examples/bench_carbuncle_cylinder --mach 20 --cells-per-d 40"
            " --flux hllc --max-seconds 900 --json {out}/cyl.json"
        ),
        movie=(
            "./target/release/examples/bench_carbuncle_cylinder --mach 20 --cells-per-d 40"
            f" --flux hllc --max-seconds 900 --movie-every {CARB_EVERY}"
            " --movie {out}/gate.cfdmovie --json {out}/cyl.json"
        ),
        extra=[],
    ),
]

# What `--render` produces. `inputs` are stream paths; two inputs = side by side.
RENDERS: list[dict] = [
    dict(
        out="examples/bench_blast_waves/movies/blast_waves_density",
        inputs=[
            f"{BLAST_STREAMS}/wc_muscl_rk3_N400.cfdmovie",
            f"{BLAST_STREAMS}/wc_hllc1_N400.cfdmovie",
        ],
        field="density",
        labels="MUSCL-minmod HLLC + SSP-RK3,HLLC 1st order",
        title="Woodward-Colella two interacting blast waves, N = 400 (dev_field_efvm)",
        flags=["--fps", "20", "--max-frames", "190", "--gif-stride", "2", "--gif-width", "760"],
    ),
    dict(
        out="examples/bench_carbuncle/movies/carbuncle_m20_schlieren_hllc_vs_rusanov",
        inputs=[
            f"{CARB_STREAMS}/cyl_m20_n40_hllc.cfdmovie",
            f"{CARB_STREAMS}/cyl_m20_n40_rusanov.cfdmovie",
        ],
        field="schlieren",
        labels="HLLC,Rusanov",
        title="Mach 20 cylinder bow shock, 40 cells/D — numerical schlieren",
        flags=[
            "--fps", "20", "--max-frames", "200",
            # The GIF is the README-embeddable copy and has to stay under the
            # 5 MB commit budget; the MP4 beside it keeps every frame.
            "--gif-stride", "4", "--gif-width", "560", "--gif-colors", "64",
        ],
    ),
    dict(
        out="examples/bench_carbuncle/movies/carbuncle_m20_pressure_hllc_vs_rusanov",
        inputs=[
            f"{CARB_STREAMS}/cyl_m20_n40_hllc.cfdmovie",
            f"{CARB_STREAMS}/cyl_m20_n40_rusanov.cfdmovie",
        ],
        field="pressure",
        labels="HLLC,Rusanov",
        title="Mach 20 cylinder bow shock, 40 cells/D — pressure",
        flags=[
            "--fps", "20", "--max-frames", "200",
            "--gif-stride", "4", "--gif-width", "560", "--gif-colors", "64",
        ],
    ),
]


def remote_script(args) -> str:
    """The whole Mac-side job, as one bash script."""
    bins = sorted({c["bin"] for c in CASES})
    lines = [
        "set -o pipefail",
        'echo "HOST=$MAC_RUN_HOST ARCH=$(uname -m)-$(uname -s)"',
        f"mkdir -p {BLAST_STREAMS} {CARB_STREAMS}",
        "rc=0",
        "cargo build --release " + " ".join(f"--example {b}" for b in bins) + " || exit 90",
    ]
    for c in CASES:
        lines += [
            f'echo "=== case {c["id"]} ==="',
            f'{c["cmd"]} 2>&1 | tail -30 || rc=1',
            f'ls -l {c["stream"]} || rc=1',
        ]
    if not args.skip_gate:
        for g in GATES:
            extra = " ".join(shlex.quote(e) for e in g["extra"])
            lines += [
                f'echo "=== gate {g["name"]} ==="',
                (
                    f"python3 -I examples/_sweeplib/movie_gate.py --name {g['name']}"
                    f" --workdir {g['workdir']}"
                    f" --plain {shlex.quote(g['plain'])}"
                    f" --movie {shlex.quote(g['movie'])} {extra} || rc=1"
                ),
            ]
    lines += ['echo "REMOTE_RC=$rc"', "exit $rc"]
    return "\n".join(lines)


def stage_run(args) -> int:
    cmd = [str(MAC_RUN)]
    if args.host:
        cmd += ["--host", mac_host(args.host)]
    if args.slots:
        cmd += ["--slots", str(args.slots)]
    cmd += ["--wait", str(args.wait)]
    cmd += ["--pull", BLAST_STREAMS, "--pull", CARB_STREAMS]
    cmd += ["--", remote_script(args)]
    print("[run ] " + " ".join(shlex.quote(c) for c in cmd[:-1]) + " <script>")
    rc = subprocess.call(cmd, cwd=REPO)
    print(f"[run ] mac-run exit {rc}")
    missing = [c["id"] for c in CASES if not (REPO / c["stream"]).exists()]
    for m in missing:
        print(f"[run ] NO STREAM: {m}")
    return rc or (1 if missing else 0)


def stage_render(args) -> int:
    rc = 0
    for r in RENDERS:
        ins = [REPO / i for i in r["inputs"]]
        if not all(p.exists() for p in ins):
            print(f"[rend] SKIP {r['out']}: missing {[str(p) for p in ins if not p.exists()]}")
            rc = 1
            continue
        cmd = [
            sys.executable,
            "-I",
            str(HERE / "render_movie.py"),
            *[str(p) for p in ins],
            "--field", r["field"],
            "--labels", r["labels"],
            "--title", r["title"],
            "--out", str(REPO / r["out"]),
            *r["flags"],
        ]
        print("[rend] " + " ".join(shlex.quote(c) for c in cmd))
        rc |= subprocess.call(cmd, cwd=REPO)
    return rc


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--render", action="store_true")
    ap.add_argument("--host", default="auto")
    ap.add_argument("--slots", type=int, default=None, help="mac-run --slots override")
    ap.add_argument("--wait", type=int, default=5400, help="seconds to wait for a slot")
    ap.add_argument("--skip-gate", action="store_true")
    args = ap.parse_args()
    if not (args.plan or args.run or args.render):
        ap.error("pick a stage: --plan | --run | --render")
    if args.plan:
        print(f"{len(CASES)} case(s), {len(GATES)} gate(s), {len(RENDERS)} render(s)\n")
        print("--- remote script for --run ---")
        print(remote_script(args))
        print("\n--- renders ---")
        for r in RENDERS:
            print(f"  {r['out']}.{{mp4,gif}}  <- {r['field']} of {', '.join(r['inputs'])}")
    rc = 0
    if args.run:
        rc |= stage_run(args)
    if args.render:
        rc |= stage_render(args)
    return rc


if __name__ == "__main__":
    sys.exit(main())
