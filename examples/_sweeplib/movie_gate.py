#!/usr/bin/env python3
"""The movie gate: recording a run must not change the run.

A diagnostic that perturbs the thing it measures is worse than no diagnostic,
and `MovieWriterPlugin` is wired into a benchmark whose numbers are the
deliverable. So every bench that records a movie has to show that the recorded
run and the plain run are the *same* run.

    tools/movie_gate.py --name blast_hllc1_400 \
        --plain  'cargo run --release --example blast_waves -- CFG --case hllc1:400 --out-dir {out}' \
        --movie  'cargo run --release --example blast_waves -- CFG --case hllc1:400 --out-dir {out} --movie-dt 2e-4' \
        --workdir runs/gate

Both commands run with `{out}` expanded to its own fresh directory. Every file
the two runs have in common is then compared **byte for byte**, except:

* `*.cfdmovie` — only the recorded run has one, by definition;
* lines matching `--allow-line-re` (default: wall-clock timings and the
  host/arch provenance strings). A wall time is not a result; it differs
  between two runs of the *same* binary on the same host. Every such skipped
  line is printed, so nothing is excluded silently.

A file present in one run and missing from the other is a FAIL, as is any file
that differs on a line the allowlist does not cover.

Optionally — `--cfdmovie/--csv/--movie-field/--csv-column` — it also checks that
the recorded stream's **last frame** is exactly the `float32` image of the
bench's own committed final-state column. That is the other half of the claim:
not just "the run was not disturbed" but "the movie is a view of *that* run".
"""

from __future__ import annotations

import argparse
import difflib
import os
import re
import shutil
import struct
import subprocess
import sys
from pathlib import Path

DEFAULT_ALLOW = [
    r"^\s*wall_seconds\s*[=:]",
    r"^\s*\"wall_seconds\"\s*:",
    r"^\s*wall_s\s*[=:]",
    r"^\s*\"host\"\s*:",
    r"^\s*host\s*=",
    r"^\s*arch\s*=",
    r"^\s*created_unix\s*=",
]


def run(cmd: str, out: Path, log: Path) -> int:
    out.mkdir(parents=True, exist_ok=True)
    full = cmd.replace("{out}", str(out))
    print(f"[gate] $ {full}")
    with log.open("w") as fh:
        rc = subprocess.call(full, shell=True, stdout=fh, stderr=subprocess.STDOUT)
    print(f"[gate]   exit {rc}  (log {log})")
    if rc != 0:
        print(log.read_text()[-4000:])
    return rc


def compare(a_dir: Path, b_dir: Path, allow: list[re.Pattern]) -> tuple[int, int, int]:
    """Returns (files_identical, files_allowed_diff, files_failed)."""
    def listing(d: Path) -> dict[str, Path]:
        return {
            str(p.relative_to(d)): p
            for p in sorted(d.rglob("*"))
            if p.is_file() and p.suffix != ".cfdmovie"
        }

    A, B = listing(a_dir), listing(b_dir)
    only_a, only_b = sorted(set(A) - set(B)), sorted(set(B) - set(A))
    ident = allowed = failed = 0
    for n in only_a:
        print(f"[gate] FAIL  only the plain run produced {n}")
        failed += 1
    for n in only_b:
        print(f"[gate] FAIL  only the recorded run produced {n}")
        failed += 1
    for n in sorted(set(A) & set(B)):
        ba, bb = A[n].read_bytes(), B[n].read_bytes()
        if ba == bb:
            print(f"[gate] ok    {n}  identical, {len(ba)} bytes")
            ident += 1
            continue
        try:
            la = ba.decode().splitlines()
            lb = bb.decode().splitlines()
        except UnicodeDecodeError:
            print(f"[gate] FAIL  {n}  binary files differ")
            failed += 1
            continue
        bad = []
        skipped = []
        for line in difflib.unified_diff(la, lb, lineterm="", n=0):
            if line.startswith(("---", "+++", "@@")):
                continue
            body = line[1:]
            if any(p.search(body) for p in allow):
                skipped.append(line)
            else:
                bad.append(line)
        if bad:
            print(f"[gate] FAIL  {n}  differs on {len(bad)} non-timing line(s):")
            for line in bad[:20]:
                print(f"[gate]        {line}")
            failed += 1
        else:
            print(f"[gate] ok    {n}  differs only on allowlisted lines:")
            for line in skipped:
                print(f"[gate]        {line}")
            allowed += 1
    return ident, allowed, failed


# ── the second half: the last frame is the final state ───────────────────────

MAGIC = b"CFDMOVIE"
FRAME_SENTINEL = 0x4D415246


def last_frame(path: Path, field: str) -> list[float]:
    raw = path.read_bytes()
    if raw[:8] != MAGIC:
        sys.exit(f"{path}: not a .cfdmovie")
    off = 8
    version, _flags = struct.unpack_from("<II", raw, off)
    off += 8
    if version != 1:
        sys.exit(f"{path}: unsupported version {version}")
    ni, nj, nk = struct.unpack_from("<III", raw, off)
    off += 12 + 48
    (nf,) = struct.unpack_from("<I", raw, off)
    off += 4
    names = []
    for _ in range(nf):
        (ln,) = struct.unpack_from("<I", raw, off)
        off += 4
        names.append(raw[off : off + ln].decode())
        off += ln
    (ml,) = struct.unpack_from("<I", raw, off)
    off += 4 + ml
    if field not in names:
        sys.exit(f"{path}: no field {field!r}; has {names}")
    n_cells = ni * nj * nk
    frame_bytes = 20 + 4 * n_cells * nf
    n_frames = (len(raw) - off) // frame_bytes
    if n_frames < 1:
        sys.exit(f"{path}: no complete frames")
    p = off + (n_frames - 1) * frame_bytes
    (sent,) = struct.unpack_from("<I", raw, p)
    if sent != FRAME_SENTINEL:
        sys.exit(f"{path}: bad sentinel in the last frame")
    step, t = struct.unpack_from("<Qd", raw, p + 4)
    base = p + 20 + 4 * names.index(field) * n_cells
    vals = list(struct.unpack_from(f"<{n_cells}f", raw, base))
    print(f"[gate] last frame of {path.name}: step {step}, t = {t!r}, {n_cells} cells")
    return vals


def check_final_frame(movie: Path, csv: Path, field: str, column: str) -> bool:
    vals = last_frame(movie, field)
    rows = csv.read_text().splitlines()
    head = [h.strip() for h in rows[0].split(",")]
    if column not in head:
        sys.exit(f"{csv}: no column {column!r}; has {head}")
    ci = head.index(column)
    want = [float(r.split(",")[ci]) for r in rows[1:] if r.strip()]
    if len(want) != len(vals):
        print(f"[gate] FAIL  {len(vals)} movie cells vs {len(want)} CSV rows")
        return False
    bad = 0
    for i, (v, w) in enumerate(zip(vals, want)):
        # The stream stores f32. The claim is therefore exact equality with the
        # f32 *rounding* of the bench's own f64 column, not approximate
        # agreement: anything else would mean the movie sampled a different
        # state than the one the bench reported.
        if struct.pack("<f", v) != struct.pack("<f", w):
            if bad < 5:
                print(f"[gate] FAIL  cell {i}: movie {v!r} vs float32(csv {w!r})")
            bad += 1
    if bad:
        print(f"[gate] FAIL  {bad}/{len(vals)} cells disagree")
        return False
    print(
        f"[gate] ok    last frame '{field}' == float32({csv.name}:{column}) exactly,"
        f" all {len(vals)} cells"
    )
    return True


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--name", required=True)
    ap.add_argument("--plain", required=True, help="command for the un-recorded run; {out} expanded")
    ap.add_argument("--movie", required=True, help="command for the recorded run; {out} expanded")
    ap.add_argument("--workdir", default="movie-gate", help="scratch root (wiped per run)")
    ap.add_argument("--allow-line-re", action="append", default=[])
    ap.add_argument("--cfdmovie", default=None, help="stream to check the last frame of")
    ap.add_argument("--csv", default=None, help="the bench's committed final-state CSV")
    ap.add_argument("--movie-field", default="density")
    ap.add_argument("--csv-column", default="rho")
    args = ap.parse_args()

    root = Path(args.workdir) / args.name
    if root.exists():
        shutil.rmtree(root)
    plain, taped = root / "plain", root / "movie"
    rc_plain = run(args.plain, plain, root / "plain.log")
    rc_movie = run(args.movie, taped, root / "movie.log")
    # The exit status is part of the result: these benches exit non-zero on their
    # own verdict (a positivity violation, a failed band). Two runs of the same
    # case must agree on it.
    status_ok = rc_plain == rc_movie
    if not status_ok:
        print(f"[gate] FAIL  exit status differs: plain {rc_plain}, recorded {rc_movie}")

    allow = [re.compile(p) for p in (DEFAULT_ALLOW + args.allow_line_re)]
    print(f"\n[gate] === {args.name}: comparing {plain} against {taped} ===")
    ident, allowed, failed = compare(plain, taped, allow)
    print(
        f"[gate] {ident} file(s) byte-identical, {allowed} differing only in"
        f" allowlisted lines, {failed} FAIL"
    )

    final_ok = True
    if args.cfdmovie and args.csv:
        mp = Path(args.cfdmovie.replace("{out}", str(taped)))
        cp = Path(args.csv.replace("{out}", str(taped)))
        print(f"\n[gate] === {args.name}: last frame vs committed final state ===")
        final_ok = check_final_frame(mp, cp, args.movie_field, args.csv_column)

    ok = failed == 0 and final_ok and status_ok and (ident + allowed) > 0
    print(f"\n[gate] {args.name}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
