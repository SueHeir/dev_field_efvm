#!/bin/bash
# The driver that produced runs/2026-12-05-macos-arm64-a-before-after.log: this
# benchmark's matrix run on a Mac mini under BOTH exit rules, back to back, in
# ONE job, from the same tree with the same arguments, so that "the exit rule
# changed and nothing else did" is a measurement rather than an argument.
#
# It is NOT part of the gate. The gate is
#   cargo run --release -p dev_field_efvm --features mpi_backend \
#       --example bench_amr_interface_order -- --fo-extra --max-secs 1800
# (which validation/run.sh runs) and sweep.py --gate. This script only exists to
# run the superseded exit rule beside the current one.
#
# Two steps, from the worktree root. The first needs git, so it runs locally;
# mac-run does not ship .git:
#
#   git show origin/main:examples/bench_amr_interface_order/main.rs \
#     > examples/bench_amr_interface_order/.before_main.rs
#   ~/projects/fleet/bin/mac-run --host macos-arm64-a -- \
#     'bash examples/bench_amr_interface_order/runs/before_after_mac.sh'
#
# where `origin/main` is any revision carrying the pre-contract main.rs. The
# CFLAGS/LIBRARY_PATH exports below are what makes the mpi_backend graph build
# on a mini at all; see README Sec. 7 for why.
set -uo pipefail
B=examples/bench_amr_interface_order

echo "### host and toolchain"
echo "${MAC_RUN_HOST:-$(uname -s | sed 's/Darwin/macos/;s/Linux/linux/')-$(uname -m)}"; uname -sm; rustc -V; cargo -V
echo "P4EST_PREFIX=${P4EST_PREFIX:-<unset>}"
ls -l "$P4EST_PREFIX/include/p4est.h" "$P4EST_PREFIX/lib/libp4est.a" "$P4EST_PREFIX/lib/libsc.a"
echo "PKG_CONFIG_PATH=${PKG_CONFIG_PATH:-<unset>}"
command -v pkg-config || echo "pkg-config: ABSENT (this is the build blocker field_p4est/build.rs trips on)"
command -v python3 || echo "python3: ABSENT"

# field_p4est/build.rs asks pkg-config for `ompi` and, when that probe cannot
# run, falls back to a hard-coded /opt/homebrew/Cellar/open-mpi/5.0.9 that does
# not exist on these machines. pkg-config itself is not installed here, so the
# probe always misses. Feed the shim compiler and the linker the real OpenMPI
# prefix instead, from the env, without patching the FIELD dependency.
MPI_PREFIX="$(dirname "$(dirname "$(command -v mpicc)")")"
echo "MPI_PREFIX=$MPI_PREFIX"
export CFLAGS="-I$MPI_PREFIX/include${CFLAGS:+ $CFLAGS}"
export LIBRARY_PATH="$MPI_PREFIX/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"
echo "CFLAGS=$CFLAGS"
echo "LIBRARY_PATH=$LIBRARY_PATH"

cp "$B/main.rs" "$B/.after_main.rs"
# the committed (linux-x86_64 x86_64) artifact, saved before the runs overwrite it
cp "$B/out/json/results.json" "$B/.committed_results.json"

echo; echo "### BUILD (before rule: exit 1 if any gated ladder leaves its band)"
cp "$B/.before_main.rs" "$B/main.rs"
cargo build --release -p dev_field_efvm --features mpi_backend --example bench_amr_interface_order
rc_build_before=$?
echo "rc_build_before=$rc_build_before"
if [ "$rc_build_before" -ne 0 ]; then
  cp "$B/.after_main.rs" "$B/main.rs"
  echo "EXITCODES build_before=$rc_build_before (aborted)"
  exit "$rc_build_before"
fi

echo; echo "### RUN before"
t0=$(date +%s)
cargo run --release -p dev_field_efvm --features mpi_backend \
  --example bench_amr_interface_order -- --fo-extra --max-secs 1800
rc_before=$?
t1=$(date +%s)
echo "rc_before=$rc_before wall_before=$((t1-t0))s"
cp "$B/out/json/results.json" "$B/.before_results.json" 2>/dev/null || echo "no before results.json"

echo; echo "### BUILD + RUN after (declared-failing-set contract)"
cp "$B/.after_main.rs" "$B/main.rs"
cargo build --release -p dev_field_efvm --features mpi_backend --example bench_amr_interface_order
echo "rc_build_after=$?"
t2=$(date +%s)
cargo run --release -p dev_field_efvm --features mpi_backend \
  --example bench_amr_interface_order -- --fo-extra --max-secs 1800
rc_after=$?
t3=$(date +%s)
echo "rc_after=$rc_after wall_after=$((t3-t2))s"
cp "$B/out/json/results.json" "$B/.after_results.json" 2>/dev/null || echo "no after results.json"

echo; echo "### re-judge the just-written JSON with no solver and no p4est"
python3 "$B/sweep.py" --gate
rc_gate=$?
echo "rc_gate=$rc_gate"

echo; echo "### field-for-field comparison: before run vs after run vs committed x86_64 JSON"
git -C . status >/dev/null 2>&1 || true
python3 - <<'PY'
import json, sys
B = "examples/bench_amr_interface_order"
def flat(o, pre="", out=None):
    if out is None: out = {}
    if isinstance(o, dict):
        for k, v in o.items(): flat(v, f"{pre}.{k}" if pre else k, out)
    elif isinstance(o, list):
        for i, v in enumerate(o): flat(v, f"{pre}[{i}]", out)
    else:
        out[pre] = o
    return out
def load(p):
    try: return flat(json.load(open(p)))
    except Exception as e:
        print(f"  could not read {p}: {e}"); return None
before = load(f"{B}/.before_results.json")
after  = load(f"{B}/.after_results.json")
committed = load(f"{B}/.committed_results.json")
if before is None or after is None: sys.exit(0)
# fields that are expected to differ: per-case wall clocks, host, the new block
def skip(k):
    return (k.endswith("secs") or k.endswith("seconds") or "wall" in k
            or k.startswith("host") or ".host" in k or "declared_fail_contract" in k
            or k.endswith("timestamp") or "utc" in k.lower())
keys = sorted(set(before) | set(after))
cmp_keys = [k for k in keys if not skip(k)]
def report(name, a, b):
    ks = sorted(set(a) | set(b))
    ck = [k for k in ks if not skip(k)]
    d = [k for k in ck if a.get(k) != b.get(k)]
    print(f"  {name}: {len(ck)} compared fields, {len(d)} differences")
    for k in d[:60]:
        print(f"    {k}: {a.get(k)!r} -> {b.get(k)!r}")
report("mac before vs mac after", before, after)
if committed is not None:
    report("committed x86_64 vs mac after", committed, after)
PY
echo; echo "EXITCODES before=$rc_before after=$rc_after gate=$rc_gate"
