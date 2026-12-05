#!/usr/bin/env python3
"""Does the collected plan run the same gates the hand-written run.sh ran?

The per-bench restructure replaced `validation/run.sh`'s hand-written block per
gate with the plan `validation/collect.py` derives from the per-bench fragments.
That is only safe if the SET of commands is the same, and "the same" here has
exactly three documented, deliberate substitutions in it:

  * `--bin <name>`                -> `--example <name>`      (auto-discovery)
  * `target/release/<name>`       -> `target/release/examples/<name>`
  * `"${BENCH_PYTHON:-python3}"`  -> `$BENCH_PYTHON`         (run.sh exports it
                                     once now; two gates spelled it `python3`
                                     in the old manifest while run.sh invoked
                                     them through BENCH_PYTHON)

Run it against the revision whose run.sh you are comparing against:

    git show <rev>:validation/run.sh > /tmp/old-run.sh
    python3 -I docs/migrations/compare-runsh-plan.py /tmp/old-run.sh

Exit 0 and an empty difference list means the plan executes that script's gate
set. It is deliberately a SET comparison: the plan groups by command (two gates
in one binary are invoked once) and orders by each entry's `order` key, so the
sequence is not expected to match line for line.
"""
import re
import subprocess
import sys
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

CMD_START = re.compile(r'^(cargo|mpirun|examples/|python3|"?\$\{?BENCH_PYTHON)')


def old_commands(path):
    src = re.sub(r"\\\n\s*", " ", open(path).read())   # join continuations
    out = []
    for line in src.split("\n"):
        t = line.strip()
        if t and not t.startswith("#") and CMD_START.match(t):
            out.append(re.sub(r"\s+", " ", t))
    return out


def planned_commands(mode="full"):
    plan = subprocess.run(
        [sys.executable, "-I", "validation/collect.py", "plan", mode],
        cwd=ROOT, capture_output=True, text=True, check=True).stdout
    out = []
    for line in plan.strip().split("\n"):
        _ids, _kinds, _caps, cmd = line.split("\t", 3)
        for part in cmd.split(" && "):
            out.append(re.sub(r"\s+", " ", part.strip()))
    return out


def norm(c):
    c = c.replace("--bin ", "--example ")
    c = re.sub(r"target/release/(?!examples/)([A-Za-z_][A-Za-z0-9_]*)",
               r"target/release/examples/\1", c)
    c = c.replace('"${BENCH_PYTHON:-python3}"', "$BENCH_PYTHON")
    c = c.replace("${BENCH_PYTHON:-python3}", "$BENCH_PYTHON")
    c = c.replace("python3 examples/bench_verification/sweep.py",
                  "$BENCH_PYTHON examples/bench_verification/sweep.py")
    return c


def main(argv):
    if len(argv) != 2:
        print(__doc__.strip(), file=sys.stderr)
        return 64
    old = [norm(c) for c in old_commands(argv[1])]
    new = [norm(c) for c in planned_commands()]
    missing = [c for c in old if c not in new]
    extra = [c for c in new if c not in old]
    print("%s: %d commands; the collected plan: %d"
          % (argv[1], len(old), len(new)))
    for c in missing:
        print("  - only in", argv[1], ":", c)
    for c in extra:
        print("  + only in the plan:", c)
    if not missing and not extra:
        print("the plan executes exactly that gate set")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
