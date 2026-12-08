#!/usr/bin/env python3
"""Assert exactly one copy of GRASS and one of FIELD in the resolved dep graph.

Reads `cargo metadata` JSON on stdin and fails if any crate whose name starts
with `grass_` or `field_` resolves to more than one distinct (version, source).

Why `cargo metadata` and not a grep over Cargo.lock. The lock is a *file*; the
graph is what cargo actually builds. They diverge in the two cases that matter
here:

  * A `[patch]` in `.cargo/config.toml` -- the local-dev workflow this repo's
    README recommends -- redirects a git source to a path checkout. `cargo
    metadata` shows the patched graph; a committed-lock grep shows the state
    before the patch.
  * Feature-gated deps. `field_p4est` and `grass_mpi` only enter the build
    graph under `mpi_backend`, so the invariant has to be checked per feature
    set. This script is run twice in CI for exactly that reason.

It is also name-list-free. The previous guard hard-coded nine crate names,
which rots in both directions: `grass_multi` was already in the graph and
unguarded, and a crate renamed upstream would make the guard fail with a count
of zero -- a false red, which is how a guard gets weakened instead of fixed.
Here the set of crates is discovered from the graph.

Exit 0 = invariant holds; exit 1 = a duplicate (the E0308 ScheduleSet wall);
exit 2 = the graph has no GRASS/FIELD at all, which means the check is not
actually looking at what it thinks it is.
"""
import json
import sys
from collections import defaultdict

PREFIXES = ("grass_", "field_")


def main() -> int:
    try:
        meta = json.load(sys.stdin)
    except json.JSONDecodeError as exc:
        print(f"error: stdin is not valid `cargo metadata` JSON: {exc}", file=sys.stderr)
        return 2

    label = sys.argv[1] if len(sys.argv) > 1 else "dependency graph"

    # name -> set of (version, source). `source` is None for a path/patched
    # crate, which is itself a legitimate single copy; two *distinct* sources
    # under one name is the fault we are hunting.
    copies: dict[str, set] = defaultdict(set)
    for pkg in meta.get("packages", []):
        name = pkg["name"]
        if name.startswith(PREFIXES):
            copies[name].add((pkg["version"], pkg.get("source") or f"path+{pkg['manifest_path']}"))

    if not copies:
        print(f"error: no grass_*/field_* crates in the {label}; guard is not inspecting the real graph", file=sys.stderr)
        return 2

    duplicates = {n: srcs for n, srcs in copies.items() if len(srcs) > 1}

    for name in sorted(copies):
        srcs = copies[name]
        mark = "DUPLICATE" if len(srcs) > 1 else "ok"
        print(f"  {mark:9s} {name:18s} {len(srcs)} copy/copies")
        if len(srcs) > 1:
            for version, source in sorted(srcs):
                print(f"              - {version} {source}")

    print(f"{len(copies)} GRASS/FIELD crates in the {label}")

    if duplicates:
        names = ", ".join(sorted(duplicates))
        print(
            f"::error::{len(duplicates)} GRASS/FIELD crate(s) appear more than once "
            f"in the {label}: {names}. Two copies give two distinct "
            f"MeshScheduleSet/ScheduleSet/CommBackend types that share a name and "
            f"do not unify -- a wall of E0308 'expected trait `grass_mpi::CommBackend`, "
            f"found trait `CommBackend`'. See README 'Pinning FIELD And GRASS'.",
            file=sys.stderr,
        )
        return 1

    print(f"OK: exactly one GRASS and one FIELD in the {label}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
