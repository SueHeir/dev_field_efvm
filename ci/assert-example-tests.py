#!/usr/bin/env python3
"""Every `#[test]` under examples/ must belong to a target cargo will RUN.

Why this exists. The example binaries used to be `[[bin]]` targets listed one
by one in the root Cargo.toml -- the list four approved PRs conflicted on in ten
minutes on 2026-12-05. They are cargo EXAMPLE targets now, auto-discovered from
`examples/<dir>/main.rs`, so adding a benchmark needs no edit to that file.

One asymmetry comes with the move: a `[[bin]]` defaults to `test = true` and an
`[[example]]` defaults to `test = false`. So an example that carries its own
`#[test]`s is compiled by `cargo test` and its tests are never RUN -- silently,
with no warning and a green run. Two benchmarks are in that position today
(bench_prandtl_meyer, 16 tests; bench_oblique_shock, 12), and both declare
`test = true` explicitly.

This script fails the build if any file under examples/ contains `#[test]` and
the target that compiles it does not say `test = true`. It reads
`cargo metadata`, so it sees the targets cargo actually resolved, including the
auto-discovered ones -- not a second hand-kept list, which is the thing this
whole restructure is removing.

    cargo metadata --format-version 1 --no-deps | python3 -I ci/assert-example-tests.py

Stdlib only; runs in CI, which installs no python packages.
"""

import json
import os
import re
import sys

TEST_RE = re.compile(r"^\s*#\[test\]", re.M)


def main() -> int:
    meta = json.load(sys.stdin)
    root = meta.get("workspace_root") or os.getcwd()

    # Every .rs file under examples/ that declares at least one #[test].
    with_tests = {}
    ex_dir = os.path.join(root, "examples")
    for dirpath, _dirs, files in os.walk(ex_dir):
        for f in files:
            if not f.endswith(".rs"):
                continue
            p = os.path.join(dirpath, f)
            with open(p, encoding="utf-8") as fh:
                n = len(TEST_RE.findall(fh.read()))
            if n:
                with_tests[os.path.relpath(p, root)] = n

    # The example targets cargo resolved, and whether it will RUN their tests.
    targets = []
    for pkg in meta.get("packages", []):
        for t in pkg.get("targets", []):
            if "example" not in t.get("kind", []):
                continue
            targets.append({
                "name": t["name"],
                "src": os.path.relpath(t["src_path"], root),
                "test": bool(t.get("test", False)),
            })

    errors = []
    # A file belongs to the target whose src_path is itself, or -- for a module
    # like pm.rs next to main.rs -- to the target rooted in the same directory.
    for rel, n in sorted(with_tests.items()):
        owners = [t for t in targets if t["src"] == rel]
        if not owners:
            d = os.path.dirname(rel)
            owners = [t for t in targets if os.path.dirname(t["src"]) == d]
        if not owners:
            errors.append(
                "%s declares %d #[test](s) but cargo resolved no example target "
                "for it, so nothing compiles those tests at all" % (rel, n))
            continue
        untested = [t["name"] for t in owners if not t["test"]]
        if untested:
            errors.append(
                "%s declares %d #[test](s), but the example target(s) %s that "
                "compile it do not set `test = true`. A cargo example defaults "
                "to test = false (a [[bin]] defaulted to true), so `cargo test` "
                "would build these tests and never run them. Either add "
                "`test = true` to that [[example]] block in the root Cargo.toml "
                "or move the tested logic into a crate under crates/."
                % (rel, n, ", ".join(sorted(untested))))

    if errors:
        sys.stderr.write("assert-example-tests: FAILED\n")
        for e in errors:
            sys.stderr.write("  * %s\n" % e)
        return 1
    print("assert-example-tests: OK -- %d examples/ file(s) with #[test], "
          "every one in a target cargo runs (%d example targets total)"
          % (len(with_tests), len(targets)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
