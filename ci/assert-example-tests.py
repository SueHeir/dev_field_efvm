#!/usr/bin/env python3
"""Every `#[test]` under examples/ must belong to a target cargo will RUN.

Why this exists. The example binaries used to be `[[bin]]` targets listed one
by one in the root Cargo.toml -- the list four approved PRs conflicted on in ten
minutes on 2026-12-05. They are cargo EXAMPLE targets now, auto-discovered from
`examples/<dir>/main.rs`, so adding a benchmark needs no edit to that file.

One asymmetry comes with the move: a `[[bin]]` defaults to `test = true` and an
`[[example]]` defaults to `test = false`. So an example that carries its own
`#[test]`s is compiled by `cargo test` and its tests are never RUN -- silently,
with no warning and a green run. Three benchmarks are in that position today
(bench_prandtl_meyer, bench_oblique_shock and bench_mms_viscous_operator), and
all three declare `test = true` explicitly.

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
# The root Cargo.toml's own header states how many `[[example]]` blocks the
# closed set has, as a one-liner the reader can run. That number went stale the
# first time the set changed, so it is derived here instead -- the same
# discipline validation/manifest.toml's skip count is under.
COUNT_RE = re.compile(r"grep -c '\^\\\[\\\[example\\\]\\\]' Cargo\.toml\s+# -> (\d+)")
BLOCK_RE = re.compile(r"^\[\[example\]\]", re.M)


def check_closed_set(root: str) -> list:
    """The count in Cargo.toml's header must equal the blocks in the file.

    A new `[[example]]` block is a shared-file edit -- the thing this
    restructure exists to remove -- so when one is genuinely necessary (a second
    entry point in one directory, or an example carrying its own `#[test]`s) the
    author has to update the stated count in the same commit, which puts the
    growth of the set in front of a reviewer instead of past them.
    """
    path = os.path.join(root, "Cargo.toml")
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    actual = len(BLOCK_RE.findall(text))
    stated = COUNT_RE.findall(text)
    if not stated:
        return ["Cargo.toml no longer states the size of the closed "
                "[[example]] set (the `grep -c ... # -> N` line in its header). "
                "Restore it: the count is what makes the set's growth visible."]
    bad = [n for n in stated if int(n) != actual]
    if bad:
        return ["Cargo.toml says the closed [[example]] set has %s block(s), "
                "but it has %d. If you added one, say why in its comment and "
                "fix the count; if you can reach the same target through "
                "`examples/<dir>/main.rs` (or an argv subcommand), the block "
                "should not be there at all -- see CONTRIBUTING.md section 1."
                % (" / ".join(bad), actual)]
    return []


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

    errors = check_closed_set(root)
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
          "every one in a target cargo runs (%d example targets total, of "
          "which %d are declared in the root Cargo.toml and the rest "
          "auto-discovered)"
          % (len(with_tests), len(targets),
             len(BLOCK_RE.findall(
                 open(os.path.join(root, "Cargo.toml"),
                      encoding="utf-8").read()))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
