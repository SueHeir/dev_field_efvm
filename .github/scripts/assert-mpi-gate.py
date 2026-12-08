#!/usr/bin/env python3
"""Anti-rot gate for the MPI-thread-safety fix.

The stack runs at ``MPI_THREAD_SINGLE`` (``grass_mpi`` bootstraps with
``mpi::initialize()``, i.e. plain ``MPI_Init``), so only one thread per process
may be inside MPI. libtest runs the ``#[test]`` functions of one binary
concurrently, so any test *binary* that builds more than one MPI-touching thing
(a GRASS ``App``, which FIELD's ``CommPlugin`` gives an ``MpiCommBackend``, or a
``ForestGrid``, which builds a ``p4est`` over the process communicator) must
serialise them.  Measured, that is not theoretical: before the gate was added,
``field_efvm_solver``'s 7-test lib binary died on 3 of 60 runs on each of two hosts,
inside ``PMPI_Allreduce``.

Rule enforced here, deliberately at file granularity because the ``App`` is
often built in a helper rather than in the test body:

    a test file that (a) declares two or more ``#[test]`` functions and
    (b) mentions, in code rather than in a comment, one of the three ways this
    repo brings a live MPI communicator into existence --- ``CommPlugin``,
    ``FieldDefaultPlugins`` (which bundles it), or ``ForestGrid::new`` (which
    builds a p4est over the process communicator) --- must take
    ``cfd_test_harness::serialize_mpi()`` as the first statement of every one of
    its tests.

``App::new`` deliberately is *not* a marker: ``field_efvm_boundary``'s lib tests build
an ``App`` with only a boundary plugin, never install a comm backend and never
call ``prepare()``, so they make no MPI call and gating them would cost test
parallelism for nothing.  If a fourth way to obtain a communicator appears, add
it to ``MPI_MARKERS`` --- the list is the whole of this check's knowledge.

Single-test binaries are exempt: one test cannot race itself.  Adding a second
test to one of them is exactly the regression this script exists to catch, since
it reintroduces the flake with no other visible change.  That is now an observed
event and not only a predicted one: ``field_efvm_solver``'s ``sod_exact_convergence.rs``
was a one-test binary, hence exempt, until the AUSM+-up goal added two more tests
to it on 2026-12-05.  All three call a ``simulate`` helper that builds a real
``App`` with ``FieldDefaultPlugins``, so the file went from exempt to a 3-test
MPI-touching binary with nothing gated, in a commit about a flux function.  The
exemption is for the arity, never for the file.

The unit at risk is the test *binary*, not the file, and that is why partial
compliance is not partial safety.  ``serialize_mpi()`` is a plain mutex, so it
excludes only the tests that actually take it: one ungated MPI-touching test in a
binary can be inside ``PMPI_Allreduce`` at the same instant as a gated one, and
the flake returns in full while every gated test still looks correct.  That is
not hypothetical either --- it is how this check came to be red on ``main`` for
every worker in the repo (22 violations, 2026-12-05): ``field_efvm_solver``'s lib binary
had ``tests.rs`` fully gated and ``positivity.rs`` not gated at all, in the same
binary.  So the remedy for a violation is the guard, never an exemption, unless
the file provably cannot reach MPI.

Nothing is exempt on those grounds today, and the bar for adding something is the
one ``field_efvm_boundary`` clears: no live communicator is constructed at all.  That
bar was tested against the two files this gate first went red on, and neither
clears it: ``field_efvm_output``'s ``residual.rs`` builds ``App::new()`` +
``FieldDefaultPlugins`` + ``prepare()`` in ``plugin_samples_completed_steps_only``,
and ``field_efvm_solver``'s ``positivity.rs`` does the same in both of its two
end-to-end plugin tests.  Narrowing this rule to exempt either file would
therefore have exempted its MPI-touching tests along with its pure-unit ones,
which is the opposite of what a narrowing is for -- so the guard went on every
test of both files instead.  Reaching
MPI through a *helper* is not an exemption --- ``field_efvm_output``'s ``movie.rs`` builds
its ``App`` in an ``app_with`` helper called from five of its six tests, which is
precisely the case the file-granularity rule above exists to cover.  Note also
that a crate needs no ``mpi_backend`` feature of its own to be at risk:
``field_efvm_output`` has none, but CI's mpi_backend step enables
``field_core/mpi_backend`` workspace-wide and feature unification hands its lib
tests the real ``MpiCommBackend`` regardless.

Run from the repository root; exits 1 and names every offending test on failure.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

MPI_MARKERS = ("CommPlugin", "FieldDefaultPlugins", "ForestGrid::new")
GATE = "cfd_test_harness::serialize_mpi()"

# A `#[test]` attribute, any further attributes (`#[should_panic]`, `#[ignore]`,
# ...), the fn signature, and the first non-blank, non-comment line of the body.
TEST_RE = re.compile(
    r"^[ \t]*#\[test\][ \t]*\n"
    r"(?:[ \t]*#\[[^\n]*\][ \t]*\n)*"
    r"[ \t]*fn[ \t]+(?P<name>\w+)[^\n]*\{[ \t]*\n"
    r"(?P<body>(?:[ \t]*(?://[^\n]*)?\n)*[ \t]*[^\n]*)",
    re.MULTILINE,
)


def strip_line_comments(text: str) -> str:
    """Drop `//`-comments so prose about `CommPlugin` is not read as code.

    Crude but sufficient: a `//` inside a string literal would be stripped too,
    which can only ever make this check *less* strict, and the markers never
    appear in a string literal in this repo.
    """
    return "\n".join(line.split("//", 1)[0] for line in text.splitlines())


def test_files(root: Path) -> list[Path]:
    """Every file that is, or is part of, a test target."""
    found = set()
    for crate in sorted((root / "crates").iterdir()):
        found.update(sorted((crate / "tests").rglob("*.rs")) if (crate / "tests").is_dir() else [])
        src = crate / "src"
        if src.is_dir():
            # Lib-test modules: `#[cfg(test)] mod tests;` lives in its own file.
            found.update(p for p in sorted(src.rglob("*.rs")) if "#[test]" in p.read_text())
    return sorted(found)


def main() -> int:
    root = Path.cwd()
    if not (root / "Cargo.toml").is_file() or not (root / "crates").is_dir():
        print("assert-mpi-gate: run me from the dev_field_efvm repository root", file=sys.stderr)
        return 2

    problems: list[str] = []
    checked = 0
    for path in test_files(root):
        text = path.read_text()
        tests = list(TEST_RE.finditer(text))
        code = strip_line_comments(text)
        if len(tests) < 2 or not any(m in code for m in MPI_MARKERS):
            continue
        checked += 1
        for m in tests:
            if GATE not in m.group("body"):
                line = text[: m.start()].count("\n") + 1
                problems.append(
                    f"{path.relative_to(root)}:{line}: test `{m.group('name')}` does not take "
                    f"`let _mpi = {GATE};` as its first statement, but this binary has "
                    f"{len(tests)} tests and touches MPI"
                )

    if problems:
        print("assert-mpi-gate: FAIL", file=sys.stderr)
        for p in problems:
            print("  " + p, file=sys.stderr)
        print(
            "\nlibtest runs these concurrently and the stack only has MPI_THREAD_SINGLE, so\n"
            "they corrupt OpenMPI's heap on a minority of runs. See\n"
            "crates/cfd_test_harness/src/lib.rs, examples/VERIFICATION.md, and\n"
            ".github/scripts/mpi-thread-flake-repro.sh.",
            file=sys.stderr,
        )
        return 1

    print(f"assert-mpi-gate: OK — {checked} multi-test MPI-touching test file(s), every test gated")
    return 0


if __name__ == "__main__":
    sys.exit(main())
