#!/usr/bin/env python3
"""Collect the per-bench gate declarations into the plan validation/run.sh runs.

WHY THIS EXISTS. Until 2026-12-05 the validation set lived in one file,
validation/manifest.toml, and every new benchmark appended to it -- as it also
appended to validation/run.sh, examples/VALIDATION.md and the root Cargo.toml.
With ~24 agents working the same repo that made the SECOND approved PR of any
pair conflict on files neither PR had any real disagreement about (four approved
PRs were thrown back in ten minutes on 2026-12-05). The fix is ownership: a gate
is declared in the registry fragment of the directory that owns it, and
everything shared is DERIVED from those fragments instead of being edited
alongside them.

    examples/<case>/bench.toml   a gate an example or benchmark owns
    validation/rows/<id>.toml    a gate that is a cargo test with no examples/
                                 directory of its own
    validation/manifest.toml     the [set] block and the RULES; no entries

Those are the same files tools/registry.py reads to generate
examples/VALIDATION.md, so a gate is declared ONCE and both the index and the
harness follow from that declaration. This script is the harness half:

    plan MODE        the run plan for validation/run.sh (MODE = smoke | full),
                     one record per distinct command, in run order
    notrun MODE      the gates in MODE that declare `run_by_run_sh = false`,
                     with their recorded outcome, so run.sh REPORTS their
                     absence by name instead of a comment claiming it
    json             the merged set, as JSON, on stdout
    check            validate every fragment and self-test the fallback parser

WHY A SECOND SCRIPT, next to tools/registry.py. The division is by python
version, not by taste. registry.py generates the index from committed result
JSON, runs in CI and on demand, and needs 3.11+ for tomllib. This script runs
INSIDE validation/run.sh, which has to work on the Mac minis -- they ship only
the macOS system python 3.9 and no homebrew python -- so it carries a small
strict parser for the TOML subset the gate entries use, and `check` asserts that
parser agrees with tomllib wherever tomllib exists. The parser raises on
anything it does not recognise inside an entry: a fragment this script cannot
read is a hard error, never a silently dropped gate.

The registry fragments also carry registry.py's own `[bench]` and `[[row]]`
tables, which use TOML this parser deliberately does not implement (dotted
sub-tables, literal multi-line strings). It SKIPS those tables whole --
consuming their multi-line values, so a bracket inside one can never be
mistaken for a table header -- and reads only `[[validation]]`,
`[[verification]]` and `[[demo]]`.
"""

import glob
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FRAGMENT_GLOBS = ("examples/*/bench.toml", "validation/rows/*.toml")
SET_FILE = "validation/manifest.toml"
KINDS = ("validation", "verification", "demo")

# Capabilities a gate may require of the host. run.sh probes exactly these.
CAPABILITIES = ("mpirun", "p4est")


