#!/usr/bin/env python3
"""dev_field_efvm validation index: one registry fragment per benchmark.

Why this exists
---------------
`examples/VALIDATION.md` used to be emitted by `write_index()` inside
`examples/make_validation_plots.py` from a hard-coded list of rows carrying
hard-coded measured numbers -- `Cd 5.6312`, `L1 ... 6.782218e-3`, p4est
`fitted order 0.848`. Two failure modes followed from that, and both had
already happened by 2026-12-05:

1. **A drifted or failing gate stayed green in the committed table.** The
   numbers were string literals in a Python file, so nothing connected them to
   the gate's actual output. The p4est row said 0.848 after the CFL unification
   moved it to 0.846, and the sphere row said 2.5402 after the viscous-energy
   fix moved it to 2.5413.
2. **A benchmark not in the list was silently dropped.** `bench_cfl_consistency`,
   `bench_stokes_first`, `bench_sedov_blast` and `bench_verification` were all
   added to the committed table by hand and were all absent from the generator,
   so the next person to run it would have deleted their rows without a word.

So the list is gone. Each example owns a `bench.toml` fragment in its *own*
directory (the five gates that are cargo tests with no directory own a file
under `validation/rows/`), and the index is assembled from those fragments:

  * adding a benchmark touches only that benchmark's directory;
  * every number a `bench_*` row quotes is read out of that benchmark's
    committed result JSON at generate time, next to the band it is gated
    against, which is itself read out of the same JSON or out of the
    benchmark's own gate script -- never typed into the fragment;
  * a fragment that points at a result file that is not there, at a JSON path
    that is not there, or at a band that is not there, is **fatal**: the
    generator exits non-zero and writes nothing, rather than emitting a row.

This mirrors `tools/registry.py` in FIELD (`cfd-field-per-bench-registries`),
with one deliberate departure. FIELD's generated `INDEX.md` restates no number
at all, on the grounds that "a generated copy of a pass band is a second source
of truth that can silently drift from the one that was measured". That argument
is exactly right about *copies*; it is why the old hard-coded list drifted. It
does not apply to a number read out of the committed result file at generate
time, which is not a second source but a view of the first one. VALIDATION.md
is the index skeptics read, DIRT-style, with a result per row, so the rows keep
their numbers -- and keep them honest by deriving them.

Where the numbers come from
---------------------------
A fragment declares, per number, which committed artefact of its own benchmark
it is read out of:

  * `[row.value.<k>]` with `file` + `path` -- a field of a committed result
    JSON, with `band` (another path), `band_py` (a module-level literal in the
    benchmark's own gate script, read by AST) or `band_re` beside it;
  * `[row.value.<k>]` with `log` + `re` -- a number out of a committed gate
    log, optionally anchored to one `# -- case:` block by `section`. `band_re`
    reads the band from the same log, or from the file `band_log` names (the
    source of a cargo test that prints no band). A gate log
    the benchmark wrote and the repo stores is a result file in the same sense
    its JSON is, and some gates record a number ONLY there, on the same line as
    the band it was gated against;
  * `[row.agg.<k>]` -- total / count / min / max / sum over a list inside a
    result file, with `where` / `where_not` filters and `flatten` for a list of
    lists. "15 of 40 cases break the declared L1 band, all first-order HLLC
    (1.04-1.53x)" is five numbers that are all in `cases`;
  * `[row.count.<k>]` -- how many committed result files match a glob;
  * `[row.gates.<k>]` -- the status of every gate in a committed list, set of files
    or text, and how many there must be (see `resolve_gates`);
  * `[row.check.<k>]` -- a non-numeric gate, by exact equality, from a JSON
    path or a log regex;
  * `[row.quote.<k>]` -- a literal that must appear, byte for byte, in a
    committed file of this benchmark's own. Weakest of the lot, for the few
    claims that are neither a field nor derivable without reimplementing the
    gate; reported separately by `check`.

An empty selection, an absent path, a regex that matches nothing, a regex that
matches two different values, a missing file, or a gated value with no recorded
band is **fatal**: exit 2, nothing written. Only the verdict word has a softer
answer: a gate without a result, or fewer gates than the fragment expects, makes
the row INCOMPLETE (see `resolve_verdict`, the one rule for every row).

Every benchmark has a row, or says why not
------------------------------------------
Three rules, which exist because each of them was broken in turn:

  * a `bench_*` directory with no `bench.toml` is fatal -- that is the silent
    drop this module was written for;
  * a fragment with no `[[row]]` is fatal too, because the first rule is
    satisfied by a file that says nothing;
  * the one escape is `[bench] indexed = false` with a `not_indexed_reason`,
    for a benchmark that is gated and written up in `examples/VERIFICATION.md`
    and has no `validation/manifest.toml` entry, so there is no manifest id for
    a row to claim. `check` PRINTS every such declaration on every run, and the
    two halves are required together: a reason on an indexed fragment is fatal,
    and so is `indexed = false` without one. The escape has to be loud or it is
    just the hole with paperwork.

What this module does NOT check, on purpose: whether the COMMITTED index has a
row twice. That cannot happen while the index is generated and `check` compares
it byte for byte -- but it did happen, five times over for one benchmark, while
`index` was unrunnable for a missing fragment. `ci/assert-no-duplicate-rows.py`
checks that directly, and in `README.md` and `examples/VERIFICATION.md` too,
which are not generated at all.

What is NOT fixed here, on the record
-------------------------------------
Every verdict is read from committed results, and `TestIndexVerdicts` in
test_sweeplib.py breaks those results one by one to prove it.
More rows, `evidence = "transcript"` with a `[row.verdict]`, read the verdict and
the counts of gates and transcribe the numbers beside them. Each transcribed row
names, in `manifest_id`, the `validation/manifest.toml` entry whose `measured` line
records the host and date of its run, and carries a `transcript_note`.
`registry.py check` lists them, and `--require-json` exits non-zero on them. Closing
it means committing the output of those gates, not an index change.

A second, smaller group of seven (`bench_sedov_blast`, `bench_stokes_first`,
`bench_oblique_shock`, `bench_prandtl_meyer`, `bench_riemann_suite`,
`bench_local_time_stepping`, `bench_viscous_analytic`) derives its numbers and
quotes one or more literals from its own write-up for the claims that would
need the gate reimplemented -- a Richardson fit, a PASS/FAIL ledger over 36
points, "pass monotone refinement everywhere". `check` reports those
separately, because a derived row with one quoted sentence is not the same risk
as a row that is typed end to end. (This paragraph named four when there were
already six; `check` prints the real list on every run, so take that over any
count written here.)

Stdlib only, on purpose: this runs in CI, which installs no python packages.
Needs python >= 3.11 for `tomllib`, same as FIELD's `tools/registry.py`. CI
(ubuntu-latest) has 3.12. The Mac minis ship only the system 3.9.6 and no
homebrew python, so there `uv run --no-project --python 3.12 python
tools/registry.py ...` is the way to run it; the generator is a pure text
transform over committed files, so the host it runs on cannot change its
output -- which is the point of the sha256 comparison in the PR.

RE-VERIFIED 2026-12-05 on the dedupe branch (`cfd-efvm-validation-md-dedupe`),
which is the first tree on which `index` runs at all. The earlier record here
quoted sha256 89e33de0... on main @ d642334; that sha is superseded, because
the index on main was never the index the fragments generate -- it had five
bench_sedov_blast rows in it.

linux-x86_64 (x86_64-unknown-linux-gnu, python 3.14.4) and macos-arm64-b
(arm64, python 3.12 via uv) both regenerate
examples/VALIDATION.md to the same sha256, byte-identical to the committed file
and to each other -- which is the point: the generator is a pure text transform
over committed files, so the host cannot change its output. That sha was
59d50f1a81c6866441ea71c6d569508b825e0cd89712a579fb18d03c7d9cedd9 when both
hosts were measured; the final rebase onto main picked up
`bench_ausm_entropy_fix`, which had landed with a fragment and a manifest entry
and NO row in the committed index -- the silent drop again, in the three days
the generator was unrunnable -- so the committed index is now
92fa571db5e08ff469ee901b73f241d0d6bb2cc30a16351e9c16065bcbdabfe3, regenerated
and re-checked on linux-x86_64 only. macos-arm64-a stayed saturated by the rest of
the fleet (active=5/4, then 4/4, for the whole window) and is NOT claimed.
On both hosts, `check` exited 0, `check --require-json` exited 1, and
`tools/registry_selftest.sh` passed all ELEVEN controls (nine fail-loud paths,
now including both halves of the `indexed = false` escape, plus both halves of
the run.sh/manifest membership boundary), every control exiting non-zero and
leaving the index untouched. `ci/assert-no-duplicate-rows.py` and its own two
fixtures passed on both as well, and run against main's pre-fix
examples/VALIDATION.md it reports exactly the seven duplicate rows that were
there.

Three of those controls had ROTTED into passing vacuously and were rewritten in
the same change; the count above is of controls that are known to fail when
they should.

    python3 tools/registry.py index     # regenerate examples/VALIDATION.md
    python3 tools/registry.py check     # fragments resolve + index is fresh
    python3 tools/registry.py check --require-json   # also: no un-derived rows
    bash tools/registry_selftest.sh     # the fail-loud half, by mutation
"""

from __future__ import annotations

import argparse
import ast
import glob
import json
import math
import os
import re
import shlex
import subprocess
import sys
import tomllib

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EXAMPLES = os.path.join(REPO, "examples")
ROWS_DIR = os.path.join(EXAMPLES, "_sweeplib", "rows")
MANIFEST = os.path.join(EXAMPLES, "manifest.toml")
INDEX = os.path.join(EXAMPLES, "VALIDATION.md")

GENERATED_BY = "examples/_sweeplib/registry.py index"

TABLES = ("validations", "verifications", "demos")


class Fatal(Exception):
    """A fragment makes a claim the tree does not back. Never recoverable."""


# ---------------------------------------------------------------------------
# fragment discovery
# ---------------------------------------------------------------------------

def example_dirs() -> list[str]:
    return sorted(
        d for d in os.listdir(EXAMPLES)
        if os.path.isdir(os.path.join(EXAMPLES, d)) and not d.startswith(".")
    )


def load_fragments() -> list[dict]:
    """Every registry fragment, each tagged with the directory it speaks for.

    `_base` is the directory JSON paths and gate scripts resolve against.
    """
    frags = []
    for name in example_dirs():
        path = os.path.join(EXAMPLES, name, "bench.toml")
        if not os.path.exists(path):
            continue
        with open(path, "rb") as fh:
            frag = tomllib.load(fh)
        frag["_path"] = path
        frag["_base"] = os.path.join(EXAMPLES, name)
        frag["_dir"] = name
        declared = frag.get("bench", {}).get("name")
        if declared != name:
            raise Fatal(f"{rel(path)}: [bench] name = {declared!r} but the "
                        f"directory is {name!r}")
        frags.append(frag)
    for path in sorted(glob.glob(os.path.join(ROWS_DIR, "*.toml"))):
        with open(path, "rb") as fh:
            frag = tomllib.load(fh)
        frag["_path"] = path
        frag["_base"] = REPO
        frag["_dir"] = None
        frags.append(frag)
    return frags


def rel(path: str) -> str:
    return os.path.relpath(path, REPO)


def load_manifest() -> tuple[dict, list[str]]:
    """The manifest keyed by id, plus its declaration order.

    validation/manifest.toml stays the reviewer-facing source of truth for
    membership, references, bands and weaknesses. This generator uses it for
    exactly two things: the order rows appear in (so the order is data, not a
    hand-kept list), and the set of entries a row must exist for (so a gate
    cannot be in the manifest and missing from the index).
    """
    with open(MANIFEST, "rb") as fh:
        man = tomllib.load(fh)
    by_id, order = {}, []
    for section in ("validation", "verification", "demo"):
        for entry in man.get(section, []):
            entry["_section"] = section
            by_id[entry["id"]] = entry
            order.append(entry["id"])
    return by_id, order


# ---------------------------------------------------------------------------
# evidence: numbers and bands, read at generate time
# ---------------------------------------------------------------------------

_INDEX_RE = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*)\[(-?\d+)\]$")


def dig(obj, path: str, where: str):
    """Walk a dotted path, with `name[i]` for list elements. Fatal if absent.

    `snapshots[-1].contours[0].rel_error` is the shape these result files want.
    """
    cur = obj
    for part in path.split("."):
        m = _INDEX_RE.match(part)
        if m:
            key, idx = m.group(1), int(m.group(2))
            if not isinstance(cur, dict) or key not in cur:
                raise Fatal(f"{where}: no key {key!r} on the way to {path!r}")
            cur = cur[key]
            if not isinstance(cur, list):
                raise Fatal(f"{where}: {key!r} is not a list in {path!r}")
            if not -len(cur) <= idx < len(cur):
                raise Fatal(f"{where}: {key}[{idx}] out of range "
                            f"(len {len(cur)}) in {path!r}")
            cur = cur[idx]
            continue
        if not isinstance(cur, dict) or part not in cur:
            raise Fatal(f"{where}: no key {part!r} on the way to {path!r}")
        cur = cur[part]
    return cur


_JSON_CACHE: dict[str, object] = {}


def read_json(base: str, name: str, where: str):
    path = os.path.join(base, name)
    if path not in _JSON_CACHE:
        if not os.path.exists(path):
            raise Fatal(f"{where}: no committed result file {rel(path)} -- a row "
                        f"may not quote a number this repo has not committed")
        try:
            with open(path, "rb") as fh:
                _JSON_CACHE[path] = json.load(fh)
        except json.JSONDecodeError as exc:
            raise Fatal(f"{where}: {rel(path)} is not valid JSON: {exc}")
    return _JSON_CACHE[path]


_PY_CACHE: dict[str, dict] = {}


def py_consts(base: str, script: str, where: str) -> dict:
    """Module-level literal assignments in a gate script, by AST.

    Bands for bench_oblique_shock, bench_sedov_blast and bench_stokes_first are
    declared as constants at the top of their own sweep.py ("fixed before the
    first run"), not written into the result JSON. Reading them from there is
    reading the recorded band; retyping them into the fragment would not be.
    """
    path = os.path.join(base, script)
    if path not in _PY_CACHE:
        if not os.path.exists(path):
            raise Fatal(f"{where}: no gate script {rel(path)} to read a band from")
        tree = ast.parse(open(path, encoding="utf-8").read(), filename=path)
        consts = {}
        for node in tree.body:
            if isinstance(node, ast.Assign):
                targets = node.targets
            elif isinstance(node, ast.AnnAssign) and node.value:
                targets = [node.target]
            else:
                continue
            for tgt in targets:
                if isinstance(tgt, ast.Name):
                    val = _literal(node.value)
                    if val is not _NOT_LITERAL:
                        consts[tgt.id] = val
        _PY_CACHE[path] = consts
    return _PY_CACHE[path]


_NOT_LITERAL = object()


def _literal(node):
    """A module-level literal, or `_NOT_LITERAL` if the node is not one.

    `ast.literal_eval` covers every literal form but one that gate scripts in
    this repo actually use: a band table written as `dict(m2_rel=0.010, ...)`
    rather than as `{"m2_rel": 0.010, ...}`. The two are the same declaration to
    a reader, and bench_prandtl_meyer's `MATRIX`/`COARSE` bands are written the
    first way, so without this a fragment could not cite them and would have to
    retype them -- which is the drift this module exists to stop. Only
    `dict(key=<literal>, ...)` is accepted: no positional argument (so
    `dict(MATRIX)` stays unreadable rather than silently resolving to an empty
    table), no `**` unpacking, and every value must itself be a literal.
    """
    try:
        return ast.literal_eval(node)
    except ValueError:
        pass
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == "dict" and not node.args
            and all(kw.arg for kw in node.keywords)):
        out = {}
        for kw in node.keywords:
            val = _literal(kw.value)
            if val is _NOT_LITERAL:
                return _NOT_LITERAL
            out[kw.arg] = val
        return out
    return _NOT_LITERAL


def resolve_py(base: str, spec: str, where: str):
    """`sweep.py:BANDS.G5_energy_drift` or `sweep.py:BAND_SPACE_ORDER.1`."""
    if ":" not in spec:
        raise Fatal(f"{where}: band_py = {spec!r} is not `<script>:<NAME>[.key]`")
    script, dotted = spec.split(":", 1)
    parts = dotted.split(".")
    consts = py_consts(base, script, where)
    if parts[0] not in consts:
        raise Fatal(f"{where}: {script} has no module-level literal {parts[0]!r} "
                    f"-- the recorded band is absent")
    cur = consts[parts[0]]
    for part in parts[1:]:
        if isinstance(cur, (list, tuple)):
            try:
                cur = cur[int(part)]
            except (ValueError, IndexError):
                raise Fatal(f"{where}: {spec!r} cannot index {type(cur).__name__}")
        elif isinstance(cur, dict) and part in cur:
            cur = cur[part]
        else:
            raise Fatal(f"{where}: {spec!r} does not resolve in {script}")
    return cur


def resolve_aggs(row: dict, base: str, where: str) -> dict:
    """Every `[row.agg.<key>]`: count / min / max / sum over a list in a result file.

    A row that says "15 of 40 cases break the declared L1 band, all first-order
    HLLC (1.04-1.53x)" is quoting five numbers that ARE in the committed
    results.json -- as a 40-element list of per-case records. Retyping the
    tally is the drift this generator exists to stop, and re-running the
    benchmark's own gate here would be reimplementing it; aggregating the
    committed list is neither. An empty selection is fatal: "0 of 40 failed"
    and "my filter matched nothing" render identically and mean opposite
    things.
    """
    out = {}
    for key, spec in (row.get("agg") or {}).items():
        w = f"{where}: agg {key!r}"
        for req in ("file", "list", "op"):
            if req not in spec:
                raise Fatal(f"{w}: needs `{req}`")
        doc = read_json(base, spec["file"], w)
        items = dig(doc, spec["list"], f"{w} in {spec['file']}")
        if isinstance(items, dict):
            items = list(items.values())  # gates stored by name
        if not isinstance(items, list):
            raise Fatal(f"{w}: {spec['list']!r} is not a list")
        if "flatten" in spec:
            # cases[].shocks: one record per shock, over every case.
            flat = []
            for it in items:
                inner = dig(it, spec["flatten"], f"{w} in {spec['file']}")
                if not isinstance(inner, list):
                    raise Fatal(f"{w}: `flatten` {spec['flatten']!r} is not a "
                                f"list")
                flat.extend(inner)
            items = flat
        total = len(items)
        if not total:
            raise Fatal(f"{w}: {spec['list']!r} is empty, so there is nothing "
                        f"to aggregate")
        eq = spec.get("where") or {}
        ne = spec.get("where_not") or {}

        def field(it, k):  # "." is the element itself, for a list of words
            return it if k == "." else dig(it, k, f"{w} element")

        sel = [it for it in items
               if all(field(it, k) == v for k, v in eq.items())
               and all(field(it, k) != v for k, v in ne.items())]
        op = spec["op"]
        if op == "total":
            out[key] = total
            continue
        if op == "count":
            if not sel and not spec.get("allow_empty", False):
                raise Fatal(f"{w}: the filter selected none of the {total} "
                            f"elements. A count of 0 reads as evidence that "
                            f"nothing failed; say `allow_empty = true` if that "
                            f"is really what this row claims")
            out[key] = len(sel)
            continue
        if op not in ("min", "max", "sum"):
            raise Fatal(f"{w}: op = {op!r} (total | count | min | max | sum)")
        if "field" not in spec:
            raise Fatal(f"{w}: op = {op!r} needs `field`")
        if not sel:
            raise Fatal(f"{w}: the filter selected none of the {total} "
                        f"elements, so {op}({spec['field']}) does not exist")
        vals = []
        for it in sel:
            v = dig(it, spec["field"], f"{w} element")
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise Fatal(f"{w}: {spec['field']!r} is {v!r}, not a number")
            vals.append(v)
        out[key] = {"min": min, "max": max, "sum": sum}[op](vals) \
            * spec.get("scale", 1.0)
    return out


_TEXT_CACHE: dict[str, str] = {}


def read_text(base: str, name: str, where: str) -> str:
    path = os.path.join(base, name)
    if path not in _TEXT_CACHE:
        if not os.path.exists(path):
            raise Fatal(f"{where}: no committed result file {rel(path)} -- a row "
                        f"may not quote a number this repo has not committed")
        _TEXT_CACHE[path] = open(path, encoding="utf-8").read()
    return _TEXT_CACHE[path]


# A gate log written by the benchmark itself is a committed result file in the
# same sense its results.json is: the gate printed it, the repo stores it, and
# re-running the gate overwrites it. Several benchmarks (bench_local_time_stepping
# is the first) record their numbers and their bands ONLY there, side by side on
# the same line -- "field agreement: ... = 4.243e-10 ... (band 1.0e-3)". Reading
# both out of that line is reading the evidence; retyping either into the
# fragment is the drift this generator exists to stop. The regex is anchored on
# the gate's own labels, so a gate that stops printing the quantity, or renames
# it, is a non-zero exit rather than a stale number.
_SECTION_MARK = "\n# \u2500\u2500 "


def log_slice(text: str, section: str, spec_where: str) -> str:
    """The one `# -- case: ...` block of a multi-case gate log.

    One gate log holds every case, and "field agreement:" appears once per case,
    so a fragment MUST say which block it means or the read is ambiguous. An
    ambiguous read is a Fatal below, not a silent first match.
    """
    i = text.find(section)
    if i < 0:
        raise Fatal(f"{spec_where}: the log has no section containing "
                    f"{section!r} -- the block this row reads is gone")
    if text.find(section, i + len(section)) >= 0:
        raise Fatal(f"{spec_where}: {section!r} marks more than one block, so "
                    f"which one this row reads is ambiguous")
    j = text.find(_SECTION_MARK, i + len(section))
    return text[i:] if j < 0 else text[i:j]


def log_capture(base: str, spec: dict, key: str, where: str) -> str:
    """Group 1 of `re` inside `log`, which must resolve to exactly one value.

    Every match must agree. A regex that matches two different numbers is a
    fragment that does not say which it means, and renders whichever comes
    first -- the same class of bug as a hard-coded literal, so it is fatal.
    """
    for req in ("log", key):
        if req not in spec:
            raise Fatal(f"{where}: a log read needs both `log` and `{key}`")
    text = read_text(base, spec["log"], where)
    if "section" in spec:
        text = log_slice(text, spec["section"], where)
    try:
        hits = re.findall(spec[key], text)
    except re.error as exc:
        raise Fatal(f"{where}: `{key}` is not a regex: {exc}")
    if not hits:
        raise Fatal(f"{where}: {spec[key]!r} matches nothing in "
                    f"{spec['log']} -- the recorded number is absent, so the "
                    f"row is not emitted")
    got = {h if isinstance(h, str) else h[0] for h in hits}
    if len(got) != 1:
        raise Fatal(f"{where}: {spec[key]!r} matches {len(got)} different "
                    f"values {sorted(got)} in {spec['log']} -- anchor it with a "
                    f"`section` or a tighter pattern")
    return got.pop()


def log_number(base: str, spec: dict, key: str, where: str) -> float:
    text = log_capture(base, spec, key, where)
    try:
        return float(text)
    except ValueError:
        raise Fatal(f"{where}: {spec[key]!r} captured {text!r}, which is not a "
                    f"number")


def resolve_checks(row: dict, base: str, where: str) -> tuple[dict, list]:
    """Every `[row.check.<key>]`: a non-numeric gate, by exact equality.

    `positivity_violation = null` and `stop_reason = "fixed_step_budget"` are
    real declared gates that are not numbers; they count toward the row's
    `n_gated` / `n_in_band` like any other.
    """
    out, gates = {}, []
    for key, spec in (row.get("check") or {}).items():
        w = f"{where}: check {key!r}"
        if ("equals" in spec) == ("same_as" in spec):
            raise Fatal(f"{w}: needs one of `equals` or `same_as`")
        if "log" in spec:
            # Same contract against a gate log: group 1 of `re`, which must
            # resolve to one value, compared to `equals` as text.
            got = log_capture(base, spec, "re", w)
        elif "file" in spec and "path" in spec:
            doc = read_json(base, spec["file"], w)
            got = dig(doc, spec["path"], f"{w} in {spec['file']}")
        else:
            raise Fatal(f"{w}: needs either `file` + `path` (JSON) or "
                        f"`log` + `re` (gate log)")
        if "same_as" in spec:
            # The same quantity in another log, for example at another rank count.
            other = spec["same_as"]
            want = log_capture(base, other, "re", f"{w}: same_as")
        else:
            want = spec["equals"]
        if want == "@null":
            ok = got is None
        else:
            ok = got == want
        # Neither the wanted value nor a statement that the gate failed.
        unknown = got is None or got != got or (
            status_of(want) in ("PASS", "FAIL") and status_of(got) not in ("PASS", "FAIL"))
        out[key] = spec.get("pass_text", "clean") if ok else \
            spec.get("fail_text", "VIOLATED")
        if spec.get("gated", True):
            gates.append((key, "PASS" if ok else "UNKNOWN" if unknown else "FAIL"))
    return out, gates


def resolve_values(row: dict, base: str, where: str) -> tuple[dict, list]:
    """Every `[row.value.<key>]` -> a number, and `<key>.band` -> its band.

    A value declared `gated = true` (the default) MUST produce a band. That is
    the second half of the fail-loud contract: a row may not quote a gated
    number without quoting what it was gated against.
    """
    out: dict[str, object] = {}
    gates: list[tuple[str, bool]] = []
    for key, spec in (row.get("value") or {}).items():
        w = f"{where}: value {key!r}"
        if "log" in spec:
            val = log_number(base, spec, "re", w)
            src_name = spec["log"]
        elif "file" in spec and "path" in spec:
            doc = read_json(base, spec["file"], w)
            val = dig(doc, spec["path"], f"{w} in {spec['file']}")
            src_name = spec["file"]
        else:
            raise Fatal(f"{w}: needs either `file` + `path` (a committed result "
                        f"JSON) or `log` + `re` (a committed gate log)")
        broken = None
        if isinstance(val, bool) or not isinstance(val, (int, float)):
            if not spec.get("gated", True):
                raise Fatal(f"{w}: {src_name} gives {val!r}, not a number")
            broken, val = "UNKNOWN" if val is None else "BROKEN", float("nan")
        elif not math.isfinite(val):
            broken = "BROKEN"
        if "relative_to" in spec:
            # The relative difference from the same quantity in another result file.
            other = read_json(base, spec["relative_to"], w)
            other = dig(other, spec["path"], f"{w} in {spec['relative_to']}")
            val = abs(val - other) / abs(other)
        # `offset` then `abs` then `scale`: enough to turn a stored ratio into
        # the deviation the row quotes (theta/theta_exact -> |ratio - 1|) or a
        # stored fraction into a percentage, without the fragment carrying a
        # second, hand-computed copy of the number.
        scale = spec.get("scale", 1.0)
        val = val + spec.get("offset", 0.0)
        if spec.get("abs", False):
            val = abs(val)
        val = val * scale
        out[key] = val
        gated = spec.get("gated", True)
        band = None
        if "band" in spec:
            if "file" not in spec:
                raise Fatal(f"{w}: `band` is a path into `file`, which this "
                            f"value does not have -- use `band_re` for a log")
            band = dig(read_json(base, spec["file"], w), spec["band"],
                       f"{w}: band in {spec['file']}")
        elif "band_re" in spec:
            # The band read out of the same gate log, normally out of the same
            # line as the value: "... = 4.243e-10 ... (band 1.0e-3)".
            # `band_log` is for a test that prints no band: its own source.
            band = log_number(base, dict(spec, re=spec["band_re"],
                                         log=spec.get("band_log", spec["log"])),
                              "re", f"{w}: band")
        elif "band_py" in spec:
            band = resolve_py(base, spec["band_py"], w)
        if gated and band is None:
            raise Fatal(f"{w}: gated, but no `band` or `band_py` -- the recorded "
                        f"PASS band is absent, so the row is not emitted")
        if band is not None:
            if isinstance(band, bool) or not isinstance(band, (int, float)):
                raise Fatal(f"{w}: band resolves to {band!r}, not a number")
            # `scale` turned a stored fraction into the percentage the row
            # quotes, so it has to be applied to the band BEFORE the comparison
            # as well as before rendering -- comparing a scaled value against an
            # unscaled band recorded bench_oblique_shock as a FAIL (rho2/rho1
            # 0.038 % read against 0.02 rather than 2 %) when all seven of its
            # JSON-recorded bands pass.
            band = band * scale
            out[f"{key}.band"] = band
            # `center` is for a band stated as a deviation from a design value
            # ("order 1.0 +/- 0.2"); without it the comparison would be against
            # zero and would read as a failure for every passing order. A STRING
            # `center` is a path into the same result file, for the benchmarks
            # that record their band as the interval [lo, hi] rather than as a
            # centre and a tolerance: without this, expressing such a band here
            # means retyping its midpoint into the fragment, which is exactly the
            # second source of truth this generator exists to remove.
            # `scale` has already been applied to `val` and to `band`, so it has
            # to be applied to a resolved centre too or the comparison is made in
            # two different units.
            center = spec.get("center", 0.0)
            if isinstance(center, str):
                if "file" not in spec:
                    raise Fatal(f"{w}: `center` is a path into `file`, which "
                                f"this value does not have -- give a number")
                center = dig(read_json(base, spec["file"], w), center,
                             f"{w}: center in {spec['file']}")
                if isinstance(center, bool) or not isinstance(center, (int, float)):
                    raise Fatal(f"{w}: center resolves to {center!r}, not a "
                                f"number")
                center = center * scale
            ok = in_band(val - center, band, spec.get("cmp", "abs_le"))
            out[f"{key}.in_band"] = ok
            if gated:
                gates.append((key, broken or ("PASS" if ok else "FAIL")))
    return out, gates


def in_band(val: float, band: float, cmp: str) -> bool:
    if cmp == "abs_le":
        return abs(val) <= band
    if cmp == "le":
        return val <= band
    if cmp == "ge":
        return val >= band
    raise Fatal(f"unknown cmp {cmp!r} (abs_le | le | ge)")


def resolve_consts(row: dict, base: str, where: str) -> dict:
    """Every `[row.const.<key>]`: a band or design value from the gate script.

    Same AST read as `band_py`, for the cases where the recorded band is what
    the row quotes directly (`band [2.70, 3.30]`) rather than the bound on a
    number quoted beside it.
    """
    out = {}
    for key, spec in (row.get("const") or {}).items():
        w = f"{where}: const {key!r}"
        if "py" not in spec:
            raise Fatal(f"{w}: needs `py`")
        val = resolve_py(base, spec["py"], w)
        if isinstance(val, bool) or not isinstance(val, (int, float)):
            raise Fatal(f"{w}: {spec['py']} is {val!r}, not a number")
        out[key] = val * spec.get("scale", 1.0)
    return out


def resolve_counts(row: dict, base: str, where: str) -> dict:
    """Every `[row.count.<key>]`: how many committed result files match.

    `glob` must match at least one file -- a count over an empty glob would
    silently render 0 and look like evidence.
    """
    out = {}
    for key, spec in (row.get("count") or {}).items():
        w = f"{where}: count {key!r}"
        pattern = spec.get("glob")
        if not pattern:
            raise Fatal(f"{w}: needs `glob`")
        paths = sorted(glob.glob(os.path.join(base, pattern)))
        if not paths:
            raise Fatal(f"{w}: glob {pattern!r} matched no committed result file")
        # Which committed cases are *gated* is sometimes knowledge in the gate
        # script rather than a flag in the JSON (bench_carbuncle's two duct
        # diagnostics). Excluding them by name is declarative and checkable;
        # inferring it would not be.
        excluded = spec.get("exclude") or []
        if excluded and not spec.get("exclude_reason"):
            raise Fatal(f"{w}: `exclude` needs an `exclude_reason`")
        for name in excluded:
            if not os.path.exists(os.path.join(base, name)):
                raise Fatal(f"{w}: excludes {name!r}, which is not in the tree")
        keep = [p for p in paths
                if os.path.relpath(p, base) not in excluded]
        if not keep:
            raise Fatal(f"{w}: `exclude` removed every matching file")
        where_eq = spec.get("where") or {}
        where_ne = spec.get("where_not") or {}
        if not where_eq and not where_ne:
            # An unfiltered count is "how many of these result files did the
            # gate commit", which does not need the files parsed -- and must
            # not, because some gates record their per-case output as CSV.
            out[key] = len(keep)
            continue
        n = 0
        for path in keep:
            doc = read_json(base, os.path.relpath(path, base), w)
            if all(dig(doc, k, f"{w} in {rel(path)}") == v
                   for k, v in where_eq.items()) and \
               all(dig(doc, k, f"{w} in {rel(path)}") != v
                   for k, v in where_ne.items()):
                n += 1
        out[key] = n
    return out


# What a result file may say about a gate. Every other word is UNKNOWN.
STATUS = {"PASS": "PASS", "OK": "PASS", "TRUE": "PASS",
          "FAIL": "FAIL", "FAILED": "FAIL", "FALSE": "FAIL",
          "WITHHELD": "WITHHELD", "N/A": "N/A", "NA": "N/A", "DIAGNOSTIC": "N/A"}


def status_of(value, words: dict | None = None) -> str:
    if isinstance(value, str):
        value = (words or {}).get(value, value)
    if isinstance(value, bool):
        return "PASS" if value else "FAIL"
    return STATUS.get(value.strip().upper(), "UNKNOWN") if isinstance(value, str) else "UNKNOWN"


def resolve_gates(row: dict, base: str, where: str) -> tuple[dict, list]:
    """Every `[row.gates.<key>]`: the name and status of each gate in committed results.

    `file` or `glob` (with `exclude` as in `resolve_counts`) names the results, and one
    of these finds the gates in each file:

      * `list` + `status`: a list (or dict) of gates and the path of the status in each,
        "." for a list of words; `flatten` and `where` as in `resolve_aggs`. The name is
        the key in a dict, or the fields in `name`;
      * `re`: every match is a gate and group 1 its status, or the group `status`, with
        the groups `name`, `name2`, ... as its name;
      * `counts`: the paths of numbers of gates in a JSON, by status;
      * a `re` with groups named PASS, FAIL, WITHHELD or NA: the same in a text;
      * `status` alone: one status per file, which gives the name;
      * nothing: one gate per file, which is that the file is there and not empty.

    `words` translates words that are not in STATUS. `expect` is the number of gates.
    `same_as` replaces it for numbers that count the gates of other blocks once more:
    they add no gate, but they must agree.

    The row can show `<key>.pass`, `.fail`, `.withheld`, `.na` and `.total`. A file that
    is missing or cannot be read has no gates, so the number is not the expected one.
    """
    blocks, gates = {}, []
    for key, spec in (row.get("gates") or {}).items():
        w = f"{where}: gates {key!r}"
        if (isinstance(spec.get("expect"), int) == ("same_as" in spec)
                or ("file" in spec) == ("glob" in spec)):
            raise Fatal(f"{w}: needs one of `expect` or `same_as`, and one of `file` or `glob`")
        if spec.get("exclude") and not spec.get("exclude_reason"):
            raise Fatal(f"{w}: `exclude` needs an `exclude_reason`")
        names = [spec["file"]] if "file" in spec else [
            n for n in (os.path.relpath(p, base)
                        for p in sorted(glob.glob(os.path.join(base, spec["glob"]))))
            if n not in spec.get("exclude", [])]
        found = []
        for name in names:
            stem = os.path.splitext(os.path.basename(name))[0]
            try:
                for gate, status in file_gates(base, name, spec, w):
                    parts = [stem] if "glob" in spec else []
                    found.append((" ".join(parts + ([gate] if gate else [])), status))
            except Fatal:
                found.append((stem, "UNKNOWN"))
        blocks[key] = found
        if "same_as" in spec:
            continue
        gates += [(key, name, status) for name, status in found]
        if len(found) != spec["expect"]:
            gates.append((key, "number of gates", "UNKNOWN"))
    out = {}
    for key, found in blocks.items():
        said = [status for _, status in found]
        for word in ("PASS", "FAIL", "WITHHELD", "N/A"):
            out[f"{key}.{word.lower().replace('/', '')}"] = said.count(word)
        out[f"{key}.total"] = len(said)
    for key, spec in (row.get("gates") or {}).items():
        if "same_as" not in spec:
            continue
        said = [status for _, status in blocks[key]]
        real = [status for other in spec["same_as"] for _, status in blocks[other]]
        if said.count("FAIL") > real.count("FAIL"):
            gates.append((key, "number of failed gates", "FAIL"))
        elif "UNKNOWN" in said or not said or any(
                said.count(word) != real.count(word) for word in counted(spec)):
            gates.append((key, "number of gates", "UNKNOWN"))
    return out, gates


def counted(spec: dict) -> set:
    """The statuses for which a `[row.gates.<key>]` gives a number."""
    return {status_of(word) for word in spec.get("counts") or re.compile(spec["re"]).groupindex}


def file_gates(base: str, name: str, spec: dict, where: str) -> list[tuple[str, str]]:
    """The name and status of the gates that one result file holds."""
    words = spec.get("words")

    def several(counts: dict) -> list[tuple[str, str]]:
        found = []
        for word, n in counts.items():
            if isinstance(n, str) and n.isdigit():
                n = int(n)
            good = isinstance(n, int) and not isinstance(n, bool) and 0 <= n < 10**6
            found += [("", status_of(word))] * n if good else [("", "UNKNOWN")]
        return found

    if "re" in spec:
        text, pattern = read_text(base, name, where), re.compile(spec["re"], re.M)
        groups = pattern.groupindex
        if groups and "status" not in groups:
            return [s for m in pattern.finditer(text) for s in several(m.groupdict())]
        return [(" ".join(" ".join(m[g] for g in groups if g != "status").split()),
                 status_of(m["status" if groups else 1], words)) for m in pattern.finditer(text)]
    if not name.endswith(".json"):
        return [("", "PASS" if read_text(base, name, where).strip() else "UNKNOWN")]
    doc = read_json(base, name, where)
    if "counts" in spec:
        return several({word: dig(doc, path, where) for word, path in spec["counts"].items()})
    if "list" not in spec:
        return [("", status_of(dig(doc, spec["status"], where), words) if "status" in spec
                 else "PASS" if doc else "UNKNOWN")]

    def named(items) -> list:
        if isinstance(items, dict):
            return list(items.items())
        if not isinstance(items, list):
            raise Fatal(f"{where}: {spec['list']!r} is not a list")
        return [(" ".join(str(it[f]) for f in spec.get("name", [])
                          if isinstance(it, dict) and f in it), it) for it in items]

    items = named(dig(doc, spec["list"], where))
    if "flatten" in spec:
        items = [(f"{outer} {inner}".strip(), it) for outer, whole in items
                 for inner, it in named(dig(whole, spec["flatten"], where))]
    found = []
    for gate, it in items:
        try:
            if all(dig(it, k, where) == v for k, v in spec.get("where", {}).items()):
                found.append((gate, status_of(it if spec["status"] == "." else
                                              dig(it, spec["status"], where), words)))
        except Fatal:
            found.append((gate, "UNKNOWN"))
    return found


def resolve_quotes(row: dict, base: str, where: str) -> dict:
    """Every `[row.quote.<key>]`: a literal this benchmark's own write-up contains.

    Some numbers in a row are neither a field of a result file nor derivable
    without reimplementing the benchmark's gate -- a PASS/FAIL tally over 36
    points, a Richardson fit across a committed ladder. Retyping those into the
    fragment would be the drift this whole generator exists to stop. A quote is
    the next best thing that is still checkable: the literal must appear, byte
    for byte, in a committed file of this benchmark's own (its README, where
    the full ledger lives). If the write-up is revised and the literal goes
    away, the generator stops instead of quietly keeping the old number.

    It is weaker evidence than a JSON read and is deliberately labelled as
    such: `registry.py check --require-json` counts a row with quotes as not
    JSON-backed.
    """
    out = {}
    for key, spec in (row.get("quote") or {}).items():
        w = f"{where}: quote {key!r}"
        for req in ("file", "text"):
            if req not in spec:
                raise Fatal(f"{w}: needs `{req}`")
        path = os.path.join(base, spec["file"])
        if path not in _TEXT_CACHE:
            if not os.path.exists(path):
                raise Fatal(f"{w}: no committed file {rel(path)} to quote from")
            _TEXT_CACHE[path] = open(path, encoding="utf-8").read()
        if spec["text"] not in _TEXT_CACHE[path]:
            raise Fatal(f"{w}: {rel(path)} does not contain {spec['text']!r} -- "
                        f"the write-up this row quotes has moved on, so the row "
                        f"is not emitted")
        out[key] = spec["text"]
    return out


def resolve_verdict(row: dict, base: str, gates: list, where: str) -> str:
    """The row's word, by one rule for every row, from the status of every gate it reads.

    The gates are the gated values and checks, every `[row.gates.<key>]`, and the overall
    verdict that the benchmark stored, if `[row.verdict]` names one (`file` + `path`, or
    `log` + `re`):

      1. `fail` ("FAIL") if a gate failed or a gated value is outside its band or not
         a finite number, unless the row declares that failure;
      2. else INCOMPLETE if a gate is missing, null or has an unknown status, or if more
         gates are WITHHELD than `withheld` declares, or not graded than `ungraded`;
      3. else the recorded word: `pass` ("PASS"), or `all_withheld` if no gate passed.

    `[row.misses]` is for a benchmark whose result is that some gates fail. It names each
    of them: `value`, `check` or the key of a `[row.gates.<key>]`, with the names of its
    failed gates, and `verdict = true` if the stored overall verdict is a failure. If
    exactly these fail, the recorded word is `declared`. With another failure, or with one
    of these repaired and others left, it is `fail` ("FAIL, not as declared"). A value that
    is not a finite number is never a declared miss.

    A file or number that the row's text itself needs is not a matter of the word: without
    it there is no row, and the generator stops.

    `text` + `reason` is a typed word, for a result that no committed file states.
    """
    spec = row.get("verdict")
    if spec is None or "{verdict}" not in row["result"]:
        raise Fatal(f"{where}: a row that reads results needs a [row.verdict] and shows "
                    f"{{verdict}}")
    if "text" in spec:
        if not spec.get("reason"):
            raise Fatal(f"{where}: a typed verdict needs a `reason`")
        return spec["text"]
    if not isinstance(spec.get("withheld"), int):
        raise Fatal(f"{where}: [row.verdict] needs `withheld`, the number of WITHHELD "
                    f"gates that is accepted")
    misses = {(source, name) for source, names in row.get("misses", {}).items()
              for name in ([source] if names is True else names)}
    if bool(misses) != ("declared" in spec):
        raise Fatal(f"{where}: [row.misses] and the word `declared` need each other")
    if "file" in spec:
        doc = read_json(base, spec["file"], where)
        gates = gates + [("verdict", "verdict", status_of(
            dig(doc, spec["path"], f"{where}: verdict")))]
    elif "log" in spec:
        gates = gates + [("verdict", "verdict", status_of(
            log_capture(base, spec, "re", f"{where}: verdict")))]
    if not gates:
        raise Fatal(f"{where}: the row reads no gate, so nothing supplies its verdict")
    found = [status for _, _, status in gates]
    failures = [(source, name) for source, name, status in gates if status == "FAIL"]
    passed = spec.get("pass", "PASS")
    bold = "**{}**" if spec.get("declared", passed).startswith("**") else "{}"
    fail = spec.get("fail", bold.format("FAIL, not as declared") if misses else "FAIL")
    # Two gates of one name cannot be told apart, so a second one is no declared miss.
    if ("BROKEN" in found or not misses.issuperset(failures)
            or len(failures) != len(set(failures))):
        return fail
    if ("UNKNOWN" in found or found.count("WITHHELD") > spec["withheld"]
            or found.count("N/A") > spec.get("ungraded", 0)):
        return bold.format("INCOMPLETE")
    if failures:
        return spec["declared"] if misses == set(failures) else fail
    if "PASS" not in found:
        return spec.get("all_withheld", "WITHHELD")
    return passed


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------

_TOKEN = re.compile(r"\{([A-Za-z_][A-Za-z0-9_.]*)(?::([^}]*))?\}")


def render(template: str, values: dict, where: str) -> str:
    def sub(m):
        name, fmt = m.group(1), m.group(2)
        if name not in values:
            raise Fatal(f"{where}: template names {{{name}}}, which no value, "
                        f"count or verdict in this fragment produces")
        val = values[name]
        if fmt and fmt.startswith("~"):
            return trim_exp(val, fmt[1:], where)
        if fmt:
            return format(val, fmt)
        return str(val)
    text = _TOKEN.sub(sub, template)
    # A bare `|` ends the cell in GitHub-flavoured markdown. The hand-written
    # bench_stokes_first row carried `|theta/theta_exact - 1|` unescaped, which
    # silently truncated that cell when GitHub rendered it; escaping here is the
    # fix, and is why that row's diff shows backslashes.
    return re.sub(r"(?<!\\)\|", r"\\|", text)


def trim_exp(val: float, fmt: str, where: str) -> str:
    """`{x:~.2e}` -> `4.86e-1`, not `4.86e-01`.

    A `~` prefix means "this python format, then drop the exponent's zero
    padding".

    The committed table writes exponents without the zero padding python's
    `e` format insists on, and this generator has to reproduce the committed
    text exactly or the diff stops meaning anything.
    """
    try:
        text = format(val, fmt)
    except ValueError:
        raise Fatal(f"{where}: `~{fmt}` is not a format python understands")
    return re.sub(r"e([+-])0*(\d)", lambda m: "e" + ("-" if m.group(1) == "-"
                                                     else "") + m.group(2), text)


def row_text(frag: dict, row: dict, man_by_id: dict) -> tuple[str, bool]:
    """One row's `result` cell, and whether it is JSON-backed."""
    where = f"{rel(frag['_path'])} row {row.get('manifest_id', '?')!r}"
    evidence = row.get("evidence")
    # A transcribed row may still read its verdict and its counts from the results.
    reads = any(row.get(k) for k in ("verdict", "value", "check", "agg", "count", "gates"))
    if evidence == "json" or (evidence == "transcript" and reads):
        if evidence == "transcript" and not row.get("transcript_note"):
            raise Fatal(f"{where}: evidence = \"transcript\" needs a `transcript_note`")
        values, gates = resolve_values(row, frag["_base"], where)
        checks, check_gates = resolve_checks(row, frag["_base"], where)
        values.update(checks)
        counts = resolve_counts(row, frag["_base"], where)
        counts.update(resolve_aggs(row, frag["_base"], where))
        gate_counts, in_blocks = resolve_gates(row, frag["_base"], where)
        counts.update(gate_counts)
        counts.update(resolve_consts(row, frag["_base"], where))
        counts.update(resolve_quotes(row, frag["_base"], where))
        clash = set(counts) & set(values)
        if clash:
            raise Fatal(f"{where}: {sorted(clash)} is declared as both a value "
                        f"and a count")
        values.update(counts)
        # `gates` comes from resolve_values, which appends only values declared
        # `gated` (the default). Scanning for `.in_band` keys instead counted a
        # value explicitly marked `gated = false` that carries a band for
        # display -- bench_sedov_blast's per-level contour errors, whose band
        # gates their fitted ORDER and not each value.
        listed = [("value", *gate) for gate in gates] + [("check", *gate) for gate in check_gates]
        gates += check_gates
        # Namespaced so they cannot collide with a fragment's own keys.
        values["gates.total"] = len(gates)
        values["gates.in_band"] = sum(1 for _, status in gates if status == "PASS")
        if "result" not in row:
            raise Fatal(f"{where}: evidence = \"json\" needs a `result` template")
        verdict = resolve_verdict(row, frag["_base"], listed + in_blocks, where)
        values["verdict"] = render(verdict, values, where)
        return (render(row["result"], values, where),
                evidence == "json" and not row.get("quote"))
    if evidence == "transcript":
        if not row.get("result"):
            raise Fatal(f"{where}: evidence = \"transcript\" needs `result`")
        if not row.get("transcript_note"):
            raise Fatal(f"{where}: evidence = \"transcript\" needs a "
                        f"`transcript_note` saying where the number came from")
        mid = row.get("manifest_id")
        if mid and mid in man_by_id and not man_by_id[mid].get("measured"):
            raise Fatal(f"{where}: manifest entry {mid!r} records no `measured` "
                        f"line, so there is no transcript to point at")
        return row["result"], False
    if evidence == "none":
        # demos: they compare against nothing, so there is no number to source.
        return row.get("result", ""), False
    raise Fatal(f"{where}: evidence = {evidence!r} "
                f"(json | transcript | none)")


def collect_rows(frags: list[dict], man_by_id: dict, man_order: list[str]):
    """Every row, ordered by validation/manifest.toml's declaration order."""
    rows, transcripts = [], []
    seen: dict[str, str] = {}
    for frag in frags:
        for row in frag.get("row", []):
            where = rel(frag["_path"])
            mid = row.get("manifest_id")
            if not mid:
                raise Fatal(f"{where}: every [[row]] needs a `manifest_id`")
            if mid not in man_by_id:
                raise Fatal(f"{where}: manifest_id {mid!r} is not an entry in "
                            f"validation/manifest.toml")
            if mid in seen:
                raise Fatal(f"{where}: manifest_id {mid!r} is already claimed by "
                            f"{seen[mid]}")
            seen[mid] = where
            # One row may report several manifest entries -- bench_verification
            # is one row over three gates inside one binary. Those entries are
            # claimed here so the "declared but not indexed" check still fires
            # for anything genuinely missing.
            for also in row.get("covers", []):
                if also not in man_by_id:
                    raise Fatal(f"{where}: covers {also!r}, which is not an "
                                f"entry in validation/manifest.toml")
                if also in seen:
                    raise Fatal(f"{where}: covers {also!r}, already claimed by "
                                f"{seen[also]}")
                seen[also] = where
            table = row.get("table")
            if table not in TABLES:
                raise Fatal(f"{where}: table = {table!r} {TABLES}")
            for col in ("label", "col2", "col3"):
                if not row.get(col):
                    raise Fatal(f"{where}: row {mid!r} needs `{col}`")
            text, backed = row_text(frag, row, man_by_id)
            if not backed and row.get("evidence") == "transcript":
                transcripts.append(("transcribed", mid, where,
                                    row.get("transcript_note")))
            elif not backed and row.get("evidence") == "json":
                transcripts.append(("quoted", mid, where, f"Derived from this "
                                    f"benchmark's own committed result files, "
                                    f"except {sorted(row['quote'])}, which are "
                                    f"literals checked to be present in its "
                                    f"write-up -- see resolve_quotes()"))
            rows.append({
                "mid": mid, "table": table, "order": man_order.index(mid),
                "label": row["label"], "col2": row["col2"], "col3": row["col3"],
                "result": text,
            })
    missing = [m for m in man_order if m not in seen]
    if missing:
        raise Fatal("validation/manifest.toml declares gates with no registry "
                    "row, so the index would silently drop them: "
                    + ", ".join(missing))
    rows.sort(key=lambda r: r["order"])
    return rows, transcripts


HEADERS = {
    "validations": ("case", "evidence tier", "mode", "result"),
    "verifications": ("case", "what it pins", "mode", "result"),
    "demos": ("case", "what it shows", "why it is not a validation", ""),
}


def render_index(rows: list[dict]) -> str:
    lines = [
        "# dev_field_efvm Validation Examples",
        "",
        f"<!-- GENERATED FILE. Do not edit by hand: run `python3 {GENERATED_BY}`.",
        "     One `examples/<case>/bench.toml` fragment per example (plus",
        "     `examples/_sweeplib/rows/*.toml` for the gates that are cargo tests with no",
        "     example directory) is the source. Every number a `bench_*` row",
        "     quotes is read, at generate time, out of that benchmark's own",
        "     committed result file -- its result JSON or the gate log it",
        "     wrote -- beside the band it is gated against; a fragment that",
        "     points at a missing file, path, pattern or band is a non-zero",
        "     exit, not a row. Row order is examples/manifest.toml's",
        "     declaration order. -->",
        "",
        "Status of every top-level example and gate, decided from what the code "
        "actually checks. The declarative source of truth — references, bands, "
        "measured values and known weaknesses — is "
        "[`examples/manifest.toml`](manifest.toml); "
        "[`examples/ci_validation.py`](ci_validation.py) runs the set (`smoke` by "
        "default, `full` for the heavy, MPI and p4est gates).",
        "",
        "Following DIRT's split: a **validation** compares against something this "
        "repo did not produce, a **verification** is a real gate but only against "
        "the code itself, and a **demo** compares against nothing and gates "
        "nothing. The numerical/software verification gates — free-stream "
        "preservation, discrete conservation, MPI rank-count invariance — are "
        "written up at length, with evidence tier, pass band and weakness per "
        "entry, in [`VERIFICATION.md`](VERIFICATION.md).",
        "",
        "Software/harness verification — evidence that a green CI run means "
        "something, rather than evidence about the physics — lives in "
        "[`VERIFICATION.md`](VERIFICATION.md).",
        "",
        "Adding a benchmark means adding `examples/<case>/bench.toml` and nothing "
        "else: no row in this file, no entry in a list in a generator. See "
        "[`_sweeplib/registry.py`](_sweeplib/registry.py) for the fragment schema "
        "and for which rows are still hand-transcribed rather than read from a "
        "committed result file.",
        "",
    ]
    titles = {
        "validations": "## Validations",
        "verifications": "## Verifications (self-consistency, not physical validation)",
        "demos": "## Demos (not validations)",
    }
    for table in TABLES:
        group = [r for r in rows if r["table"] == table]
        if not group:
            continue
        head = HEADERS[table]
        ncol = 4 if table != "demos" else 3
        lines += [titles[table], ""]
        lines.append("| " + " | ".join(head[:ncol]) + " |")
        lines.append("|" + "---|" * ncol)
        for r in group:
            cells = [r["label"], r["col2"], r["col3"]]
            if ncol == 4:
                cells.append(r["result"])
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# the run.sh / manifest membership boundary
# ---------------------------------------------------------------------------

RUN_SH = os.path.join(EXAMPLES, "ci_validation.py")

_COUNT_LINE = re.compile(
    r"grep -c '\^run_by_run_sh = false' examples/manifest\.toml\s*#\s*->\s*(\d+)")


def check_skips() -> list[str]:
    """`run_by_run_sh = false` is the one flag that can hide a gate.

    Both validation/manifest.toml and validation/run.sh carry a prose paragraph
    naming the entries run.sh does not run, and a line stating how many there
    are. That prose went stale three times in a row -- "the ONLY entry" with
    three flagged, then two conflicting copies claiming FOUR and two, then
    "FIVE" one commit before bench_local_time_stepping brought the sixth -- so
    the fourth attempt is this: the number both files state must equal the
    number of flagged entries, and every flagged id must be named in run.sh.
    A reader of either comment is then reading something CI re-derives.
    """
    errors = []
    man_text = open(MANIFEST, encoding="utf-8").read()
    flagged = []
    current = None
    for line in man_text.splitlines():
        m = re.match(r'^id = "([^"]+)"', line)
        if m:
            current = m.group(1)
        elif line.startswith("run_by_run_sh = false"):
            flagged.append(current)
    actual = len(flagged)
    if None in flagged:
        errors.append("validation/manifest.toml has a `run_by_run_sh = false` "
                      "before any `id =`")
    for path in (MANIFEST, RUN_SH):
        text = open(path, encoding="utf-8").read()
        stated = _COUNT_LINE.findall(text)
        if not stated:
            errors.append(f"{rel(path)}: no `grep -c '^run_by_run_sh = false' "
                          f"examples/manifest.toml   # -> N` line, so its "
                          f"membership paragraph states a count nothing checks")
            continue
        for s in set(stated):
            if int(s) != actual:
                errors.append(f"{rel(path)}: says {s} entries carry "
                              f"`run_by_run_sh = false`, but "
                              f"examples/manifest.toml has {actual} "
                              f"({', '.join(x for x in flagged if x)})")
    run_text = open(RUN_SH, encoding="utf-8").read()
    for mid in flagged:
        if mid and mid not in run_text:
            errors.append(f"examples/ci_validation.py never names {mid!r}, which the "
                          f"manifest flags `run_by_run_sh = false` -- ci_validation.py "
                          f"must record the absence from its own side")
    return errors


def cargo_targets() -> tuple[dict, dict]:
    """Workspace packages (name -> directory) and examples (name -> directory)."""
    root = tomllib.load(open(os.path.join(REPO, "Cargo.toml"), "rb"))
    packages = {root["package"]["name"]: REPO}
    for path in glob.glob(os.path.join(REPO, "crates", "*", "Cargo.toml")):
        name = tomllib.load(open(path, "rb"))["package"]["name"]
        packages[name] = os.path.dirname(path)
    examples = {e["name"]: os.path.dirname(os.path.join(REPO, e["path"]))
                for e in root["example"]}
    return packages, examples


def script_strings(path: str) -> set:
    """The string constants of a Python script, or the quoted words of Rust sources.

    A script that imports `sweeplib` also takes the flags of that module.
    """
    if path.endswith(".py"):
        tree = ast.parse(open(path, encoding="utf-8").read())
        found = {n.value for n in ast.walk(tree)
                 if isinstance(n, ast.Constant) and isinstance(n.value, str)}
        if any(isinstance(n, ast.Import) and n.names[0].name == "sweeplib"
               or isinstance(n, ast.ImportFrom) and n.module == "sweeplib"
               for n in ast.walk(tree)):
            found |= script_strings(os.path.join(EXAMPLES, "_sweeplib", "sweeplib.py"))
        return found
    text = "".join(open(f, encoding="utf-8").read()
                   for f in glob.glob(os.path.join(path, "*.rs")))
    return set(re.findall(r'"([^"\n]*)"', text))


def command_errors(command: str, packages: dict, examples: dict) -> list[str]:
    """Files, cargo targets and flags that a shell command names but the tree lacks.

    Checks `cargo` with -p, --example and --test, Python and shell scripts, and binaries
    under target/release/examples. Knows no flags of a shell script, and skips every other
    program.
    """
    lexer = shlex.shlex(command, posix=True, punctuation_chars=";&|")
    lexer.whitespace_split = True
    errors, part = [], []
    for word in [*lexer, ";"]:
        if word.strip(";&|"):
            joined = re.fullmatch(r"(--(?:package|example|test))=(.+)", word)
            part += joined.groups() if joined else [word.removeprefix("./")]
            continue
        named = {flag: value for flag, value in zip(part, part[1:])
                 if flag in ("-p", "--package", "--example", "--test")
                 } if "cargo" in part else {}
        package = named.get("-p", named.get("--package"))
        if package and package not in packages:
            errors.append(f"no package {package!r}")
        elif "--test" in named and not any(
                os.path.exists(os.path.join(packages[p], "tests", named["--test"] + ".rs"))
                for p in ([package] if package else packages)):
            errors.append(f"no test {named['--test']!r} in {package or 'any package'}")
        example, flags, source = named.get("--example"), [], None
        if example and "--" in part:
            flags = part[part.index("--") + 1:]
        for i, item in enumerate(part):
            if item.startswith("target/release/examples/"):
                example, flags = os.path.basename(item), part[i + 1:]
            elif item.endswith(".py"):
                source, flags = os.path.join(REPO, item), part[i + 1:]
                if not os.path.exists(source):
                    errors.append(f"no file {item}")
                    flags = []
                # Python's argument parser adds --help itself.
                flags = [f for f in flags if f != "--help"]
                break
            elif item.endswith(".sh"):
                if not os.path.exists(os.path.join(REPO, item)):
                    errors.append(f"no file {item}")
                flags = []
                break
        if example and example not in examples:
            errors.append(f"no example {example!r}")
            flags = []
        flags = [f.split("=")[0] for f in flags if f.startswith("--")]
        if flags:
            known = script_strings(source or examples[example])
            errors += [f"{os.path.relpath(source, REPO) if source else example} "
                       f"has no flag {f}" for f in flags if f not in known]
        part = []
    return errors


def check_commands(entries: dict) -> list[str]:
    """Every registered command must name files, cargo targets and flags that exist."""
    packages, examples = cargo_targets()
    commands = [(f"examples/manifest.toml: {mid}.{key}", entry[key])
                for mid, entry in entries.items()
                for key in ("command", "regenerate") if key in entry]
    skipped = py_consts(EXAMPLES, "ci_validation.py", "examples/ci_validation.py")
    for mid, reason in skipped["DOCUMENTED_EXCLUSIONS"].items():
        for command in re.findall(r"examples/\S+\.py(?: --[\w-]+)*", reason):
            commands.append((f"examples/ci_validation.py: {mid}", command))
    return [f"{where}: {error}" for where, command in commands
            for error in command_errors(command, packages, examples)]


def used_crates(example: str, packages: dict) -> list[str]:
    """The workspace crates that an example's sources name, with their dependencies."""
    text = "".join(open(f, encoding="utf-8").read()
                   for f in glob.glob(os.path.join(EXAMPLES, example, "*.rs")))
    todo, used = [p for p in packages if re.search(rf"\b{p}\b", text)], set()
    while todo:
        crate = todo.pop()
        if crate in used or packages[crate] == REPO:
            continue
        used.add(crate)
        manifest = tomllib.load(open(os.path.join(packages[crate], "Cargo.toml"), "rb"))
        todo += [d for d in manifest.get("dependencies", {}) if d in packages]
    return sorted(used)


def git(*args: str) -> str | None:
    """Output of a git command in this repository, or None if it fails."""
    done = subprocess.run(["git", "-C", REPO, *args], capture_output=True, text=True)
    return done.stdout.strip() if done.returncode == 0 else None


def code_changed(old: str, new: str, path: str) -> bool:
    """Whether `path` differs in more than blank lines and lines that are only a comment.

    A changed string, such as a message, counts: it cannot be told from code safely.
    """
    diff = git("diff", "--unified=0", "--no-color", old, new, "--", path)
    if diff is None:
        return True
    lines = [line[1:].strip() for line in diff.splitlines()
             if line[:1] in "+-" and not re.match(r"(\+\+\+|---) ", line)]
    return any(line and not line.startswith("//") for line in lines)


def locked_revisions(commit: str) -> dict:
    """The FIELD and GRASS revisions in Cargo.lock at `commit`; empty if it is unreadable."""
    lock = git("show", f"{commit}:Cargo.lock") or ""
    return {repo.upper(): revision[:7] for repo, revision in
            re.findall(r'"git\+[^"#]*/(field|grass)(?:\.git)?[?#][^"#]*#?([0-9a-f]{40})"', lock)}


def report_freshness(entries: dict) -> list[str]:
    """Print which records that CI skips are older than the crates, FIELD or GRASS they use.

    Only a missing `solver_commit` is an error. An old record is a warning, most changed
    first: it may still be right. Commits from before the crates were renamed do not count.
    """
    packages, _ = cargo_targets()
    present = locked_revisions("HEAD")
    errors, stale, fresh, unknown = [], [], [], []
    for mid, entry in entries.items():
        if entry.get("run_by_run_sh") is not False:
            continue
        commit = entry.get("solver_commit")
        if not commit:
            errors.append(f"examples/manifest.toml: {mid} is not run by CI and has no "
                          f"`solver_commit`: give the commit that made the record, or "
                          f"\"unknown\"")
        elif commit == "unknown":
            unknown.append(mid)
        else:
            crates = used_crates(entry["example"], packages)
            sources = [os.path.join(rel(packages[c]), "src") for c in crates]
            log = git("log", "--format=%h", f"{commit}..HEAD", "--", *sources)
            if log is None:
                unknown.append(f"{mid} ({commit} is not in this clone)")
                continue
            changed = [(c, d) for c, d in zip(crates, sources)
                       if code_changed(commit, "HEAD", d)]
            why = []
            if changed:
                log = git("log", "--format=%h", f"{commit}..HEAD", "--",
                          *(d for _, d in changed)) or ""
                why.append(f"{', '.join(c for c, _ in changed)} changed "
                           f"(at least {len(log.split())} commits)")
            recorded = locked_revisions(commit)
            for repo in ("FIELD", "GRASS"):
                was, now = recorded.get(repo), present.get(repo)
                if not was or not now:
                    why.append(f"{repo} revision unknown")
                elif was != now:
                    why.append(f"{repo} went from {was} to {now}")
            if why:
                stale.append((len(log.split()) if changed else 0, mid, commit, why))
            else:
                fresh.append(mid)
    print(f"\nRecords that CI does not run: {len(fresh)} made with the present code, "
          f"{len(stale)} with other ones, {len(unknown)} with an unknown commit.")
    for _, mid, commit, why in sorted(stale, reverse=True):
        print(f"  WARNING {mid}: since {commit}, {'; '.join(why)}")
    if unknown:
        print(f"  WARNING unknown: {', '.join(unknown)}")
    return errors


def unindexed(frags: list[dict]) -> list[tuple[str, str]]:
    """Benchmarks that DECLARE they have no row here, each with its reason.

    A `bench_*` directory with no row in this index is normally the silent drop
    this generator exists to prevent, so it is fatal. There is one real case it
    would otherwise make unrepresentable: a benchmark that is gated and written
    up in `examples/VERIFICATION.md` but has no `validation/manifest.toml`
    entry yet, and so has no manifest id for a row to claim. For those a
    fragment may say

        [bench]
        name = "bench_x"
        indexed = false
        not_indexed_reason = "..."

    and the absence becomes a DECLARED, reasoned, printed fact instead of a
    hole. Both keys are required together: `indexed = false` with no reason is
    fatal, so this cannot be used to quietly park a benchmark. `check` prints
    the list on every run, which is the whole point -- the escape is loud.
    """
    out = []
    for frag in frags:
        bench = frag.get("bench", {})
        if bench.get("indexed", True):
            if "not_indexed_reason" in bench:
                raise Fatal(f"{rel(frag['_path'])}: has a "
                            f"`not_indexed_reason` but is still indexed -- "
                            f"drop one or the other")
            # The hole this closes: a fragment EXISTS, so the "bench_* with no
            # fragment" check above is satisfied, but it declares no row, so the
            # benchmark is absent from the index anyway and nothing says so.
            # That is the same silent drop by a different route.
            if not frag.get("row"):
                raise Fatal(f"{rel(frag['_path'])}: declares no [[row]] and "
                            f"does not say `indexed = false` with a "
                            f"`not_indexed_reason`, so this benchmark would be "
                            f"absent from the index with nothing recording why")
            continue
        if frag.get("row"):
            raise Fatal(f"{rel(frag['_path'])}: `indexed = false` but it also "
                        f"declares {len(frag['row'])} [[row]], which would be "
                        f"emitted -- the two contradict each other")
        reason = bench.get("not_indexed_reason")
        if not reason:
            raise Fatal(f"{rel(frag['_path'])}: `indexed = false` needs a "
                        f"`not_indexed_reason`; an undeclared absence from the "
                        f"index is the silent drop this generator prevents")
        out.append((bench.get("name") or rel(frag["_path"]), reason))
    return out


def build() -> tuple[str, list, list]:
    man_by_id, man_order = load_manifest()
    frags = load_fragments()
    bench_dirs = [d for d in example_dirs() if d.startswith("bench_")]
    for d in bench_dirs:
        if not os.path.exists(os.path.join(EXAMPLES, d, "bench.toml")):
            raise Fatal(f"examples/{d}/ is a benchmark with no bench.toml "
                        f"registry fragment, so the index would not know it "
                        f"exists")
    absent = unindexed(frags)
    rows, transcripts = collect_rows(frags, man_by_id, man_order)
    return render_index(rows), transcripts, absent


def cmd_index(args) -> int:
    text, transcripts, absent = build()
    with open(INDEX, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"wrote {rel(INDEX)}")
    report_unindexed(absent)
    report_transcripts(transcripts)
    if args.require_json and transcripts:
        print(f"FAILED: {len(transcripts)} rows are not backed by a committed "
              f"result file", file=sys.stderr)
        return 1
    return 0


def report_transcripts(transcripts) -> None:
    """The remaining work, in two groups, because they are not the same gap.

    A row whose numbers are all typed is a different risk from a row that
    derives its numbers and quotes one sentence of its own write-up. Reporting
    one count over both read as if 21 rows were hand-typed when 17 are.
    """
    if not transcripts:
        return
    groups = (
        ("transcribed", "rows are hand-transcribed (no committed result file "
                        "to read their numbers from)"),
        ("quoted", "rows derive their numbers but quote a literal from their "
                   "own write-up"),
    )
    for kind, headline in groups:
        group = [t for t in transcripts if t[0] == kind]
        if not group:
            continue
        print(f"\n{len(group)} {headline}:")
        for _, mid, where, note in group:
            print(f"  * {mid:38s} {where}\n      {note}")


def report_unindexed(absent) -> None:
    """The declared absences, printed on every run so they stay visible."""
    if not absent:
        return
    print(f"\n{len(absent)} benchmark(s) DECLARE they have no row in "
          f"{rel(INDEX)}:")
    for name, reason in absent:
        print(f"  * {name}\n      {reason}")


def cmd_check(args) -> int:
    text, transcripts, absent = build()
    errors = []
    if not os.path.exists(INDEX):
        errors.append(f"{rel(INDEX)} does not exist")
    elif open(INDEX, encoding="utf-8").read() != text:
        errors.append(f"{rel(INDEX)} is stale: regenerate with "
                      f"`python3 {GENERATED_BY}`")
    errors += check_skips()
    entries, _ = load_manifest()
    errors += check_commands(entries)
    report_unindexed(absent)
    report_transcripts(transcripts)
    errors += report_freshness(entries)
    if args.require_json and transcripts:
        errors.append(f"{len(transcripts)} rows are not backed by a committed "
                      f"result file")
    if errors:
        print("\nregistry check FAILED:", file=sys.stderr)
        for e in errors:
            print("  * " + e, file=sys.stderr)
        return 1
    print("\nregistry check OK")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("index", cmd_index), ("check", cmd_check)):
        p = sub.add_parser(name)
        p.add_argument("--require-json", action="store_true",
                       help="treat a hand-transcribed row as an error")
        p.set_defaults(fn=fn)
    args = ap.parse_args()
    try:
        return args.fn(args)
    except Fatal as exc:
        print("FATAL: " + str(exc), file=sys.stderr)
        print("\nNothing was written. A registry fragment claims evidence this "
              "tree does not contain; fix the fragment or commit the result "
              "file. The index never invents a number.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
