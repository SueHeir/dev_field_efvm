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
under `validation/rows/`), and the index is assembled from those fragments.
Since 2026-12-05 that fragment carries the gate's `[[validation]]` /
`[[verification]]` / `[[demo]]` ENTRY as well as its `[[row]]`, so a benchmark
is declared once, in one file, in its own directory:
`validation/manifest.toml` keeps the rules and no entries, and
`validation/collect.py` builds `validation/run.sh`'s plan out of the same
fragments this generator reads. The index properties below are unchanged:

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
    log, optionally anchored to one `# -- case:` block by `section`. A gate log
    the benchmark wrote and the repo stores is a result file in the same sense
    its JSON is, and some gates record a number ONLY there, on the same line as
    the band it was gated against;
  * `[row.agg.<k>]` -- total / count / min / max / sum over a list inside a
    result file, with `where` / `where_not` filters and `flatten` for a list of
    lists. "15 of 40 cases break the declared L1 band, all first-order HLLC
    (1.04-1.53x)" is five numbers that are all in `cases`;
  * `[row.count.<k>]` -- how many committed result files match a glob;
  * `[row.check.<k>]` -- a non-numeric gate, by exact equality, from a JSON
    path or a log regex;
  * `[row.quote.<k>]` -- a literal that must appear, byte for byte, in a
    committed file of this benchmark's own. Weakest of the lot, for the few
    claims that are neither a field nor derivable without reimplementing the
    gate; reported separately by `check`.

An empty selection, an absent path, a regex that matches nothing, a regex that
matches two different values, a missing file, or a gated value with no recorded
band is **fatal**: exit 2, nothing written.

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
Seventeen rows still carry their result text verbatim, `evidence =
"transcript"`, because the gate prints its numbers to stdout and the repo
stores nothing: every `cargo test` gate (the five under `validation/rows/`),
the IBM cases `cylinder_drag_validation`, `sphere_drag_validation`,
`sphere_drag_resolved`, `dkt_sedimentation`, `isentropic_vortex`,
`periodic_advected_pulse`, `poisson_mms`, `restart_determinism`,
`p4est_multirank`, `bench_blast_waves`, `bench_billig_standoff` and
`bench_verification`. Each names, in `manifest_id`, the gate
entry -- in that same fragment -- whose `measured` line records the host and
date of the run it came from,
and each must carry a `transcript_note` saying so -- so they are transcribed,
not invented, but they can still drift. `registry.py check` lists them, and
`--require-json` exits non-zero on them, so the remaining work is a report
rather than a secret. Closing it means re-running those gates and committing
their output, which is a sweep, not an index change.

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

elizabeth-hpc (x86_64-unknown-linux-gnu, python 3.14.4) and mini-2
(Elizabeths-Mac-Mini-2, arm64, python 3.12 via uv) both regenerate
examples/VALIDATION.md to the same sha256, byte-identical to the committed file
and to each other -- which is the point: the generator is a pure text transform
over committed files, so the host cannot change its output. That sha was
59d50f1a81c6866441ea71c6d569508b825e0cd89712a579fb18d03c7d9cedd9 when both
hosts were measured; the final rebase onto main picked up
`bench_ausm_entropy_fix`, which had landed with a fragment and a manifest entry
and NO row in the committed index -- the silent drop again, in the three days
the generator was unrunnable -- so the committed index is now
92fa571db5e08ff469ee901b73f241d0d6bb2cc30a16351e9c16065bcbdabfe3, regenerated
and re-checked on elizabeth-hpc only. mini-1 stayed saturated by the rest of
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

SUPERSEDED, 2026-12-05 (third pass): both figures above are of an earlier tree.
On the tree this docstring is in -- `origin/main` @ 961035e merged, three more
benchmarks rebased onto the convention -- the committed indexes are
examples/VALIDATION.md sha256
0a5fac84ad603c6ec196cb143adfc539ec56698a0180eb12cc7cb11cbc77b3cc and
examples/VERIFICATION.md sha256
011c81ebe2d993b50a2a1f6d84424f454746daaaf1e30a312b6f99a1dbc3c796, measured on
elizabeth-hpc (x86_64-unknown-linux-gnu, python 3.14.4). `check` exits 0,
`check --require-json` exits 1 (17 transcribed + 7 quoted rows, listed by name),
and `tools/registry_selftest.sh` now has **SEVENTEEN** controls -- main's two
`indexed = false` halves merged with this branch's three `[[doc]]` controls and
three skip-count controls -- every one of which exits non-zero and leaves BOTH
indexes byte-identical. A second host is NOT claimed for the generator here:
the Macs ran the build, the test suite and the smoke set instead, which is where
the wall clock went.

TWO generated indexes since 2026-12-05. `examples/VALIDATION.md` is the table of
gates above. `examples/VERIFICATION.md` is the second one, and it is a different
shape for a reason: verification evidence is long-form PROSE and prose cannot be
derived from a result file, so instead of being summarised it is SPLIT -- each
write-up lives in the directory that owns the evidence it is about and declares
itself with a `[[doc]]` block in that directory's fragment, and the index is
generated from those declarations. See `load_docs` / `render_verify_index`. The
shared copy had already been damaged by two benchmarks editing it at once: it
carried two concatenated `# dev_field_efvm ... Verification` titles when the
split was made. A crate can own a page too (`crates/<name>/bench.toml`), which
is why `load_fragments` reads `crates/*/bench.toml` as well.

An earlier version of this file recorded a Mac verification of its own output
(both minis, python 3.12 via uv, byte-identical index at a stated sha256). That
claim was true of the tree it was written against and is NOT restated here: this
tree merges 60 commits of main, two further benchmarks and the second index, so
the sha256 it quoted no longer exists. What was re-run for THIS tree is recorded
in the PR, not here, so that a stale provenance paragraph cannot outlive the
numbers it describes.

    python3 tools/registry.py index     # regenerate BOTH indexes
    python3 tools/registry.py check     # fragments resolve + both are fresh
    python3 tools/registry.py check --require-json   # also: no un-derived rows
    bash tools/registry_selftest.sh     # the fail-loud half, by mutation:
                                        # 14 negative controls, every one of
                                        # which must exit non-zero and leave
                                        # both indexes byte-identical
"""

from __future__ import annotations

import argparse
import ast
import glob
import json
import os
import re
import sys
import tomllib

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLES = os.path.join(REPO, "examples")
ROWS_DIR = os.path.join(REPO, "validation", "rows")
CRATES = os.path.join(REPO, "crates")
MANIFEST = os.path.join(REPO, "validation", "manifest.toml")
INDEX = os.path.join(EXAMPLES, "VALIDATION.md")
VERIFY_INDEX = os.path.join(EXAMPLES, "VERIFICATION.md")

# Spelled out rather than written as an escape, so a future edit of this file
# through a shell heredoc cannot turn it into a literal backslash-n.
LF = chr(10)

GENERATED_BY = "tools/registry.py index"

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
    for path in sorted(glob.glob(os.path.join(CRATES, "*", "bench.toml"))):
        name = os.path.basename(os.path.dirname(path))
        with open(path, "rb") as fh:
            frag = tomllib.load(fh)
        frag["_path"] = path
        frag["_base"] = os.path.dirname(path)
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


MANIFEST_SECTIONS = ("validation", "verification", "demo")


def load_manifest() -> tuple[dict, list[str]]:
    """The validation set keyed by id, plus the order its rows appear in.

    The set is the reviewer-facing source of truth for membership, references,
    bands and weaknesses -- but it is no longer ONE file. Each gate's entry
    lives in the registry fragment of the directory that owns it, beside the
    `[[row]]` that renders it:

        examples/<case>/bench.toml      a gate an example owns
        validation/rows/<id>.toml       a gate that is a cargo test with no
                                        examples/ directory

    validation/manifest.toml keeps the RULES -- what counts as a validation, a
    verification or a demo, what `mode` means, where the membership boundary is
    -- and no entries at all, so adding a benchmark no longer appends to a file
    every other benchmark also appends to. An entry left behind there is fatal
    rather than merely ignored, because a silently-unread entry is exactly the
    failure this split has to not introduce.

    Order is data too: each entry carries an `order` key (its slot in the
    generated index), and ties break by id, so two benchmarks that pick the
    same number are a stable ordering rather than a merge conflict.
    """
    with open(MANIFEST, "rb") as fh:
        man = tomllib.load(fh)
    stale = [e.get("id", "<no id>") for s in MANIFEST_SECTIONS
             for e in man.get(s, [])]
    if stale:
        raise Fatal(
            f"{rel(MANIFEST)} still declares {len(stale)} gate "
            f"entr{'y' if len(stale) == 1 else 'ies'} ({', '.join(stale)}); "
            f"entries belong in the owning directory's registry fragment "
            f"(examples/<case>/bench.toml or validation/rows/<id>.toml). "
            f"That file holds the rules and the [set] block only")
    by_id = {}
    for frag in load_fragments():
        for section in MANIFEST_SECTIONS:
            for entry in frag.get(section, []):
                eid = entry.get("id")
                if not eid:
                    raise Fatal(f"{rel(frag['_path'])}: a [[{section}]] entry "
                                f"has no `id`")
                if eid in by_id:
                    raise Fatal(f"duplicate gate id {eid!r}: "
                                f"{rel(by_id[eid]['_frag'])} and "
                                f"{rel(frag['_path'])}")
                if not isinstance(entry.get("order"), int):
                    raise Fatal(f"{rel(frag['_path'])}: {eid} has no integer "
                                f"`order` key, so its slot in the generated "
                                f"index would depend on directory listing order")
                entry["_section"] = section
                entry["_frag"] = frag["_path"]
                entry["_dir"] = frag["_dir"]
                by_id[eid] = entry
    if not by_id:
        raise Fatal("no gate entries in any registry fragment -- the validation "
                    "set cannot be empty")
    order = sorted(by_id, key=lambda i: (by_id[i]["order"], i))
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
            if not isinstance(node, ast.Assign):
                continue
            for tgt in node.targets:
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
        sel = [it for it in items
               if all(dig(it, k, f"{w} element") == v for k, v in eq.items())
               and all(dig(it, k, f"{w} element") != v for k, v in ne.items())]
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
        if "equals" not in spec:
            raise Fatal(f"{w}: needs `equals`")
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
        want = spec["equals"]
        if want == "@null":
            ok = got is None
        else:
            ok = got == want
        out[key] = spec.get("pass_text", "clean") if ok else \
            spec.get("fail_text", "VIOLATED")
        gates.append((key, ok))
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
        if isinstance(val, bool) or not isinstance(val, (int, float)):
            raise Fatal(f"{w}: {src_name} gives {val!r}, not a number")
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
            band = log_number(base, dict(spec, re=spec["band_re"]),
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
                gates.append((key, ok))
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
    """The row's PASS/FAIL word, derived wherever it can be derived.

    `kind = "json"` reads the gate's own boolean out of the result file, so a
    gate that starts failing turns this table red by itself. `kind = "bands"`
    derives it from the gated values the row already quotes, which does the
    same for benchmarks whose JSON has no verdict field. `kind = "declared"`
    is for the benchmarks whose recorded result is a deliberate FAIL across
    many sub-gates: re-deriving those here would be reimplementing their gate
    script, so the word is declared and must carry a `reason`.
    """
    spec = row.get("verdict")
    if spec is None:
        return ""
    kind = spec.get("kind")
    if kind == "json":
        doc = read_json(base, spec["file"], where)
        val = dig(doc, spec["path"], f"{where}: verdict")
        if "equals" in spec:
            # A gate that records its verdict as a word rather than a boolean.
            return spec.get("pass", "PASS") if val == spec["equals"] \
                else spec.get("fail", "FAIL")
        if not isinstance(val, bool):
            raise Fatal(f"{where}: verdict path {spec['path']!r} is {val!r}, "
                        f"not a boolean (add `equals` to compare a word)")
        return spec.get("pass", "PASS") if val else spec.get("fail", "FAIL")
    if kind == "log":
        # The gate's own overall verdict line, read out of its committed log,
        # so a run that starts failing turns this table red by itself.
        got = log_capture(base, spec, "re", f"{where}: verdict")
        if "equals" not in spec:
            raise Fatal(f"{where}: verdict kind = \"log\" needs `equals`")
        return spec.get("pass", "PASS") if got == spec["equals"] \
            else spec.get("fail", "FAIL")
    if kind == "bands":
        if not gates:
            raise Fatal(f"{where}: verdict kind = \"bands\" but no gated value")
        ok = all(flag for _, flag in gates)
        return spec.get("pass", "PASS") if ok else spec.get("fail", "FAIL")
    if kind == "declared":
        if not spec.get("text") or not spec.get("reason"):
            raise Fatal(f"{where}: verdict kind = \"declared\" needs both `text` "
                        f"and `reason`")
        return spec["text"]
    raise Fatal(f"{where}: verdict kind = {kind!r} "
                f"(json | log | bands | declared)")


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
    if evidence == "json":
        values, gates = resolve_values(row, frag["_base"], where)
        checks, check_gates = resolve_checks(row, frag["_base"], where)
        values.update(checks)
        counts = resolve_counts(row, frag["_base"], where)
        counts.update(resolve_aggs(row, frag["_base"], where))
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
        gates += check_gates
        # Namespaced so they cannot collide with a fragment's own keys.
        values["gates.total"] = len(gates)
        values["gates.in_band"] = sum(1 for _, ok in gates if ok)
        verdict = resolve_verdict(row, frag["_base"], gates, where)
        if verdict:
            values["verdict"] = verdict
        if "result" not in row:
            raise Fatal(f"{where}: evidence = \"json\" needs a `result` template")
        return render(row["result"], values, where), not row.get("quote")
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
    """Every row, ordered by the `order` key its gate entry carries."""
    rows, transcripts = [], []
    seen: dict[str, str] = {}
    for frag in frags:
        for row in frag.get("row", []):
            where = rel(frag["_path"])
            mid = row.get("manifest_id")
            if not mid:
                raise Fatal(f"{where}: every [[row]] needs a `manifest_id`")
            if mid not in man_by_id:
                raise Fatal(f"{where}: manifest_id {mid!r} is not a gate "
                            f"entry in any registry fragment")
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
                    raise Fatal(f"{where}: covers {also!r}, which is not a "
                                f"gate entry in any registry fragment")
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
        raise Fatal("the fragments declare gates with no registry "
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
        "     `validation/rows/*.toml` for the gates that are cargo tests with no",
        "     example directory) is the source. Every number a `bench_*` row",
        "     quotes is read, at generate time, out of that benchmark's own",
        "     committed result file -- its result JSON or the gate log it",
        "     wrote -- beside the band it is gated against; a fragment that",
        "     points at a missing file, path, pattern or band is a non-zero",
        "     exit, not a row. Row order is the `order` key each gate",
        "     entry carries in that same fragment; ties break by id. -->",
        "",
        "Status of every top-level example and gate, decided from what the code "
        "actually checks. The declarative source of truth — reference, band, "
        "measured value and known weakness — is the gate entry in the SAME "
        "per-bench fragment this row comes from; "
        "[`validation/manifest.toml`](../validation/manifest.toml) holds the "
        "rules those entries are written to and no entries at all. "
        "[`validation/run.sh`](../validation/run.sh) runs the set (`smoke` by "
        "default, `full` for the heavy, MPI and p4est gates) from the plan "
        "[`validation/collect.py`](../validation/collect.py) derives from the "
        "same fragments, so a new gate needs no edit there either.",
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
        "else: no row in this file, no entry in a shared manifest, no block in "
        "the root `Cargo.toml`, no gate in `run.sh`. See "
        "[`CONTRIBUTING.md`](../CONTRIBUTING.md) for the convention and "
        "[`../tools/registry.py`](../tools/registry.py) for the fragment schema "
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
# the second generated index: examples/VERIFICATION.md
# ---------------------------------------------------------------------------
#
# VALIDATION.md is a table of gates, so it can be derived from result files.
# VERIFICATION.md is long-form PROSE, and prose cannot be derived from a JSON.
# So it is SPLIT rather than summarised: each write-up lives in the directory
# that owns the evidence it is about, declares itself with a `[[doc]]` block in
# that directory's registry fragment, and this file becomes a generated index of
# links. Two benchmarks adding verification evidence at once then touch two
# different files, which is the point -- the shared copy had already been
# damaged by exactly that collision and carried TWO concatenated
# `# dev_field_efvm ... Verification` titles when this split was made.

DOC_REQUIRED = ("page", "order", "title", "summary")


def load_docs(frags: list[dict]) -> list[dict]:
    """Every `[[doc]]`, resolved against the fragment's own directory."""
    docs = []
    for frag in frags:
        for d in frag.get("doc", []):
            where = rel(frag["_path"])
            for key in DOC_REQUIRED:
                if key not in d:
                    raise Fatal(f"{where}: a [[doc]] block is missing {key!r}")
            if not isinstance(d["order"], int):
                raise Fatal(f"{where}: [[doc]] {d['page']!r} has no integer "
                            f"`order`, so its slot in the index would depend "
                            f"on the directory listing")
            abspath = os.path.normpath(os.path.join(frag["_base"], d["page"]))
            if not os.path.exists(abspath):
                raise Fatal(f"{where}: [[doc]] points at {d['page']!r}, which "
                            f"is not in the tree ({rel(abspath)})")
            docs.append(dict(d, _path=abspath,
                             _link=os.path.relpath(abspath, EXAMPLES),
                             _owner=rel(frag["_base"]), _frag=where))
    if not docs:
        raise Fatal("no [[doc]] block anywhere, so the generated "
                    "examples/VERIFICATION.md would be an index of nothing")
    seen = {}
    for d in docs:
        if d["_path"] in seen:
            raise Fatal(f"{d['_frag']} and {seen[d['_path']]} both declare "
                        f"{rel(d['_path'])}")
        seen[d["_path"]] = d["_frag"]
    docs.sort(key=lambda d: (d["order"], d["_link"]))
    return docs


def render_verify_index(docs: list[dict]) -> str:
    lines = [
        "# dev_field_efvm Verification",
        "",
        f"<!-- GENERATED FILE. Do not edit by hand: run `python3 {GENERATED_BY}`.",
        "     This is an INDEX. Each write-up below lives in the directory that",
        "     owns the evidence it is about and declares itself with a `[[doc]]`",
        "     block in that directory's own registry fragment (bench.toml), so",
        "     two benchmarks adding verification evidence at once touch two",
        "     different files. `tools/registry.py check`, which CI runs, fails",
        "     if this index is stale or if a declared page is not in the tree.",
        "     Order is the `order` key each `[[doc]]` carries; ties break by",
        "     path. -->",
        "",
        "Verification evidence: that the discretisation conserves what it says "
        "it conserves, gives the same answer however the mesh is partitioned, "
        "converges at its design order, and that the test machinery itself is "
        "not lying about what it ran. **None of it is evidence that the CFD "
        "physics is right** — that is [`VALIDATION.md`](VALIDATION.md). Same "
        "split as DIRT's "
        "([`dirt/examples/VERIFICATION.md`](https://github.com/SueHeir/dirt)).",
        "",
        "Each gate's own PASS/FAIL and numbers are a row in "
        "[`VALIDATION.md`](VALIDATION.md), read out of its committed result "
        "files at generate time. What the pages below add is the long form: "
        "evidence tier, where the band came from, the measured residual, and "
        "where the test is weak.",
        "",
        "A new benchmark does **not** append to this file. It writes its own "
        "page in its own directory and declares it with a `[[doc]]` block in "
        "its own `bench.toml`; see [`CONTRIBUTING.md`](../CONTRIBUTING.md).",
        "",
    ]
    for d in docs:
        lines.append(f"## [{d['title']}]({d['_link']})")
        lines.append("")
        lines.append(f"Owned by `{d['_owner']}/` — the directory whose code "
                     f"and evidence it is about.")
        lines.append("")
        lines.append(" ".join(str(d["summary"]).split()))
        lines.append("")
    return LF.join(lines)


# ---------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# the run.sh / manifest membership boundary
# ---------------------------------------------------------------------------

RUN_SH = os.path.join(REPO, "validation", "run.sh")
CONTRIBUTING = os.path.join(REPO, "CONTRIBUTING.md")

# The one-liner any prose count must quote, so a reader can re-derive it and CI
# can check it. `grep -h` over the fragment set, because the entries no longer
# live in one file.
_COUNT_CMD = ("grep -h '^run_by_run_sh = false' "
              "examples/*/bench.toml validation/rows/*.toml | wc -l")
_COUNT_LINE = re.compile(
    r"grep -h '\^run_by_run_sh = false' "
    r"examples/\*/bench\.toml validation/rows/\*\.toml \| wc -l\s*#\s*->\s*(\d+)")


def check_skips() -> list[str]:
    """`run_by_run_sh = false` is the one flag that can hide a gate.

    The hazard this guards used to be prose going stale: both
    validation/manifest.toml and validation/run.sh carried a paragraph naming
    the entries run.sh does not run, and that paragraph was wrong three times
    in a row -- "the ONLY entry" with three flagged, then two conflicting
    copies claiming FOUR and two, then "FIVE" one commit before
    bench_local_time_stepping brought the sixth.

    Half of that hazard is now gone structurally rather than by checking:
    run.sh no longer contains a list of gates at all, it runs the plan
    validation/collect.py derives from the fragments, and it NAMES every
    not-run entry in its log from that plan. It cannot omit one silently and it
    cannot name a stale one. What is left to check is therefore:

      * every flagged entry carries a machine-read `run_by_run_sh_reason`, so the
        reason travels with the entry instead of living in a comment in a file
        the entry no longer sits in -- and so run.sh can print it;
      * any file that states a COUNT of flagged entries states the right one,
        and quotes the one-liner that re-derives it.
    """
    errors = []
    by_id, _ = load_manifest()
    flagged = [i for i in sorted(by_id)
               if by_id[i].get("run_by_run_sh") is False]
    actual = len(flagged)
    for mid in flagged:
        reason = by_id[mid].get("run_by_run_sh_reason")
        if not (isinstance(reason, str) and reason.strip()):
            errors.append(
                f"{rel(by_id[mid]['_frag'])}: {mid} sets "
                f"`run_by_run_sh = false` with no `run_by_run_sh_reason` -- the "
                f"reason a gate is not run must be data the harness can print, "
                f"not a comment")
    for path in (MANIFEST, RUN_SH, CONTRIBUTING):
        if not os.path.exists(path):
            continue
        text = open(path, encoding="utf-8").read()
        stated = _COUNT_LINE.findall(text)
        if not stated:
            if "run_by_run_sh = false" not in text:
                continue
            errors.append(f"{rel(path)}: mentions `run_by_run_sh = false` but "
                          f"carries no `{_COUNT_CMD}   # -> N` line, so its "
                          f"membership paragraph states a count nothing checks")
            continue
        for st in set(stated):
            if int(st) != actual:
                errors.append(f"{rel(path)}: says {st} entries carry "
                              f"`run_by_run_sh = false`, but the fragments "
                              f"have {actual} ({', '.join(flagged)})")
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

    A fragment that declares a `[[doc]]` and no `[[row]]` is NOT such a hole and
    needs no escape: it appears in the OTHER generated index,
    `examples/VERIFICATION.md`. `crates/cfd_test_harness/bench.toml` is the
    case -- a crate that owns a verification write-up and no gate of its own.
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
            if not frag.get("row") and not frag.get("doc"):
                raise Fatal(f"{rel(frag['_path'])}: declares neither a [[row]] "
                            f"nor a [[doc]] and does not say `indexed = false` "
                            f"with a `not_indexed_reason`, so this benchmark "
                            f"would be absent from BOTH generated indexes with "
                            f"nothing recording why")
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


def build() -> tuple[str, str, list, list]:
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
    docs = load_docs(frags)
    return render_index(rows), render_verify_index(docs), transcripts, absent


def cmd_index(args) -> int:
    text, verify_text, transcripts, absent = build()
    with open(INDEX, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"wrote {rel(INDEX)}")
    with open(VERIFY_INDEX, "w", encoding="utf-8") as fh:
        fh.write(verify_text)
    print(f"wrote {rel(VERIFY_INDEX)}")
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
    text, verify_text, transcripts, absent = build()
    errors = []
    for path, want in ((INDEX, text), (VERIFY_INDEX, verify_text)):
        if not os.path.exists(path):
            errors.append(f"{rel(path)} does not exist")
        elif open(path, encoding="utf-8").read() != want:
            errors.append(f"{rel(path)} is stale: regenerate with "
                          f"`python3 {GENERATED_BY}`")
    errors += check_skips()
    report_unindexed(absent)
    report_transcripts(transcripts)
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
