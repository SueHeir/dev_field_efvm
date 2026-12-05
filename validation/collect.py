#!/usr/bin/env python3
"""Collect the per-bench validation manifest fragments into one logical manifest.

WHY THIS EXISTS. Until 2026-12-05 the validation set lived in one file,
validation/manifest.toml, and every new benchmark appended to it -- as it also
appended to validation/run.sh, examples/VALIDATION.md and the root Cargo.toml.
With ~24 agents working the same repo that made the SECOND approved PR of any
pair conflict on files neither PR had any real disagreement about (four approved
PRs were thrown back in ten minutes on 2026-12-05). The fix is ownership: a gate
is declared in a fragment inside the directory that owns it, and everything
shared is GENERATED from the fragments instead of being edited alongside them.

    examples/<case>/manifest.toml   gates owned by an example / benchmark
    crates/<crate>/manifest.toml    gates owned by a crate's own tests
    validation/manifest.toml        the [set] block and the rules; NO entries

Subcommands
    json             the merged manifest, as JSON, on stdout
    plan MODE        the run plan for validation/run.sh (MODE = smoke | full)
    excluded MODE    the gates in MODE that declare run_by_run_sh = false, so
                     run.sh can report their absence instead of hiding it
    index            the generated examples/VALIDATION.md on stdout
    write-index      write that file
    check            validate every fragment, self-test the TOML fallback
                     parser, and assert the committed index is up to date

`check` is what CI runs; it exits non-zero with a diff when the index is stale.

PYTHON SUPPORT. tomllib is 3.11+, and validation/run.sh has to run on the Mac
minis, which have the macOS system python 3.9. So this file carries a small
strict parser for the TOML subset the fragments use, and `check` asserts that it
agrees with tomllib wherever tomllib exists. The parser raises on anything it
does not recognise: a fragment this script cannot read is an error, never a
silently dropped gate.
"""

import glob
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FRAGMENT_GLOBS = ("examples/*/manifest.toml", "crates/*/manifest.toml")
SET_FILE = "validation/manifest.toml"
INDEX_FILE = "examples/VALIDATION.md"
INDEX_TEMPLATE = "validation/VALIDATION.md.in"
KINDS = ("validation", "verification", "demo")

# Capabilities a gate may require of the host. run.sh probes exactly these.
CAPABILITIES = ("mpirun", "p4est")

BANNER = (
    "<!-- GENERATED FILE -- do not edit by hand.\n"
    "     Rows come from the per-bench fragments (examples/<case>/manifest.toml,\n"
    "     crates/<crate>/manifest.toml); the prose comes from\n"
    "     validation/VALIDATION.md.in. Regenerate with:\n"
    "         python3 validation/collect.py write-index\n"
    "     CI fails if this file is not what the fragments generate. -->\n"
)


# ---------------------------------------------------------------- TOML subset
class TomlSubsetError(Exception):
    pass


def _parse_scalar(raw, where):
    raw = raw.strip()
    if raw.startswith('"'):
        if not raw.endswith('"') or len(raw) < 2:
            raise TomlSubsetError("unterminated string at %s" % where)
        body, out, i = raw[1:-1], [], 0
        while i < len(body):
            c = body[i]
            if c == "\\":
                nxt = body[i + 1]
                out.append({"n": "\n", "t": "\t", '"': '"', "\\": "\\"}[nxt])
                i += 2
            else:
                if c == '"':
                    raise TomlSubsetError("unescaped quote at %s" % where)
                out.append(c)
                i += 1
        return "".join(out)
    if raw in ("true", "false"):
        return raw == "true"
    if re.match(r"^-?\d+$", raw):
        return int(raw)
    if re.match(r"^-?\d+\.\d+([eE][-+]?\d+)?$", raw):
        return float(raw)
    raise TomlSubsetError("unsupported value %r at %s" % (raw, where))


def _split_toplevel(s, where):
    """Split a bracket body on commas that are not inside a string."""
    items, buf, in_str, esc = [], [], False, False
    for c in s:
        if in_str:
            buf.append(c)
            if esc:
                esc = False
            elif c == "\\":
                esc = True
            elif c == '"':
                in_str = False
            continue
        if c == '"':
            in_str = True
            buf.append(c)
        elif c == ",":
            items.append("".join(buf))
            buf = []
        else:
            buf.append(c)
    if in_str:
        raise TomlSubsetError("unterminated string in list at %s" % where)
    items.append("".join(buf))
    return [i for i in items if i.strip()]


def _find_close(body):
    """Index of the first ']' that is NOT inside a string, else -1.

    The entries really do contain brackets inside their strings -- bands read
    "fitted order in [1.8, 2.2]" -- so a naive scan for ']' truncates the list
    mid-string. This is why the parser is string-aware rather than regex-based.
    """
    in_str, esc = False, False
    for i, c in enumerate(body):
        if in_str:
            if esc:
                esc = False
            elif c == "\\":
                esc = True
            elif c == '"':
                in_str = False
            continue
        if c == '"':
            in_str = True
        elif c == "#":
            # a comment runs to the end of this line; skip it
            nl = body.find("\n", i)
            if nl < 0:
                return -1
            return _find_close_from(body, nl + 1)
        elif c == "]":
            return i
    return -1


def _find_close_from(body, start):
    found = _find_close(body[start:])
    return -1 if found < 0 else start + found


def _strip_comment(line):
    """Drop a trailing comment, honouring quotes. Returns the code part."""
    out, in_str, esc = [], False, False
    for c in line:
        if in_str:
            out.append(c)
            if esc:
                esc = False
            elif c == "\\":
                esc = True
            elif c == '"':
                in_str = False
            continue
        if c == "#":
            break
        if c == '"':
            in_str = True
        out.append(c)
    return "".join(out)


def mini_parse(text, where="<toml>"):
    """Parse the TOML subset the fragments use. Strict: unknown syntax raises."""
    doc, cur = {}, None
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        raw = lines[i]
        i += 1
        line = _strip_comment(raw).strip()
        if not line:
            continue
        m = re.match(r"^\[\[([A-Za-z_][A-Za-z0-9_]*)\]\]$", line)
        if m:
            cur = {}
            doc.setdefault(m.group(1), []).append(cur)
            continue
        m = re.match(r"^\[([A-Za-z_][A-Za-z0-9_]*)\]$", line)
        if m:
            cur = doc.setdefault(m.group(1), {})
            if not isinstance(cur, dict):
                raise TomlSubsetError("[%s] clashes with an array at %s" % (m.group(1), where))
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.*)$", line)
        if not m:
            raise TomlSubsetError("cannot parse %r at %s line %d" % (raw, where, i))
        key, val = m.group(1), m.group(2).strip()
        if cur is None:
            raise TomlSubsetError("key %r before any table at %s" % (key, where))
        if val.startswith("["):
            body = val[1:]
            while _find_close(body) < 0:
                if i >= len(lines):
                    raise TomlSubsetError("unterminated list for %r at %s" % (key, where))
                body += "\n" + lines[i]
                i += 1
            body = body[: _find_close(body)]
            items = [_strip_comment(x).strip() for x in _split_toplevel(body, where)]
            cur[key] = [_parse_scalar(x, "%s/%s" % (where, key)) for x in items if x]
        else:
            cur[key] = _parse_scalar(val, "%s/%s" % (where, key))
    return doc


try:
    import tomllib
except ImportError:  # python < 3.11 (the Mac minis run the system 3.9)
    tomllib = None


def load_toml(path):
    with open(path, "r") as fh:
        text = fh.read()
    if tomllib is not None:
        return tomllib.loads(text)
    return mini_parse(text, path)


# ------------------------------------------------------------------- collect
REQUIRED = {
    "validation": ("id", "mode", "kind", "command", "tier_of_evidence", "reference",
                   "checks", "measured", "weakness", "order",
                   "doc_case", "doc_evidence", "doc_mode", "doc_result"),
    "verification": ("id", "mode", "kind", "command", "tier_of_evidence", "reference",
                     "checks", "measured", "weakness", "order",
                     "doc_case", "doc_pins", "doc_mode", "doc_result"),
    "demo": ("id", "command", "role", "not_a_validation", "order",
             "doc_case", "doc_shows", "doc_not_validation"),
}


def fragment_paths():
    paths = []
    for pat in FRAGMENT_GLOBS:
        paths += glob.glob(os.path.join(ROOT, pat))
    return sorted(paths)


def collect():
    """Return (set_block, entries). entries are dicts with _kind/_fragment added."""
    errors = []
    set_doc = load_toml(os.path.join(ROOT, SET_FILE))
    for kind in KINDS:
        if set_doc.get(kind):
            errors.append("%s must hold no [[%s]] entries -- they belong in a "
                          "per-bench fragment (that is the whole point of the split)"
                          % (SET_FILE, kind))
    entries = []
    paths = fragment_paths()
    if not paths:
        errors.append("no fragments found under %s" % " or ".join(FRAGMENT_GLOBS))
    for path in paths:
        rel = os.path.relpath(path, ROOT)
        doc = load_toml(path)
        owner = os.path.dirname(rel)
        unknown = [k for k in doc if k not in KINDS]
        if unknown:
            errors.append("%s: unknown top-level key(s) %s" % (rel, ", ".join(sorted(unknown))))
        for kind in KINDS:
            for e in doc.get(kind, []):
                e = dict(e)
                e["_kind"] = kind
                e["_fragment"] = rel
                e["_owner"] = owner
                entries.append(e)
    entries.sort(key=lambda e: (0 if e.get("mode", "demo") == "smoke" else 1,
                                e.get("order", 1 << 30), e.get("id", "")))
    errors += validate(entries)
    return set_doc, entries, errors


def validate(entries):
    errors, seen = [], {}
    ids = set(e.get("id") for e in entries)
    for e in entries:
        eid, kind, frag = e.get("id"), e["_kind"], e["_fragment"]
        if not eid:
            errors.append("%s: a [[%s]] entry has no id" % (frag, kind))
            continue
        if eid in seen:
            errors.append("duplicate id %r in %s and %s" % (eid, seen[eid], frag))
        seen[eid] = frag
        # An entry may share another entry's index row -- three gates of one
        # binary can be one line in the index without any of them going
        # unrecorded -- but it has to say WHOSE row, and that row has to exist.
        if e.get("doc_row") is False:
            covered = e.get("doc_covered_by")
            if not covered:
                errors.append("%s: entry %r sets doc_row = false without "
                              "doc_covered_by naming the entry whose index row "
                              "covers it" % (frag, eid))
            elif covered not in ids:
                errors.append("%s: entry %r says its index row is covered by %r, "
                              "which is not an entry id" % (frag, eid, covered))
        for key in REQUIRED[kind]:
            if key.startswith("doc_") and e.get("doc_row") is False:
                continue
            if key not in e:
                errors.append("%s: entry %r is missing %r" % (frag, eid, key))
        if kind != "demo" and e.get("mode") not in ("smoke", "full"):
            errors.append("%s: entry %r has mode %r (want smoke or full)"
                          % (frag, eid, e.get("mode")))
        bad = [c for c in e.get("requires_caps", []) if c not in CAPABILITIES]
        if bad:
            errors.append("%s: entry %r requires unknown capability %s (run.sh probes %s)"
                          % (frag, eid, ", ".join(bad), ", ".join(CAPABILITIES)))
        # mpi_backend pulls field_p4est, so such a gate cannot run without p4est.
        if "mpi_backend" in e.get("features", []) and "p4est" not in e.get("requires_caps", []):
            errors.append("%s: entry %r enables mpi_backend but does not require the "
                          "p4est capability; run.sh would try to run it on a box "
                          "without p4est and fail instead of skipping it" % (frag, eid))
        if e.get("run_by_run_sh") is False and not e.get("expected_result"):
            errors.append("%s: entry %r sets run_by_run_sh = false without an "
                          "expected_result; a gate the harness does not run has to say "
                          "what its recorded outcome is" % (frag, eid))
    return errors


# ---------------------------------------------------------------------- plan
def plan(entries, mode):
    """Run plan: one record per distinct command, in run order.

    Two manifest entries can be two gates of ONE binary (cfl_consistency_*), and
    the old hand-written run.sh invoked that binary exactly once. Grouping by
    command keeps that property automatic rather than remembered.
    """
    want = ("smoke",) if mode == "smoke" else ("smoke", "full")
    groups, order = {}, []
    for e in entries:
        if e["_kind"] == "demo" or e.get("mode") not in want:
            continue
        if e.get("run_by_run_sh") is False:
            continue
        cmd = e["command"]
        if cmd not in groups:
            groups[cmd] = {"ids": [], "caps": [], "kinds": []}
            order.append(cmd)
        groups[cmd]["ids"].append(e["id"])
        groups[cmd]["kinds"].append(e["_kind"])
        for c in e.get("requires_caps", []):
            if c not in groups[cmd]["caps"]:
                groups[cmd]["caps"].append(c)
    return [(cmd, groups[cmd]) for cmd in order]


# --------------------------------------------------------------------- index
def table(entries, kind, columns):
    head = "| " + " | ".join(c[0] for c in columns) + " |"
    rule = "|" + "|".join("---" for _ in columns) + "|"
    rows = [head, rule]
    for e in entries:
        if e["_kind"] != kind or e.get("doc_row") is False:
            continue
        # A cell may legitimately contain a '|' -- the Stokes entry quotes
        # |theta/theta_exact - 1| -- and an unescaped one SPLITS THE CELL when
        # the table renders, which is how main's committed index had a row whose
        # last column broke in two. Escape it here so a fragment can write
        # ordinary prose and still get a correct table.
        rows.append("| " + " | ".join(str(e[c[1]]).replace("|", "\\|") for c in columns) + " |")
    return "\n".join(rows)


def index(entries):
    with open(os.path.join(ROOT, INDEX_TEMPLATE), "r") as fh:
        tpl = fh.read()
    out = tpl.replace("{{validations}}", table(entries, "validation", (
        ("case", "doc_case"), ("evidence tier", "doc_evidence"),
        ("mode", "doc_mode"), ("result", "doc_result"))))
    out = out.replace("{{verifications}}", table(entries, "verification", (
        ("case", "doc_case"), ("what it pins", "doc_pins"),
        ("mode", "doc_mode"), ("result", "doc_result"))))
    out = out.replace("{{demos}}", table(entries, "demo", (
        ("case", "doc_case"), ("what it shows", "doc_shows"),
        ("why it is not a validation", "doc_not_validation"))))
    left = re.findall(r"\{\{\w+\}\}", out)
    if left:
        raise SystemExit("unfilled placeholder(s) in %s: %s" % (INDEX_TEMPLATE, ", ".join(left)))
    return BANNER + out


# ---------------------------------------------------------------------- main
def selftest():
    """Assert the fallback parser agrees with tomllib on every real fragment."""
    if tomllib is None:
        # python < 3.11 (macOS system python). The cross-check needs tomllib as
        # the oracle, so it is skipped -- loudly -- rather than failed here; CI
        # runs on a python that has it.
        sys.stderr.write("validation/collect.py: NOTE: no tomllib on this python "
                         "(%s), so the fallback TOML parser could not be "
                         "cross-checked here; CI does that.\n"
                         % ".".join(str(n) for n in sys.version_info[:3]))
        return []
    bad = []
    for path in fragment_paths() + [os.path.join(ROOT, SET_FILE)]:
        with open(path, "r") as fh:
            text = fh.read()
        rel = os.path.relpath(path, ROOT)
        try:
            mine = mini_parse(text, rel)
        except TomlSubsetError as exc:
            bad.append("%s: fallback parser cannot read this fragment: %s" % (rel, exc))
            continue
        if mine != tomllib.loads(text):
            bad.append("%s: fallback parser disagrees with tomllib" % rel)
    return bad


def main(argv):
    cmd = argv[1] if len(argv) > 1 else "check"
    set_doc, entries, errors = collect()
    if cmd == "plan":
        if errors:
            die(errors)
        mode = argv[2] if len(argv) > 2 else "smoke"
        if mode not in ("smoke", "full"):
            raise SystemExit("plan: mode must be smoke or full, not %r" % mode)
        for command, g in plan(entries, mode):
            # order: ids \t kinds \t caps \t command  (tab-separated, one per line)
            print("%s\t%s\t%s\t%s" % (",".join(g["ids"]), ",".join(g["kinds"]),
                                      ",".join(g["caps"]), command))
        return 0
    if cmd == "excluded":
        if errors:
            die(errors)
        mode = argv[2] if len(argv) > 2 else "smoke"
        want = ("smoke",) if mode == "smoke" else ("smoke", "full")
        for e in entries:
            if (e["_kind"] != "demo" and e.get("mode") in want
                    and e.get("run_by_run_sh") is False):
                print("%s\t%s\t%s" % (e["id"], e["_kind"], e["expected_result"]))
        return 0
    if cmd == "json":
        if errors:
            die(errors)
        print(json.dumps({"set": set_doc.get("set", {}), "entries": entries}, indent=2, sort_keys=True))
        return 0
    if cmd == "index":
        if errors:
            die(errors)
        sys.stdout.write(index(entries))
        return 0
    if cmd == "write-index":
        if errors:
            die(errors)
        with open(os.path.join(ROOT, INDEX_FILE), "w") as fh:
            fh.write(index(entries))
        sys.stderr.write("wrote %s from %d fragments\n" % (INDEX_FILE, len(fragment_paths())))
        return 0
    if cmd == "check":
        errors = list(errors) + selftest()
        with open(os.path.join(ROOT, INDEX_FILE), "r") as fh:
            committed = fh.read()
        want = index(entries)
        if committed != want:
            import difflib
            diff = "".join(difflib.unified_diff(committed.splitlines(True), want.splitlines(True),
                                                INDEX_FILE + " (committed)", "(generated)"))
            errors.append("%s is not what the fragments generate. Run\n"
                          "    python3 validation/collect.py write-index\n"
                          "and commit the result. Diff:\n%s" % (INDEX_FILE, diff))
        if errors:
            die(errors)
        counts = {}
        for e in entries:
            counts[e["_kind"]] = counts.get(e["_kind"], 0) + 1
        sys.stderr.write("OK: %d fragments, %s, index up to date\n" % (
            len(fragment_paths()),
            ", ".join("%d %ss" % (counts.get(k, 0), k) for k in KINDS)))
        return 0
    raise SystemExit(__doc__.strip().splitlines()[0] + "\nusage: collect.py "
                     "{json|plan MODE|index|write-index|check}")


def die(errors):
    for e in errors:
        sys.stderr.write("validation/collect.py: %s\n" % e)
    raise SystemExit(1)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
