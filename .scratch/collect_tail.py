_TRIPLE = ('"""', "'''")


def _consume_value(raw_value, lines, i, where, key):
    """Return (text, next_i): swallow a multi-line value whole.

    For a table this parser skips, only the value's EXTENT matters -- what must
    never happen is a `[` inside a multi-line string being read as a table
    header, which is how a selective parser silently loses a gate.
    """
    for q in _TRIPLE:
        if raw_value.startswith(q):
            body = raw_value[len(q):]
            while True:
                end = body.find(q)
                if end >= 0:
                    return body[:end], i
                if i >= len(lines):
                    raise TomlSubsetError(
                        "unterminated multi-line string for %r at %s" % (key, where))
                body += "\n" + lines[i]
                i += 1
    if raw_value.lstrip().startswith("["):
        body = raw_value.lstrip()[1:]
        while _find_close(body) < 0:
            if i >= len(lines):
                raise TomlSubsetError("unterminated list for %r at %s" % (key, where))
            body += "\n" + lines[i]
            i += 1
        return "[" + body[: _find_close(body)] + "]", i
    return _strip_comment(raw_value).strip(), i


_AOT_RE = re.compile(r"^\[\[([A-Za-z_][A-Za-z0-9_.-]*)\]\]\s*$")
_TBL_RE = re.compile(r"^\[([A-Za-z_][A-Za-z0-9_.-]*)\]\s*$")
_KEY_RE = re.compile(r"^([A-Za-z_][A-Za-z0-9_-]*)\s*=\s*(.*)$")


def mini_parse(text, where="<toml>", sections=KINDS):
    """Parse the `sections` arrays-of-tables out of a TOML file, skip the rest.

    Strict inside a section it reads -- unknown syntax raises rather than being
    dropped -- and deliberately lenient about tables it does not read, of whose
    values it only measures the extent.
    """
    doc, cur = {}, None
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        raw = lines[i]
        i += 1
        if not raw.strip():
            continue
        bare = _strip_comment(raw).strip()
        if not bare:
            continue
        m = _AOT_RE.match(bare)
        if m:
            if m.group(1) in sections:
                cur = {}
                doc.setdefault(m.group(1), []).append(cur)
            else:
                cur = None
            continue
        m = _TBL_RE.match(bare)
        if m:
            if m.group(1) in sections:
                cur = doc.setdefault(m.group(1), {})
            else:
                cur = None      # a table this script does not read
            continue
        m = _KEY_RE.match(raw.strip())
        if not m:
            if cur is None:
                continue        # inside a table this script does not read
            raise TomlSubsetError("cannot parse %r at %s line %d" % (raw, where, i))
        key, raw_value = m.group(1), m.group(2)
        text_value, i = _consume_value(raw_value, lines, i, where, key)
        if cur is None:
            continue
        if raw_value.startswith(_TRIPLE[0]) or raw_value.startswith(_TRIPLE[1]):
            cur[key] = text_value
        elif text_value.startswith("["):
            items = [_strip_comment(x).strip()
                     for x in _split_toplevel(text_value[1:-1], where)]
            cur[key] = [_parse_scalar(x, "%s/%s" % (where, key)) for x in items if x]
        else:
            cur[key] = _parse_scalar(text_value, "%s/%s" % (where, key))
    return doc


try:
    import tomllib
except ImportError:  # python < 3.11 (the Mac minis run the system 3.9)
    tomllib = None


def load_toml(path):
    with open(path, "r") as fh:
        text = fh.read()
    if tomllib is not None:
        doc = tomllib.loads(text)
        return dict((k, v) for k, v in doc.items() if k in KINDS or k == "set")
    return mini_parse(text, path, KINDS + ("set",))


# ------------------------------------------------------------------- collect
REQUIRED = {
    "validation": ("id", "order", "mode", "kind", "command", "requires_caps",
                   "tier_of_evidence", "reference", "checks", "measured",
                   "weakness"),
    "verification": ("id", "order", "mode", "kind", "command", "requires_caps",
                     "tier_of_evidence", "reference", "checks", "measured",
                     "weakness"),
    "demo": ("id", "order", "command", "requires_caps", "role",
             "not_a_validation"),
}


def fragment_paths():
    paths = []
    for pat in FRAGMENT_GLOBS:
        paths += glob.glob(os.path.join(ROOT, pat))
    return sorted(paths)


def collect():
    """Return (set_block, entries, errors). entries carry _kind/_fragment."""
    errors = []
    set_doc = load_toml(os.path.join(ROOT, SET_FILE))
    for kind in KINDS:
        if set_doc.get(kind):
            errors.append("%s must hold no [[%s]] entries -- they belong in the "
                          "owning directory's registry fragment, which is the "
                          "whole point of the split" % (SET_FILE, kind))
    entries = []
    paths = fragment_paths()
    if not paths:
        errors.append("no fragments found under %s" % " or ".join(FRAGMENT_GLOBS))
    for path in paths:
        rel = os.path.relpath(path, ROOT)
        doc = load_toml(path)
        for kind in KINDS:
            for e in doc.get(kind, []):
                e = dict(e)
                e["_kind"] = kind
                e["_fragment"] = rel
                e["_owner"] = os.path.dirname(rel)
                entries.append(e)
    entries.sort(key=lambda e: (0 if e.get("mode", "full") == "smoke" else 1,
                                e.get("order", 1 << 30), e.get("id", "")))
    errors += validate(entries)
    return set_doc, entries, errors


def validate(entries):
    errors, seen = [], {}
    for e in entries:
        eid, kind, frag = e.get("id"), e["_kind"], e["_fragment"]
        if not eid:
            errors.append("%s: a [[%s]] entry has no id" % (frag, kind))
            continue
        if eid in seen:
            errors.append("duplicate id %r in %s and %s" % (eid, seen[eid], frag))
        seen[eid] = frag
        for key in REQUIRED[kind]:
            if key not in e:
                errors.append("%s: entry %r is missing %r" % (frag, eid, key))
        if not isinstance(e.get("order"), int):
            errors.append("%s: entry %r has no integer `order`, so its slot in "
                          "the run and in the index would depend on the "
                          "directory listing" % (frag, eid))
        if kind != "demo" and e.get("mode") not in ("smoke", "full"):
            errors.append("%s: entry %r has mode %r (want smoke or full)"
                          % (frag, eid, e.get("mode")))
        caps = e.get("requires_caps", [])
        bad = [c for c in caps if c not in CAPABILITIES]
        if bad:
            errors.append("%s: entry %r requires unknown capability %s "
                          "(run.sh probes %s)"
                          % (frag, eid, ", ".join(bad), ", ".join(CAPABILITIES)))
        # The human-facing `requires` prose and the machine-read capability list
        # are two statements of one fact, so they are checked against each other:
        # a gate whose prose says p4est but whose caps are empty would be RUN on
        # a box without p4est, and fail there instead of skipping.
        prose = " ".join(e.get("requires", [])).lower()
        for cap in CAPABILITIES:
            if cap in prose and cap not in caps:
                errors.append("%s: entry %r says `requires` %s but does not list "
                              "it in requires_caps, so run.sh would try to run "
                              "it on a host without it" % (frag, eid, cap))
        if "mpi_backend" in e.get("features", []) and "p4est" not in caps:
            errors.append("%s: entry %r enables mpi_backend but does not require "
                          "the p4est capability; the feature pulls field_p4est"
                          % (frag, eid))
        if e.get("run_by_run_sh") is False:
            if not e.get("expected_result") and kind != "verification":
                errors.append("%s: entry %r sets run_by_run_sh = false without "
                              "an expected_result; a gate the harness does not "
                              "run has to say what its recorded outcome is"
                              % (frag, eid))
            if not e.get("run_by_run_sh_reason"):
                errors.append("%s: entry %r sets run_by_run_sh = false without a "
                              "run_by_run_sh_reason; the reason has to be data "
                              "the harness can print, not a comment in a file "
                              "the entry does not live in" % (frag, eid))
    return errors


# ---------------------------------------------------------------------- plan
def in_mode(e, mode):
    want = ("smoke",) if mode == "smoke" else ("smoke", "full")
    return e["_kind"] != "demo" and e.get("mode") in want


def plan(entries, mode):
    """Run plan: one record per distinct command, in run order.

    Two entries can be two gates of ONE binary (cfl_consistency_*), and the
    hand-written run.sh invoked that binary exactly once. Grouping by command
    keeps that property automatic rather than remembered.
    """
    groups, order = {}, []
    for e in entries:
        if not in_mode(e, mode) or e.get("run_by_run_sh") is False:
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


def notrun(entries, mode):
    """The gates in MODE that run.sh deliberately does not run, and why."""
    return [e for e in entries
            if in_mode(e, mode) and e.get("run_by_run_sh") is False]


# ---------------------------------------------------------------------- main
def selftest():
    """Assert the fallback parser agrees with tomllib on every real fragment."""
    if tomllib is None:
        return ["cannot self-test the fallback parser: this python has no "
                "tomllib to compare it against. That is expected on the Mac "
                "minis (system python 3.9); CI runs 3.12, where this check is "
                "the point"]
    errors = []
    for path in fragment_paths() + [os.path.join(ROOT, SET_FILE)]:
        rel = os.path.relpath(path, ROOT)
        with open(path, "r") as fh:
            text = fh.read()
        ref = dict((k, v) for k, v in tomllib.loads(text).items()
                   if k in KINDS or k == "set")
        try:
            got = mini_parse(text, rel, KINDS + ("set",))
        except TomlSubsetError as exc:
            errors.append("%s: the python-3.9 fallback parser cannot read this "
                          "fragment (%s), so validation/run.sh would drop its "
                          "gates on the Mac minis" % (rel, exc))
            continue
        if got != ref:
            detail = []
            for k in sorted(set(list(got) + list(ref))):
                g, r = got.get(k), ref.get(k)
                if g == r:
                    continue
                if isinstance(g, list) and isinstance(r, list) and len(g) == len(r):
                    for n, (a, b) in enumerate(zip(g, r)):
                        for kk in sorted(set(list(a) + list(b))):
                            if a.get(kk) != b.get(kk):
                                detail.append("%s[%d].%s: %r != %r"
                                              % (k, n, kk, a.get(kk), b.get(kk)))
                else:
                    detail.append("%s: %r != %r" % (k, g, r))
            errors.append("%s: the fallback parser disagrees with tomllib: %s"
                          % (rel, "; ".join(detail)[:800]))
    return errors


USAGE = "usage: collect.py {json|plan MODE|notrun MODE|check}"


def main(argv):
    if len(argv) < 2:
        return die([USAGE])
    cmd = argv[1]
    set_doc, entries, errors = collect()
    if cmd == "check":
        errors = errors + selftest()
        if errors:
            return die(errors)
        counts = dict((k, sum(1 for e in entries if e["_kind"] == k))
                      for k in KINDS)
        print("OK: %d fragments, %d validations, %d verifications, %d demos"
              % (len(fragment_paths()), counts["validation"],
                 counts["verification"], counts["demo"]))
        return 0
    if errors:
        return die(errors)
    if cmd == "json":
        print(json.dumps({"set": set_doc.get("set", {}), "entries": entries},
                         indent=2, sort_keys=True))
        return 0
    if cmd in ("plan", "notrun"):
        if len(argv) < 3 or argv[2] not in ("smoke", "full"):
            return die([USAGE])
        mode = argv[2]
        if cmd == "plan":
            # TAB-separated, and run.sh reads it with `cut` rather than `read`,
            # because a tab is IFS whitespace: `IFS=<tab> read a b c d`
            # COLLAPSES an empty field, which on 2026-12-05 made every
            # capability-free gate parse its own command as its capability list
            # and report SKIPPED while run.sh still exited 0.
            for command, g in plan(entries, mode):
                print("%s\t%s\t%s\t%s" % (",".join(g["ids"]),
                                          ",".join(g["kinds"]),
                                          ",".join(g["caps"]),
                                          command))
        else:
            for e in notrun(entries, mode):
                outcome = str(e.get("expected_result", "see the entry"))
                print("%s\t%s\t%s" % (e["id"], e["_kind"],
                                      " ".join(outcome.split())))
        return 0
    return die(["unknown subcommand %r" % cmd, USAGE])


def die(errors):
    for e in errors:
        sys.stderr.write("FATAL: %s\n" % e)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
