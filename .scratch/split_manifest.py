#!/usr/bin/env python3
"""One-shot: move every validation/manifest.toml entry, VERBATIM, into the
registry fragment of the directory that owns it."""
import glob, os, re, sys, tomllib

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAN = os.path.join(REPO, "validation", "manifest.toml")

EXTRA_OWNER = {
    "verification_conservation": "examples/bench_verification/bench.toml",
    "verification_mpi_rank_invariance": "examples/bench_verification/bench.toml",
}

def owners():
    own = dict(EXTRA_OWNER)
    for p in sorted(glob.glob(os.path.join(REPO, "examples/*/bench.toml"))) + \
             sorted(glob.glob(os.path.join(REPO, "validation/rows/*.toml"))):
        with open(p, "rb") as fh:
            d = tomllib.load(fh)
        for r in d.get("row", []):
            own[r["manifest_id"]] = os.path.relpath(p, REPO)
    return own

HDR = re.compile(r"^\[\[(validation|verification|demo)\]\]\s*$")
TOP = re.compile(r"^\[")
ID = re.compile(r'^id\s*=\s*"([^"]+)"')

def main():
    lines = open(MAN, encoding="utf-8").read().split("\n")
    # locate entry start lines
    starts = [i for i, l in enumerate(lines) if HDR.match(l)]
    bounds = []
    for n, i in enumerate(starts):
        j = len(lines)
        for k in range(i + 1, len(lines)):
            if TOP.match(lines[k]):
                j = k
                break
        bounds.append((i, j))
    own = owners()
    kept = [True] * len(lines)
    frags = {}
    order = 0
    for (i, j) in bounds:
        body = lines[i:j]
        # strip trailing blanks, then a trailing comment block that is set-level
        # (separated from the entry's keys by a blank line).
        end = len(body)
        while end > 0 and body[end - 1].strip() == "":
            end -= 1
        c = end
        while c > 0 and body[c - 1].lstrip().startswith("#"):
            c -= 1
        if c < end and c > 0 and body[c - 1].strip() == "":
            end = c  # trailing comment block belongs to the set, not this entry
        entry = body[:end]
        kind = HDR.match(body[0]).group(1)
        eid = None
        for l in entry:
            m = ID.match(l)
            if m:
                eid = m.group(1)
                break
        if eid is None:
            sys.exit("entry at line %d has no id" % (i + 1))
        if eid not in own:
            sys.exit("no fragment owns %r" % eid)
        order += 10
        # insert the `order` key straight after `id`, with a comment the first time
        out = []
        for l in entry:
            out.append(l)
            if ID.match(l):
                out.append("order = %d          # slot in the generated index; ties break by id" % order)
        frags.setdefault(own[eid], []).append((eid, kind, out))
        for k in range(i, i + end):
            kept[k] = False
    # rewrite the manifest without entries
    rest = [l for k, l in enumerate(lines) if kept[k]]
    # collapse runs of >2 blank lines left behind
    cleaned = []
    for l in rest:
        if l.strip() == "" and cleaned and cleaned[-1].strip() == "" :
            continue
        cleaned.append(l)
    open(MAN, "w", encoding="utf-8").write("\n".join(cleaned))
    # append entries to their fragments
    for path, entries in sorted(frags.items()):
        with open(os.path.join(REPO, path), "a", encoding="utf-8") as fh:
            for eid, kind, out in entries:
                fh.write("\n# ── validation-set membership: the entry this gate had in\n"
                         "#    validation/manifest.toml, moved here verbatim ─────────────────────────\n")
                fh.write("\n".join(out).rstrip("\n") + "\n")
        print("%-52s <- %s" % (path, ", ".join(e for e, _, _ in entries)))

main()
