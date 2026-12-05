# `run8-incomplete/` — 13 of the 15 shards of a sweep that did not finish

These are **not** this benchmark's records. The committed measurement is run 7,
in the parent directory; `sweep.py` globs `results/*.jsonl` non-recursively, so
nothing in here is ever read by the gate, the plot or the index.

They are kept because the claim they support would otherwise be unreproducible
from the tree. Run 8 was the eighth full re-measurement, dispatched on
`origin/main` `9d2bc18`, and **it did not complete**: mini-1 was `BAD` and mini-2
was held at `active=4/4` by other agents' jobs, so the two lowest-Mach shards of
the **gated** row (`M = 0.003` and `M = 0.01` at `N = 64`) exited `mac-run` code
75 without ever getting a slot, and `sweep.py` refused to fit A1/A2 over the
surviving three Mach numbers against a band declared for five. No `q`, no `s` and
no verdict is claimed from run 8 anywhere.

What these 13 records do establish, and the only thing they are cited for, is
that every shard that *did* run on that base came back bit-identical to run 7's:

    examples/bench_low_mach/rerun_compare.py \
        examples/bench_low_mach/results/run8-incomplete

`rerun_compare.py` fails on a key-set disagreement, so pointing it at the parent
`results/` (15 records) against this directory (13) will correctly refuse. To
reproduce the comparison that is quoted in the README, compare against the
matching 13 — the 15 committed records minus `asymptotic-gated-m0.003-n64.jsonl`
and `asymptotic-gated-m0.01-n64.jsonl`:

    d=$(mktemp -d -p "${TMPDIR:-$HOME/scratch}") && \
    for f in examples/bench_low_mach/results/run8-incomplete/*.jsonl; do \
        cp "examples/bench_low_mach/results/$(basename "$f")" "$d/"; done && \
    examples/bench_low_mach/rerun_compare.py "$d" \
        examples/bench_low_mach/results/run8-incomplete

which prints `compared 208 scalar fields and 13 ke_history series over 13
matched records` and `VERDICT: every compared field is bit-identical`.
