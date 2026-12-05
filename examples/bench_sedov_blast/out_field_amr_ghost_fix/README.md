# `out_field_amr_ghost_fix/` — reported, **not** this benchmark's evidence

These four JSONs are **not** part of the gated matrix and `sweep.py` never reads
them: it globs `out/*.json` only. They are the raw output of the two arms
described in the main README's section 6.0, finding 1, kept here so that section
is auditable rather than asserted.

**What they are.** The same `bench_sedov_blast` binary as `out/`, built twice
against a read-only clone of FIELD and nothing else changed:

| file | FIELD commit | what that commit is |
|---|---|---|
| `prefix_amr_n400.json`, `prefix_amr_n400_noref.json` | `73bb9ab` | `fdbfbe7^` — the commit immediately **before** the ghost-band fix |
| `postfix_amr_n400.json`, `postfix_amr_n400_noref.json` | `fdbfbe7` | `field_amr: mirror refinement into the ghost band, and gate it` |

Both commits are on FIELD's branch
`auto/cfd-field-amr-coarse-fine-energy-conservation`, which is **not in FIELD's
`main`**. This repo's `Cargo.lock` pins FIELD at `8732e02`, so nothing here can
be reproduced by building this repo as committed — which is exactly why these
files are segregated from `out/` instead of replacing it.

**Why both arms, rather than just the fixed one.** `prefix_*` reproduces the
committed `out/amr_n400.json` in every gated field, which is what licenses
reading the difference between the two arms as the effect of that one FIELD
commit rather than of the hundred-odd FIELD commits between `8732e02` and that
branch. `*_noref` is the second control: with `--amr-radius 0` there is no
refinement to mirror, and the two arms are bit-identical.

**Host:** `Elizabeths-Mac-Mini` (mini-1), `aarch64-apple-darwin`, Rust stable,
`--max-secs 1200`, all four exit 0. No wall time here is performance data.

When FIELD `main` carries `fdbfbe7`, the right move is to rerun the real matrix
and re-gate G6 — `cfd-efvm-sedov-amr-n400-restale` — and delete this directory,
not to promote these files into `out/`.
