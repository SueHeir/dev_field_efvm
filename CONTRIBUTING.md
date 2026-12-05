# Adding a benchmark to dev_field_efvm

**One rule: your change lives in `examples/bench_<name>/`.** Nothing about a new
benchmark requires an edit to a file another benchmark also edits — not the root
`Cargo.toml`, not `validation/manifest.toml`, not `validation/run.sh`, not
`examples/VALIDATION.md`, not `examples/VERIFICATION.md`, not the root
`.gitignore`. If you find yourself
editing one of those to land a benchmark, stop: either you have hit a case the
convention does not cover (say so in your PR, and read the "closed set" note in
the root `Cargo.toml`), or there is a simpler way to do what you want.

That rule exists for a measured reason. On 2026-12-05, 05:28–05:38 UTC, four
*approved* benchmark PRs were thrown back within ten minutes because each of
them appended to the same five files; with ~24 agents in one repo, the second
PR of any pair always conflicted on files the two PRs did not actually disagree
about. Everything shared is now **derived** from per-bench declarations instead
of being edited alongside them.

## The five minutes version

```bash
mkdir -p examples/bench_sedov
$EDITOR examples/bench_sedov/main.rs      # the gate; exits non-zero out of band
$EDITOR examples/bench_sedov/bench.toml   # declare the gate AND its index row
$EDITOR examples/bench_sedov/README.md    # evidence tier, band, honest weakness
$EDITOR examples/bench_sedov/sweep.py     # regenerates plots/ from committed output

cargo run --release -p dev_field_efvm --example bench_sedov -- <args>
python3 validation/collect.py check       # the gate declaration + the run plan
python3 tools/registry.py index           # regenerate BOTH generated indexes
python3 tools/registry.py check           # what CI asserts about them
validation/run.sh full                    # your gate is now in the set
git add examples/bench_sedov examples/VALIDATION.md examples/VERIFICATION.md
```

The only files outside your directory in that `git add` are the two
**generated** indexes, and they are generated: if two benches land together and
one conflicts, you do not hand-merge it — take either side and re-run
`tools/registry.py index`. (`examples/VERIFICATION.md` only moves at all if you
declared a `[[doc]]` page; see section 3.)

## 1. The binary: no `Cargo.toml` edit

`autoexamples = true` in the root `Cargo.toml` means cargo registers
`examples/<dir>/main.rs` as the example target `<dir>` by itself. So:

- name the directory after the target you want (`examples/bench_sedov` →
  `--example bench_sedov`);
- put the entry point in `main.rs` (a bench may have as many other `.rs` files
  in its directory as it likes — `mod helper;` resolves next to `main.rs`);
- run it with `cargo run --release -p dev_field_efvm --example <name> -- <args>`.

This changed on 2026-12-05: these binaries used to be `[[bin]]` targets, so the
old `--bin <name>` invocation is now `--example <name>`, and the built artefact
is `target/release/examples/<name>` rather than `target/release/<name>` (which
matters only if you run it directly, e.g. under `mpirun`).

**If your bench needs a cargo feature** (`mpi_backend`, which pulls
`field_p4est` and therefore p4est), an auto-discovered example cannot declare
`required-features`. Guard it in your own `main.rs` instead:

```rust
#[cfg(not(feature = "mpi_backend"))]
fn main() {
    eprintln!("bench_sedov needs --features mpi_backend (p4est)");
    std::process::exit(2);
}
```

with the real `main` behind `#[cfg(feature = "mpi_backend")]`. The property that
matters is the one the older `required-features` blocks were added for: a gate
invoked without its feature must not be able to exit 0 and be mistaken for a
pass. Exiting 2 satisfies that; exiting 0 with a friendly message does not.

**If your bench wants TWO runnable targets from one directory** — a cheap gate
and a heavy one, say, or two arms of the same study — auto-discovery cannot name
the second one: it looks only at `examples/<dir>/main.rs`. Dispatch both from
one `main.rs` on an argv subcommand (`--example bench_sedov -- arm-a`), which
needs no manifest edit and is what `bench_verification` does. Declaring the
second entry point as its own `[[example]]` block *is* the other answer, and
eight of the sixteen blocks in the root `Cargo.toml` are there for exactly this
reason (`bench_carbuncle`, `bench_ausm_plus_up`, `bench_ausm_entropy_fix` and
`bench_cfl_consistency`, two each) — but every one of them is a shared-file
edit, which is the thing this convention exists to avoid, so reach for the
subcommand first. Derive that count rather than trusting this sentence:
`grep -c '^\[\[example\]\]' Cargo.toml`.

**If your bench puts `#[test]`s in its own `main.rs`**, that is the other case
that still needs a root `Cargo.toml` block, because a cargo *example* defaults
to `test = false` where a `[[bin]]` defaulted to `true` — so `cargo test` would
compile your tests and never run them. Either

- move the tested logic into a crate under `crates/` and let the example drive
  it (preferred: it is then testable, reusable and needs no manifest edit), or
- declare the target explicitly with `test = true` (what `bench_prandtl_meyer`
  and `bench_oblique_shock` do).

`ci/assert-example-tests.py` fails the build if an `examples/` file carries
`#[test]` and the target compiling it does not say `test = true`, so this cannot
regress silently either way.

## 2. The declaration: `examples/bench_<name>/bench.toml`

One file, two readers, and it lives in your directory:

| reader | what it reads | what it produces |
|---|---|---|
| `tools/registry.py` | `[bench]`, `[[row]]` | your row in `examples/VALIDATION.md`, with every number read out of *your own* committed result files at generate time |
| `validation/collect.py` | `[[validation]]` / `[[verification]]` / `[[demo]]` | the plan `validation/run.sh` runs |

### 2a. The gate entry

```toml
[[validation]]                 # or [[verification]] (self-consistency) / [[demo]] (no verdict)
id = "sedov_self_similar"
order = 300                    # slot in the index / run sequence; ties break by id
requires_caps = ["p4est"]      # "p4est", "mpirun"; [] when your gate needs neither
mode = "full"                  # smoke = fast, every push/PR; full = heavy / MPI / p4est
kind = "cargo-bin"
example = "bench_sedov"
command = "cargo run --release -p dev_field_efvm --example bench_sedov -- examples/bench_sedov/config.toml"
tier_of_evidence = "analytical"
reference = "<the independent reference, cited; a primary source, not a fleet CSV row>"
checks = ["<what exits non-zero, with the band and where the band comes from>"]
measured = "<the numbers from the run you are committing, with host and arch>"
weakness = "<what this gate does NOT establish>"
```

Notes that save a review round:

- `order` is yours to pick; two benches choosing the same number is **not** a
  conflict (ties break by id).
- `requires_caps` is required and may be `[]`. A gate with
  `features = ["mpi_backend"]` **must** list `"p4est"`, and a gate whose
  human-facing `requires` prose mentions p4est or mpirun must list it too:
  `collect.py check` rejects the mismatch, because `run.sh` would otherwise try
  to run the gate on a box without the prerequisite instead of reporting it as
  SKIPPED by name. **A skip is never a pass** — `run.sh` names every skipped
  gate and withholds the "ALL VALIDATIONS PASSED" wording whenever anything was
  skipped.
- Two gates inside one binary: give both entries the same `command`. The plan is
  grouped by command, so the binary is invoked once and both verdicts come out
  of that single run (`bench_cfl_consistency` is the worked example).
- A gate `run.sh` must *not* run — because its declared result contains FAILs,
  or because its one gated number is host-load sensitive — sets
  `run_by_run_sh = false`, `run_by_run_sh_reason` and `expected_result`.
  `run.sh` then prints it in the log, by name, with that reason and that
  outcome, instead of a comment claiming it. Nine entries are in that position
  today; read `examples/bench_carbuncle/bench.toml` before adding a tenth.
  How many there are is a derived number, not a sentence:

  ```bash
  grep -h '^run_by_run_sh = false' examples/*/bench.toml validation/rows/*.toml | wc -l   # -> 10
  ```

  `tools/registry.py check` re-derives it and fails if this line, or the same
  line in `validation/manifest.toml` or `validation/run.sh`, disagrees.
- The verdict in `measured` and in the row is what you actually measured. A
  recorded FAIL or WITHHELD, honestly reported, is a successful outcome; a
  widened band is an automatic rejection.

### 2b. The index row

`[[row]]` is read by `tools/registry.py`, which **reads every number out of
your benchmark's own committed result file at generate time** rather than
letting you type it. That is the point: the hand-typed list it replaced had
drifted (it said `Cd 5.6312` after the viscous-energy fix moved it, and
`fitted order 0.848` after the CFL unification moved it to 0.846). Point a
`[row.value.<k>]` at a JSON path and a band, and the row cannot say something
your evidence does not. A fragment that points at a missing file, path, pattern
or band is a non-zero exit and writes nothing. The schema, including `agg`,
`count`, `check` and the (weakest, last-resort) `quote`, is documented at the
top of `tools/registry.py`.

If a gate of yours is a `cargo test` with no `examples/` directory, its
fragment is `validation/rows/<id>.toml` instead — one file per gate, so adding
one is still conflict-free.

## 3. The index and the run plan: both generated

```bash
python3 tools/registry.py index     # regenerate both indexes, then commit them
python3 tools/registry.py check     # CI: the committed indexes are what the fragments say
python3 validation/collect.py check # CI: every fragment parses and declares what run.sh needs
python3 validation/collect.py plan full   # exactly what run.sh will run, in order
VALIDATION_DRY_RUN=1 validation/run.sh full   # the same, through the harness
```

`validation/manifest.toml` keeps the **rules** — what counts as a validation, a
verification or a demo, what `mode` means, where the membership boundary is —
and no entries at all. An entry left there is fatal, not ignored.

`examples/VERIFICATION.md` is **generated too**, and it is an INDEX of long-form
pages rather than a document you edit. Prose cannot be derived from a result
file the way a table row can, so it is split by owner instead: each write-up
lives in the directory that owns the evidence it is about and declares itself
there.

**A new benchmark does not append to `examples/VERIFICATION.md`.** If your work
adds verification evidence worth a long-form write-up — an exact invariant, a
parallel-correctness argument, an order-of-accuracy study, something about the
harness itself — write it as `VERIFICATION.md` in your own directory and declare
it in your own `bench.toml`:

```toml
[[doc]]
page = "VERIFICATION.md"     # relative to this fragment's directory
order = 40                   # slot in the index; ties break by path
title = "What this page establishes, in one line"
summary = """Two or three sentences: evidence tier, what is gated, and what it does NOT establish."""
```

Then `python3 tools/registry.py index` and commit the regenerated index.
`registry.py check`, which CI runs, fails if the index is stale, if a declared
page is not in the tree, or if two fragments claim the same page. Your gate's
PASS/FAIL and numbers still go in your `[[row]]` and reach `VALIDATION.md` from
there; the page is the long form beside them.

A crate, not an example, can own a page the same way: `crates/<name>/bench.toml`
with a `[bench] name` matching the directory and no gate entry at all is a valid
fragment (`crates/cfd_test_harness` is the worked example). A fragment that
declares a `[[doc]]` and no `[[row]]` is fine for that reason — it is in the
verification index instead — and does not need the `indexed = false` escape,
which exists for a benchmark that is in NEITHER index.

One directory may own MORE than one page, each with its own `[[doc]]` block and
its own `order`, when they are about different things:
`examples/bench_verification/` owns `VERIFICATION.md` (the finite-volume core's
verification evidence) and `VERIFICATION-harvest.md` (the before/after proof
that moving its result sink into a crate changed no verdict). Two pages in one
directory are still two files in one directory, so two agents editing them do
not collide; two sections in one shared document do.

## 4. Ignore rules: `examples/bench_<name>/.gitignore`

The root `.gitignore` is generic and closed to per-bench entries. It ignores
everything under `examples/*/out/` — matching the *files*, not the directory, so
your bench can re-include its own committed evidence from its own `.gitignore`:

```gitignore
# examples/bench_sedov/.gitignore
!out/json/
!out/json/*.json      # the committed per-case evidence
out/log/              # raw stdout, regenerated by sweep.py
```

(Re-inclusion only works because the root pattern does not exclude the
directory itself; git cannot re-include a file whose parent directory is
excluded. `examples/bench_carbuncle` is the worked example.)

## 5. Before you push

```bash
python3 validation/collect.py check
python3 tools/registry.py check
cargo metadata --format-version 1 --no-deps | python3 -I ci/assert-example-tests.py
cargo build --release --workspace --all-targets
cargo test --release --workspace
validation/run.sh                              # smoke
validation/run.sh full                         # if your gate is `full`
```

Heavy builds, test suites and sweeps go to the Mac minis first
(`~/projects/fleet/bin/mac-run -- <cmd>`); the p4est gates are Linux-only here,
because the Macs have no p4est. Record the host and arch for every number you
report — `validation/run.sh` is bash-3.2- and python-3.9-clean so that it runs
on macOS unchanged, which is why `collect.py` carries its own small TOML parser
and `check` compares that parser against `tomllib` on every committed fragment.
`tools/registry.py` needs python 3.11+; on a Mac run it as
`uv run --no-project --python 3.12 python tools/registry.py ...`.

Rebase on `origin/main` right before pushing. With the per-bench layout the only
file you can still collide on is the generated index, and the fix for that is
`tools/registry.py index`, not a hand merge.

## Rebasing a branch that was written before this convention (2026-12-05)

If your branch already adds a benchmark the old way — a `[[bin]]` block in the
root `Cargo.toml`, rows appended to `validation/manifest.toml` and
`examples/VALIDATION.md` — then after rebasing onto this convention:

1. **Delete your `[[bin]]` block.** Your `examples/<dir>/main.rs` is already
   discovered as the example target `<dir>`; change your commands from
   `--bin <name>` to `--example <name>`. (Leaving the block in place *works* —
   cargo warns that the file is in two build targets and builds both — but if
   your bin carried `required-features`, the auto-discovered example will not
   have them, and the feature-less `cargo build --workspace --all-targets` that
   CI runs will then try to compile your p4est code and fail. Delete the block
   and guard `main.rs` with `#[cfg(...)]` as above.)
2. **Move your manifest entry** into `examples/<your dir>/bench.toml`, beside
   your `[[row]]`, and add the `order` and `requires_caps` keys.
3. **Do not hand-merge `examples/VALIDATION.md`.** Take either side, then
   `python3 tools/registry.py index`.
4. `python3 validation/collect.py check` and `python3 tools/registry.py check`
   before you push.

Your conflicts should then be confined to the generated index, and that one is
resolved by regenerating it.
