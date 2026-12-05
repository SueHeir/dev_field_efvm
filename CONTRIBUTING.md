# Adding a benchmark to dev_field_efvm

**One rule: your change lives in `examples/bench_<name>/`.** Nothing about a new
benchmark requires an edit to a file another benchmark also edits — not the root
`Cargo.toml`, not `validation/manifest.toml`, not `validation/run.sh`, not
`examples/VALIDATION.md`, not the root `.gitignore`. If you find yourself
editing one of those to land a benchmark, stop: either you have hit a case the
convention does not cover (say so in your PR, and read the "closed set" note in
the root `Cargo.toml`), or there is a simpler way to do what you want.

That rule exists for a measured reason. On 2026-12-05, 05:28–05:38 UTC, four
*approved* benchmark PRs were thrown back within ten minutes because each of
them appended to the same five files; with ~24 agents in one repo, the second
PR of any pair always conflicted on files the two PRs did not actually disagree
about. Everything shared is now **generated** from per-bench declarations
instead of being edited alongside them.

## The five minutes version

```bash
mkdir -p examples/bench_sedov
$EDITOR examples/bench_sedov/main.rs        # the gate; exits non-zero out of band
$EDITOR examples/bench_sedov/manifest.toml  # declare the gate (see below)
$EDITOR examples/bench_sedov/README.md      # evidence tier, band, honest weakness
$EDITOR examples/bench_sedov/sweep.py       # regenerates plots/ from committed output

cargo run --release -p dev_field_efvm --example bench_sedov -- <args>
python3 validation/collect.py write-index   # regenerate examples/VALIDATION.md
python3 validation/collect.py check         # what CI asserts
validation/run.sh full                      # your gate is now in the set
git add examples/bench_sedov examples/VALIDATION.md
```

The only file outside your directory in that `git add` is the **generated**
index, and it is generated: if two benches land together and it conflicts, you
do not hand-merge it — take either side and re-run `write-index`.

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

## 2. The gate declaration: `examples/bench_<name>/manifest.toml`

`validation/collect.py` collects every `examples/*/manifest.toml` and
`crates/*/manifest.toml` into one logical manifest. `validation/run.sh` runs the
plan it produces, and `examples/VALIDATION.md` is generated from it, so this one
file is how your gate enters the set:

```toml
[[validation]]                 # or [[verification]] (self-consistency) / [[demo]] (no verdict)
id = "sedov_self_similar"
mode = "full"                  # smoke = fast, every push/PR; full = heavy / MPI / p4est
kind = "cargo-bin"
example = "bench_sedov"
command = "cargo run --release -p dev_field_efvm --example bench_sedov -- examples/bench_sedov/config.toml"
tier_of_evidence = "analytical"
reference = "<the independent reference, cited; a primary source, not a fleet CSV row>"
checks = ["<what exits non-zero, with the band and where the band comes from>"]
measured = "<the numbers from the run you are committing, with host and arch>"
weakness = "<what this gate does NOT establish>"

order = 300                    # slot in the index / run sequence; ties break by id
requires_caps = ["p4est"]      # "p4est", "mpirun"; omit when your gate needs neither
doc_case = "[bench_sedov](bench_sedov/README.md)"
doc_evidence = "analytical (self-similar blast)"
doc_mode = "full"
doc_result = "PASS — <the one-line result the index shows>"
```

Notes that save a review round:

- `order` is yours to pick; two benches choosing the same number is **not** a
  conflict (ties break by id).
- A gate with `features = ["mpi_backend"]` **must** list `"p4est"` in
  `requires_caps`. `collect.py check` rejects it otherwise, because `run.sh`
  would then try to run it on a box without p4est instead of reporting it as
  SKIPPED by name. A skip is never a pass.
- Two gates inside one binary: give both entries the same `command`. The plan is
  grouped by command, so the binary is invoked once and both verdicts come out
  of that single run (`bench_cfl_consistency` is the worked example).
- A gate `run.sh` must *not* run (because its declared result contains FAILs,
  say) sets `run_by_run_sh = false` **and** `expected_result`, and argues the
  case in a comment in its own fragment. `run.sh` then names it in the log as
  not-run rather than hiding it. `examples/bench_carbuncle` is the one such
  entry today; read it before adding a second.
- The verdict in `doc_result`/`measured` is what you actually measured. A
  recorded FAIL or WITHHELD, honestly reported, is a successful outcome; a
  widened band is an automatic rejection.

## 3. The index: generated, never hand-edited

`examples/VALIDATION.md` carries a generated-file banner and comes from the
`doc_*` keys plus the prose template `validation/VALIDATION.md.in`. Run

```bash
python3 validation/collect.py write-index
```

and commit the result. CI runs `python3 validation/collect.py check`, which
fails with a diff when the committed index is not what the fragments generate,
when a fragment is missing a key `run.sh` needs, or when two entries share an
`id`. (It also cross-checks the small fallback TOML parser `collect.py` carries
for the Mac minis' python 3.9 against `tomllib`.)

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
cargo build --workspace --all-targets          # serial graph
validation/run.sh                              # smoke
validation/run.sh full                         # if your gate is `full`
```

Heavy builds, test suites and sweeps go to the Mac minis first
(`~/projects/fleet/bin/mac-run -- <cmd>`); the p4est gates are Linux-only here,
because the Macs have no p4est. Record the host and arch for every number you
report — `validation/run.sh` is bash-3.2- and python-3.9-clean so that it runs
on macOS unchanged.

Rebase on `origin/main` right before pushing. With the per-bench layout the only
file you can still collide on is the generated index, and the fix for that is
`write-index`, not a hand merge.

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
2. **Move your manifest rows** into `examples/<your dir>/manifest.toml` and add
   the `order`, `requires_caps` (if any) and `doc_*` keys.
3. **Do not hand-merge `examples/VALIDATION.md`.** Take either side, then
   `python3 validation/collect.py write-index`.
4. `python3 validation/collect.py check` before you push.

Your conflicts should then be confined to the generated index, and that one is
resolved by regenerating it.
