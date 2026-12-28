# `examples/_sweeplib/` — the crash-safe case runner

Two files, one job: **a finished case must be impossible to lose, and an
unfinished one must be impossible to report as a result.**

| file | side | what it owns |
|---|---|---|
| `cfd_verify::case_runner` (`crates/cfd_verify/src/case_runner.rs`) | Rust, in the case example | the STATUS line, the hard wall-clock cap, the verdict, the atomic per-case JSON write, the host/target stamp, the timing figures |
| [`sweeplib.py`](sweeplib.py) | Python, in the bench's `sweep.py` | the four stages (`--plan`, `--anchor`, `--build`, `--run`, `--plot`), the `--no-sync` rule, the `NO_RESULT` stub, the reading-side verdict check |

The directory is named with a leading underscore so it sorts above the
`bench_*` directories and reads as "not a benchmark". It is **not** a crate:
the examples are `[[bin]]` targets of the root package, so the Rust half is
included as a source module.

## 1. Why this exists

Between 2026-12-04 and 2026-12-05, **thirteen `cfd` goals** in this repo died
with one line in the fleet log:

```
no STATUS line; timed out or crashed
```

That message is the whole problem. It means the reviewer got no FAIL, no
partial table, and not even the name of the case that was in flight — and that
cases which had already finished went down with the process that was still
running. The fix is not "run faster". It is to make losing a finished case
structurally impossible, and to make a cut-short case say so.

Two implementations in this repo had already solved the two halves of that,
independently, and each only had its own half:

* **`bench_riemann_suite/main.rs`** (goal `cfd-efvm-riemann-suite-retry2`) got
  the Rust side right — a STATUS line printed *before* the run because two
  earlier attempts at that goal had died with exactly this symptom; a per-case
  JSON written to a temp name and `rename(2)`d into place the instant the case
  finished; a recorded wall-clock cap; and a `--anchor` mode that measures one
  case before the matrix is launched.
* **`bench_carbuncle/sweep.py`** (goal `cfd-efvm-carbuncle-retry`) got the
  Python side right — four separate stages, `mac-run --no-sync` so a concurrent
  `rsync -a --delete` cannot eat another case's unpulled result, a `NO_RESULT`
  stub instead of a hole, and plots regenerated only from committed JSON.

Keeping them apart had a cost beyond duplication: the two **disagreed on what
to call a case that ran out of wall clock** — `INCOMPLETE` in one, `WITHHELD` in
the other. Two names for one state is precisely how a timeout ends up quoted as
a pass. There is one name now, and it is `WITHHELD`.

## 2. The six guarantees

Each is a mechanic, not a convention, and each is in exactly one place.

1. **A STATUS line before any compute.** `case_runner::status_start` is the
   first thing a case prints, before the mesh exists. A log truncated by
   `kill -9` still names the case. "No STATUS line" can then only mean "died
   before it started" — a different and far rarer bug than "died somewhere in a
   matrix of 17".

2. **A hard per-case wall clock, recorded rather than merely enforced.**
   `case_runner::WallCap` is polled from the time loop; `cap.trip(step, steps)`
   returns `Stop::WallClock` and prints why, so a call site cannot forget to
   record the reason. It is *cooperative* on purpose: a watchdog thread that
   killed the process at the cap would leave no JSON at all, which is the
   failure this library exists to prevent. The involuntary backstop is the shell
   `timeout` at `cap + 120 s` in `sweeplib.py`, for a loop that has genuinely
   wedged.

3. **WITHHELD, never PASS — checked twice.** `case_runner::verdict(breached,
   stop)` is the single place a case is labelled, and it *cannot* return `PASS`
   for a case that did not run its declared budget. `sweeplib.classify(rec)`
   re-applies the same rule on the reading side, and is deliberately stricter:
   a record claiming `PASS` with a `stop_reason` outside
   `COMPLETE_STOP_REASONS` is downgraded to `WITHHELD`, which covers a stale
   JSON from an older binary, a hand-edited one, and a future bench that forgets
   to route its verdict through `verdict()`. A breach of the band is still a
   `FAIL` whether or not the budget finished: an instability that has already
   been observed does not become unobserved by running longer.

4. **Per-case JSON written atomically, the instant the case finishes.**
   `case_runner::write_case_json` writes a unique same-directory temp file
   (`<dir>/.<name>.<pid>.<nanos>.<seq>.tmp`, created exclusively), syncs it,
   and `rename(2)`s it onto the target. `rename` within a directory is atomic,
   so every reader — `--plot`, or `mac-run --pull` racing a kill — sees either
   nothing, or the old file, or the whole new one, and concurrent writers never
   race on a shared temp filename. `sweeplib.py` uses the same unique-temp +
   `os.replace()` pattern for `NO_RESULT` stubs, and isolates each attempt's
   remote output path so a stale remote JSON can never mask a crash or timeout.
   A plain `fs::write` truncates first and can be caught at zero bytes, which
   reads downstream as "unparseable JSON" and loses a case that had in fact
   succeeded. (`bench_carbuncle` used a plain `fs::write` before this library;
   that is the hole this closes.)

5. **`--build` is the single upload point, and `--run` uses `--no-sync`.**
   Load-bearing, not an optimisation. `mac-run` uploads with
   `rsync -a --delete`, so a second case starting while a first is still running
   would delete the first case's not-yet-pulled JSON **on the Mac**: a finished
   case would vanish because a *later* case started. The consequence you must
   remember is the price of the guarantee — **re-run `--build` after any source
   edit, even when nothing needs recompiling.**

6. **A case with no result is an outcome, not an absence.** If a case produces
   no JSON at all, `sweeplib` writes a stub carrying the case id, the host, the
   harness exit code and a `stop_reason` that distinguishes
   `killed_by_harness_timeout` (124/137) from `mac_unavailable` (75) from
   `ssh_failed` (255). A hole in `out/json/` is indistinguishable from a case
   nobody ran; a stub is not. If the case has a record of an earlier run, that
   record stays, the case is printed as a `FAIL`, and `--plot` in the same call
   does nothing. `--run` exits non-zero only in these two cases, because that is
   a harness fault — a `FAIL` that a case wrote itself is a deliverable and exits 0.

Plus one that is about honesty rather than survival:

7. **`--anchor` before `--run`.** One case, measured end to end, then the whole
   matrix projected from its microseconds per cell-step. The goals that died
   here launched matrices nobody had costed. The projection is linear in a
   `work` figure the benchmark declares (conventionally `steps * cells`) and says
   out loud that it is an extrapolation from one case.

## 3. What is deliberately *not* here

Nothing in this directory decides a band, a physical constant, a mesh, or what
a case measures. This library cannot change a result; it can only decide whether
a result survives, and what it is allowed to be called. Physics stays in the
benchmark.

## 4. Using it

### Rust side

```rust
use cfd_verify::case_runner::{self, arg, host, target, write_case_json, Stop, WallCap};

fn main() {
    let max_seconds: f64 = arg("--max-seconds", "1800").parse().unwrap();
    let json_path = arg("--json", "");

    // 1. STATUS first, before any compute.
    case_runner::status_start("mycase:hllc", &format!("n=256 cap={max_seconds}s"));

    let cap = WallCap::start(max_seconds);
    let mut stop = Stop::Complete;
    let mut steps_done = 0u64;
    loop {
        if steps_done >= steps { break; }
        // 2. One poll per step; the reason is recorded, not inferred.
        if let Some(s) = cap.trip(steps_done, steps) { stop = s; break; }
        steps_done += 1;
        /* ... */
    }

    // 3. One place decides the label, and it cannot say PASS for a capped case.
    let verdict = case_runner::verdict(breached, stop);
    let timing = case_runner::timing(cap.elapsed(), steps_done, cells as u64);

    let mut j = String::from("{\n");
    j.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    j.push_str(&format!("  \"stop_reason\": \"{}\",\n", stop.key()));
    j.push_str(&timing.json_fields());                    // wall/steps/cells/us
    j.push_str(&format!("  \"host\": \"{}\",\n", host())); // provenance
    j.push_str(&format!("  \"target\": \"{}\"\n", target()));
    j.push_str("}\n");

    // 4. Atomic, the moment the numbers exist — before tables, before CSVs.
    write_case_json(&json_path, &j);
    case_runner::status_done("mycase:hllc", verdict, stop, "...");
}
```

Each binary uses only part of the surface, so the module carries a
module-level `#![allow(dead_code)]` rather than an attribute per item.

### Python side

```python
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "_sweeplib"))
from sweeplib import Case, Sweep, classify, fmt

def cases() -> list[Case]:
    return [Case(id="hllc_n256", bin="bench_mine", cap=1200, group="main",
                 args=["--flux", "hllc", "--n", "256"],
                 work=steps * cells, anchor=True,
                 meta=dict(flux_key="hllc", n=256))]

def plot(sweep: Sweep) -> int:
    sweep.ensure_plot_deps()
    recs = sweep.load_json()          # the ONLY input to --plot
    ...
    sweep.update_readme(table_md)     # between <!-- RESULTS:BEGIN/END -->
    return 0

if __name__ == "__main__":
    sys.exit(Sweep(name="bench_mine", bench_dir=HERE, cases=cases(),
                   build_bins=["bench_mine"], plot=plot).main())
```

`sweep.py --json` / `--max-seconds` are appended by the harness, so a case can
never be launched without either. `Sweep.__init__` refuses duplicate case ids,
because two cases sharing an id silently overwrite each other's evidence.

A script that starts its cases itself and then grades the files on disk takes `record_stamps(files)` before the
run and stops if `not_rewritten(stamps)` names any file: a crashed case leaves the record of an earlier run in place.

### Running it

```bash
python3 examples/bench_mine/sweep.py --plan     # the matrix, no compute
python3 examples/bench_mine/sweep.py --anchor   # one case, timed; costs the matrix
python3 examples/bench_mine/sweep.py --build    # once per Mac; the ONLY upload
python3 examples/bench_mine/sweep.py --run      # every case, both Macs
python3 examples/bench_mine/sweep.py --plot     # plots + README table from JSON
```

If `mac-run` reports no usable Mac (exit 75), `--local` is the mac-fleet
fallback — identical per-case JSON, cap, `stop_reason` and stub; only
`host`/`target` differ, which is exactly why they are recorded. Submit it
through the queue, never in the foreground.

## 5. Adding a completion mode

`sweeplib.COMPLETE_STOP_REASONS` is the allowlist of `stop_reason` values that
may carry a `PASS`:

| `stop_reason` | meaning | from |
|---|---|---|
| `steps_complete` | ran the declared step budget | `bench_carbuncle` |
| `reached_t_out` | integrated to the declared output time | `bench_riemann_suite` |
| `converged` | hit a declared residual floor | steady-state benches |

Extend it when a benchmark adds a genuinely new way of finishing. **Never**
extend it to make a capped case scoreable — that is a widened band wearing a
different hat, and `INCOMPLETE`/`WITHHELD` is in the deny list for the same
reason.

## 6. Who uses it

| benchmark | status |
|---|---|
| [`bench_carbuncle`](../bench_carbuncle/README.md) | **switched**, local copies deleted. All 17 committed records reproduced: same verdicts, same `Dmax`/`N`/`P`/grade/residual digits, byte-identical plots; only the `wall [s]` column moved, which is the Mac's clock. |
| `bench_riemann_suite` | **not switched — it is not on `main`.** It exists only on the unmerged branch `origin/auto/cfd-efvm-riemann-suite-retry2`, whose diff against `main` is 105 files and ~19k lines of another goal's work. Its Rust-side pattern is harvested here in full (guarantees 1, 2, 4, 7 and the `WITHHELD` spelling all come from it), but there was nothing on `main` to switch. See the FOLLOWUP on the PR that added this directory. |

New benchmarks should start here rather than copying either of the two
originals.
