#!/usr/bin/env python3
"""Crash-safe sweep harness — the **Python half** of `examples/_sweeplib/`.

Pair this with `case_runner.rs`, which is the Rust half. Between them they kill
one failure mode: between 2026-12-04 and 2026-12-05, thirteen `cfd` goals in
this repo died with

    no STATUS line; timed out or crashed

and took every already-finished case down with them. Nothing here can lose a
finished case, and nothing here can report an unfinished one as a result.

Four explicit stages, separate invocations on purpose
-----------------------------------------------------
    <bench>/sweep.py --plan      # print the case matrix and exit; no compute
    <bench>/sweep.py --anchor    # run ONE case end to end, then cost the matrix
    <bench>/sweep.py --build     # cargo build --release, once per Mac host
    <bench>/sweep.py --run       # every case concurrently, split across the Macs
    <bench>/sweep.py --plot      # regenerate plots + README table from out/json/

Why it is shaped this way
-------------------------
1. **Build once per host.** `mac-run` keeps a persistent remote `target/` per
   worktree, so one `cargo build --release` per Mac makes every subsequent
   `cargo run --release` a no-op recompile. Two builds is the floor with two
   hosts that do not share a filesystem; it is *not* two builds per case.

2. **`--build` is the single upload point, and `--run` uses `--no-sync`.**
   This is load-bearing, not an optimisation. `mac-run`'s upload is
   `rsync -a --delete`; a second case starting while a first is still running
   would delete the first case's not-yet-pulled JSON *on the Mac*, so a finished
   case would vanish because a later case started. `--run` therefore runs
   against what `--build` already put there. The consequence you must remember:
   **after any source edit, re-run `--build`, even when nothing needs
   recompiling.**

3. **One JSON per case, pulled the moment that case finishes.** Each case is its
   own `mac-run` invocation with its own `--pull`, so a completed case's evidence
   is on local disk before the next case ends. A timeout, a killed sweep or a
   dead Mac cannot destroy work that already finished. The Rust side writes that
   JSON through `case_runner::write_case_json`, i.e. temp-file + `rename(2)`, so
   a `--pull` racing a kill cannot capture a half-written record either.

4. **A hard per-case wall clock, recorded, with an involuntary backstop.** Each
   binary takes `--max-seconds` and stops *itself* at that point, writing
   `stop_reason` into its JSON. A shell `timeout` at `cap + TIMEOUT_GRACE` is the
   backstop for a loop that has genuinely wedged; if *that* fires there is no
   JSON, so this harness writes a stub with
   `stop_reason = "killed_by_harness_timeout"` and `verdict = "NO_RESULT"`.
   **A case with no result is a reportable outcome, not an absence.**

5. **WITHHELD can never be quoted as a PASS.** `case_runner::verdict` enforces
   that on the writing side; `classify()` below re-applies the same rule on the
   reading side, so a stale or hand-edited JSON that claims `PASS` with a
   non-completing `stop_reason` is still downgraded to `WITHHELD`. Two
   independent checks, because this is the one that turns a timeout into a false
   result.

6. **Plots are a separate stage over committed JSON.** `--plot` touches no
   compute and no Mac. It reads `out/json/*.json` and nothing else, so the
   figures in a README can be regenerated from a fresh clone.

7. **`--anchor` before `--run`.** One case, measured end to end, then the whole
   matrix projected from its microseconds per cell-step. The goals that died
   here launched matrices nobody had costed.

Using it from a benchmark's `sweep.py`
--------------------------------------
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_sweeplib"))
    from sweeplib import Case, Sweep, classify, fmt

    def cases() -> list[Case]:
        return [Case(id="...", bin="...", args=[...], cap=1200, group="...",
                     work=steps * cells, anchor=True)]

    def plot(sweep) -> int:
        recs = sweep.load_json()
        ...

    if __name__ == "__main__":
        sys.exit(Sweep(name="bench_foo", bench_dir=Path(__file__).resolve().parent,
                       cases=cases(), build_bins=["foo_a", "foo_b"],
                       plot=plot).main())

Provenance: stages 1-6 are `bench_carbuncle/sweep.py` as it already worked
(goal `cfd-efvm-carbuncle-retry`, 2026-12-05), generalised off that one
benchmark's case shape. Stage 7 and the `WITHHELD` spelling are
`bench_riemann_suite/main.rs --anchor` (goal
`cfd-efvm-riemann-suite-retry2`). Nothing here decides a band, a physical
constant or what a case measures.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path

MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

# Seconds added to a case's own cap before the shell `timeout` fires. The
# binary is expected to stop itself first and write its JSON; this only catches
# a wedged loop, and the margin has to cover process start plus the JSON write.
TIMEOUT_GRACE = 120

# `stop_reason` values that mean "the case ran its declared budget to the end".
# Only these can carry a PASS. Extend when a benchmark adds a new completion
# mode -- never to make a capped case scoreable.
#   steps_complete  : ran the declared step budget      (bench_carbuncle)
#   reached_t_out   : integrated to the declared t_out   (bench_riemann_suite)
#   converged       : hit a declared residual floor      (steady-state benches)
COMPLETE_STOP_REASONS = frozenset({"steps_complete", "reached_t_out", "converged"})

# Verdict labels. `INCOMPLETE` is the name `bench_carbuncle` used for WITHHELD
# before this library existed; it is accepted on read so already-committed JSON
# still classifies, but nothing writes it any more. Two names for one state is
# how a withheld case gets quoted as a pass.
PASS, FAIL, WITHHELD, NO_RESULT = "PASS", "FAIL", "WITHHELD", "NO_RESULT"
_WITHHELD_ALIASES = frozenset({WITHHELD, "INCOMPLETE"})

# Strict character sets for filesystem- and shell-safe identifiers/flags.
_SAFE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_SAFE_FLAG_RE = re.compile(r"^--?[A-Za-z0-9][A-Za-z0-9._-]*$")


def host_label() -> str:
    """The label a record gives the machine it was made on.

    `MAC_RUN_HOST` if it is set and not empty, else `<os>-<arch>`, for example
    `linux-x86_64` or `macos-arm64`; never the machine's own network name.
    """
    label = os.environ.get("MAC_RUN_HOST", "").strip()
    if label:
        return label
    system = platform.system().lower()
    return f"{'macos' if system == 'darwin' else system}-{platform.machine()}"


_MAC_HOSTS: dict[str, str] = {}


def mac_host(label: str) -> str:
    """The name to give `mac-run --host` for the Mac called `label`.

    Sweeps call the Macs `macos-arm64-a` and `macos-arm64-b` in everything they
    print and write. `mac-run` knows them by other names, and its `--status`
    lists both, so the name is looked up there and never written down here.
    Anything that is not such a label, `auto` for one, is returned unchanged. So
    is a label `mac-run` does not list, which it then refuses by name.
    """
    if not re.fullmatch(r"macos-arm64-[a-z]", label):
        return label
    if label not in _MAC_HOSTS:
        try:
            out = subprocess.run([str(MAC_RUN), "--status"], capture_output=True,
                                 text=True, timeout=120).stdout
        except (OSError, subprocess.TimeoutExpired):
            out = ""
        for line in out.splitlines():
            # Only the columns: the message after them can name another Mac.
            words = line.partition("active=")[0].split()
            for word in words[1:]:
                if re.fullmatch(r"macos-arm64-[a-z]", word):
                    _MAC_HOSTS[word] = words[0]
    return _MAC_HOSTS.get(label, label)


def _validate_identifier(value: str, label: str) -> None:
    if (
        not isinstance(value, str)
        or not _SAFE_ID_RE.match(value)
        or ".." in value
    ):
        raise ValueError(
            f"invalid {label} {value!r}: must match {_SAFE_ID_RE.pattern} "
            f"and must not contain '..'"
        )


def _validate_flag(value: str, label: str) -> None:
    if not isinstance(value, str) or not _SAFE_FLAG_RE.match(value):
        raise ValueError(
            f"invalid {label} {value!r}: must match {_SAFE_FLAG_RE.pattern}"
        )


def _validate_rel_path(value: str, label: str) -> None:
    if not isinstance(value, str) or not value or "\x00" in value:
        raise ValueError(
            f"invalid {label} {value!r}: must be a non-empty relative path"
        )
    p = Path(value)
    if p.is_absolute() or ".." in p.parts:
        raise ValueError(
            f"invalid {label} {value!r}: must be a relative path without '..'"
        )


def _validate_hosts(hosts: list[str]) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for h in hosts:
        hs = h.strip() if isinstance(h, str) else ""
        if not hs:
            continue
        _validate_identifier(hs, "host")
        if hs not in seen:
            seen.add(hs)
            out.append(hs)
    if not out:
        raise ValueError("at least one host is required")
    return out


def _validate_positive_int(value: int, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(f"{label} must be an integer >= 1 (got {value!r})")
    return value


def _atomic_write_text(path: Path, text: str) -> None:
    """Write `text` to `path` via a unique same-directory temp file + os.replace()."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=str(path.parent),
    )
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, path)
    except BaseException:
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise


# ─── The case matrix ──────────────────────────────────────────────────────────

@dataclass
class Case:
    """One case of a sweep: one process, one JSON, one row of the results table."""

    id: str
    """Unique, filesystem-safe. Names `out/json/<id>.json` and `out/log/<id>.log`."""

    bin: str
    """`cargo run --release --example <bin>`."""

    args: list[str]
    """Everything the binary needs except `--json` and `--max-seconds`, which
    this harness appends so a case can never be launched without either."""

    cap: int
    """Hard per-case wall clock in seconds, passed as `--max-seconds`."""

    gated: bool = True
    """False for a diagnostic or control that is reported but does not gate.
    A non-gating case still gets a JSON and still cannot be lost."""

    group: str = ""
    """Which sub-problem of the benchmark this is. Written into a NO_RESULT stub
    as `case`, so the plot stage can route a stub to the right table."""

    work: float = 0.0
    """Declared relative cost, conventionally `steps * cells`. Used only by
    `--anchor` to project this case's wall clock from the measured one. 0 means
    "not declared", and `--anchor` says so rather than guessing."""

    anchor: bool = False
    """Exactly one case of a sweep should set this: the cheapest *gated* case,
    which `--anchor` runs end to end before the matrix is launched."""

    meta: dict = field(default_factory=dict)
    """Extra scalar fields copied verbatim into a NO_RESULT stub (`mach`,
    `cells_per_d`, `flux_key`, ...), so a stub row carries the same identity
    columns as a real one and the plot stage needs no special case."""


# ─── Reading results back ─────────────────────────────────────────────────────

def classify(rec: dict) -> str:
    """The verdict a record is *allowed* to be quoted as.

    Mirrors `case_runner::verdict` on the reading side, and is deliberately the
    stricter of the two: a record claiming `PASS` with a `stop_reason` that is
    not a completion reason is downgraded to `WITHHELD`. That covers a stale
    JSON from an older binary, a hand-edited one, and a future bench that
    forgets to route its verdict through `case_runner::verdict`.

    Returns one of PASS / FAIL / WITHHELD / NO_RESULT.
    """
    v = str(rec.get("verdict") or NO_RESULT).upper()
    if v == NO_RESULT:
        return NO_RESULT
    if v == FAIL:
        return FAIL
    if v in _WITHHELD_ALIASES:
        return WITHHELD
    if v == PASS:
        if str(rec.get("stop_reason") or "") not in COMPLETE_STOP_REASONS:
            return WITHHELD
        return PASS
    # An unknown label is not a pass. Say what it was rather than inventing one.
    return WITHHELD


def fmt(v, spec="{:.5f}", none="n/a") -> str:
    """Format a possibly-missing, possibly-non-numeric JSON scalar for a table."""
    if v is None:
        return none
    try:
        return spec.format(float(v))
    except (TypeError, ValueError):
        return str(v)


# ─── The harness ──────────────────────────────────────────────────────────────

class Sweep:
    """Four-stage crash-safe driver for one benchmark's case matrix."""

    def __init__(
        self,
        *,
        name: str,
        bench_dir: Path,
        cases: list[Case],
        build_bins: list[str],
        plot=None,
        json_flag: str = "--json",
        cap_flag: str = "--max-seconds",
        extra_pull: tuple[str, ...] = (),
    ) -> None:
        self.name = name
        self.dir = Path(bench_dir).resolve()
        self.repo = self.dir.parent.parent
        self.json_dir = self.dir / "out" / "json"
        self.log_dir = self.dir / "out" / "log"
        self.plot_dir = self.dir / "plots"
        self._kept_old = False  # a case crashed and left the record of an earlier run
        self.cases = list(cases)
        self.build_bins = list(build_bins)
        self._plot = plot
        self.json_flag = json_flag
        self.cap_flag = cap_flag
        self.extra_pull = tuple(extra_pull)
        _validate_flag(self.json_flag, "json_flag")
        _validate_flag(self.cap_flag, "cap_flag")
        if self.json_flag == self.cap_flag:
            raise ValueError(
                f"json_flag and cap_flag must be distinct (both {self.json_flag!r})"
            )
        for b in self.build_bins:
            _validate_identifier(b, "build_bin")
        for p in self.extra_pull:
            _validate_rel_path(p, "extra_pull")
        reserved_flags = (self.json_flag, self.cap_flag)
        for c in self.cases:
            _validate_identifier(c.id, "case id")
            _validate_identifier(c.bin, f"case {c.id!r} bin")
            if isinstance(c.cap, bool) or not isinstance(c.cap, int):
                raise ValueError(
                    f"case {c.id!r} cap must be an int (got {c.cap!r})"
                )
            if not isinstance(c.meta, dict):
                raise ValueError(
                    f"case {c.id!r} meta must be a dict (got {type(c.meta).__name__})"
                )
            if not isinstance(c.args, (list, tuple)):
                raise ValueError(
                    f"case {c.id!r} args must be a sequence of strings"
                )
            for tok in c.args:
                if not isinstance(tok, str) or "\x00" in tok:
                    raise ValueError(f"case {c.id!r} has invalid arg: {tok!r}")
                for flag in reserved_flags:
                    if tok == flag or tok.startswith(f"{flag}="):
                        raise ValueError(
                            f"case {c.id!r} args must not contain harness-managed "
                            f"flag {flag!r}"
                        )
        ids = [c.id for c in self.cases]
        dupes = sorted({i for i in ids if ids.count(i) > 1})
        if dupes:
            raise ValueError(f"duplicate case ids would overwrite each other: {dupes}")

    # ── paths ────────────────────────────────────────────────────────────────

    @property
    def rel(self) -> str:
        """The bench directory relative to the repo root, as mac-run wants it."""
        return str(self.dir.relative_to(self.repo))

    def json_rel(self, c: Case) -> str:
        return f"{self.rel}/out/json/{c.id}.json"

    def log_rel(self, c: Case) -> str:
        return f"{self.rel}/out/log/{c.id}.log"

    # ── stage: --plan ────────────────────────────────────────────────────────

    def stage_plan(self) -> int:
        cs = self.cases
        gated = [c for c in cs if c.gated]
        print(f"{self.name}: {len(cs)} cases "
              f"({len(gated)} gated, {len(cs) - len(gated)} non-gating diagnostics)")
        anchors = [c.id for c in cs if c.anchor]
        print(f"anchor case: {anchors[0] if anchors else '(none declared)'}")
        capped_sum = sum(c.cap for c in cs if c.cap > 0)
        uncapped = sum(1 for c in cs if c.cap <= 0)
        uncapped_note = f" (+ {uncapped} uncapped)" if uncapped else ""
        print(f"worst-case wall clock if every capped case hits its cap: "
              f"{capped_sum / 3600.0:.2f} h serial{uncapped_note}")
        print(f"{'id':28} {'bin':26} {'gated':6} {'cap[s]':7} {'work':>12} args")
        for c in cs:
            cap_str = str(c.cap) if c.cap > 0 else "none"
            print(f"{c.id:28} {c.bin:26} {str(c.gated):6} {cap_str:<7} "
                  f"{c.work:>12.4g} {' '.join(c.args)}")
        return 0

    # ── stage: --build ───────────────────────────────────────────────────────

    def _build_argv(self) -> list[str]:
        argv = ["cargo", "build", "--release"]
        for b in self.build_bins:
            argv.extend(["--example", b])
        return argv

    def _build_cmd(self) -> str:
        return shlex.join(self._build_argv())

    def stage_build(self, hosts: list[str]) -> int:
        """One release build per host, concurrently.

        Also the single point at which the worktree is uploaded -- see this
        module's docstring, point 2. Must be re-run after any source edit.
        """
        hosts = _validate_hosts(hosts)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        cmd = self._build_cmd()
        rcs: dict[str, int] = {}

        def one(host: str) -> None:
            argv = [str(MAC_RUN), "--host", mac_host(host), "--", cmd]
            print(f"[build] {host}: {cmd}", flush=True)
            log = self.log_dir / f"build_{host}.log"
            with log.open("w") as fh:
                rcs[host] = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
            print(f"[build] {host}: rc={rcs[host]}  (log: {log})", flush=True)
            if rcs[host] != 0:
                print(f"[build] {host}: last 25 lines of the build log")
                for line in log.read_text(errors="replace").splitlines()[-25:]:
                    print(f"    {line}")

        ts = [threading.Thread(target=one, args=(h,)) for h in hosts]
        for t in ts:
            t.start()
        for t in ts:
            t.join()
        bad = [h for h, rc in rcs.items() if rc != 0]
        if bad:
            print(f"[build] FAILED on: {', '.join(bad)}")
            return 1
        print("[build] all hosts OK")
        return 0

    def stage_build_local(self) -> int:
        """mac-fleet fallback: build on linux-x86_64. Submit this via qsub."""
        self.log_dir.mkdir(parents=True, exist_ok=True)
        build_argv = self._build_argv()
        print(f"[build] local: {shlex.join(build_argv)}")
        log = self.log_dir / "build_local.log"
        with log.open("w") as fh:
            rc = subprocess.call(build_argv, cwd=self.repo,
                                 stdout=fh, stderr=subprocess.STDOUT)
        print(f"[build] local: rc={rc} (log: {log})")
        if rc:
            for line in log.read_text(errors="replace").splitlines()[-25:]:
                print(f"    {line}")
        return rc

    # ── stage: --run ─────────────────────────────────────────────────────────

    def _new_attempt_id(self) -> str:
        return f"{os.getpid()}_{time.time_ns()}_{uuid.uuid4().hex[:8]}"

    def _attempt_paths(self, c: Case, attempt: str) -> tuple[str, str]:
        base = f"{self.rel}/out/.attempts/{attempt}"
        return f"{base}/{c.id}.json", f"{base}/{c.id}.log"

    def _inner_cmd(self, c: Case, json_rel: str) -> list[str]:
        return (["cargo", "run", "--release", "--example", c.bin, "--"]
                + list(c.args)
                + [self.json_flag, json_rel, self.cap_flag, str(c.cap)])

    def remote_command(
        self,
        c: Case,
        *,
        json_rel: str | None = None,
        log_rel: str | None = None,
    ) -> str:
        """The shell line that runs on the Mac.

        `timeout` (or Homebrew `gtimeout` on macOS) is a backstop only when
        `c.cap > 0` -- the binary's own cap should stop it first and write a
        JSON with `stop_reason`. When `c.cap <= 0`, no timeout wrapper is used,
        matching `case_runner::WallCap::start`. Stale remote JSON/log targets
        are always removed before launch. `CFD_SWEEP_TARGET` is recorded in
        the JSON so an aarch64-darwin number can never be mistaken for an
        x86_64-linux one. The trailing `tail` puts the end of the case log into
        the driver log, so a reviewer reading only the driver log still sees the
        STATUS lines.
        """
        jrel = self.json_rel(c) if json_rel is None else json_rel
        lrel = self.log_rel(c) if log_rel is None else log_rel
        jdir = str(Path(jrel).parent)
        ldir = str(Path(lrel).parent)
        q_jdir = shlex.quote(jdir)
        q_ldir = shlex.quote(ldir)
        q_jrel = shlex.quote(jrel)
        q_lrel = shlex.quote(lrel)
        inner = shlex.join(self._inner_cmd(c, jrel))
        label = shlex.quote(f"[case {c.id}]")
        if c.cap > 0:
            limit = c.cap + TIMEOUT_GRACE
            run_expr = (
                f"set -- {inner} && "
                f"( if command -v timeout >/dev/null 2>&1; then "
                f'exec timeout -k 10 {limit} "$@"; '
                f"elif command -v gtimeout >/dev/null 2>&1; then "
                f'exec gtimeout -k 10 {limit} "$@"; '
                f"else "
                f'echo "[warn] neither timeout nor gtimeout found; relying on binary cap" >&2; '
                f'exec "$@"; fi ) > {q_lrel} 2>&1'
            )
        else:
            run_expr = f"{inner} > {q_lrel} 2>&1"
        return (
            f"mkdir -p -- {q_jdir} {q_ldir} && "
            f"rm -f -- {q_jrel} {q_lrel} && "
            f'export CFD_SWEEP_TARGET="$(uname -m)-$(uname -s | tr "[:upper:]" "[:lower:]")" && '
            f'export CARB_TARGET="$CFD_SWEEP_TARGET" && '
            f"{run_expr}; "
            f'rc=$?; printf "%s rc=%s host=%s target=%s\\n" {label} "$rc" "$MAC_RUN_HOST" "$CFD_SWEEP_TARGET"; '
            f"if [ -f {q_lrel} ]; then tail -n 40 -- {q_lrel}; fi; exit $rc"
        )

    def _stub(self, c: Case, rc: int, wall: float, host: str, note: str) -> dict:
        """What gets written when a case produced no JSON at all.

        A hole in `out/json/` is indistinguishable from a case nobody ran. A
        stub says which case, on which host, with which exit code, and why -- and
        classifies as NO_RESULT, which is never a pass. Protected harness fields
        are applied *after* `c.meta` so metadata can never overwrite them.
        """
        reason = ("killed_by_harness_timeout" if rc in (124, 137)
                  else "mac_unavailable" if rc == 75
                  else "ssh_failed" if rc == 255
                  else f"no_json_rc_{rc}")
        stub = dict(c.meta)
        stub.update(
            case=c.group or self.name,
            id=c.id,
            verdict=NO_RESULT,
            stop_reason=reason,
            wall_seconds=round(wall, 1),
            max_seconds=c.cap,
            host=host,
            gated=c.gated,
            harness_rc=rc,
            note=note,
        )
        return stub

    def _finish(
        self,
        c: Case,
        jpath: Path,
        rc: int,
        wall: float,
        host: str,
        note: str,
        *,
        source_jpath: Path | None = None,
    ) -> dict:
        src = source_jpath if source_jpath is not None else jpath
        if src.is_file():
            try:
                rec = json.loads(src.read_text(encoding="utf-8"))
                if not isinstance(rec, dict):
                    raise ValueError(
                        f"expected JSON object, got {type(rec).__name__}"
                    )
                if src != jpath:
                    jpath.parent.mkdir(parents=True, exist_ok=True)
                    os.replace(src, jpath)
                print(f"[run ] {c.id:28} {classify(rec):9} "
                      f"stop_reason={rec.get('stop_reason')}  "
                      f"wall={rec.get('wall_seconds')}s  host={rec.get('host')}  rc={rc}",
                      flush=True)
                return dict(id=c.id, rc=rc, ok=True)
            except (json.JSONDecodeError, ValueError, OSError) as e:
                print(f"[run ] {c.id:28} JSON UNPARSEABLE: {e}", flush=True)
                # Only the kind of error: its text can hold a home path, and the
                # note goes into a committed record.
                note = f"{note}; JSON on disk was unparseable: {type(e).__name__}"
        if src != jpath and jpath.is_file():
            self._kept_old = True
            print(f"FAIL  {c.id}: {note}; the earlier record is kept, not graded", flush=True)
            return dict(id=c.id, rc=rc, ok=False)
        stub = self._stub(c, rc, wall, host, note)
        _atomic_write_text(jpath, json.dumps(stub, indent=2) + "\n")
        print(f"[run ] {c.id:28} NO_RESULT  stop_reason={stub['stop_reason']}  rc={rc}",
              flush=True)
        return dict(id=c.id, rc=rc, ok=False)

    def run_one(self, c: Case, host: str) -> dict:
        _validate_identifier(host, "host")
        jrel, lrel = self.json_rel(c), self.log_rel(c)
        jpath, lpath = self.repo / jrel, self.repo / lrel
        # The record of an earlier run stays until this one has finished.
        # Use isolated per-attempt paths on the remote host so a stale committed remote JSON/log
        # can never be pulled if this attempt crashes or fails to launch before writing a fresh
        # record.
        attempt = self._new_attempt_id()
        attempt_jrel, attempt_lrel = self._attempt_paths(c, attempt)
        attempt_jpath = self.repo / attempt_jrel
        attempt_lpath = self.repo / attempt_lrel
        attempt_dir = attempt_jpath.parent
        # `--no-sync` is load-bearing: see this module's docstring, point 2.
        argv = [str(MAC_RUN), "--host", mac_host(host), "--no-sync",
                "--pull", attempt_jrel, "--pull", attempt_lrel]
        for p in self.extra_pull:
            argv += ["--pull", p]
        argv += ["--", self.remote_command(c, json_rel=attempt_jrel,
                                           log_rel=attempt_lrel)]
        t0 = time.time()
        print(f"[run ] {c.id:28} -> {host}", flush=True)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        driver_log = self.log_dir / f"{c.id}.macrun.log"
        try:
            with driver_log.open("w") as fh:
                rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
            if attempt_lpath.is_file():
                lpath.parent.mkdir(parents=True, exist_ok=True)
                os.replace(attempt_lpath, lpath)
            return self._finish(
                c, jpath, rc, time.time() - t0, host,
                f"no JSON produced; mac-run rc={rc}; "
                f"see out/log/{c.id}.macrun.log",
                source_jpath=attempt_jpath,
            )
        finally:
            shutil.rmtree(attempt_dir, ignore_errors=True)
            try:
                attempt_dir.parent.rmdir()
            except OSError:
                pass

    def run_one_local(self, c: Case) -> dict:
        """Fallback path: run a case on linux-x86_64.

        Used only when `mac-run` reports no usable Mac (exit 75), per the
        mac-fleet skill. Everything else -- the per-case JSON, the hard wall
        clock, the `stop_reason`, the stub -- is identical; only `host`/`target`
        in the JSON differ, which is exactly why they are recorded.
        """
        jrel, lrel = self.json_rel(c), self.log_rel(c)
        jpath, lpath = self.repo / jrel, self.repo / lrel
        attempt = self._new_attempt_id()
        attempt_jrel, _ = self._attempt_paths(c, attempt)
        attempt_jpath = self.repo / attempt_jrel
        attempt_dir = attempt_jpath.parent
        attempt_dir.mkdir(parents=True, exist_ok=True)
        lpath.parent.mkdir(parents=True, exist_ok=True)
        inner = self._inner_cmd(c, attempt_jrel)
        if c.cap > 0:
            timeout_bin = shutil.which("timeout") or shutil.which("gtimeout")
            if timeout_bin:
                argv = [timeout_bin, "-k", "10", str(c.cap + TIMEOUT_GRACE)] + inner
            else:
                argv = inner
        else:
            argv = inner
        env = dict(os.environ)
        env["CFD_SWEEP_TARGET"] = env["CARB_TARGET"] = (
            f"{os.uname().machine}-{os.uname().sysname.lower()}")
        env.pop("MAC_RUN_HOST", None)
        t0 = time.time()
        print(f"[run ] {c.id:28} -> local", flush=True)
        try:
            with lpath.open("w") as fh:
                rc = subprocess.call(argv, cwd=self.repo, stdout=fh,
                                     stderr=subprocess.STDOUT, env=env)
            return self._finish(
                c, jpath, rc, time.time() - t0, "local",
                f"no JSON produced; rc={rc}; see out/log/{c.id}.log",
                source_jpath=attempt_jpath,
            )
        finally:
            shutil.rmtree(attempt_dir, ignore_errors=True)
            try:
                attempt_dir.parent.rmdir()
            except OSError:
                pass

    def _selected(self, only: list[str] | None) -> list[Case]:
        if not only:
            return self.cases
        known = {c.id for c in self.cases}
        unknown = [i for i in only if i not in known]
        if unknown:
            raise SystemExit(f"--only names no such case: {', '.join(unknown)}")
        return [c for c in self.cases if c.id in only]

    def stage_run(self, hosts: list[str], per_host: int,
                  only: list[str] | None) -> int:
        hosts = _validate_hosts(hosts)
        per_host = _validate_positive_int(per_host, "--per-host")
        self.json_dir.mkdir(parents=True, exist_ok=True)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        cs = self._selected(only)
        if not cs:
            print("no cases selected")
            return 2
        # Round-robin the cases over the hosts, longest cap first (uncapped
        # first), then run at most `per_host` concurrently on each. Both Macs
        # therefore work at once, and the longest cases are spread rather than
        # stacked.
        buckets: dict[str, list[Case]] = {h: [] for h in hosts}
        for i, c in enumerate(sorted(cs, key=lambda c: (0 if c.cap <= 0 else 1, -c.cap))):
            buckets[hosts[i % len(hosts)]].append(c)
        results: list[dict] = []
        lock = threading.Lock()

        def worker(host: str, queue: list[Case]) -> None:
            sem = threading.Semaphore(per_host)
            ts = []

            def go(c: Case) -> None:
                with sem:
                    r = self.run_one(c, host)
                with lock:
                    results.append(r)

            for c in queue:
                t = threading.Thread(target=go, args=(c,))
                t.start()
                ts.append(t)
            for t in ts:
                t.join()

        for h, q in buckets.items():
            print(f"[run ] {h}: {len(q)} cases, {per_host} at a time")
        hts = [threading.Thread(target=worker, args=(h, buckets[h])) for h in hosts]
        for t in hts:
            t.start()
        for t in hts:
            t.join()
        return self._report_run(results)

    def stage_run_local(self, jobs: int, only: list[str] | None) -> int:
        jobs = _validate_positive_int(jobs, "--jobs")
        self.json_dir.mkdir(parents=True, exist_ok=True)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        cs = self._selected(only)
        if not cs:
            print("no cases selected")
            return 2
        print(f"[run ] local fallback: {len(cs)} cases, {jobs} at a time")
        results: list[dict] = []
        lock = threading.Lock()
        sem = threading.Semaphore(jobs)

        def go(c: Case) -> None:
            with sem:
                r = self.run_one_local(c)
            with lock:
                results.append(r)

        ts = [threading.Thread(target=go, args=(c,))
              for c in sorted(cs, key=lambda c: (0 if c.cap <= 0 else 1, -c.cap))]
        for t in ts:
            t.start()
        for t in ts:
            t.join()
        return self._report_run(results)

    @staticmethod
    def _report_run(results: list[dict]) -> int:
        bad = [r["id"] for r in results if not r["ok"]]
        print(f"[run ] {len(results)} cases launched, {len(bad)} without a JSON result")
        for b in bad:
            print(f"[run ]   NO_RESULT: {b}")
        # Exit 0 even with FAILs: a FAIL is a deliverable, and this stage's job
        # is to produce evidence, not to grade it. Exit non-zero only if a case
        # produced no result at all, which is a harness problem.
        return 1 if bad else 0

    # ── stage: --anchor ──────────────────────────────────────────────────────

    def stage_anchor(self, hosts: list[str], local: bool) -> int:
        """Run ONE case end to end, then cost the whole matrix from it.

        This is the sweep's first deliverable, deliberately. The cfd goals that
        died with "no STATUS line" launched matrices whose cost nobody had
        measured; one case, timed, turns "this should be minutes" into a number
        you can divide the budget by.
        """
        if not local:
            hosts = _validate_hosts(hosts)
        anchors = [c for c in self.cases if c.anchor]
        if len(anchors) != 1:
            print(f"[anch] need exactly one Case(anchor=True); found {len(anchors)}")
            return 2
        a = anchors[0]
        self.json_dir.mkdir(parents=True, exist_ok=True)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        cap_desc = f"cap {a.cap} s" if a.cap > 0 else "uncapped"
        print(f"[anch] timing anchor: {a.id} ({cap_desc})")
        r = self.run_one_local(a) if local else self.run_one(a, hosts[0])
        jpath = self.repo / self.json_rel(a)
        rec = json.loads(jpath.read_text(encoding="utf-8"))
        if classify(rec) == NO_RESULT:
            print(f"[anch] the anchor itself produced no result "
                  f"(stop_reason={rec.get('stop_reason')}). Do not launch the matrix.")
            return 1
        wall = float(rec.get("wall_seconds") or 0.0)
        steps = rec.get("steps_done")
        stop_reason = str(rec.get("stop_reason") or "")
        print(f"--- timing anchor: {a.id} ---")
        print(f"  host                : {rec.get('host')} ({rec.get('target')})")
        print(f"  verdict             : {classify(rec)}  "
              f"(stop_reason {stop_reason})")
        print(f"  wall clock          : {wall:.3f} s  ({cap_desc})")
        print(f"  steps               : {steps}")
        for k in ("us_per_step", "us_per_cell_step"):
            if rec.get(k) is not None:
                print(f"  {k:20}: {float(rec[k]):.4f}")
        if stop_reason not in COMPLETE_STOP_REASONS:
            print(
                f"[anch] anchor did not complete its declared budget "
                f"(stop_reason={stop_reason or 'unknown'}, verdict={classify(rec)}); "
                f"refusing to extrapolate matrix runtimes from partial work."
            )
            return 1
        if a.work <= 0:
            print("  no `work` declared on the anchor case, so the matrix cannot be "
                  "projected from it. Declare `work=steps*cells` to get a projection.")
            return 0
        print(f"  declared work       : {a.work:.4g} (cell-steps)")
        print(f"  measured            : {wall / a.work * 1e6:.4f} us per declared "
              f"unit of work")
        print()
        print("  projected wall clock for the matrix, scaling linearly in `work`:")
        total = 0.0
        undeclared = []
        for c in self.cases:
            if c.work <= 0:
                undeclared.append(c.id)
                continue
            est = wall * c.work / a.work
            total += est
            over = "  ** OVER ITS OWN CAP **" if (c.cap > 0 and est > c.cap) else ""
            c_cap_str = f"cap {c.cap}" if c.cap > 0 else "uncapped"
            print(f"    {c.id:28} {est:9.1f} s  ({c_cap_str}){over}")
        print(f"    {'TOTAL (serial)':28} {total:9.1f} s = {total / 60.0:.1f} min")
        n_hosts = 1 if local else max(1, len(hosts))
        print(f"    {'TOTAL (2 Macs, 3 slots each)':28} "
              f"{total / (n_hosts * 3):9.1f} s = {total / (n_hosts * 3) / 60.0:.1f} min"
              "   (a lower bound; slots contend)")
        if undeclared:
            print(f"  not projected (no `work` declared): {', '.join(undeclared)}")
        print()
        print("  This is a linear-in-work extrapolation from ONE case, not a "
              "measurement of the others.")
        return 0

    # ── stage: --plot ────────────────────────────────────────────────────────

    def ensure_plot_deps(self) -> None:
        """Re-exec under `uv` if matplotlib/numpy are missing.

        linux-x86_64 has no system matplotlib, and the plot stage must still
        run from a fresh clone. The env guard stops an infinite re-exec if even
        uv cannot supply them.
        """
        try:
            import matplotlib  # noqa: F401
            import numpy  # noqa: F401
            return
        except ImportError:
            pass
        guard = "CFD_SWEEPLIB_UV"
        if os.environ.get(guard):
            sys.exit("matplotlib/numpy unavailable even under uv; "
                     "install them and rerun --plot")
        os.environ[guard] = "1"
        os.execvp("uv", ["uv", "run", "--quiet", "--with", "matplotlib",
                         "--with", "numpy", "python3",
                         str(Path(sys.argv[0]).resolve()), *sys.argv[1:]])

    def load_json(self) -> list[dict]:
        """Every committed case record, in id order. The ONLY input to --plot."""
        recs = []
        for p in sorted(self.json_dir.glob("*.json")):
            try:
                r = json.loads(p.read_text(encoding="utf-8"))
            except (json.JSONDecodeError, OSError) as e:
                print(f"  ! {p.name}: unparseable ({e}) — skipped")
                continue
            if not isinstance(r, dict):
                print(f"  ! {p.name}: not a JSON object — skipped")
                continue
            r.setdefault("id", p.stem)
            recs.append(r)
        return recs

    def update_readme(self, md: str) -> None:
        """Replace the block between the RESULTS markers in the bench README."""
        rd = self.dir / "README.md"
        txt = rd.read_text(encoding="utf-8")
        b, e = "<!-- RESULTS:BEGIN -->", "<!-- RESULTS:END -->"
        if b not in txt or e not in txt:
            print("  ! README has no RESULTS markers; table not inserted")
            return
        pre, rest = txt.split(b, 1)
        _, post = rest.split(e, 1)
        _atomic_write_text(rd, f"{pre}{b}\n{md}\n{e}{post}")
        print(f"  wrote the results table into {rd.relative_to(self.repo)}")

    def missing(self) -> list[str]:
        """Declared cases with no JSON on disk at all. Reported by --plot, so a
        table can never silently be short a row."""
        have = {p.stem for p in self.json_dir.glob("*.json")}
        return [c.id for c in self.cases if c.id not in have]

    # ── dispatch ─────────────────────────────────────────────────────────────

    def main(self, argv: list[str] | None = None) -> int:
        ap = argparse.ArgumentParser(
            description=f"{self.name} sweep driver (examples/_sweeplib)",
            formatter_class=argparse.RawDescriptionHelpFormatter)
        ap.add_argument("--plan", action="store_true",
                        help="print the case matrix and exit; no compute")
        ap.add_argument("--anchor", action="store_true",
                        help="run ONE case end to end, then cost the matrix from it")
        ap.add_argument("--build", action="store_true",
                        help="cargo build --release, once per host (also the only upload)")
        ap.add_argument("--run", action="store_true",
                        help="run the matrix across the Macs")
        ap.add_argument("--plot", action="store_true",
                        help="regenerate plots/ and the README table from out/json/")
        ap.add_argument("--hosts", default="macos-arm64-a,macos-arm64-b")
        ap.add_argument("--per-host", type=int, default=3,
                        help="concurrent cases per Mac (mac-run allows 4 slots; 3 "
                             "leaves room for other agents)")
        ap.add_argument("--only", default="", help="comma-separated case ids to run")
        ap.add_argument("--local", action="store_true",
                        help="run on linux-x86_64 instead of the Macs (mac-fleet "
                             "fallback when mac-run reports no usable Mac); submit "
                             "this via qsub, never in the foreground")
        ap.add_argument("--jobs", type=int, default=4,
                        help="concurrent cases for --local")
        a = ap.parse_args(argv)
        raw_hosts = [h.strip() for h in a.hosts.split(",") if h.strip()]
        only = [s.strip() for s in a.only.split(",") if s.strip()] or None
        if not (a.plan or a.anchor or a.build or a.run or a.plot):
            return self.stage_plan()
        try:
            _validate_positive_int(a.per_host, "--per-host")
            _validate_positive_int(a.jobs, "--jobs")
            needs_remote = (a.build or a.anchor or a.run) and not a.local
            hosts = _validate_hosts(raw_hosts) if needs_remote else raw_hosts
        except ValueError as e:
            ap.error(str(e))
        rc = 0
        if a.plan:
            rc |= self.stage_plan()
        if a.build:
            brc = self.stage_build_local() if a.local else self.stage_build(hosts)
            if brc:
                print("build failed; not running anything")
                return brc
        if a.anchor:
            arc = self.stage_anchor(hosts, a.local)
            if arc:
                return arc
        if a.run:
            rc |= (self.stage_run_local(a.jobs, only) if a.local
                   else self.stage_run(hosts, a.per_host, only))
            if self._kept_old and a.plot:
                print("not plotting: the records of the cases above are those of an earlier run")
                return rc
        if a.plot:
            if self._plot is None:
                print("this benchmark supplied no --plot callback")
                return 2
            miss = self.missing()
            if miss:
                print(f"  ! {len(miss)} declared case(s) with no JSON: "
                      f"{', '.join(miss)}")
            rc |= self._plot(self)
        return rc


# ── Shared JSON / CSV / subprocess / order-fit helpers for sweep.py scripts ──

def load_json(path: Path | str) -> dict | None:
    """Read a JSON object from *path*, returning ``None`` if absent or invalid."""
    p = Path(path)
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def record_stamps(paths) -> dict[Path, tuple[int, int] | None]:
    """The time and size of each record in *paths* (``None`` if absent), taken before a run."""
    def stamp(p: Path) -> tuple[int, int] | None:
        try:
            st = p.stat()
        except OSError:
            return None
        return st.st_mtime_ns, st.st_size
    return {Path(p): stamp(Path(p)) for p in paths}


def not_rewritten(before: dict[Path, tuple[int, int] | None]) -> list[str]:
    """Names of the records that the run since :func:`record_stamps` did not write.

    A case that crashed or was killed leaves the record of an earlier run in place. Grading
    that file would pass an old result off as the new one; the exit code cannot tell, because
    an honest FAIL exits non-zero too. Prints each such case as a FAIL.
    """
    # A copy fetched from another machine keeps its file time, so an old one is not newer.
    now = record_stamps(before)
    old = sorted(p for p, was in before.items()
                 if now[p] is None or was is not None and now[p][0] <= was[0])
    for p in old:
        kept = "; the earlier record is not graded" if now[p] else ""
        print(f"FAIL  {p.name}: not written by this run{kept}")
    return [p.name for p in old]


def load_json_dir(directory: Path | str, pattern: str = "*.json") -> dict[str, dict]:
    """Load every valid JSON file matching *pattern* in *directory*, keyed by stem."""
    d = Path(directory)
    out: dict[str, dict] = {}
    if not d.is_dir():
        return out
    for p in sorted(d.glob(pattern)):
        rec = load_json(p)
        if rec is not None:
            out[p.stem] = rec
    return out


def read_csv(path: Path | str) -> list[dict[str, str]]:
    """Read a headered CSV file into a list of row dicts."""
    import csv
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f))


def sh(cmd: list[str], cwd: Path | str | None = None, check: bool = False) -> int:
    """Run *cmd* with stdout/stderr inherited and return its exit code."""
    proc = subprocess.run(cmd, cwd=cwd, check=check)
    return proc.returncode


def log_log_slope(xs: list[float], ys: list[float]) -> float:
    """Least-squares slope of ``log(ys)`` against ``log(xs)``."""
    from convergence import log_log_slope as _slope
    return _slope(xs, ys)


def fitted_order(ns: list[int] | list[float], errs: list[float]) -> float:
    """Observed convergence order ``-d(log err)/d(log N)`` on a refinement ladder."""
    from convergence import fitted_order as _order
    return _order([int(n) for n in ns], errs)


def fit_order_positive(xs: list[float], errs: list[float]) -> float | None:
    """Least-squares ``d(log err)/d(log x)`` over strictly positive pairs, or ``None``."""
    pts = [(x, e) for x, e in zip(xs, errs) if x > 0.0 and e > 0.0]
    if len(pts) < 2:
        return None
    return log_log_slope([p[0] for p in pts], [p[1] for p in pts])

