# aarch64 re-measurement: the six first attempts that produced no JSON

Committed against `out/.gitignore`'s "no logs" convention, for the reason that
file already names: a claim in the README rests on this, and it is a statement
about what two shared hosts did at one moment, so it cannot be re-measured
later. Nothing here is a result and nothing here is quoted as one. Every one of
these six cases was **re-run to completion**; `out/json_arm64/` holds 67 real
records and no `NO_RESULT` stub.

What happened: in `sweep.py --tag arm64 --run --hosts mini-1,mini-2 --per-host 4`
(qsub job 8295, started 2026-12-05 16:51:21Z), the four cases `mini-2` launched
first were killed about 74 s in by a signal that `mac-run`'s own
`trap on_signal INT TERM HUP` caught — it printed `interrupted; stopping remote
job` and exited 130. Two of those four, re-launched in job 8370, were then
`SIGTERM`ed (`rc=-15`) while still sitting in `all slots busy on mini-2 (max 4
each); waiting...`. Nothing bound for `mini-1` was ever touched: every `mini-1`
case in both jobs ran to completion. The cause was not diagnosed — it is a
harness/host matter, not a statement about either flux — and the fix was simply
to re-run, the last two on `mini-1` alone (job 8397, Success).

## The four `rc=130` stubs, verbatim as `sweep.py` wrote them

```json
{
  "id": "cfl160_hllc_m0.01_c0.05",
  "arm": "cflsweep",
  "verdict": "NO_RESULT",
  "stop_reason": "no_json_rc_130",
  "wall_s": 73.8,
  "max_seconds": 4800,
  "host": "mini-2",
  "gated": false,
  "note": "no JSON produced; rc=130; see out/log_arm64/cfl160_hllc_m0.01_c0.05.macrun.log",
  "scheme": "hllc",
  "mach": 0.01,
  "n": 160
}
```

```json
{
  "id": "vtx_hllc_m0.01_n160",
  "arm": "vortex",
  "verdict": "NO_RESULT",
  "stop_reason": "no_json_rc_130",
  "wall_s": 73.8,
  "max_seconds": 2400,
  "host": "mini-2",
  "gated": false,
  "note": "no JSON produced; rc=130; see out/log_arm64/vtx_hllc_m0.01_n160.macrun.log",
  "scheme": "hllc",
  "mach": 0.01,
  "n": 160
}
```

```json
{
  "id": "vtx_hllc_m0.1_n160",
  "arm": "vortex",
  "verdict": "NO_RESULT",
  "stop_reason": "no_json_rc_-15",
  "wall_s": 73.6,
  "max_seconds": 2400,
  "host": "mini-2",
  "gated": false,
  "note": "no JSON produced; rc=-15; see out/log_arm64/vtx_hllc_m0.1_n160.macrun.log",
  "scheme": "hllc",
  "mach": 0.1,
  "n": 160
}
```

```json
{
  "id": "vtx_rusanov_m0.03_n160",
  "arm": "vortex",
  "verdict": "NO_RESULT",
  "stop_reason": "no_json_rc_-15",
  "wall_s": 73.6,
  "max_seconds": 2400,
  "host": "mini-2",
  "gated": false,
  "note": "no JSON produced; rc=-15; see out/log_arm64/vtx_rusanov_m0.03_n160.macrun.log",
  "scheme": "rusanov",
  "mach": 0.03,
  "n": 160
}
```

## The two `rc=-15` attempts, as job 8370 recorded them

```text
[run ] mini-1: 2 cases, 2 at a time
[run ] mini-2: 2 cases, 2 at a time
[run ] vtx_hllc_m0.1_n160         -> mini-1
[run ] cfl160_hllc_m0.01_c0.05    -> mini-1
[run ] vtx_hllc_m0.01_n160        -> mini-2
[run ] vtx_rusanov_m0.03_n160     -> mini-2
[run ] vtx_hllc_m0.01_n160        NO_RESULT  rc=-15
[run ] vtx_rusanov_m0.03_n160     NO_RESULT  rc=-15
[run ] vtx_hllc_m0.1_n160         ok  rc=0  host=Elizabeths-Mac-Mini  stop_reason=t_final_reached
```

and the `mac-run` driver log of one of them, which is all it got to say:

```text
[mac-run] all slots busy on mini-2 (max 4 each); waiting...
```
