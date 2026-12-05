# `results_linux/` — the same twelve cases on x86_64 Linux

A second, independent run of the whole case set on `x86_64-unknown-linux-gnu`
(elizabeth-hpc), from the same source tree as the committed
[`results/`](../results), which are `aarch64-apple-darwin` (mini-1 / mini-2).

**Nothing here is gated.** `sweep.py` reads `results/` only. This directory
exists so the README's cross-platform claim is a file a reader can check rather
than a sentence they have to trust.

What it shows, comparing the eleven cases that completed on both platforms:

* Every `stop_reason` agrees — including all three strong-expansion cases, so
  the non-physical failure of `m5_t20` and `m5_t20_cfl02`, and the survival of
  `m5_t20_minmod`, are properties of the scheme and not of one platform's
  floating point.
* Every gated scalar agrees to the eleven digits the JSON carries, with one
  exception of 1e-15 (`m2_t20`, `p2_rel`) — i.e. agreement at round-off, six to
  thirteen orders inside every band.

This directory also earns its keep as a **negative test of the judge itself**.
Point `sweep.py` at it and the suite correctly FAILs, on exactly one check:

```
$ python3 examples/bench_prandtl_meyer/sweep.py --results examples/bench_prandtl_meyer/results_linux
12/12 cases present, 343 checks, 1 gated failures, ...
  FAIL      grid_n384      stop_reason is residual_converged  1 (band 0)
bench_prandtl_meyer: FAIL
```

That is the right answer, and it is the reason the `stop_reason` gate exists:
the Linux `grid_n384` rung is *inside every accuracy band* and its residual had
already fallen to 5.7e-7, so a judge that looked only at the numbers would have
called it a PASS. It was cut short at 1.925 of its required 2.0 flow-throughs
by the wall-clock cap, which makes it INCOMPLETE, and a benchmark that cannot
tell those two apart cannot be trusted when a future sweep runs out of time.

**`grid_n384` is the exception and is INCOMPLETE here**: on Linux it hit its
3600 s wall-clock cap (`stop_reason = "wall_clock_cap"`) instead of converging,
because this box is both slower per core and shared. A case cut short is not a
result; it is excluded from the comparison above and must not be read as a
disagreement with the Mac rung, which did converge.

Regenerate with:

```sh
PM_OUT=examples/bench_prandtl_meyer/results_linux \
    examples/bench_prandtl_meyer/run_cases.sh <labels...>
```
