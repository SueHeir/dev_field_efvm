"""Shared helpers for the `examples/bench_*/sweep.py` drivers.

Each benchmark keeps its own `sweep.py` — that is deliberate, because a
benchmark's cases, gates and bands are the benchmark — but the machinery that
is *about* the records rather than about the physics belongs in one place.

Modules
-------
`provenance`
    Fingerprint the source that can change a recorded number, stamp a record
    set with it, and detect when a committed record set has drifted out of date
    with the tree. Harvested from `examples/bench_stokes_first/sweep.py`, which
    grew it after that benchmark's predecessor shipped records produced at one
    commit and merged at another with `crates/cfd_solver` reworked in between.
"""
