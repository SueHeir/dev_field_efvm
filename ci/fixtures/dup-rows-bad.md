# Fixture: what a union merge does to a shared validation document

Negative-control input for `ci/assert-no-duplicate-rows.py`, reduced from the
real defect it was written for: `examples/VALIDATION.md` on main, 2026-12-05,
carrying five `bench_sedov_blast` rows with four different PASS/FAIL tallies.

Five errors are expected from this file: three duplicate rows in the first
table -- `bench_alpha` twice, the second of those re-worded so that it is
caught on its link target rather than on its text, and a repeated cargo-test
row keyed on its code span -- one duplicate row in the second table, and one
duplicated heading.

## Validations

| case | evidence tier | mode | result |
|---|---|---|---|
| [bench_alpha](bench_alpha/README.md) | analytical | full | **FAIL** — 14 PASS / 5 FAIL / 12 WITHHELD of 31 |
| [bench_beta](bench_beta/README.md) | analytical | smoke | PASS — 7 of 7 |
| [bench_alpha](bench_alpha/README.md) | analytical | full | **FAIL** — 18 PASS / 9 FAIL / 3 WITHHELD of 30 |
| [bench_alpha, the fourth sweep](bench_alpha/README.md) | analytical | full | **FAIL** — 35 PASS / 1 FAIL of 36 |
| `crates/x/tests/gamma.rs` | analytical | smoke | PASS |
| `crates/x/tests/gamma.rs` | analytical | smoke | PASS |

## Verifications

| case | what it pins | mode | result |
|---|---|---|---|
| [bench_beta](bench_beta/README.md) | rank-count invariance | full | PASS |
| [bench_beta](bench_beta/README.md) | rank-count invariance | full | PASS |

## Validations
