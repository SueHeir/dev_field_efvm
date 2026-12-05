<!-- This page is one of the per-directory verification write-ups indexed by
     examples/VERIFICATION.md. It was SPLIT OUT of that file (where it was
     hand-appended on 2026-12-05) by the per-bench-registries restructure, so
     that two benchmarks adding verification evidence at once touch two
     different files instead of colliding on one. The text is unchanged apart
     from relative links, which are one directory deeper now, and this comment.
     Declared by the `[[doc]]` block in this directory's bench.toml. -->

## Viscous operator cross-validation (numerical verification, indexed here by request)

**Where the evidence lives:** [`bench_mms_viscous_operator`](README.md),
with its declarative entry (`mms_viscous_operator_crossvalidation`) and its
registry row in one file, this directory's own registry fragment
[`bench_mms_viscous_operator/bench.toml`](bench.toml) — it was in
[`validation/manifest.toml`](../../validation/manifest.toml) when this page was
written, and that file now carries the rules and no entries,
from which [`VALIDATION.md`](../VALIDATION.md) is generated. By this repo's own
split that is where it belongs — it compares the code against a closed-form
reference it did not produce, so it is a *validation* entry, not
software/harness verification. It is recorded here as well because it is the
gate that answers two of this file's own "what is not verified here" bullets,
and because the goal that created it asked for a row here.

**Caveat on the index, stated rather than hidden:** `VALIDATION.md` does not yet
carry the generated row, because `tools/registry.py` cannot run on this tree at
all — three fragments that are not this benchmark's are broken on `main`
(`examples/bench_prandtl_meyer/` has no `bench.toml`, and
`bench_sedov_blast/bench.toml` points at a band and quotes a literal that its
own `sweep.py` and README no longer contain), and the generator is
all-or-nothing by design. The fragment here was proved to resolve by driving
`registry.py`'s own readers over it alone; the rendered row is quoted in the
benchmark's README §4.1.

**Evidence tier:** closed-form analytic reference. The continuum Newtonian
stress tensor `τ_ij = μ(∂_ju_i + ∂_iu_j) − ⅔μδ_ij∇·u` and the viscous energy
flux `G = τ·u − q`, `q = −κ∇T`, differentiated by hand in the benchmark's
`field.rs` — which never calls `cfd_solver`. Not an experiment.

**Pass band (declared before the first run,
`git log --diff-filter=A -- examples/bench_mms_viscous_operator/bands.toml`):**
fitted order of the volume-weighted L2 error ∈ [1.70, 2.30], order from the two
finest levels ∈ [1.75, 2.25], error strictly monotone, on a ladder
N = 8/16/32/64/128, for `∇·τ`, `∇·(τ·u)`, `∇·(κ∇T)` and the total viscous
energy term, in four cases (uniform, Taylor–Green, stretched-mesh, stretched +
Sutherland `μ(T)`) × two input variants. Formal order 2.

**Result: PASS** — 32/32 order gates and 26 non-vacuity checks, nothing
WITHHELD, no band widened. 1.930–2.017 fitted / 1.992–2.003 finest-pair for
`∇·τ`; 1.879–1.890 / 1.964–1.978 for the shear work; 1.905–2.017 / 1.976–2.003
for conduction and for the total. Over **every** one of the 32 gates the fitted
order lies in [1.872, 2.017] and the finest-pair order in [1.959, 2.003], and
all 32 L2 ladders are strictly monotone. Relative error 1.0e-4 to 1.1e-3 at
N = 128. Run 2026-12-05 on mini-1 and mini-2 (`aarch64-apple-darwin`, release),
concurrently. The reconstructed flux divergence is **bitwise** the `rhs` that
`cfd_solver::assemble_viscous` writes, at all 2 396 672 owned cells of the
ladder, in each case — which is what makes it evidence about the shipped
operator rather than about a copy of it.

**Re-verified on `main` @ 6c11274**, 129 commits after the run above: every
committed `ladder.*`, `summary.*` and `verdicts.*` file reproduces
**byte-identically** on both Macs, and `sweep.py`'s independent NumPy
recomputation still agrees to 4.515e-10 against its 1e-9 tolerance. The C3
negative control was re-applied on the same tree and still takes the gate out
in exactly the same way (8 of 57 checks fail, all `work`, relative error
1.0000, `energy` still PASS at 2.0303), with the corrupted file restored and
its md5 verified equal to the committed one afterwards.

**Why it exists.** `bench_mms_order`'s viscous half is self-consistent by
construction: its analytic source is derived from a model of the viscous
operator written in its own `mms.rs`, and its consistency test
finite-differences that same model. It passed while `cfd_solver` carried only
`u·(∇·τ) + κ∇²T` and discarded `τ:∇u` — every watt of viscous heating. This
gate compares the operator against the continuum instead, and its C3 negative
control reproduces exactly that defect: with the stress work dropped from the
energy flux, the separately-gated `∇·(τ·u)` fails at a relative error of 1.000
while the **total** viscous energy flux still passes at order 2.030, because
conduction is four orders larger. That is why the two are gated separately.

**Honest weakness.** It is code verification, not validation: it says the
operator discretises those three terms at second order, not that the continuum
model is the right physics (Stokes' hypothesis, constant `Pr`, perfect gas, no
bulk viscosity, no thermal non-equilibrium). Single rank. No IBM mask. y/z
stretching only. And one thing it found rather than gated: in the single owned
cell layer next to a ghost the momentum RHS **does not converge at all** —
L∞ converges to a non-zero constant, 3.543 → 4.929 across N = 8..128 on Taylor–Green — attributed exactly to
`ViscousCellState::has_grad = false` on ghost cells, since the variant that
differs only in giving ghosts an exact gradient is second order over the same
full interior. The conduction term is unaffected. That layer is excluded from
the gated norm by declaration, with the reason, and measured and reported
separately rather than hidden.
