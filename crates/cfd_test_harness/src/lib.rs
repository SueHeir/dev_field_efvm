//! Test-harness support for the dev_field_efvm test binaries that build a real
//! GRASS `App`, and therefore a real MPI communicator, more than once.
//!
//! # The guarantee the production path relies on
//!
//! A dev_field_efvm run is **one `App` per process, built and driven by one
//! thread**. `app.prepare()` and `app.run()` are called from the thread that
//! constructed the `App`, and no solver, boundary, AMR or output system in this
//! repo spawns a thread that touches `grass_mpi::CommResource`. Every MPI call a
//! rank makes therefore comes from a single thread.
//!
//! That is exactly — and only — what `MPI_THREAD_SINGLE` licenses, and
//! `MPI_THREAD_SINGLE` is the level the stack actually has: `grass_mpi` bootstraps
//! with `mpi::initialize()`, i.e. plain `MPI_Init`, which never requests a higher
//! level. It is also the promise behind `unsafe impl Send + Sync for
//! MpiCommBackend` in `grass_mpi` — the comm handle is marked shareable by hand,
//! on the understanding that no two threads will use it at the same time.
//!
//! **Production does not rely on MPI being callable from several threads at once,
//! and must not come to rely on it.** If a future dev_field_efvm system wants to
//! call a collective from a worker thread, the fix is to request
//! `MPI_THREAD_MULTIPLE` in `grass_mpi`'s bootstrap (and to check the level the
//! implementation actually granted) — not to assume it already works.
//!
//! # What breaks that promise, and why it is the harness's problem
//!
//! `libtest` runs the `#[test]` functions of one binary concurrently, one per
//! core by default. With the `mpi_backend` comm compiled in, each test builds its
//! own `App`, FIELD's `CommPlugin` hands each one an `MpiCommBackend` over
//! `MPI_COMM_WORLD`, and `cfl_system` / `cfl_generic_system` then call
//! `MPI_Allreduce` from several libtest threads at the same time. That is
//! undefined behaviour at `MPI_THREAD_SINGLE`, and in practice OpenMPI corrupts
//! its own heap: `free(): invalid size`, SIGABRT or SIGSEGV inside
//! `PMPI_Allreduce`, on a minority of runs.
//!
//! The solver is not wrong — the test harness is asking for something the MPI
//! level does not provide. So the fix belongs here: serialise the whole
//! `App` lifetime (construction, `prepare`, `run`, drop) across the binary's
//! tests, so that at most one thread is inside MPI at any instant and the
//! happens-before edge of the lock orders every MPI call against the next.
//!
//! # Use
//!
//! Take the guard as the **first** statement of the test, binding it to a named
//! local. Rust drops locals in reverse declaration order, so a guard declared
//! first is released last — after the `App` and its communicator have been
//! dropped, which is itself an MPI call.
//!
//! ```
//! // #[test] fn my_mpi_touching_test() {
//! let _mpi = cfd_test_harness::serialize_mpi();
//! // ... build the App, prepare(), run(), assert ...
//! // }
//! ```
//!
//! The real call sites are in `field_efvm_solver`'s and `test_cfd`'s test modules, and
//! `.github/scripts/assert-mpi-gate.py` checks that every test in a multi-test MPI-touching
//! binary has one.
//!
//! Do not take the guard twice in one test: it is a plain mutex, not reentrant,
//! and a nested call deadlocks.
//!
//! # The `CFD_TEST_MPI_GATE=off` control
//!
//! Setting that variable makes [`serialize_mpi`] return a guard that holds
//! nothing, so the tests run unserialised again. It exists for exactly one
//! purpose: measuring the abort rate with and without the gate **on one binary**,
//! so a before/after comparison cannot be confounded by two different builds (or
//! by a build that quietly lacked `mpi_backend` and therefore could not abort at
//! all). `ci/mpi-thread-flake-repro.sh --both` is that experiment.
//!
//! Never set it in CI. With it set, the test binaries are expected to die on a
//! few percent of runs.

use std::sync::{Mutex, MutexGuard};

/// Process-wide gate. One per test binary, since each test binary is its own
/// process; the `static` lives in whichever binary links this crate.
static MPI_SERIAL: Mutex<()> = Mutex::new(());

/// Held for the duration of a test that touches MPI. See [`serialize_mpi`].
///
/// `None` only under the `CFD_TEST_MPI_GATE=off` measurement control.
#[must_use = "the lock is released as soon as the guard is dropped; bind it to a \
              local (`let _mpi = serialize_mpi();`) rather than discarding it, or \
              the test runs unserialised"]
pub struct MpiSerialGuard(#[allow(dead_code)] Option<MutexGuard<'static, ()>>);

/// Acquire the process-wide MPI gate, blocking until no other test in this
/// binary holds it.
///
/// Poisoning is ignored on purpose. A test that panics while holding the gate is
/// already reported as a failure by libtest; propagating the poison would turn
/// every *other* test in the binary into a second, misleading failure and hide
/// the one that actually broke.
///
/// Returns an empty guard, acquiring nothing, when `CFD_TEST_MPI_GATE=off`. That
/// is the measurement control described in the module docs, not a supported way
/// to run the tests.
pub fn serialize_mpi() -> MpiSerialGuard {
    if gate_disabled() {
        return MpiSerialGuard(None);
    }
    MpiSerialGuard(Some(
        MPI_SERIAL.lock().unwrap_or_else(|poisoned| poisoned.into_inner()),
    ))
}

fn gate_disabled() -> bool {
    gate_disabled_by(std::env::var_os("CFD_TEST_MPI_GATE").as_deref())
}

/// Split out from [`gate_disabled`] so it can be tested without mutating the
/// process environment. Mutating it from a test would race the *other* tests in
/// this binary, which read the same variable — the very class of bug this crate
/// exists to prevent.
fn gate_disabled_by(value: Option<&std::ffi::OsStr>) -> bool {
    value.is_some_and(|v| v.eq_ignore_ascii_case("off"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The gate is mutual exclusion, and it really is released on drop (a
    /// second acquire in the same thread after the first guard dies must not
    /// block).
    #[test]
    fn gate_is_exclusive_and_released_on_drop() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        use std::sync::Arc;

        {
            let _g = serialize_mpi();
        }
        let _g = serialize_mpi();
        drop(_g);

        let inside = Arc::new(AtomicUsize::new(0));
        let peak = Arc::new(AtomicUsize::new(0));
        let handles: Vec<_> = (0..8)
            .map(|_| {
                let inside = Arc::clone(&inside);
                let peak = Arc::clone(&peak);
                std::thread::spawn(move || {
                    for _ in 0..200 {
                        let _g = serialize_mpi();
                        let n = inside.fetch_add(1, Ordering::SeqCst) + 1;
                        peak.fetch_max(n, Ordering::SeqCst);
                        std::thread::yield_now();
                        inside.fetch_sub(1, Ordering::SeqCst);
                    }
                })
            })
            .collect();
        for h in handles {
            h.join().expect("worker panicked");
        }
        assert_eq!(peak.load(Ordering::SeqCst), 1, "two threads were inside the gate at once");
    }

    /// The control flag is recognised, and is off unless explicitly set. This is
    /// what makes the measured before/after rates in `examples/VERIFICATION.md`
    /// comparable on one binary, so it is worth pinning.
    #[test]
    fn control_flag_is_recognised_and_defaults_to_on() {
        use std::ffi::OsStr;
        assert!(!gate_disabled_by(None));
        assert!(!gate_disabled_by(Some(OsStr::new(""))));
        assert!(!gate_disabled_by(Some(OsStr::new("on"))));
        assert!(!gate_disabled_by(Some(OsStr::new("1"))));
        assert!(gate_disabled_by(Some(OsStr::new("off"))));
        assert!(gate_disabled_by(Some(OsStr::new("OFF"))));
        assert!(
            !gate_disabled(),
            "CFD_TEST_MPI_GATE is set in this environment; the gate is disabled and \
             these tests are expected to abort on a few percent of runs"
        );
    }

    /// A panic while holding the gate must not poison it for the next test.
    #[test]
    fn panic_does_not_poison_the_gate() {
        let r = std::panic::catch_unwind(|| {
            let _g = serialize_mpi();
            panic!("as a failing test would");
        });
        assert!(r.is_err());
        let _g = serialize_mpi(); // would panic on `unwrap()` of a poisoned lock
    }
}
