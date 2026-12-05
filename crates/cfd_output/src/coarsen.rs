//! **Exact conservative coarsening of cell averages.**
//!
//! Harvested from `examples/bench_blast_waves/main.rs` and an independent copy
//! in `examples/bench_shu_osher/main.rs`, which had written the same six lines
//! twice. It lives beside [`crate::bench`] for the same reason that module
//! does: it is not CFD physics, it is the arithmetic every fine-grid-reference
//! or self-convergence benchmark in this repository has to get right before any
//! of its numbers mean anything.
//!
//! # Why this is worth a module of its own
//!
//! A finite-volume solver does not store point values. `u[i]` is the **average**
//! of `u` over cell `i`:
//!
//! ```text
//!   u_i = (1/Δx) ∫_{x_{i-1/2}}^{x_{i+1/2}} u(x) dx
//! ```
//!
//! so the only projection of a fine solution onto a coarser grid that preserves
//! `∫ u dx` is the **unweighted arithmetic mean of the fine cell averages that
//! tile the coarse cell**:
//!
//! ```text
//!   U_I = (1/m) Σ_{j=0}^{m-1} u_{I m + j},     m = n_fine / n_coarse
//! ```
//!
//! Each fine cell carries the same volume `Δx_fine`, so each enters with the
//! same weight, and `Σ_I U_I · (m Δx_fine) = Σ_i u_i · Δx_fine` **identically**
//! — to round-off, not to truncation error.
//!
//! Three ways to get it wrong, all of which look plausible and none of which
//! announces itself:
//!
//! 1. **Sampling instead of averaging** (`fine[i * m]`, or linear
//!    interpolation at the coarse centroid). First-order accurate, so an error
//!    study still produces a convergence rate — just the wrong one, and biased
//!    high or low depending on which side of a shock the sample lands. This is
//!    the failure that is hardest to spot, because nothing is NaN and nothing
//!    is negative.
//! 2. **Dividing by the wrong count** — `n_coarse` instead of `m`, or summing
//!    `m + 1` cells by an off-by-one slice. Scales the whole coarse field, so
//!    an L1 error against it is wrong by a constant factor that a ratio-to-
//!    published-value band can absorb without complaint.
//! 3. **A non-integer refinement ratio.** `12800 / 1600 = 8` tiles exactly;
//!    `12800 / 1500` does not, and silently truncating to `m = 8` drops the
//!    last 800 fine cells — i.e. the right-hand 6 % of the domain, which in
//!    `bench_blast_waves` is where the strongest shock is. [`block_average`]
//!    therefore **panics** rather than return a plausible-looking answer: the
//!    ratio is a property of the matrix a benchmark declared, so a mismatch is
//!    a configuration bug, not a runtime condition to recover from.
//!
//! None of these is caught by a positivity check, a conservation check on the
//! *solver*, or by eyeballing a plot. They are caught by asserting the integral
//! here, which is what this module's tests do.
//!
//! # What this is not
//!
//! * **Not** a non-uniform-mesh restriction. Equal weights are only correct
//!   when every fine cell inside a coarse cell has the same volume. On a graded
//!   mesh the weights are the fine cell volumes; see
//!   [`block_average_weighted`].
//! * **Not** AMR restriction. `field_amr` owns the fine→coarse transfer between
//!   forest levels; this is a post-processing projection of a *recorded*
//!   solution onto an analysis grid.
//! * **Not** a filter. The output has exactly `n_coarse` values and no halo.

/// Exact conservative block average of a fine uniform field of **cell averages**
/// onto a coarser uniform grid.
///
/// `fine.len()` must be a positive exact multiple of `n_coarse`; anything else
/// panics (see the module docs for why that is the right answer rather than a
/// `Result`).
///
/// A `1:1` ratio returns the input unchanged, bit for bit — `m = 1` makes the
/// sum a single term and the division by `1.0` exact — so a caller may project
/// onto the grid it is already on without special-casing it.
///
/// ```
/// use cfd_output::coarsen::block_average;
/// // Four fine cells, two coarse: each coarse value is the mean of its pair.
/// assert_eq!(block_average(&[1.0, 3.0, 10.0, 20.0], 2), vec![2.0, 15.0]);
/// // 1:1 is the identity.
/// assert_eq!(block_average(&[1.0, 3.0], 2), vec![1.0, 3.0]);
/// ```
#[must_use]
pub fn block_average(fine: &[f64], n_coarse: usize) -> Vec<f64> {
    let m = block_ratio(fine.len(), n_coarse);
    (0..n_coarse).map(|i| mean_of(&fine[i * m..(i + 1) * m])).collect()
}

/// [`block_average`] writing into a caller-owned buffer, for a sweep that
/// projects many fields onto the same coarse grid and does not want one
/// allocation per field.
///
/// `coarse.len()` is the coarse resolution, so the same multiple rule applies.
pub fn block_average_into(fine: &[f64], coarse: &mut [f64]) {
    let m = block_ratio(fine.len(), coarse.len());
    for (i, c) in coarse.iter_mut().enumerate() {
        *c = mean_of(&fine[i * m..(i + 1) * m]);
    }
}

/// The volume-weighted generalisation, for a fine grid whose cells are **not**
/// all the same size: `U_I = Σ_j v_j u_j / Σ_j v_j` over the fine cells tiling
/// coarse cell `I`.
///
/// This preserves `Σ_i v_i u_i` exactly, which is the conserved quantity when
/// `u` is a density and `v` a cell volume. With all `v_j` equal it reduces to
/// [`block_average`] — but *not* bitwise, since it divides by a summed weight
/// rather than by an integer, so prefer [`block_average`] on a uniform grid.
///
/// `fine`, `volume` and the coarse output must all agree on the same integer
/// ratio. A coarse cell whose fine volumes sum to zero yields `0.0`, which is
/// the only answer that keeps the conserved sum right.
#[must_use]
pub fn block_average_weighted(fine: &[f64], volume: &[f64], n_coarse: usize) -> Vec<f64> {
    assert_eq!(
        fine.len(),
        volume.len(),
        "block_average_weighted: {} values but {} volumes",
        fine.len(),
        volume.len()
    );
    let m = block_ratio(fine.len(), n_coarse);
    (0..n_coarse)
        .map(|i| {
            let (u, v) = (&fine[i * m..(i + 1) * m], &volume[i * m..(i + 1) * m]);
            let w: f64 = v.iter().sum();
            if w == 0.0 {
                0.0
            } else {
                u.iter().zip(v).map(|(a, b)| a * b).sum::<f64>() / w
            }
        })
        .collect()
}

/// The refinement ratio `m = n_fine / n_coarse`, with the integer-ratio
/// assertion every entry point in this module shares.
///
/// Public because a caller that builds its own coarse grid wants the same
/// failure, with the same message, at the point where it chose the ratio —
/// before it has spent an hour of wall clock on a run it cannot project.
///
/// # Panics
/// If `n_coarse` is zero, if `n_fine` is zero, if `n_coarse > n_fine`, or if
/// `n_fine` is not an exact multiple of `n_coarse`.
#[must_use]
pub fn block_ratio(n_fine: usize, n_coarse: usize) -> usize {
    assert!(n_coarse > 0, "block_average: coarse grid has no cells");
    assert!(n_fine > 0, "block_average: fine grid has no cells");
    assert!(
        n_fine >= n_coarse,
        "block_average: fine grid ({n_fine}) is coarser than the target ({n_coarse}); \
         this function only coarsens"
    );
    assert_eq!(
        n_fine % n_coarse,
        0,
        "block_average: fine grid ({n_fine}) is not an exact multiple of the coarse grid \
         ({n_coarse}); ratio would be {:.6}, and truncating it would silently drop the \
         last {} fine cells",
        n_fine as f64 / n_coarse as f64,
        n_fine - (n_fine / n_coarse) * n_coarse
    );
    n_fine / n_coarse
}

/// Mean of a non-empty slice. Split out so all three entry points share one
/// summation order, which is what makes the `1:1` identity and the integral
/// test reproducible.
#[inline]
fn mean_of(block: &[f64]) -> f64 {
    block.iter().sum::<f64>() / block.len() as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A field with structure on every scale, so a sampling bug cannot pass by
    /// luck: a smooth part, a jump, and a two-cell spike.
    fn nonuniform_field(n: usize) -> Vec<f64> {
        (0..n)
            .map(|i| {
                let x = (i as f64 + 0.5) / n as f64;
                let smooth = 1.0 + 0.5 * (7.0 * std::f64::consts::TAU * x).sin() + 3.0 * x * x;
                let jump = if x > 0.37 { 4.25 } else { 0.0 };
                let spike = if (0.77..0.772).contains(&x) { 11.0 } else { 0.0 };
                smooth + jump + spike
            })
            .collect()
    }

    #[test]
    #[should_panic(expected = "not an exact multiple")]
    fn non_integer_ratio_panics() {
        // 12800 / 1500 = 8.533...: truncating to 8 would drop 800 fine cells.
        let _ = block_average(&nonuniform_field(12800), 1500);
    }

    #[test]
    #[should_panic(expected = "coarse grid has no cells")]
    fn zero_coarse_panics() {
        let _ = block_average(&[1.0, 2.0], 0);
    }

    #[test]
    #[should_panic(expected = "fine grid has no cells")]
    fn empty_fine_panics() {
        let _ = block_average(&[], 4);
    }

    #[test]
    #[should_panic(expected = "only coarsens")]
    fn refining_panics() {
        let _ = block_average(&[1.0, 2.0], 4);
    }

    #[test]
    fn one_to_one_is_the_identity() {
        let fine = nonuniform_field(997);
        let same = block_average(&fine, 997);
        assert_eq!(same.len(), fine.len());
        // Bitwise, not approximately: m = 1 sums one term and divides by 1.0.
        for (a, b) in same.iter().zip(&fine) {
            assert_eq!(a.to_bits(), b.to_bits(), "1:1 block average is not bit-exact");
        }
    }

    #[test]
    fn coarse_integral_equals_fine_integral_to_round_off() {
        // One unit domain, so the integral is (1/n) Σ u_i at every level. Every
        // level below is a divisor of 12800, which is bench_blast_waves'
        // reference resolution and the ladder it has to project onto.
        let n_fine = 12800;
        let fine = nonuniform_field(n_fine);
        let dx_fine = 1.0 / n_fine as f64;
        let i_fine: f64 = fine.iter().sum::<f64>() * dx_fine;
        assert!(i_fine > 1.0, "test field is degenerate: integral {i_fine}");

        for n_coarse in [1, 2, 5, 25, 100, 200, 400, 800, 1600, 3200, 6400, 12800] {
            let coarse = block_average(&fine, n_coarse);
            assert_eq!(coarse.len(), n_coarse);
            let i_coarse: f64 = coarse.iter().sum::<f64>() / n_coarse as f64;
            let rel = (i_coarse - i_fine).abs() / i_fine;
            // Round-off only: ~n_fine * eps worst case for naive summation.
            assert!(
                rel < 1e-13,
                "n_coarse = {n_coarse}: integral {i_coarse:.17e} vs fine {i_fine:.17e}, \
                 relative error {rel:.3e} — that is truncation, not round-off"
            );
        }
    }

    /// The test that fails for a *sampling* implementation and passes for an
    /// averaging one. Sampling `fine[i * m]` reproduces the integral of a
    /// linear field only by accident; on a field with curvature it does not.
    #[test]
    fn rejects_sampling_and_endpoint_bugs() {
        // u = x^2 on [0, 1], cell averages. ∫ = 1/3.
        let n = 1200;
        let fine: Vec<f64> =
            (0..n).map(|i| ((i as f64 + 0.5) / n as f64).powi(2)).collect();
        let coarse = block_average(&fine, 4);
        // Exact cell averages of x^2 over the four quarters, to the fine grid's
        // own O(dx^2) representation of them.
        for (i, c) in coarse.iter().enumerate() {
            let (a, b) = (i as f64 / 4.0, (i as f64 + 1.0) / 4.0);
            let want = (b * b * b - a * a * a) / (3.0 * (b - a));
            assert!((c - want).abs() < 1e-6, "quarter {i}: {c} vs {want}");
        }
        // And a left-sample implementation would give 0.0 for the first coarse
        // cell, which this pins down.
        assert!(coarse[0] > 1e-3, "first coarse cell looks like a sample, not a mean");
    }

    #[test]
    fn into_matches_allocating_form() {
        let fine = nonuniform_field(3200);
        let mut buf = vec![0.0; 400];
        block_average_into(&fine, &mut buf);
        assert_eq!(buf, block_average(&fine, 400));
    }

    #[test]
    fn weighted_reduces_to_unweighted_on_a_uniform_grid() {
        let fine = nonuniform_field(800);
        let vol = vec![1.0 / 800.0; 800];
        let w = block_average_weighted(&fine, &vol, 100);
        let u = block_average(&fine, 100);
        for (a, b) in w.iter().zip(&u) {
            assert!((a - b).abs() <= 1e-15 * b.abs().max(1.0), "{a} vs {b}");
        }
    }

    #[test]
    fn weighted_preserves_the_volume_integral_on_a_graded_grid() {
        // Geometrically graded fine cells: equal weights would be wrong here,
        // and the integral test is what says so.
        let n = 600;
        let vol: Vec<f64> = (0..n).map(|i| 1.0 + 3.0 * i as f64 / n as f64).collect();
        let fine = nonuniform_field(n);
        let i_fine: f64 = fine.iter().zip(&vol).map(|(u, v)| u * v).sum();
        let n_coarse = 50;
        let m = n / n_coarse;
        let coarse = block_average_weighted(&fine, &vol, n_coarse);
        let coarse_vol: Vec<f64> =
            (0..n_coarse).map(|i| vol[i * m..(i + 1) * m].iter().sum::<f64>()).collect();
        let i_coarse: f64 = coarse.iter().zip(&coarse_vol).map(|(u, v)| u * v).sum();
        let rel = (i_coarse - i_fine).abs() / i_fine;
        assert!(rel < 1e-13, "graded integral off by {rel:.3e}");

        // ...and the equal-weight average is measurably wrong on this grid, so
        // the test above is not vacuous.
        let naive = block_average(&fine, n_coarse);
        let i_naive: f64 = naive.iter().zip(&coarse_vol).map(|(u, v)| u * v).sum();
        assert!(
            (i_naive - i_fine).abs() / i_fine > 1e-6,
            "equal weights happen to be right here; pick a harsher grading"
        );
    }
}
