//! **Normal-frame (rotated) flux wrapper** — the one thing that makes a face
//! whose normal is not axis-aligned solvable with any of this crate's schemes.
//!
//! # Why this is here
//!
//! [`RiemannFlux::flux_normal`](crate::RiemannFlux::flux_normal)'s default
//! implementation handles **axis-aligned** normals only — every face of a
//! structured Cartesian mesh — and its own documentation asks for this wrapper
//! by name: *"A mesh with rotated/unstructured faces must override this with a
//! true normal-frame solver (rotate momentum into the face frame, solve 1-D,
//! rotate back)."* [`RotatedFlux`] is that override, and it is scheme-agnostic:
//! it wraps `Rusanov`, `Hllc`, `HllcTextbook`, `AusmPlusUp` or anything else
//! that implements the trait.
//!
//! It was written for `examples/bench_carbuncle/quirk_duct.rs`, whose perturbed
//! centre-line tilts one row of face normals by `≈2ε/Δx` radians, and moved
//! here because it is the generic missing piece rather than a property of
//! Quirk's duct: it is what every non-axis-aligned face in the repo needs.
//!
//! # Consumers that need it next
//!
//! `bench_oblique_shock`, `bench_prandtl_meyer` and `bench_underexpanded_jet`
//! all want a frame that is not the mesh's, and any future cut-cell or
//! body-fitted case cannot run without one. See the crate README.
//!
//! # What the rotation is, and what it is not
//!
//! Mass and energy are **frame-invariant scalars**; momentum is a vector, so it
//! is rotated into the right-handed frame `(n̂, t̂₁, t̂₂)`, the inner scheme
//! solves the 1-D problem along `n̂` through its own `dir = 0` path, and the
//! momentum flux is rotated back. Nothing about the inner scheme changes: this
//! wrapper adds no dissipation, no limiter and no low-Mach fix, and a
//! carbuncle-prone scheme stays carbuncle-prone inside it.
//!
//! The frame is built from `n̂` alone, so two cells sharing a face always agree
//! on it. The tangential pair is *not* unique — any rotation about `n̂` is a
//! valid frame — but for a scheme whose transverse momentum flux is pure
//! advection (every scheme in this crate) the answer does not depend on which
//! one is chosen. [`tests::tangential_frame_choice_does_not_change_the_flux`]
//! checks that rather than assuming it.

use crate::RiemannFlux;
use field_efvm_eos::Eos;
use field_efvm_state::ConsVar;

/// A right-handed orthonormal frame `(n̂, t̂₁, t̂₂)`.
pub type Frame = ([f64; 3], [f64; 3], [f64; 3]);

/// Right-handed orthonormal frame with `n̂` as its first axis.
///
/// `n` must already be a unit vector — it becomes the frame's first axis
/// verbatim, so a face normal is used exactly as the mesh reported it.
#[inline]
pub fn frame(n: [f64; 3]) -> Frame {
    // Pick the world axis least aligned with n̂ to seed t̂₁ (keeps it well
    // conditioned for every normal).
    let a = if n[0].abs() <= n[1].abs() && n[0].abs() <= n[2].abs() {
        [1.0, 0.0, 0.0]
    } else if n[1].abs() <= n[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    // t₁ = n × a, normalised; t₂ = n × t₁.
    let mut t1 = [
        n[1] * a[2] - n[2] * a[1],
        n[2] * a[0] - n[0] * a[2],
        n[0] * a[1] - n[1] * a[0],
    ];
    let m = (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]).sqrt();
    t1 = [t1[0] / m, t1[1] / m, t1[2] / m];
    let t2 = [
        n[1] * t1[2] - n[2] * t1[1],
        n[2] * t1[0] - n[0] * t1[2],
        n[0] * t1[1] - n[1] * t1[0],
    ];
    (n, t1, t2)
}

/// Rotate a conserved state's momentum **into** the frame `e`: the returned
/// `rho_u` is the normal momentum, `rho_v`/`rho_w` the two tangential ones.
/// `rho` and `rho_e` are unchanged (frame-invariant scalars).
#[inline]
pub fn rotate_into(u: &ConsVar, e: &Frame) -> ConsVar {
    let m = [u.rho_u, u.rho_v, u.rho_w];
    let dot = |b: &[f64; 3]| m[0] * b[0] + m[1] * b[1] + m[2] * b[2];
    ConsVar::new(u.rho, dot(&e.0), dot(&e.1), dot(&e.2), u.rho_e)
}

/// Rotate a flux vector's momentum components **out of** the frame `e`, back
/// into world axes. Inverse of [`rotate_into`] (the frame is orthonormal, so
/// the inverse is the transpose).
#[inline]
pub fn rotate_out(f: &ConsVar, e: &Frame) -> ConsVar {
    let (a, b, c) = (f.rho_u, f.rho_v, f.rho_w);
    ConsVar::new(
        f.rho,
        a * e.0[0] + b * e.1[0] + c * e.2[0],
        a * e.0[1] + b * e.1[1] + c * e.2[1],
        a * e.0[2] + b * e.1[2] + c * e.2[2],
        f.rho_e,
    )
}

/// Wraps any [`RiemannFlux`] in a true normal-frame solve, so a face whose
/// normal is *not* axis-aligned is handled exactly instead of falling into the
/// trait's axis-aligned default.
///
/// `flux` (the direction-indexed entry point) is forwarded unchanged, so a
/// `RotatedFlux<F>` is a drop-in replacement for `F` on a Cartesian mesh too.
#[derive(Debug, Clone, Copy)]
pub struct RotatedFlux<F>(pub F);

impl<F: RiemannFlux> RiemannFlux for RotatedFlux<F> {
    fn flux(&self, left: &ConsVar, right: &ConsVar, eos: &dyn Eos, dir: usize) -> ConsVar {
        self.0.flux(left, right, eos, dir)
    }

    fn flux_normal(
        &self,
        owner: &ConsVar,
        other: &ConsVar,
        eos: &dyn Eos,
        normal: [f64; 3],
    ) -> ConsVar {
        let e = frame(normal);
        let l = rotate_into(owner, &e);
        let r = rotate_into(other, &e);
        rotate_out(&self.0.flux(&l, &r, eos, 0), &e)
    }

    fn name(&self) -> &'static str {
        self.0.name()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AusmPlusUp, Hllc, HllcTextbook, Rusanov};
    use field_efvm_eos::IdealGas;
    use field_efvm_state::PrimVar;

    fn gas() -> IdealGas {
        IdealGas::air()
    }

    fn cons(rho: f64, u: f64, v: f64, w: f64, p: f64) -> ConsVar {
        let g = gas();
        g.prim_to_cons(&PrimVar::new(rho, u, v, w, p, p / (rho * g.r_gas)))
    }

    fn rot(th: f64, v: [f64; 3]) -> [f64; 3] {
        // Rotation by `th` about ẑ.
        [
            th.cos() * v[0] - th.sin() * v[1],
            th.sin() * v[0] + th.cos() * v[1],
            v[2],
        ]
    }

    /// Run `$body` (a generic `fn<F: RiemannFlux>(&str, F)`) once per shipped
    /// scheme. `&dyn RiemannFlux` does not itself implement `RiemannFlux`, so a
    /// `Vec<Box<dyn RiemannFlux>>` cannot be wrapped in `RotatedFlux`; this
    /// monomorphises instead, which is also how production wires it.
    macro_rules! for_each_scheme {
        ($f:ident) => {{
            $f("rusanov", Rusanov);
            $f("hllc", Hllc);
            $f("hllc_textbook", HllcTextbook);
            $f("ausm+-up", AusmPlusUp::with_cutoff_mach(1.0));
        }};
    }

    fn ulps(a: f64, b: f64) -> i64 {
        if a == b {
            return 0;
        }
        (a.to_bits() as i64 - b.to_bits() as i64).abs()
    }

    /// **The axis-aligned claim, measured rather than asserted.** For a `+x`
    /// face normal the rotation is a signed permutation of the momentum
    /// components, so the wrapper must return the inner scheme's own
    /// direction-indexed flux. It does so *bit-for-bit* for states whose
    /// transverse velocity is zero.
    ///
    /// It is **not** bit-for-bit for a state with all three velocity components
    /// non-zero, and that is a real (if tiny) finding about this wrapper, not
    /// about the move that brought it here: `frame([1,0,0])` is
    /// `(x̂, ẑ, −ŷ)`, so the kinetic-energy sum inside `cons_to_prim` is
    /// evaluated as `u² + w² + v²` instead of `u² + v² + w²`. IEEE addition is
    /// commutative but not associative, so the two can differ in the last bit.
    /// `examples/bench_carbuncle/quirk_duct.rs` — the only consumer today — is
    /// 2-D with `w = 0`, so it is in the bit-exact case. The ULP bound below is
    /// the honest statement of the general case.
    #[test]
    fn axis_aligned_normals_reproduce_the_wrapped_flux() {
        fn check<F: RiemannFlux + Copy>(name: &str, f: F) {
            let eos = gas();
            let w = RotatedFlux(f);
            // Planar states (w = 0): bit-for-bit on every axis and both signs.
            let planar = [
                (cons(1.0, 300.0, 0.0, 0.0, 1.0e5), cons(0.125, 0.0, 0.0, 0.0, 1.0e4)),
                (cons(2.0, -120.0, 40.0, 0.0, 2.0e5), cons(1.0, 60.0, -10.0, 0.0, 5.0e4)),
            ];
            for dir in 0..3usize {
                for sign in [1.0f64, -1.0] {
                    let mut n = [0.0; 3];
                    n[dir] = sign;
                    for (l, r) in &planar {
                        // Rotate the state with the axis, so the "w = 0"
                        // component lands in the frame's third slot.
                        let (l, r) = (axis_permute(l, dir), axis_permute(r, dir));
                        let got = w.flux_normal(&l, &r, &eos, n);
                        let want = if sign > 0.0 {
                            f.flux(&l, &r, &eos, dir)
                        } else {
                            let m = f.flux(&r, &l, &eos, dir);
                            ConsVar::new(-m.rho, -m.rho_u, -m.rho_v, -m.rho_w, -m.rho_e)
                        };
                        for (c, (a, b)) in [
                            ("rho", (got.rho, want.rho)),
                            ("rho_u", (got.rho_u, want.rho_u)),
                            ("rho_v", (got.rho_v, want.rho_v)),
                            ("rho_w", (got.rho_w, want.rho_w)),
                            ("rho_e", (got.rho_e, want.rho_e)),
                        ] {
                            assert_eq!(
                                a, b,
                                "{name} dir={dir} sign={sign}: {c} not bit-for-bit \
                                 ({a:e} vs {b:e})"
                            );
                        }
                    }
                }
            }
            // Fully 3-D state: equal to within the documented last-bit
            // reordering of the kinetic-energy sum.
            let l = cons(1.3, 210.0, -70.0, 45.0, 1.7e5);
            let r = cons(0.4, 95.0, 30.0, -12.0, 3.1e4);
            let got = w.flux_normal(&l, &r, &eos, [1.0, 0.0, 0.0]);
            let want = f.flux(&l, &r, &eos, 0);
            for (c, (a, b)) in [
                ("rho", (got.rho, want.rho)),
                ("rho_u", (got.rho_u, want.rho_u)),
                ("rho_e", (got.rho_e, want.rho_e)),
            ] {
                assert!(
                    ulps(a, b) <= 4,
                    "{name}: {c} differs by {} ulp ({a:e} vs {b:e})",
                    ulps(a, b)
                );
            }
        }
        for_each_scheme!(check);
    }

    /// Cycle a state's velocity components so component `dir` plays the role of
    /// the normal one.
    fn axis_permute(u: &ConsVar, dir: usize) -> ConsVar {
        let m = [u.rho_u, u.rho_v, u.rho_w];
        let p = [m[(3 - dir) % 3], m[(4 - dir) % 3], m[(5 - dir) % 3]];
        ConsVar::new(u.rho, p[0], p[1], p[2], u.rho_e)
    }

    /// **Rotational equivariance on a uniform state.** Rotate the left and
    /// right states and the face normal through the same angle and the flux
    /// must come back rotated by that angle: `F(Qθ, nθ) = Q F(Q⁻¹…)`. This is
    /// the property that makes the wrapper a *frame* change rather than a
    /// reinterpretation of the data.
    #[test]
    fn a_rotated_state_gives_the_rotationally_transformed_flux() {
        fn check<F: RiemannFlux + Copy>(name: &str, f: F) {
            let eos = gas();
            let w = RotatedFlux(f);
            let l0 = cons(1.0, 350.0, -80.0, 0.0, 1.2e5);
            let r0 = cons(0.3, 120.0, 25.0, 0.0, 2.0e4);
            let n0 = [1.0, 0.0, 0.0];
            let base = w.flux_normal(&l0, &r0, &eos, n0);
            for th in [0.05f64, 0.5, 1.0, 2.0, -1.3, std::f64::consts::FRAC_PI_2] {
                let spin = |u: &ConsVar| {
                    let m = rot(th, [u.rho_u, u.rho_v, u.rho_w]);
                    ConsVar::new(u.rho, m[0], m[1], m[2], u.rho_e)
                };
                let got = w.flux_normal(&spin(&l0), &spin(&r0), &eos, rot(th, n0));
                let want = spin(&base);
                let scale = base.rho_u.abs().max(base.rho_e.abs()).max(1.0);
                for (c, (a, b)) in [
                    ("rho", (got.rho, want.rho)),
                    ("rho_u", (got.rho_u, want.rho_u)),
                    ("rho_v", (got.rho_v, want.rho_v)),
                    ("rho_w", (got.rho_w, want.rho_w)),
                    ("rho_e", (got.rho_e, want.rho_e)),
                ] {
                    assert!(
                        (a - b).abs() <= 1e-11 * scale,
                        "{name} theta={th}: {c} not equivariant ({a:e} vs {b:e}, \
                         scale {scale:e})"
                    );
                }
            }
        }
        for_each_scheme!(check);
    }

    /// The tangential pair is arbitrary up to a rotation about `n̂`; the flux
    /// must not depend on which one [`frame`] picked. Checked by solving the
    /// same face in a hand-built alternative frame.
    #[test]
    fn tangential_frame_choice_does_not_change_the_flux() {
        let eos = gas();
        let f = Hllc;
        let w = RotatedFlux(f);
        let l = cons(1.0, 300.0, -50.0, 20.0, 1.0e5);
        let r = cons(0.2, 80.0, 15.0, -5.0, 1.0e4);
        let n = {
            let v = [0.6f64, -0.48, 0.64];
            let m = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            [v[0] / m, v[1] / m, v[2] / m]
        };
        let got = w.flux_normal(&l, &r, &eos, n);
        // An alternative right-handed frame: spin (t̂₁, t̂₂) by 0.7 rad about n̂.
        let e = frame(n);
        let (c, s) = (0.7f64.cos(), 0.7f64.sin());
        let lin = |a: &[f64; 3], b: &[f64; 3], ca: f64, cb: f64| {
            [ca * a[0] + cb * b[0], ca * a[1] + cb * b[1], ca * a[2] + cb * b[2]]
        };
        let alt: Frame = (e.0, lin(&e.1, &e.2, c, s), lin(&e.1, &e.2, -s, c));
        let want = rotate_out(
            &f.flux(&rotate_into(&l, &alt), &rotate_into(&r, &alt), &eos, 0),
            &alt,
        );
        let scale = got.rho_e.abs().max(1.0);
        for (name, (a, b)) in [
            ("rho", (got.rho, want.rho)),
            ("rho_u", (got.rho_u, want.rho_u)),
            ("rho_v", (got.rho_v, want.rho_v)),
            ("rho_w", (got.rho_w, want.rho_w)),
            ("rho_e", (got.rho_e, want.rho_e)),
        ] {
            assert!(
                (a - b).abs() <= 1e-11 * scale,
                "{name} depends on the tangential frame ({a:e} vs {b:e})"
            );
        }
    }

    /// **A rotated shock problem matches the unrotated one to round-off.** The
    /// physics test: take a 1-D Riemann problem, lay it out along a direction
    /// `θ` off the x-axis, and the normal flux through a face aligned with that
    /// direction must be the unrotated answer, rotated. Run over a sweep of
    /// angles and over all four schemes.
    #[test]
    fn a_rotated_shock_aligned_problem_matches_the_unrotated_one() {
        // Mach-6 normal shock in air, from the Rankine-Hugoniot relations, so
        // the face really straddles a shock rather than a mild jump. Scaled so
        // a1 = 1, exactly as `examples/bench_carbuncle/quirk_duct.rs` does.
        let g = 1.4f64;
        let s = field_efvm_eos::gasdynamics::MovingShock::into_still_gas(6.0, g, g, 1.0);
        fn check<F: RiemannFlux + Copy>(
            name: &str,
            f: F,
            g: f64,
            s: field_efvm_eos::gasdynamics::MovingShock,
        ) {
            let eos = gas();
            let w = RotatedFlux(f);
            let post = cons(s.rho2, s.u2, 0.0, 0.0, s.p2);
            let pre = cons(s.rho1, 0.0, 0.0, 0.0, s.p1);
            let base = w.flux_normal(&post, &pre, &eos, [1.0, 0.0, 0.0]);
            let scale = base.rho.abs().max(base.rho_u.abs()).max(base.rho_e.abs());
            for th in [1e-6f64, 1e-3, 0.1, std::f64::consts::FRAC_PI_4, 1.5, 3.0, -0.4] {
                let n = rot(th, [1.0, 0.0, 0.0]);
                let spin = |rho: f64, un: f64, p: f64| {
                    let m = rot(th, [rho * un, 0.0, 0.0]);
                    let ke = 0.5 * (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) / rho;
                    ConsVar::new(rho, m[0], m[1], m[2], p / (g - 1.0) + ke)
                };
                let got = w.flux_normal(
                    &spin(s.rho2, s.u2, s.p2),
                    &spin(s.rho1, 0.0, s.p1),
                    &eos,
                    n,
                );
                let want = {
                    let m = rot(th, [base.rho_u, base.rho_v, base.rho_w]);
                    ConsVar::new(base.rho, m[0], m[1], m[2], base.rho_e)
                };
                for (c, (a, b)) in [
                    ("rho", (got.rho, want.rho)),
                    ("rho_u", (got.rho_u, want.rho_u)),
                    ("rho_v", (got.rho_v, want.rho_v)),
                    ("rho_w", (got.rho_w, want.rho_w)),
                    ("rho_e", (got.rho_e, want.rho_e)),
                ] {
                    assert!(
                        (a - b).abs() <= 1e-12 * scale,
                        "{name} theta={th}: {c} off by {:e} (band {:e}); {a:e} vs {b:e}",
                        (a - b).abs(),
                        1e-12 * scale
                    );
                }
            }
        }
        check("rusanov", Rusanov, g, s);
        check("hllc", Hllc, g, s);
        check("hllc_textbook", HllcTextbook, g, s);
        check("ausm+-up", AusmPlusUp::with_cutoff_mach(1.0), g, s);
    }

    /// The frame really is right-handed and orthonormal, for a spread of
    /// normals including the three axes and the near-degenerate cases the
    /// seed-axis choice exists to avoid.
    #[test]
    fn frame_is_orthonormal_and_right_handed() {
        let mut normals: Vec<[f64; 3]> = vec![
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [-1.0, 0.0, 0.0],
        ];
        for k in 0..64 {
            let (a, b) = (0.1 * k as f64, 0.37 * k as f64);
            normals.push([a.sin() * b.cos(), a.sin() * b.sin(), a.cos()]);
        }
        for n in normals {
            let m = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            let n = [n[0] / m, n[1] / m, n[2] / m];
            let (e0, e1, e2) = frame(n);
            let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            for (lbl, v) in [("n", &e0), ("t1", &e1), ("t2", &e2)] {
                assert!((dot(v, v) - 1.0).abs() < 1e-13, "{lbl} not unit for {n:?}");
            }
            assert!(dot(&e0, &e1).abs() < 1e-13, "n·t1 for {n:?}");
            assert!(dot(&e0, &e2).abs() < 1e-13, "n·t2 for {n:?}");
            assert!(dot(&e1, &e2).abs() < 1e-13, "t1·t2 for {n:?}");
            // Right-handed: n̂ × t̂₁ = t̂₂.
            let cr = [
                e0[1] * e1[2] - e0[2] * e1[1],
                e0[2] * e1[0] - e0[0] * e1[2],
                e0[0] * e1[1] - e0[1] * e1[0],
            ];
            for i in 0..3 {
                assert!((cr[i] - e2[i]).abs() < 1e-13, "not right-handed for {n:?}");
            }
            assert_eq!(e0, n, "n̂ must be the face normal verbatim");
        }
    }

    /// `rotate_out ∘ rotate_into` is the identity to round-off, and both leave
    /// the scalar components untouched bit for bit.
    #[test]
    fn rotate_into_and_out_are_inverses() {
        let u = cons(1.3, 210.0, -70.0, 45.0, 1.7e5);
        for n in [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.5773502691896258; 3]] {
            let e = frame(n);
            let back = rotate_out(&rotate_into(&u, &e), &e);
            assert_eq!(back.rho, u.rho);
            assert_eq!(back.rho_e, u.rho_e);
            for (a, b) in [
                (back.rho_u, u.rho_u),
                (back.rho_v, u.rho_v),
                (back.rho_w, u.rho_w),
            ] {
                assert!((a - b).abs() < 1e-10, "{a} vs {b} for n = {n:?}");
            }
        }
    }
}
