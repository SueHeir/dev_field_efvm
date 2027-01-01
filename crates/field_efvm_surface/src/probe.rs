//! The probe itself: fluid state near a wall → wall shear stress, wall pressure
//! and (when the wall temperature is known) wall heat flux.
//!
//! # What is measured, and with which sign
//!
//! For each [`WallStation`](crate::WallStation) with outward unit normal `n̂`
//! (wall → fluid), let `n` be distance along `n̂` and
//!
//! ```text
//!     w(n) = (u_fluid(n) − u_wall)  −  [(u_fluid(n) − u_wall)·n̂] n̂
//! ```
//!
//! the **tangential slip** velocity. No-slip gives `w(0) = 0` exactly, which is
//! the extra data point that makes a two-sample fit second order. The probe fits
//! a polynomial in `n` that vanishes at the wall through the sampled offsets and
//! reports
//!
//! ```text
//!     τ_w = μ_w · dw/dn |₀        [Pa], a vector in the tangent plane
//!     p_w = p(h₁)                  [Pa] (zero normal pressure gradient)
//!     q_w = k_w · dT/dn |₀         [W/m²], positive INTO the wall
//! ```
//!
//! `τ_w` points *along the fluid motion over the wall*, i.e. it is the traction
//! the fluid exerts on the wall. That is the sign an erosion model wants: shear
//! that drags grains downstream. `q_w > 0` means the gas is heating the wall.
//!
//! # Why `p_w = p(h₁)` and not an extrapolation
//!
//! Across a boundary layer `∂p/∂n = O(δ/L)²` — the boundary-layer approximation
//! — and the ghost-cell wall condition `field_efvm_ibm` imposes is *exactly*
//! `∂p/∂n = 0`. Extrapolating pressure from two samples therefore amplifies
//! discretisation noise to chase a gradient the wall model has set to zero.
//! [`PressureRule::LinearExtrapolate`] exists for walls with strong normal
//! pressure gradients (a strongly curved or accelerating wall), but it is not the
//! default, and the Hiemenz gate in `examples/bench_surface_loads` measures what
//! each choice costs.

use field_efvm_eos::{Eos, Viscosity};
use field_efvm_state::{CfdState, PrimVar, SolidMask};
use field_core::{StructuredMesh, Vec3};

use crate::{WallStation, WallStations};

// ─── Sampling the fluid ──────────────────────────────────────────────────────

/// Anything that can report the fluid primitive state at a physical point.
///
/// The probe is written against this and nothing else, so it can be driven by a
/// mesh ([`MeshSampler`]) or by an analytic field (a closure) — which is how the
/// Hiemenz verification separates *probe* error from *solver* error.
pub trait FlowSampler {
    /// Primitive state at `point`, or `None` if the point is unusable (outside
    /// the rank, inside solid, non-physical).
    fn sample(&self, point: Vec3) -> Option<PrimVar>;
}

impl<F: Fn(Vec3) -> Option<PrimVar>> FlowSampler for F {
    fn sample(&self, point: Vec3) -> Option<PrimVar> {
        self(point)
    }
}

/// Trilinear sampler over a structured FIELD mesh, skipping solid and
/// non-physical cells and renormalising the remaining weights.
///
/// This is the same rule `field_efvm_ibm`'s image-point sampling uses, kept here so the
/// probe works on a mesh with **no** `SolidMask` registered (a plain boundary
/// wall) as well as on an immersed body.
pub struct MeshSampler<'a, M: StructuredMesh> {
    pub mesh: &'a M,
    pub state: &'a CfdState,
    pub mask: Option<&'a SolidMask>,
    pub eos: &'a dyn Eos,
}

impl<M: StructuredMesh> FlowSampler for MeshSampler<'_, M> {
    fn sample(&self, point: Vec3) -> Option<PrimVar> {
        let (lo, t) = self.mesh.locate(point)?;
        let mut acc = [0.0f64; 6];
        let mut total_w = 0.0f64;
        for di in 0..2 {
            let wx = if di == 0 { 1.0 - t[0] } else { t[0] };
            for dj in 0..2 {
                let wy = if dj == 0 { 1.0 - t[1] } else { t[1] };
                for dk in 0..2 {
                    let wz = if dk == 0 { 1.0 - t[2] } else { t[2] };
                    let c = self.mesh.idx_raw(lo[0] + di, lo[1] + dj, lo[2] + dk);
                    if self.mask.map(|m| m.solid[c]).unwrap_or(false) {
                        continue;
                    }
                    let u = &self.state.u[c];
                    if !u.rho.is_finite() || u.rho <= 0.0 {
                        continue;
                    }
                    let w = wx * wy * wz;
                    if w == 0.0 {
                        continue;
                    }
                    let p = self.eos.cons_to_prim(u);
                    acc[0] += w * p.rho;
                    acc[1] += w * p.u;
                    acc[2] += w * p.v;
                    acc[3] += w * p.w;
                    acc[4] += w * p.p;
                    acc[5] += w * p.t;
                    total_w += w;
                }
            }
        }
        if total_w <= 0.0 {
            return None;
        }
        let inv = 1.0 / total_w;
        let out = PrimVar::new(
            acc[0] * inv,
            acc[1] * inv,
            acc[2] * inv,
            acc[3] * inv,
            acc[4] * inv,
            acc[5] * inv,
        );
        if [out.rho, out.u, out.v, out.w, out.p, out.t].iter().all(|x| x.is_finite()) {
            Some(out)
        } else {
            None
        }
    }
}

// ─── Wall-normal derivative at a no-slip wall ────────────────────────────────

/// Derivative at `n = 0` of the unique polynomial `f(n) = a₁n + a₂n² + …` of
/// degree `offsets.len()` that **vanishes at the wall** and passes through
/// `(offsets[i], values[i])`.
///
/// The no-slip (or known-wall-value) condition is enforced as structure, not as
/// an extra sample, which is why one off-wall sample already gives first order
/// and two give second order. Returns `None` for a degenerate offset set.
///
/// Solved by Gaussian elimination with partial pivoting on the small Vandermonde
/// `M[i][j] = offsets[i]^(j+1)`; `offsets.len()` is 1–4 in practice.
pub fn wall_derivative(offsets: &[f64], values: &[f64]) -> Option<f64> {
    let k = offsets.len();
    if k == 0 || values.len() != k || k > 8 {
        return None;
    }
    if offsets.iter().any(|h| !h.is_finite() || h.abs() <= 0.0) {
        return None;
    }
    // Scale by the first offset so the Vandermonde stays well conditioned for
    // small h: solve in ξ = n/h₁, then a₁ = â₁/h₁.
    let s = offsets[0];
    let mut a = [[0.0f64; 8]; 8];
    let mut b = [0.0f64; 8];
    for (i, (&h, &v)) in offsets.iter().zip(values).enumerate() {
        let xi = h / s;
        let mut pw = xi;
        for a_ij in a[i].iter_mut().take(k) {
            *a_ij = pw;
            pw *= xi;
        }
        b[i] = v;
    }
    for col in 0..k {
        let mut piv = col;
        for r in (col + 1)..k {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if a[piv][col].abs() < 1e-300 {
            return None;
        }
        if piv != col {
            a.swap(piv, col);
            b.swap(piv, col);
        }
        // Split the pivot row off so the elimination can be written as a
        // zip over the two rows' tails. Same arithmetic in the same order as
        // the index form it replaces -- `a[r][c] -= f * a[col][c]` for
        // `c = col..k` -- which matters because this is floating point.
        let (head, tail) = a.split_at_mut(col + 1);
        let pivot = &head[col];
        let (b_head, b_tail) = b.split_at_mut(col + 1);
        let b_col = b_head[col];
        for (row, b_r) in tail.iter_mut().zip(b_tail.iter_mut()).take(k - col - 1) {
            let f = row[col] / pivot[col];
            if f == 0.0 {
                continue;
            }
            for (row_c, piv_c) in row[col..k].iter_mut().zip(&pivot[col..k]) {
                *row_c -= f * piv_c;
            }
            *b_r -= f * b_col;
        }
    }
    let mut x = [0.0f64; 8];
    for i in (0..k).rev() {
        let mut acc = b[i];
        for j in (i + 1)..k {
            acc -= a[i][j] * x[j];
        }
        x[i] = acc / a[i][i];
    }
    let d = x[0] / s;
    d.is_finite().then_some(d)
}

// ─── Configuration ───────────────────────────────────────────────────────────

/// Wall-normal sample offsets [m], measured from the wall along `+n̂`.
///
/// The number of offsets *is* the order of the gradient fit: one offset is first
/// order, two is second, three is third. More offsets reach further from the wall
/// and so trade truncation error for a larger stencil — `examples/bench_surface_loads`
/// measures that trade on Hiemenz rather than asserting it.
#[derive(Debug, Clone, PartialEq)]
pub struct WallGradient {
    pub offsets: Vec<f64>,
}

impl WallGradient {
    /// First-order: `τ_w = μ w(h)/h`. This is what `field_efvm_ibm`'s marker traction
    /// does today.
    ///
    /// **Solver consistency on a `field_efvm_boundary::NoSlipWall` boundary:** when
    /// `h = dy / 2` (the first interior cell centre), `w(h) / h = 2 u_0 / dy`
    /// is algebraically identical to `field_efvm_solver`'s viscous wall-face gradient
    /// under linear ghost reflection (`u_{-1} = -u_0`). On a flow with nonzero
    /// wall curvature `u''(0) = (1/μ) ∂p/∂x`, linear reflection introduces a
    /// uniform `O(dy²)` velocity shift `δu = -(1/8) u''(0) dy²` across the
    /// near-wall cells so that the conservative wall flux `2 μ u_0 / dy` stays
    /// `O(dy²)` accurate; this 1-point fit cancels that shift identically,
    /// whereas [`two_point`](Self::two_point) does not.
    pub fn one_point(h: f64) -> Self {
        WallGradient { offsets: vec![h] }
    }
    /// Second-order: fit `w = a n + b n²` through two samples.
    ///
    /// Achieves formal second order on an exact or unshifted field (and
    /// third order when `∂³w/∂n³|_0 = 0`, as in Hiemenz). On a field solved
    /// with 2-point linear ghost reflection (`field_efvm_boundary::NoSlipWall`), the
    /// solver's uniform `δu = -(1/8) u''(0) dy²` shift is amplified by
    /// `(9 - 1) / (3 dy)` into a first-order error `-(1/3) μ u''(0) dy`; use
    /// [`one_point`](Self::one_point) at `dy / 2` to match the solver's own
    /// conservative wall flux on such fields.
    pub fn two_point(h1: f64, h2: f64) -> Self {
        WallGradient { offsets: vec![h1, h2] }
    }
    /// Third-order: fit `w = a n + b n² + c n³` through three samples.
    pub fn three_point(h1: f64, h2: f64, h3: f64) -> Self {
        WallGradient { offsets: vec![h1, h2, h3] }
    }
    pub fn from_offsets(offsets: Vec<f64>) -> Self {
        WallGradient { offsets }
    }
    pub fn order(&self) -> usize {
        self.offsets.len()
    }
}

/// How the wall pressure is taken from the samples. See the module docs for why
/// [`PressureRule::NearestSample`] is the default.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PressureRule {
    /// `p_w = p(h₁)` — zero normal pressure gradient.
    #[default]
    NearestSample,
    /// Extrapolate the sampled pressures to `n = 0` with a polynomial of degree
    /// `n_offsets − 1`. Needs at least two offsets; falls back to the nearest
    /// sample with one.
    LinearExtrapolate,
}

/// Which temperature `μ_w` (and `k_w`) are evaluated at.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum WallTransportTemperature {
    /// The station's `wall_temperature` when it has one, else the nearest sample.
    /// This is the physically right choice: `μ` in `τ_w = μ ∂u/∂n|₀` is the
    /// viscosity *at the wall*.
    #[default]
    WallElseSample,
    /// Always the nearest sample's temperature — what a one-point marker traction
    /// does implicitly, kept so the difference can be measured.
    NearestSample,
}

/// `k = μ c_p / Pr`. Defaults are air: `c_p = γR/(γ−1) = 1004.70 J/(kg·K)` with
/// `γ = 1.4, R = 287.058`, and `Pr = 0.72` — the same Prandtl number
/// `field_efvm_eos::thermal_conductivity` uses.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalModel {
    pub cp: f64,
    pub prandtl: f64,
}

impl ThermalModel {
    pub fn air() -> Self {
        ThermalModel { cp: 1.4 * 287.058 / 0.4, prandtl: 0.72 }
    }
    #[inline]
    pub fn conductivity(&self, mu: f64) -> f64 {
        mu * self.cp / self.prandtl
    }
}

impl Default for ThermalModel {
    fn default() -> Self {
        ThermalModel::air()
    }
}

/// Everything the probe needs besides the stations and the flow: a GRASS resource.
///
/// [`SurfaceLoadProbePlugin`](crate::SurfaceLoadProbePlugin) ignores `thermal` and
/// `viscosity` and takes both from the app, as the viscous operator does.
#[derive(Debug, Clone, PartialEq)]
pub struct ProbeConfig {
    pub gradient: WallGradient,
    pub pressure: PressureRule,
    pub transport_temperature: WallTransportTemperature,
    pub thermal: ThermalModel,
    pub viscosity: Viscosity,
}

impl ProbeConfig {
    fn transport(&self, t: f64) -> (f64, f64) {
        let mu = self.viscosity.mu(t);
        (mu, self.thermal.conductivity(mu))
    }

    /// First-order probe at offset `h` — the lowest-cost configuration, and the
    /// one that reproduces `field_efvm_ibm::compute_marker_loadings`.
    pub fn first_order(h: f64, viscosity: Viscosity) -> Self {
        ProbeConfig {
            gradient: WallGradient::one_point(h),
            pressure: PressureRule::default(),
            transport_temperature: WallTransportTemperature::default(),
            thermal: ThermalModel::air(),
            viscosity,
        }
    }
    /// Second-order probe at offsets `h1 < h2`.
    pub fn second_order(h1: f64, h2: f64, viscosity: Viscosity) -> Self {
        ProbeConfig {
            gradient: WallGradient::two_point(h1, h2),
            pressure: PressureRule::default(),
            transport_temperature: WallTransportTemperature::default(),
            thermal: ThermalModel::air(),
            viscosity,
        }
    }
    pub fn with_gradient(mut self, g: WallGradient) -> Self {
        self.gradient = g;
        self
    }
    pub fn with_pressure_rule(mut self, r: PressureRule) -> Self {
        self.pressure = r;
        self
    }
    pub fn with_thermal(mut self, t: ThermalModel) -> Self {
        self.thermal = t;
        self
    }
}

// ─── The result ──────────────────────────────────────────────────────────────

/// The surface load at one wall station. This struct *is* the CFD→DEM hand-off
/// record; see the `field_efvm_surface` crate-level rustdocs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceLoad {
    pub patch: u32,
    pub position: Vec3,
    /// Unit outward normal (wall → fluid).
    pub normal: Vec3,
    /// Surface area represented [m²].
    pub area: f64,
    /// Wall pressure [Pa].
    pub pressure: f64,
    /// Wall shear-stress vector [Pa], tangent to the wall, pointing along the
    /// fluid's motion over the wall (the traction *on* the wall).
    pub shear: Vec3,
    /// `|shear|` [Pa] — the scalar an excess-shear erosion law consumes.
    pub shear_magnitude: f64,
    /// Wall heat flux [W/m²], **positive into the wall**. `None` when the
    /// station has no known wall temperature (adiabatic wall): a zero there would
    /// be indistinguishable from a measurement, so it is not reported.
    pub heat_flux: Option<f64>,
    /// Gas density at the nearest sample [kg/m³].
    pub density: f64,
    /// Gas temperature at the nearest sample [K].
    pub temperature: f64,
    /// Gas speed relative to the wall at the nearest sample [m/s]. Roberts'
    /// shear balance needs a gas velocity as well as a shear stress; this is it.
    pub gas_speed: f64,
    /// Dynamic viscosity used for `τ_w` [Pa·s].
    pub mu: f64,
    /// How many of the requested offsets were usable. Equal to
    /// `gradient.order()` on a healthy probe; smaller near a mesh/rank edge,
    /// where the fit silently drops to that lower order — so a consumer that
    /// cares can filter on it.
    pub n_samples: usize,
}

/// All surface loads on all probed patches: the GRASS resource other plugins
/// read.
#[derive(Debug, Default, Clone)]
pub struct SurfaceLoads {
    pub loads: Vec<SurfaceLoad>,
    /// Stations the probe could not measure at all (every offset unusable).
    pub n_missed: usize,
}

impl SurfaceLoads {
    /// Wetted area actually measured [m²].
    pub fn area(&self) -> f64 {
        self.loads.iter().map(|l| l.area).sum()
    }
    /// Peak `|τ_w|` [Pa].
    pub fn peak_shear(&self) -> f64 {
        self.loads.iter().map(|l| l.shear_magnitude).fold(0.0, f64::max)
    }
    /// Area-weighted mean `|τ_w|` [Pa].
    pub fn mean_shear(&self) -> f64 {
        let a = self.area();
        if a <= 0.0 {
            return 0.0;
        }
        self.loads.iter().map(|l| l.shear_magnitude * l.area).sum::<f64>() / a
    }
    /// Net pressure force on the wall, `Σ −p n̂ A` [N] (the fluid pushes along
    /// `−n̂`).
    pub fn pressure_force(&self) -> Vec3 {
        let mut f = [0.0; 3];
        for l in &self.loads {
            for (f_d, n_d) in f.iter_mut().zip(&l.normal) {
                *f_d -= l.pressure * n_d * l.area;
            }
        }
        f
    }
    /// Net viscous force on the wall, `Σ τ_w A` [N].
    pub fn viscous_force(&self) -> Vec3 {
        let mut f = [0.0; 3];
        for l in &self.loads {
            for (f_d, t_d) in f.iter_mut().zip(&l.shear) {
                *f_d += t_d * l.area;
            }
        }
        f
    }
    /// Integrated heat load into the wall over the stations that report one [W].
    pub fn heat_load(&self) -> f64 {
        self.loads.iter().filter_map(|l| l.heat_flux.map(|q| q * l.area)).sum()
    }
}

// ─── The probe ───────────────────────────────────────────────────────────────

/// Measure the surface load at every station.
///
/// Allocation: one `Vec` for the output, plus small stack arrays per station —
/// no per-station heap traffic, so this is cheap enough to call every step.
pub fn probe_surface<S: FlowSampler>(
    stations: &WallStations,
    sampler: &S,
    cfg: &ProbeConfig,
) -> SurfaceLoads {
    probe_surface_with_transport(stations, sampler, cfg, |t| cfg.transport(t))
}

pub(crate) fn probe_surface_with_transport<S: FlowSampler>(
    stations: &WallStations,
    sampler: &S,
    cfg: &ProbeConfig,
    transport: impl Fn(f64) -> (f64, f64),
) -> SurfaceLoads {
    let mut out = SurfaceLoads { loads: Vec::with_capacity(stations.len()), n_missed: 0 };
    for st in &stations.stations {
        match probe_station_with_transport(st, sampler, cfg, &transport) {
            Some(l) => out.loads.push(l),
            None => out.n_missed += 1,
        }
    }
    out
}

/// Measure one station. `None` when no offset yielded usable fluid state.
pub fn probe_station<S: FlowSampler>(
    st: &WallStation,
    sampler: &S,
    cfg: &ProbeConfig,
) -> Option<SurfaceLoad> {
    probe_station_with_transport(st, sampler, cfg, |t| cfg.transport(t))
}

fn probe_station_with_transport<S: FlowSampler>(
    st: &WallStation,
    sampler: &S,
    cfg: &ProbeConfig,
    transport: impl Fn(f64) -> (f64, f64),
) -> Option<SurfaceLoad> {
    const MAX: usize = 8;
    let k = cfg.gradient.offsets.len().min(MAX);
    let mut hs = [0.0f64; MAX];
    let mut wt = [[0.0f64; 3]; MAX]; // tangential slip per offset
    let mut ps = [0.0f64; MAX];
    let mut ts = [0.0f64; MAX];
    let mut n = 0usize;
    let mut first: Option<PrimVar> = None;

    for m in 0..k {
        let h = cfg.gradient.offsets[m];
        let p = [
            st.position[0] + h * st.normal[0],
            st.position[1] + h * st.normal[1],
            st.position[2] + h * st.normal[2],
        ];
        let Some(q) = sampler.sample(p) else { continue };
        let slip = [
            q.u - st.wall_velocity[0],
            q.v - st.wall_velocity[1],
            q.w - st.wall_velocity[2],
        ];
        let sn = slip[0] * st.normal[0] + slip[1] * st.normal[1] + slip[2] * st.normal[2];
        hs[n] = h;
        for d in 0..3 {
            wt[n][d] = slip[d] - sn * st.normal[d];
        }
        ps[n] = q.p;
        ts[n] = q.t;
        if first.is_none() {
            first = Some(q);
        }
        n += 1;
    }
    let near = first?;
    if n == 0 {
        return None;
    }

    // μ at the wall temperature when we know it (that is the μ in τ_w = μ ∂u/∂n|₀).
    let t_transport = match cfg.transport_temperature {
        WallTransportTemperature::WallElseSample => st.wall_temperature.unwrap_or(ts[0]),
        WallTransportTemperature::NearestSample => ts[0],
    };
    let (mu, conductivity) = transport(t_transport);

    // Shear: component-wise wall derivative of the tangential slip.
    let mut shear = [0.0f64; 3];
    for (d, shear_d) in shear.iter_mut().enumerate() {
        let vals: [f64; MAX] = {
            let mut v = [0.0; MAX];
            for (v_i, wt_i) in v.iter_mut().zip(&wt[..n]) {
                *v_i = wt_i[d];
            }
            v
        };
        *shear_d = mu * wall_derivative(&hs[..n], &vals[..n]).unwrap_or(0.0);
    }
    // Re-project onto the tangent plane: the fit is per-component, and a normal
    // residual of order the fit error can creep back in.
    let sn = shear[0] * st.normal[0] + shear[1] * st.normal[1] + shear[2] * st.normal[2];
    for (shear_d, n_d) in shear.iter_mut().zip(&st.normal) {
        *shear_d -= sn * n_d;
    }
    let shear_magnitude = (shear[0] * shear[0] + shear[1] * shear[1] + shear[2] * shear[2]).sqrt();

    // Pressure.
    let pressure = match cfg.pressure {
        PressureRule::NearestSample => ps[0],
        PressureRule::LinearExtrapolate => {
            if n >= 2 {
                extrapolate_to_wall(&hs[..n], &ps[..n]).unwrap_or(ps[0])
            } else {
                ps[0]
            }
        }
    };

    // Heat flux, only for a wall whose temperature we know.
    let heat_flux = st.wall_temperature.map(|tw| {
        let mut dt = [0.0f64; MAX];
        for i in 0..n {
            dt[i] = ts[i] - tw;
        }
        let grad = wall_derivative(&hs[..n], &dt[..n]).unwrap_or(0.0);
        conductivity * grad
    });

    let rel = [
        near.u - st.wall_velocity[0],
        near.v - st.wall_velocity[1],
        near.w - st.wall_velocity[2],
    ];
    let gas_speed = (rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2]).sqrt();

    Some(SurfaceLoad {
        patch: st.patch,
        position: st.position,
        normal: st.normal,
        area: st.area,
        pressure,
        shear,
        shear_magnitude,
        heat_flux,
        density: near.rho,
        temperature: near.t,
        gas_speed,
        mu,
        n_samples: n,
    })
}

/// Value at `n = 0` of the degree-`(k−1)` polynomial through `(offsets, values)`
/// — a plain Lagrange extrapolation to the wall, used by
/// [`PressureRule::LinearExtrapolate`].
fn extrapolate_to_wall(offsets: &[f64], values: &[f64]) -> Option<f64> {
    let k = offsets.len();
    if k == 0 || values.len() != k {
        return None;
    }
    let mut acc = 0.0;
    for i in 0..k {
        let mut term = values[i];
        for j in 0..k {
            if i == j {
                continue;
            }
            let d = offsets[i] - offsets[j];
            if d.abs() < 1e-300 {
                return None;
            }
            term *= (0.0 - offsets[j]) / d;
        }
        acc += term;
    }
    acc.is_finite().then_some(acc)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_point_fit_is_exact_for_linear_and_first_order_for_quadratic() {
        // f(n) = 3n  → derivative 3, exactly.
        assert!((wall_derivative(&[0.25], &[0.75]).unwrap() - 3.0).abs() < 1e-14);
        // f(n) = 3n + 10n² at h=0.25 → 0.75+0.625=1.375, one-point reads 5.5.
        let d = wall_derivative(&[0.25], &[1.375]).unwrap();
        assert!((d - 5.5).abs() < 1e-12);
    }

    #[test]
    fn two_point_fit_is_exact_for_a_quadratic_and_halves_error_as_h_squared() {
        let f = |n: f64| 3.0 * n + 10.0 * n * n;
        let d = wall_derivative(&[0.25, 0.5], &[f(0.25), f(0.5)]).unwrap();
        assert!((d - 3.0).abs() < 1e-12, "quadratic not exact: {d}");
        // Cubic: error must fall like h².
        let g = |n: f64| 3.0 * n + 10.0 * n * n - 7.0 * n * n * n;
        let e = |h: f64| (wall_derivative(&[h, 2.0 * h], &[g(h), g(2.0 * h)]).unwrap() - 3.0).abs();
        let r = e(0.1) / e(0.05);
        assert!((r - 4.0).abs() < 0.2, "observed ratio {r}, expected 4");
    }

    #[test]
    fn three_point_fit_is_exact_for_a_cubic() {
        let g = |n: f64| 3.0 * n + 10.0 * n * n - 7.0 * n * n * n;
        let h = 0.1;
        let d = wall_derivative(&[h, 2.0 * h, 3.0 * h], &[g(h), g(2.0 * h), g(3.0 * h)]).unwrap();
        assert!((d - 3.0).abs() < 1e-10, "cubic not exact: {d}");
    }

    #[test]
    fn degenerate_offsets_are_refused_not_fudged() {
        assert!(wall_derivative(&[0.0], &[1.0]).is_none());
        assert!(wall_derivative(&[0.1, 0.1], &[1.0, 2.0]).is_none());
        assert!(wall_derivative(&[], &[]).is_none());
    }

    /// A manufactured linear-shear slab: u = S·y, p = p0, T = T0 + G·y. Every
    /// probe output has a closed form, so this pins signs and units.
    #[test]
    fn probe_recovers_shear_pressure_and_heat_flux_signs() {
        const S: f64 = 40.0; // du/dy [1/s]
        const P0: f64 = 1.0e5;
        const TW: f64 = 300.0;
        const G: f64 = 500.0; // dT/dy [K/m]
        const MU: f64 = 2.0e-5;
        let field = |p: Vec3| Some(PrimVar::new(1.2, S * p[1], 0.0, 0.0, P0, TW + G * p[1]));
        let st = WallStation::new(2, [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0)
            .with_wall_temperature(TW);
        let cfg = ProbeConfig::second_order(1e-4, 2e-4, Viscosity::Constant(MU));
        let l = probe_station(&st, &field, &cfg).unwrap();

        // τ_w = μ S, along +x (the fluid drags the wall downstream).
        assert!((l.shear[0] - MU * S).abs() < 1e-18, "tau_x {}", l.shear[0]);
        assert!(l.shear[1].abs() < 1e-20 && l.shear[2].abs() < 1e-20);
        assert!((l.shear_magnitude - MU * S).abs() < 1e-18);
        // p_w = p0.
        assert!((l.pressure - P0).abs() < 1e-9);
        // q_w = k G > 0: the gas is hotter above, so heat flows INTO the wall.
        let k = ThermalModel::air().conductivity(MU);
        let q = l.heat_flux.unwrap();
        assert!(q > 0.0 && (q - k * G).abs() < 1e-12 * k * G.abs(), "q {q} vs {}", k * G);
        assert_eq!(l.n_samples, 2);
    }

    #[test]
    fn adiabatic_station_reports_no_heat_flux_rather_than_zero() {
        let field = |p: Vec3| Some(PrimVar::new(1.0, 10.0 * p[1], 0.0, 0.0, 1e5, 300.0));
        let st = WallStation::new(0, [0.0; 3], [0.0, 1.0, 0.0], 1.0);
        let cfg = ProbeConfig::first_order(1e-3, Viscosity::Constant(1e-5));
        assert!(probe_station(&st, &field, &cfg).unwrap().heat_flux.is_none());
    }

    #[test]
    fn moving_wall_is_differentiated_on_slip_not_on_absolute_velocity() {
        // Fluid in rigid translation with the wall ⇒ no shear at all.
        let field = |_p: Vec3| Some(PrimVar::new(1.0, 7.0, 0.0, 0.0, 1e5, 300.0));
        let st = WallStation::new(0, [0.0; 3], [0.0, 1.0, 0.0], 1.0)
            .with_wall_velocity([7.0, 0.0, 0.0]);
        let cfg = ProbeConfig::second_order(1e-3, 2e-3, Viscosity::Constant(1e-5));
        let l = probe_station(&st, &field, &cfg).unwrap();
        assert!(l.shear_magnitude < 1e-18, "moving wall saw shear {}", l.shear_magnitude);
        assert!(l.gas_speed < 1e-15);
    }

    #[test]
    fn missed_stations_are_counted_not_silently_dropped() {
        let nothing = |_p: Vec3| None;
        let s = WallStations::new(vec![WallStation::new(0, [0.0; 3], [0.0, 1.0, 0.0], 1.0); 3]);
        let cfg = ProbeConfig::first_order(1e-3, Viscosity::Constant(1e-5));
        let out = probe_surface(&s, &nothing, &cfg);
        assert!(out.loads.is_empty());
        assert_eq!(out.n_missed, 3);
    }

    #[test]
    fn integrated_forces_have_the_right_sign() {
        // Uniform p on a y=0 wall with n̂ = +y: pressure pushes the wall in −y.
        let field = |p: Vec3| Some(PrimVar::new(1.0, 100.0 * p[1], 0.0, 0.0, 2e5, 300.0));
        let st = WallStation::new(0, [0.0; 3], [0.0, 1.0, 0.0], 3.0);
        let cfg = ProbeConfig::second_order(1e-3, 2e-3, Viscosity::Constant(1e-4));
        let out = probe_surface(&WallStations::new(vec![st]), &field, &cfg);
        assert!((out.pressure_force()[1] + 2e5 * 3.0).abs() < 1e-6);
        assert!(out.viscous_force()[0] > 0.0);
        assert!((out.area() - 3.0).abs() < 1e-14);
    }

    /// Pin the exact algebraic mechanism measured in `bench_surface_loads -- cfd`:
    /// a conservative cell-centred FVM with linear no-slip reflection (`u_{-1} = -u_0`)
    /// on a quadratic profile `u(y) = a y + ½ c y²` has discrete steady state
    /// `u_j = u_exact(y_j) - (1/8) c dy²`. The 1-sample fit at `dy/2` cancels the
    /// shift identically and recovers `a`; the 2-sample fit at `(dy/2, 3 dy/2)`
    /// amplifies the uniform shift into a first-order error `-(1/3) c dy`.
    #[test]
    fn linear_reflection_shift_cancels_in_one_point_and_is_first_order_in_two_point() {
        let a = 12.5;
        let c = -40.0;
        let dy = 0.02;
        let shift = -0.125 * c * dy * dy;
        let u_exact = |y: f64| a * y + 0.5 * c * y * y;
        let h1 = 0.5 * dy;
        let h2 = 1.5 * dy;
        let u0 = u_exact(h1) + shift;
        let u1 = u_exact(h2) + shift;

        let d1 = wall_derivative(&[h1], &[u0]).unwrap();
        let d2 = wall_derivative(&[h1, h2], &[u0, u1]).unwrap();
        assert!((d1 - a).abs() < 1e-12, "1-point should cancel shift: got {d1}, expected {a}");
        let expected_d2_err = -(1.0 / 3.0) * c * dy;
        assert!(
            ((d2 - a) - expected_d2_err).abs() < 1e-12,
            "2-point error should be -(1/3) c dy = {expected_d2_err}, got {}",
            d2 - a
        );
    }
}
