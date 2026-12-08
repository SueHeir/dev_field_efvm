//! Adapters from a FIELD structured mesh to the slice-based locators.
//!
//! These are the parts of `bench_billig_standoff`'s and `bench_carbuncle`'s
//! locator code that touched the mesh. They are thin on purpose: the locators
//! themselves take slices so they can be unit-tested against analytic fields
//! with no mesh, no solver and no app, and everything mesh-shaped lives here.
//!
//! Every function takes `k = 0`: these are 2-D diagnostics on an x–y plane,
//! which is what all four CFD benchmarks that needed them run.

use field_efvm_state::{CfdState, SolidMask};
use field_core::{FvMesh, StructuredMesh};

use crate::{locate_front, Front, FrontRule, Row, SearchWindow};

/// Cell-centre `x` of the `j = 0, k = 0` interior row.
///
/// The same for every row on a Cartesian mesh, which is why the locators take it
/// once rather than per row.
pub fn row_x_coords<M: StructuredMesh + FvMesh>(mesh: &M) -> Vec<f64> {
    let [ni, _, _] = mesh.dims();
    (0..ni).map(|i| mesh.cell_centroid(mesh.idx(i, 0, 0))[0]).collect()
}

/// Cell-centre `y` of interior row `j`.
pub fn row_y<M: StructuredMesh + FvMesh>(mesh: &M, j: usize) -> f64 {
    mesh.cell_centroid(mesh.idx(0, j, 0))[1]
}

/// Any cell-centred scalar along interior row `j`, via a per-cell closure.
pub fn row_values<M: StructuredMesh, F: Fn(usize) -> f64>(mesh: &M, j: usize, f: F) -> Vec<f64> {
    let [ni, _, _] = mesh.dims();
    (0..ni).map(|i| f(mesh.idx(i, j, 0))).collect()
}

/// Density along interior row `j`.
pub fn row_density<M: StructuredMesh>(mesh: &M, state: &CfdState, j: usize) -> Vec<f64> {
    row_values(mesh, j, |c| state.u[c].rho)
}

/// Solid flags along interior row `j`, for [`Row::with_solid`].
pub fn row_solid<M: StructuredMesh>(mesh: &M, mask: &SolidMask, j: usize) -> Vec<bool> {
    let [ni, _, _] = mesh.dims();
    (0..ni).map(|i| mask.solid[mesh.idx(i, j, 0)]).collect()
}

/// Locate the front on every interior row of a structured mesh.
///
/// * `value(cell) -> f64` is the field to find the front in: density for
///   [`FrontRule::GradientMax`], pressure for [`FrontRule::HalfJumpCrossing`].
/// * `window(y) -> SearchWindow` is where on that row the front is allowed to
///   be. For a blunt body that must depend on `y`; see
///   [`SearchWindow::billig_blunt_body`]. For the whole row, pass
///   `|_| SearchWindow::unbounded()`.
/// * `solid` masks an immersed body; pass `None` on a body-free mesh.
pub fn scan_structured_front<M, V, W>(
    mesh: &M,
    dx: f64,
    rule: &FrontRule,
    value: V,
    window: W,
    solid: Option<&SolidMask>,
) -> Front
where
    M: StructuredMesh + FvMesh,
    V: Fn(usize) -> f64,
    W: Fn(f64) -> SearchWindow,
{
    let [_, nj, _] = mesh.dims();
    let xs = row_x_coords(mesh);
    let mut front = Front::default();
    for j in 0..nj {
        let y = row_y(mesh, j);
        let f = row_values(mesh, j, &value);
        let s = solid.map(|m| row_solid(mesh, m, j));
        let mut row = Row::new(&xs, &f, dx);
        if let Some(sv) = s.as_deref() {
            row = row.with_solid(sv);
        }
        front.y.push(y);
        front.x.push(locate_front(row, &window(y), rule).map(|h| h.x));
    }
    front
}

/// The stagnation-line profile: the average of the two interior rows straddling
/// `y = 0`, with the mean of their `y`.
///
/// Averaging the straddling pair rather than taking the nearer one is what
/// `bench_billig_standoff` does, and it matters: on an even `nj` there is no row
/// at `y = 0`, and either row on its own reads a standoff biased by the front's
/// own curvature over half a cell. Averaging cancels that to leading order.
///
/// On an **odd** `nj` the mesh has a row exactly on `y = 0` and that row should
/// be used directly — see [`stagnation_row`]. Which convention a case uses is a
/// property of its grid, so it is the caller's choice, not a guess made here.
pub fn stagnation_pair_average<M, V>(mesh: &M, value: V) -> (f64, Vec<f64>)
where
    M: StructuredMesh + FvMesh,
    V: Fn(usize) -> f64,
{
    let [ni, nj, _] = mesh.dims();
    let (jlo, jhi) = (nj / 2 - 1, nj / 2);
    let f: Vec<f64> = (0..ni)
        .map(|i| 0.5 * (value(mesh.idx(i, jlo, 0)) + value(mesh.idx(i, jhi, 0))))
        .collect();
    (0.5 * (row_y(mesh, jlo) + row_y(mesh, jhi)), f)
}

/// Interior row whose centre is closest to `y = 0` — the stagnation row on a
/// mesh built with an odd transverse cell count so one row lands on the axis.
pub fn stagnation_row<M: StructuredMesh + FvMesh>(mesh: &M) -> usize {
    let [_, nj, _] = mesh.dims();
    (0..nj)
        .min_by(|&a, &b| row_y(mesh, a).abs().partial_cmp(&row_y(mesh, b).abs()).unwrap())
        .expect("mesh has at least one transverse row")
}

/// Standoff distance of a blunt-body bow shock from the stagnation line, in the
/// units of the mesh: `−x_s − radius`, with `x_s` the
/// [`FrontRule::GradientMax`] position on the stagnation-pair-averaged profile
/// inside [`SearchWindow::billig_blunt_body`].
///
/// `None` when there is no front in the window — which is the answer that must
/// not be rounded to zero.
pub fn blunt_body_standoff<M, V>(
    mesh: &M,
    dx: f64,
    radius: f64,
    g_min: f64,
    value: V,
) -> Option<f64>
where
    M: StructuredMesh + FvMesh,
    V: Fn(usize) -> f64,
{
    let xs = row_x_coords(mesh);
    let (y_mid, f) = stagnation_pair_average(mesh, value);
    let win = SearchWindow::billig_blunt_body(y_mid, radius, dx);
    let hit = locate_front(Row::new(&xs, &f, dx), &win, &FrontRule::GradientMax { g_min })?;
    Some(-hit.x - radius)
}
