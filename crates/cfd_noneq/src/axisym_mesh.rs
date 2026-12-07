//! Body-fitted curvilinear 2-D axisymmetric spherical-forebody structured mesh
//! with exact Pappus cylindrical cell volumes, exact geometric conservation
//! law (GCL), and MPI angular-slab partitioning.
//!
//! # Coordinate & Indexing Convention
//! - Physical coordinates `(z, r)`: `z` is axial (freestream flows in `+z`),
//!   `r >= 0` is cylindrical radius from the symmetry axis.
//! - Sphere of radius `R` centered at `(0, 0)`: stagnation point at `(-R, 0)`.
//! - Logical index `i in 0..ni`: wall-normal (`i = 0` touches the sphere wall,
//!   `i = ni - 1` touches the outer supersonic inflow boundary).
//! - Logical index `j_global in 0..nj_global`: polar angle `theta in [0, theta_max]`
//!   measured from the stagnation axis `-z` (`j = 0` touches `r = 0`, `j = nj_global - 1`
//!   touches the supersonic outflow boundary at `theta = theta_max`).
//! - Ghost padding `NG = 2` on all 4 sides of each rank's local slab for
//!   2nd-order MUSCL reconstruction and exact MPI rank invariance.

/// Number of halo / ghost cell layers on each side of a local block.
pub const NG: usize = 2;

/// Configuration for the body-fitted axisymmetric sphere forebody mesh.
#[derive(Debug, Clone, Copy)]
pub struct SphereMeshConfig {
    /// Sphere nose radius `R` [m].
    pub radius: f64,
    /// Number of wall-normal cells (`xi` direction).
    pub ni: usize,
    /// Global number of angular cells (`theta` direction).
    pub nj_global: usize,
    /// Maximum polar angle `theta_max` [rad] (default `85 deg` -> strictly supersonic outflow).
    pub theta_max_rad: f64,
    /// Outer boundary standoff at the stagnation line, as a fraction of `R`
    /// (default `0.28`, comfortably > 2x ideal-gas standoff `~0.135`).
    pub delta_out_stag: f64,
    /// Angular expansion factor `c_theta` in `Delta_out(theta) = Delta_0 * (1 + c_theta * (1 - cos(theta)))`
    /// (default `2.2`, giving `R_out(85 deg) ~ 1.84 R` well outside the oblique bow shock).
    pub c_theta: f64,
}

impl SphereMeshConfig {
    /// Standard shock-conforming hemisphere mesh configuration for a given
    /// nose radius `R` [m] and cell counts `(ni, nj_global)`.
    pub fn new(radius: f64, ni: usize, nj_global: usize) -> Self {
        Self {
            radius,
            ni,
            nj_global,
            theta_max_rad: 85.0_f64.to_radians(),
            delta_out_stag: 0.28,
            c_theta: 2.2,
        }
    }

    /// Physical `(z, r)` coordinates of logical point `(xi, theta)`.
    #[inline]
    pub fn map_point(&self, xi: f64, theta: f64) -> (f64, f64) {
        let r_sph = self.radius
            * (1.0 + xi * self.delta_out_stag * (1.0 + self.c_theta * (1.0 - theta.cos())));
        let z = -r_sph * theta.cos();
        let r = r_sph * theta.sin();
        (z, r)
    }
}

/// Face metric: area-weighted normal `(az, ar)`, scalar area `area`, and unit normal `(nz, nr)`.
#[derive(Debug, Clone, Copy, Default)]
pub struct AxisymFace {
    pub az: f64,
    pub ar: f64,
    pub area: f64,
    pub nz: f64,
    pub nr: f64,
}

impl AxisymFace {
    /// Build exact cylindrical face metric for a straight segment from `(za, ra)` to `(zb, rb)`
    /// with outward normal `(rb - ra, -(zb - za))` (right-hand rule for CCW quad).
    #[inline]
    pub fn from_edge(za: f64, ra: f64, zb: f64, rb: f64) -> Self {
        let dz = zb - za;
        let dr = rb - ra;
        let r_mid = 0.5 * (ra + rb);
        let two_pi_r = std::f64::consts::TAU * r_mid;
        let lz = dr;
        let lr = -dz;
        let az = two_pi_r * lz;
        let ar = two_pi_r * lr;
        let len = (lz * lz + lr * lr).sqrt();
        let area = two_pi_r * len;
        let (nz, nr) = if len > 1e-30 {
            (lz / len, lr / len)
        } else {
            (0.0, 0.0)
        };
        Self {
            az,
            ar,
            area,
            nz,
            nr,
        }
    }
}

/// Local MPI-partitioned axisymmetric sphere mesh.
#[derive(Debug, Clone)]
pub struct SphereAxisymMesh {
    pub cfg: SphereMeshConfig,
    /// MPI rank index and total rank count.
    pub rank: usize,
    pub n_ranks: usize,
    /// Local owned `i` count (`== cfg.ni`).
    pub ni: usize,
    /// Local owned `j` count (slab of `cfg.nj_global`).
    pub nj: usize,
    /// Global starting `j` index owned by this rank.
    pub j_global_start: usize,
    /// Total array dimensions including `NG` ghosts on each side.
    pub ni_tot: usize,
    pub nj_tot: usize,
    /// Exact cylindrical cell volume `V_c = 2*pi * r_pappus * area_2d` [m³] for owned cells `(ni * nj)`.
    pub vol: Vec<f64>,
    /// Exact 2-D quad area `area_2d` [m²] for owned cells `(ni * nj)`.
    pub area_2d: Vec<f64>,
    /// Exact hoop-pressure factor `2*pi * area_2d / vol == 1 / r_pappus` [1/m] for owned cells.
    pub hoop_inv_r: Vec<f64>,
    /// Cell centroid `(z_c, r_c)` for owned cells `(ni * nj)`.
    pub centroid_z: Vec<f64>,
    pub centroid_r: Vec<f64>,
    /// `xi`-faces `(ni + 1) * nj`: `face_xi[j * (ni + 1) + i]` points from cell `i-1` to cell `i`.
    pub face_xi: Vec<AxisymFace>,
    /// `theta`-faces `ni * (nj + 1)`: `face_th[j * ni + i]` points from cell `j-1` to cell `j`.
    pub face_th: Vec<AxisymFace>,
}

impl SphereAxisymMesh {
    /// Partition `cfg.nj_global` across `n_ranks` and build exact cylindrical metrics
    /// for `rank`.
    pub fn new(cfg: SphereMeshConfig, rank: usize, n_ranks: usize) -> Self {
        assert!(n_ranks >= 1 && rank < n_ranks);
        assert!(cfg.ni >= 4 && cfg.nj_global >= n_ranks * 2);

        let base = cfg.nj_global / n_ranks;
        let rem = cfg.nj_global % n_ranks;
        let nj = base + usize::from(rank < rem);
        let j_global_start = rank * base + rank.min(rem);
        let ni = cfg.ni;
        let ni_tot = ni + 2 * NG;
        let nj_tot = nj + 2 * NG;

        let dxi = 1.0 / (ni as f64);
        let dth = cfg.theta_max_rad / (cfg.nj_global as f64);

        // Node coordinates for local owned cells: (ni + 1) x (nj + 1)
        let n_nodes = (ni + 1) * (nj + 1);
        let mut node_z = vec![0.0; n_nodes];
        let mut node_r = vec![0.0; n_nodes];
        for j in 0..=nj {
            let th = ((j_global_start + j) as f64) * dth;
            for i in 0..=ni {
                let xi = (i as f64) * dxi;
                let (z, r) = cfg.map_point(xi, th);
                let nid = j * (ni + 1) + i;
                node_z[nid] = z;
                node_r[nid] = r;
            }
        }
        let nidx = |i: usize, j: usize| j * (ni + 1) + i;

        // Cell volumes, 2-D areas, centroids, and exact hoop factor
        let n_cells = ni * nj;
        let mut vol = vec![0.0; n_cells];
        let mut area_2d = vec![0.0; n_cells];
        let mut hoop_inv_r = vec![0.0; n_cells];
        let mut centroid_z = vec![0.0; n_cells];
        let mut centroid_r = vec![0.0; n_cells];

        for j in 0..nj {
            for i in 0..ni {
                // CCW quad vertices in (z, r): P00=(i,j), P01=(i,j+1), P11=(i+1,j+1), P10=(i+1,j)
                let (z00, r00) = (node_z[nidx(i, j)], node_r[nidx(i, j)]);
                let (z01, r01) = (node_z[nidx(i, j + 1)], node_r[nidx(i, j + 1)]);
                let (z11, r11) = (node_z[nidx(i + 1, j + 1)], node_r[nidx(i + 1, j + 1)]);
                let (z10, r10) = (node_z[nidx(i + 1, j)], node_r[nidx(i + 1, j)]);

                // Split CCW quad into two triangles: (P00, P01, P11) and (P00, P11, P10)
                let a1 = 0.5 * ((z01 - z00) * (r11 - r00) - (r01 - r00) * (z11 - z00));
                let a2 = 0.5 * ((z11 - z00) * (r10 - r00) - (r11 - r00) * (z10 - z00));
                debug_assert!(a1 > 0.0 && a2 > 0.0, "non-CCW quad at ({i},{j}): a1={a1}, a2={a2}");

                let r_c1 = (r00 + r01 + r11) / 3.0;
                let r_c2 = (r00 + r11 + r10) / 3.0;
                let z_c1 = (z00 + z01 + z11) / 3.0;
                let z_c2 = (z00 + z11 + z10) / 3.0;

                let a_tot = a1 + a2;
                let v_tot = std::f64::consts::TAU * (a1 * r_c1 + a2 * r_c2);
                let z_c = (a1 * z_c1 + a2 * z_c2) / a_tot;
                let r_c = (a1 * r_c1 + a2 * r_c2) / a_tot;

                let cid = j * ni + i;
                area_2d[cid] = a_tot;
                vol[cid] = v_tot;
                hoop_inv_r[cid] = std::f64::consts::TAU * a_tot / v_tot;
                centroid_z[cid] = z_c;
                centroid_r[cid] = r_c;
            }
        }

        // xi-faces: normal pointing from (i-1, j) to (i, j) => edge from (i, j+1) to (i, j)
        let mut face_xi = vec![AxisymFace::default(); (ni + 1) * nj];
        for j in 0..nj {
            for i in 0..=ni {
                let (za, ra) = (node_z[nidx(i, j + 1)], node_r[nidx(i, j + 1)]);
                let (zb, rb) = (node_z[nidx(i, j)], node_r[nidx(i, j)]);
                face_xi[j * (ni + 1) + i] = AxisymFace::from_edge(za, ra, zb, rb);
            }
        }

        // theta-faces: normal pointing from (i, j-1) to (i, j) => edge from (i, j) to (i+1, j)
        let mut face_th = vec![AxisymFace::default(); ni * (nj + 1)];
        for j in 0..=nj {
            for i in 0..ni {
                let (za, ra) = (node_z[nidx(i, j)], node_r[nidx(i, j)]);
                let (zb, rb) = (node_z[nidx(i + 1, j)], node_r[nidx(i + 1, j)]);
                face_th[j * ni + i] = AxisymFace::from_edge(za, ra, zb, rb);
            }
        }

        Self {
            cfg,
            rank,
            n_ranks,
            ni,
            nj,
            j_global_start,
            ni_tot,
            nj_tot,
            vol,
            area_2d,
            hoop_inv_r,
            centroid_z,
            centroid_r,
            face_xi,
            face_th,
        }
    }

    #[inline]
    pub fn cell_id(&self, i: usize, j: usize) -> usize {
        j * self.ni + i
    }

    /// Map owned cell `(i, j)` into the ghost-padded SoA index `(i + NG, j + NG)`.
    #[inline]
    pub fn soa_idx(&self, i: usize, j: usize) -> usize {
        (j + NG) * self.ni_tot + (i + NG)
    }

    /// True if `j_global = 0` (the `r = 0` symmetry axis) belongs to this rank.
    #[inline]
    pub fn has_axis_boundary(&self) -> bool {
        self.rank == 0
    }

    /// True if `j_global = nj_global` (the `theta = theta_max` outflow) belongs to this rank.
    #[inline]
    pub fn has_outflow_boundary(&self) -> bool {
        self.rank + 1 == self.n_ranks
    }
}
