# dev_field_efvm Validation Examples

- [isentropic_vortex](isentropic_vortex/README.md)
- [periodic_advected_pulse](periodic_advected_pulse/README.md)
- [cylinder_drag_validation](cylinder_drag_validation/README.md)
- [sphere_drag_validation](sphere_drag_validation/README.md)
- [sphere_drag_resolved](sphere_drag_resolved/README.md)
- [dkt_sedimentation](dkt_sedimentation/README.md)
- [sod_shock_tube](sod_shock_tube/README.md)
- [bench_riemann_suite](bench_riemann_suite/README.md) — standard 1-D Riemann battery
  (Sod anchor + Lax + Toro Ch. 4 tests 2/3/4) gated on L1 density error against exact
  Riemann solutions, for first-order HLLC and both MUSCL limiters. Evidence tier:
  Analytical. **Result: FAIL — 52 PASS / 8 FAIL.** The 8 FAILs are one finding: MUSCL with
  the monotonized-central limiter goes non-physical within 2–3 steps on Toro tests 2 (123,
  near-vacuum) and 3 (strong shock), at every resolution, at every timestep down to 1/64
  of the gated CFL, with either HLLC or Rusanov. First-order HLLC and MUSCL+minmod pass
  every case, every band and the wrong-γ negative control.
- [config_driven](config_driven/README.md)
- [p4est_multirank](p4est_multirank/README.md)
- [poisson_mms](poisson_mms/README.md)
- [restart_determinism](restart_determinism/README.md)
