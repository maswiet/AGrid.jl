# Changelog

## v0.1.0 (2026-12-30)
- `AGrid2D`: Julia port of the Fortran 90 program agrid (2D P-SV grid method on triangular meshes):
  source types 1–5, wavelets 0–5, model types 1, 2, 4, Cerjan and rate-based absorbing zones,
  velocity-proportional attenuation, ASCII/binary/box snapshots.
- `AGrid3D`: Julia port of agrid3d (3D grid method on tetrahedral TetGen meshes): point force and
  moment-tensor sources, Ricker or tabulated wavelet, homogeneous or per-region media, Cerjan zones,
  automatic stable time step, surface snapshots, reciprocal Green's-function output.
- Mesh helpers `AGrid2D.rect_mesh2d` and `AGrid3D.box_mesh3d`.
- Test suite with Fortran reference outputs; validation scripts against the Fortran programs and
  the analytical 3D Lamb problem.
