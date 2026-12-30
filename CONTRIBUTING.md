# Contributing to AGrid.jl

Thank you for your interest. Bug reports, questions and pull requests are welcome.

- **Report a bug or ask a question**: open an issue with the parameter file, the mesh size, the
  Julia version (`versioninfo()`) and, if possible, a small mesh that shows the problem
  (`AGrid3D.box_mesh3d` / `AGrid2D.rect_mesh2d` make small meshes).
- **Pull requests**: run the tests with `julia --project -e 'using Pkg; Pkg.test()'` before
  submitting. Changes to the numerical kernels must keep the regression tests against the Fortran
  reference outputs in `test/data/ref*` passing; if a change is meant to alter results (for example
  a new boundary condition), add it as an option that is off by default, and add a test.
- **Floating-point order**: the kernels keep the summation order of the Fortran programs so that
  the two codes agree bit for bit. Please do not add `@fastmath`, `muladd` or reorder sums in
  `strain_rate_to_stress!`, `nodal_force!`, `pder12!` and `pder21!` without discussing it first.
- **Style**: four-space indentation, Float32 for fields (as Fortran `REAL`), docstrings for
  exported or user-facing functions.

## Support

Issues are answered on a best-effort basis by the maintainers listed in `CITATION.cff`.
