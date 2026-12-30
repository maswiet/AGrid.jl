# AGrid.jl

Elastic wave propagation on unstructured triangular (2D) and tetrahedral (3D) meshes with the
velocity–stress **grid method** of Zhang & Liu (1999, 2002), in Julia.

AGrid.jl is a port of two Fortran programs used for topographic waveform modelling at volcanoes:

| module | Fortran original | physics | mesh |
|---|---|---|---|
| `AGrid2D` | `agrid` (F. Bethmann, Fortran 90, 2001–2002, extended 2008–2025) | P-SV, 2D | triangles from [Triangle](https://www.cs.cmu.edu/~quake/triangle.html) |
| `AGrid3D` | `agrid3d` (Fortran 90 + OpenMP) | elastic, 3D | tetrahedra from [TetGen](https://wias-berlin.de/software/tetgen/) |

Both modules read the parameter files and meshes of the Fortran programs and write the same
output files, so existing workflows keep working. The kernels keep the floating-point operation
order of the Fortran code: with gfortran's `-ffp-contract=off` the Julia and Fortran outputs are
**bit-identical** (see [validation](validation/README.md)).

## Features

- Unstructured meshes that follow topography; the free surface is a natural boundary condition
  (no special treatment of the surface).
- Velocities at the nodes, stresses constant per element, leapfrog in time.
- 2D: single forces, explosion, inclined force, moment tensor; Gauss, Ricker, Küpper, delta or
  tabulated wavelets; homogeneous, thin-layer or per-element (binary file) models; Cerjan or
  rate-based absorbing zones; velocity-proportional attenuation; ASCII, binary or box snapshots.
- 3D: point force or moment tensor; Ricker or tabulated wavelet; homogeneous or per-region
  media; Cerjan zones; automatic stable time step (power iteration on M⁻¹K); surface snapshots;
  stress and velocity at chosen points for reciprocal Green's functions.
- Shared-memory parallelism with Julia threads (`julia -t auto`).

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/maswiet/AGrid.jl")
```

Julia ≥ 1.10. No binary dependencies; meshes are made with Triangle or TetGen (or with the small
helpers `AGrid2D.rect_mesh2d` and `AGrid3D.box_mesh3d`).

## Quick start (3D)

```julia
using AGrid
AGrid3D.box_mesh3d("box"; x = (-600, 600), y = (-600, 600), zbot = -600, h = 20)
write("rec.txt", "300 0 0\n400 0 0\n")
write("lamb.par", """
&par3d
 nodefile='box.node', elefile='box.ele', outname='lamb', recfile='rec.txt'
 tmax=0.8, fac=0.9
 vp0=3000., vs0=1732., rho0=2000.
 src_type=1, fz=-1.e10, wavelet=1, f0=5.
 abs_width=150., abs_refl=1.e-2
/
""")
r = agrid3d("lamb.par")       # r.t, r.seis[component, receiver, sample]; also lamb_seis.txt
```

From the shell, with the parameter files of the Fortran programs:

```bash
julia --project=/path/to/AGrid.jl -t auto /path/to/AGrid.jl/bin/agrid3d.jl agrid3d.par
julia --project=/path/to/AGrid.jl -t auto /path/to/AGrid.jl/bin/agrid2d.jl agridpar
```

See [docs/usage.md](docs/usage.md) for every parameter and file format, and
[examples/](examples/) for complete runs.

## Tests and validation

```bash
julia --project -e 'using Pkg; Pkg.test()'
```

The tests check the mesh geometry, the namelist parser, the stable time step, and compare
small 2D and 3D runs with reference outputs of the Fortran programs. The scripts in
[validation/](validation/) repeat the comparison on meshes with 10⁵ (2D) and 10⁶ (3D) nodes and
compare the 3D solution with the analytical Lamb problem.

## Contributing and support

Bug reports, questions, and pull requests are welcome via
[GitHub Issues](https://github.com/maswiet/AGrid.jl/issues). See
[CONTRIBUTING.md](CONTRIBUTING.md) for development conventions, testing instructions, and
support guidelines.

## Citation

If you use AGrid.jl, please cite the software (see `CITATION.cff`) and the method papers
Zhang & Liu (1999, 2002) and Bethmann (2002).

## License

MIT, see [LICENSE](LICENSE). The original 2D Fortran program `agrid` (F. Bethmann, 2001–2002) is
not redistributed in this repository.
