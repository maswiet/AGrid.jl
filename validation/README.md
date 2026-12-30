# Validation of AGrid.jl against the Fortran programs

This directory reproduces the comparison reported in the paper. Requirements: gfortran,
Python 3 with NumPy, SciPy and Matplotlib, and (for the 2D mesh) Triangle.

| path | content |
|---|---|
| `fortran3d/` | source of the 3D prototype `agrid3d.f90` and a Makefile for two builds |
| `cases/` | parameter files, receiver lists, material tables, and wavelets for all validation cases |
| `results/` | reference comparison metrics (`compare_summary.md`, `lamb_misfit.md`) and timings (`bench.txt`) |
| `mesh3d.py` | box / hill / layered tetrahedral meshes (TetGen format) |
| `make_gauss_hill.py` | 2D Gaussian-hill geometry generator for Triangle |
| `lamb_ref.py` | analytical 3D Lamb solution by frequency–wavenumber integration |
| `run3d.sh` | runs one 3D case with Fortran (FMA and no-FMA builds) and Julia |
| `compare.py` | metrics (`results/compare_summary.md`, `results/lamb_misfit.md`) and paper figures |
| `bench.sh` | timings of the time loops with 1 and 10 threads (`results/bench.txt`) |

> **Note on the original 2D Fortran code:** Falko Bethmann's original Fortran 90 sources (`agrid`)
> are not redistributed in this repository. All parameter files (`cases/agridpar_hill2d_{A,B}`),
> comparison scripts (`compare.py`, `bench.sh`), and reference outputs (`results/` and
> `test/data/ref2d/`) are included. If you have access to `agrid`, compile it with `-O3 -march=native`
> (`AGRID2D_F`) and `-O3 -march=native -ffp-contract=off` (`AGRID2D_FN`) to rerun the 2D Fortran
> side of the comparison.

Builds: `F` = `gfortran -O3 -march=native` (default; fused multiply–add allowed);
`FN` = the same with `-ffp-contract=off`; `J` = AGrid.jl.

## Steps

```bash
(cd fortran3d && make)

# 2D: Gaussian hill, 108 315 nodes, 215 485 triangles (mesh from make_gauss_hill.py + Triangle)
#   case A explosion, Ricker 10 Hz;  case B moment tensor, Gauss 10 Hz, Q = 150
#   copy hill.1.node, hill.1.ele, hill.node to work2d/, an agridpar to work2d/{A,B}_J/
#   (and optionally work2d/{A,B}_{F,FN}/ if using an external build of Bethmann's agrid), then:
#   (cd work2d/A_J && julia --project=../../.. -t 10 ../../../bin/agrid2d.jl agridpar)

# 3D: Lamb problem (regular mesh) and Gaussian hill with two layers (perturbed mesh)
mkdir -p work3d/lamb work3d/hill      # with case.par, rec.txt (and mat.txt, stf.txt, grid.txt)
(cd work3d/lamb && python3 ../../mesh3d.py reg20 --x -1200 1200 --y -1200 1200 --zbot -1200 --h 20)
(cd work3d/hill && python3 ../../mesh3d.py hill20 --x -1200 1200 --y -1200 1200 --zbot -1200 --h 20 \
                    --topo 400,500 --jitter 0.15 --layer 250)
(cd work3d && bash ../run3d.sh lamb 10 && bash ../run3d.sh hill 10)

python3 compare.py
bash bench.sh
```

The parameter files of all cases are in `cases/`.

## Results (macOS 15, Apple M-series, 10 cores, gfortran 16.2, Julia 1.13)

See `results/compare_summary.md`. In short: Julia and the `FN` Fortran build give
bit-identical seismograms, snapshots and Green's-function files in every case. Against the
default `F` build the differences are round-off from fused multiply–add, at most
1.6 × 10⁻⁵ of the peak amplitude after 2000 steps, and the same as between the two Fortran
builds themselves.

Timings (`results/bench.txt`, wall clock, s):

| run | threads | Fortran F | Fortran FN | AGrid.jl |
|---|---|---|---|---|
| 3D Lamb, time loop (420 steps) | 1 | 43.2 | 48.6 | 50.2 |
| 3D Lamb, time loop | 10 | 11.4 | 11.9 | 12.7 |
| 2D hill A, total (2000 steps) | 1 | 18.9 | 19.5 | 16.0 |
| 2D hill A, total | 10 | – | – | 10.4 |
