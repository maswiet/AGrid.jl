---
title: 'AGrid.jl: Elastic wave propagation on unstructured 2D and 3D meshes with the grid method, verified bit for bit against its Fortran origin'
tags:
  - Julia
  - seismology
  - wave propagation
  - unstructured meshes
  - topography
  - volcano seismology
authors:
  - name: Wiwit Suryanto
    orcid: 0000-0002-6275-7880
    corresponding: true
    affiliation: 1
affiliations:
  - name: Geophysics, Faculty of Mathematics and Natural Sciences, Universitas Gadjah Mada, Yogyakarta, Indonesia
    index: 1
    ror: 03ke6d638
date: 30 December 2026
bibliography: paper.bib
---

# Summary

Seismic waves recorded on a volcano or in mountainous terrain are shaped as much by topography as
by the seismic source. To separate the two, seismologists compute synthetic seismograms on meshes
conforming to the ground surface. `AGrid.jl` is a Julia [@Bezanson:2017] package for two- and
three-dimensional elastic wave propagation on unstructured meshes of triangles (2D) or tetrahedra
(3D), such as those produced by Triangle [@Shewchuk:1996] and TetGen [@Si:2015], allowing element
size to adapt to both topography and wavelength. The package solves the velocity–stress equations
[@Virieux:1986] using the unstructured grid method of Zhang & Liu [-@Zhang:1999; -@Zhang:2002], in
which the free surface is a natural boundary condition requiring no special treatment. It provides
point-force, explosion and moment-tensor sources, layered or per-element media, Cerjan absorbing
zones [@Cerjan:1985], attenuation, wavefield snapshots, and nodal stress and velocity output for
reciprocal Green's functions in source inversions.

`AGrid.jl` ports two Fortran programs: `agrid` (2D) by @Bethmann:2002 and its 3D extension
`agrid3d`. It reads their parameter and mesh files and writes the same output files, allowing
existing workflows to run unchanged. Its outputs are bit-identical to those of the Fortran programs
compiled without fused multiply–add, and agree with default builds to floating-point round-off.

# Statement of need

Topographic waveform modelling is routine in volcano seismology [@Ohminato:1997; @Ripperger:2003],
yet the codes used in individual studies are often unpublished Fortran executables that are
difficult to modify, test or share. `agrid` is one such code: written in 2001–2002 for the
unstructured grid method [@Bethmann:2002; @Kaser:2001a; @Kaser:2001b], extended over two decades
(absorbing zones, attenuation, moment-tensor sources, file-based models), and recently applied to
2D and 3D Green's functions for very-long-period events at Merapi volcano, Indonesia
[@Hidayat:2002]. Users face typical legacy-code obstacles: an untested executable, fixed-format
input, no packaging, and—for the 3D extension—no independent verification.

`AGrid.jl` addresses these needs for volcano and near-surface seismologists and for students
learning numerical wave propagation. It provides (i) an installable, tested Julia package with a
documented API for scripting parameter studies and modifying kernels without a compile–link cycle;
(ii) both 2D and 3D solvers in one code base with shared conventions; and (iii) verified bit-for-bit
reproduction of the Fortran originals so earlier and ongoing studies remain reproducible.

# State of the field

Mature general-purpose solvers exist for seismic waves on unstructured meshes: SPECFEM
[@Komatitsch:1998; @Komatitsch:1999] and Salvus [@Afanasiev:2019] employ spectral elements on
hexahedra or quadrilaterals, while SeisSol uses discontinuous Galerkin methods on tetrahedra
[@Dumbser:2006]. They offer higher accuracy per degree of freedom and scale to large clusters, but
require hexahedral meshing or a substantial software stack and use different formulations. Within
Julia, JUDI [@Witte:2019] targets imaging and inversion on structured grids, and Trixi.jl
[@Ranocha:2022] solves general hyperbolic systems with discontinuous Galerkin methods without a
seismological front end.

Rather than contributing to those frameworks, we created a standalone package to preserve an
actively used method and its accumulated features in a maintainable, reproducible form. The grid
method is a low-order scheme with a compact data structure (nodal velocities, element stresses,
lumped mass), well suited for teaching, rapid topography-sensitivity tests on Triangle or TetGen
meshes, and workstation-scale reciprocal Green's-function databases. To our knowledge, no other
open-source implementation of the unstructured grid method is available.

# Software design

`AGrid.jl` provides two modules, `AGrid2D` and `AGrid3D`, mirroring the Fortran routines for input,
mesh geometry, medium setup, stable time stepping, absorbing zones, sources, and a two-kernel
leapfrog time loop. In 3D, `strain_rate_to_stress!` updates element stresses from linear velocity
gradients, and `nodal_force!` gathers nodal forces
$f_a = -\sum_e V_e\,\boldsymbol\sigma_e \nabla N_a$ via a compressed node-to-element list, keeping
both kernels conflict-free and parallelised with Julia threads. In 2D, `pder12!` and `pder21!`
serve the same roles.

The central design choice prioritises exact reproducibility over idiomatic reformulation. Fields
use single precision (`Float32`, matching Fortran `REAL`); geometry is computed in double
precision and rounded; every sum preserves Fortran evaluation order; and setup transcendentals call
C-library routines (`expf`, `logf`, …) matching gfortran, because Julia's single-precision
functions can differ by 1 ulp. Julia does not fuse multiply–add operations unless requested
[@Goldberg:1991], whereas gfortran contracts them by default on FMA-capable CPUs. With
`-ffp-contract=off`, both codes therefore yield identical bits, making the Fortran outputs a strict
test oracle in the automated test suite. The performance cost is modest: kernels remain plain
loops running close to the matching Fortran build.

Existing input and output formats (fixed-format `agridpar` in 2D, Fortran namelist in 3D) are
supported directly. Every run also returns its seismograms and metadata as Julia arrays inside a
`NamedTuple`, and lower-level functions (mesh reading, geometry, kernels, stable time step) are
exposed for custom workflows.

# Verification

We compared `AGrid.jl` with the Fortran programs compiled with gfortran 16.2 (`-O3 -march=native`),
with (F) and without (FN) fused multiply–add, on a 10-core Apple M-series workstation
(\autoref{tab:verif}). The 2D tests use a 500 m Gaussian hill (108,315 nodes, 215,485 triangles,
2000 steps) with an explosion (case A) and a moment tensor with $Q = 150$ (case B;
\autoref{fig:hill}). The 3D tests use 893,101 nodes and 5,184,000 tetrahedra: Lamb's problem (420
steps) and a moment tensor with a tabulated wavelet beneath a 400 m Gaussian hill in a two-layer
perturbed mesh, including reciprocal Green's functions (640 steps).

: Agreement of `AGrid.jl` (J) with Fortran builds without (FN) and with (F) fused multiply–add. Maximum difference relative to peak output amplitude.\label{tab:verif}

| case | output | J vs FN | J vs F |
|---|---|---|---|
| 2D hill A, B | seismograms, snapshots | identical | $\le 1.6\times10^{-5}$ |
| 3D Lamb | seismograms, surface snapshots | identical | $\le 7.8\times10^{-6}$ |
| 3D hill, two layers | seismograms, snapshots, Green's functions | identical | $\le 2.7\times10^{-6}$ |

All outputs match the FN build bit for bit. Differences against the F build equal those between the
two Fortran builds themselves and lie four orders of magnitude below discretisation error. For
Lamb's problem [@Lamb:1904], both codes match an analytical frequency–wavenumber solution with the
same rms misfit (7.0 % at 400 m and 9.7 % at 800 m for 20 m elements at 3 Hz; \autoref{fig:lamb}),
consistent with ~30 nodes per S wavelength. Wall-clock times are comparable (\autoref{tab:time}):
the 3D Julia time loop is 3–7 % slower than FN and 11–16 % slower than F, while the 2D Julia run is
faster than the serial Fortran code even on one thread.

: Wall-clock times (s) of the 3D Lamb time loop (420 steps) and complete 2D case A run (2000 steps). Fortran 2D is serial.\label{tab:time}

| run | threads | Fortran F | Fortran FN | `AGrid.jl` |
|---|---|---|---|---|
| 3D Lamb, time loop | 1 | 43.2 | 48.6 | 50.2 |
| 3D Lamb, time loop | 10 | 11.4 | 11.9 | 12.7 |
| 2D hill A, total | 1 | 18.9 | 19.5 | 16.0 |
| 2D hill A, total | 10 | – | – | 10.4 |

Comparison scripts, parameter files, numerical reference results, and the 3D Fortran prototype are
provided in `validation/` (the original 2D Fortran sources of @Bethmann:2002 are not redistributed).

![2D Gaussian-hill test (108,315 nodes, $v_p = 3000$ m/s, $v_s = 1730$ m/s). (a) Horizontal velocity from `AGrid.jl` at 1.6 s after a 10 Hz Ricker explosion 1 km below a 500 m Gaussian hill (star). (b) Horizontal seismograms for case A at four surface receivers. (c) Vertical seismograms for case B (moment tensor, Gauss wavelet, $Q = 150$). Black: Fortran `agrid`; red dashed: `AGrid.jl`; blue: difference against Fortran FMA build ($\times 10^5$; difference against no-FMA build is zero).\label{fig:hill}](fig_hill2d.png)

![3D Lamb's problem: vertical surface displacement from a 3 Hz Ricker vertical point force on a half-space at (a) 400 m, 0°, (b) 800 m, 0°, and (c) 792 m, 45° (20 m mesh, 893,101 nodes). Grey: analytical frequency–wavenumber solution; black: Fortran `agrid3d`; red dashed: `AGrid.jl`; blue: difference against Fortran FMA build ($\times 10^5$, shifted; no-FMA difference is zero). Panels are normalised by analytical peak amplitude.\label{fig:lamb}](fig_lamb3d.png)

# Research impact statement

The Fortran `agrid` code has been used for topographic waveform modelling since 2002
[@Bethmann:2002], and both the Fortran and Julia implementations support an ongoing study of Merapi
volcano computing 2D and 3D DEM-based Green's functions for very-long-period source inversions
(Suryanto, manuscript in preparation). Because `AGrid.jl` reproduces the Fortran outputs bit for
bit, it replaces the legacy executables in ongoing and future studies without altering results. The
repository includes automated tests, continuous integration, documented file formats, examples, and
validation scripts so other researchers can adopt and extend the method.

# AI usage disclosure

Generative AI tools were used during development and manuscript preparation. Anthropic's Claude
models (including Claude Opus 5.6 via Claude Code) assisted with translating the 2D Fortran code to
Julia, developing the 3D Fortran prototype `agrid3d` and its Julia port `AGrid3D`, writing test
scaffolding, validation and benchmark scripts, documentation, and an initial draft of this paper.
Google's Gemini Neon assisted with auditing the submission package against JOSS guidelines, fixing
API and packaging issues, expanding tests and docstrings, and copy-editing the manuscript. The
author directed the problem framing and design choices (notably bit-for-bit reproducibility),
reviewed and verified all code, tests, numerical comparisons, and text, and takes full
responsibility for the software and paper.

# Acknowledgements

We thank Falko Bethmann, author of the original Fortran program `agrid`, on which this package
builds. No external funding was received for this work.

# References
