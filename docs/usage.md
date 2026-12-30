# AGrid.jl user guide

## 1. Method

Both modules solve the elastic wave equation in velocity–stress form,

    ρ ∂v/∂t = ∇·σ + f,        ∂σ/∂t = λ (∇·v) I + μ (∇v + ∇vᵀ),

with the grid method of Zhang & Liu (1999, 2D; 2002, 3D):

- velocities live on the mesh nodes, stresses are constant inside each triangle/tetrahedron;
- the stress rate in an element follows from the gradient of the linear velocity field
  (`pder12!` in 2D, `strain_rate_to_stress!` in 3D);
- the acceleration of a node follows from the integral equilibrium of the stresses of the
  elements around it, divided by a lumped mass (`pder21!` in 2D, `nodal_force!` in 3D);
- the free surface needs no extra term (natural boundary condition);
- time stepping is leapfrog; velocities are known at half steps.

The 3D lumped mass is Σ ρV/4 over the tetrahedra of a node. The 2D module keeps agrid's original
lumping (mean triangle area), which is exact only for six triangles per node.

## 2. AGrid3D

### 2.1 Parameter file (`&par3d` namelist, identical to agrid3d.x)

| name | default | meaning |
|---|---|---|
| `nodefile`, `elefile` | `mesh.node`, `mesh.ele` | TetGen mesh, indices 0- or 1-based; optional element attribute = region |
| `scale` | 1 | factor applied to the coordinates |
| `outname` | `out` | prefix of the output files |
| `recfile` | `receivers.txt` | receivers, lines `x y z`; each is moved to the nearest node |
| `nt`, `tmax` | 1000, 0 | number of steps; `tmax > 0` sets `nt = ceil(tmax/dt)` |
| `dt`, `fac` | 0, 0.9 | time step; `dt = 0` → `fac · 2/√(1.02 λmax(M⁻¹K))` |
| `isamp`, `ssamp`, `icheck` | 1, 0, 100 | seismogram / snapshot / log intervals (steps) |
| `model_type` | 1 | 1 homogeneous (`vp0`, `vs0`, `rho0`); 2 per region from `matfile` (lines `region vp vs rho`) |
| `src_type` | 1 | 1 point force (`fx`, `fy`, `fz` in N) at the nearest node; 2 moment tensor (`mxx … mxy` in N m) in the tetrahedron with the nearest centroid |
| `xso`, `yso`, `zso` | 0 | source position (z is up) |
| `wavelet` | 1 | 1 Ricker (`f0`, delay `t0`, default `1.2/f0`); 2 table `stffile` (lines `t value`, linear interpolation) |
| `abs_width`, `abs_refl`, `abs_top` | 0, 1e-3, false | Cerjan zone width (m) on sides and bottom (and top), target reflection |
| `gridfile`, `gsamp` | –, 0 | points (`x y z`) where stress and velocity are written every `gsamp` steps |

### 2.2 Output

| file | content |
|---|---|
| `<outname>_seis.txt` | one line per sample: `t`, then `vx vy vz` of every receiver (`t = (j-1/2)·dt·isamp`) |
| `<outname>_rec.txt` | receiver number, node number and node coordinates |
| `<outname>_surf_xyz.f32` | `Int32 n`, then x, y, z (Float32) of the nodes with boundary marker 1 |
| `<outname>_surf_vz.f32` | vz of those nodes every `ssamp` steps (Float32 frames) |
| `<outname>_grid.f32` | `Int32 ngrid, nsamp`, `Float32 dt_out`, node coordinates, then per sample a `9 × ngrid` block `sxx syy szz syz sxz sxy vx vy vz` |

With a point force at a station, the `_grid.f32` file contains the Green's functions of all
moment tensors and forces at all grid points for that station component (reciprocity).

### 2.3 Julia API

```julia
p = AGrid3D.read_par("run.par")      # or AGrid3D.Par3D(nodefile = ..., nt = ..., ...)
p.f0 = 4                              # parameters are mutable
r = AGrid3D.run_agrid3d(p; verbose = true)   # (; t, seis, dt, irec, mesh, tloop)
t, seis = AGrid3D.read_seis("out_seis.txt", nrec)
```

Lower-level functions: `read_mesh`, `geometry`, `model`, `lumped_mass`, `stable_dt`,
`absorbing`, `strain_rate_to_stress!`, `nodal_force!`, `box_mesh3d`.

## 3. AGrid2D

### 3.1 Parameter file (`agridpar`, identical to agrid)

Line-oriented: every value line has a 15-character label followed by the value; lines starting
with `---` or `===` are headers. Reals without a decimal point are read as Fortran `F10.6`
(value × 10⁻⁶), as in the original program. Main block, in order: `seisfile`, `nodefile`
(`.1.node`), `cornerfile` (`.1.ele`), `edgesfile` (input `.node`), `nt`, *dt line*, `dx`
(coordinate scale), `fac` (stability factor), `ibound` (0 absorbing everywhere, 1 free
surface on top, 2 all free), `model_type` (1 homogeneous, 2 thin weak layer, 4 binary file),
`vs0`, `vp0`, `rho0`, `xso`, `zso`, `i_source_type` (1 force x, 2 force z, 3 explosion,
4 inclined force, 5 moment tensor), `i_wavelet_type` (0 Gauss, 1 Ricker, 2 Ricker 2nd kind,
3 Küpper, 4 delta, 5 file), `f0`, `alpha` (Gaussian source width; 0 = single point), `it0`,
`irec` (receiver spacing in surface nodes), `isamp`, `ssamp`, `icheck`.

Optional block (stops at the first missing line): `abs_side`, `abs_bottom`, `abs_refl`
(rate-based absorbing zones), `snp_format` (0 ASCII, 1 binary, 2 box), `seis_rot`,
`src_angle`, `mxx`, `mzz`, `mxz`, `src_file`, `model_file`, `q_damp`, `q_fref`
(attenuation Q at `q_fref`), `box_x1`, `box_x2`, `box_z1`, `box_z2`.

Receivers are the nodes of the input node file with marker 99 (the surface), taken every
`irec` nodes. The time step follows from the shortest edge and `fac`.

### 3.2 Output

`<seisfile>_x`, `_z` (header `nr`, `nt`, `dt`, then the traces one after another), `_off`
(receiver offsets and heights), `_src` (wavelet), `_xp`, `_zp` (node coordinates) and the
snapshots `_x_snp[.f32]`, `_z_snp[.f32]` or the box files.

### 3.3 Julia API

```julia
p = open(AGrid2D.read_par, "agridpar")   # or AGrid2D.Par(nodefile = ..., nt = ..., ...)
r = AGrid2D.run_agrid(p; verbose = true) # (; t, seisx, seisz, dt, dts, irx, mesh, tloop)
r = agrid2d("agridpar")                  # convenience wrapper
```

Here `r.seisx[r, j]` and `r.seisz[r, j]` are the horizontal and vertical velocity seismograms of
receiver `r` at time `r.t[j]`. Lower-level functions: `build_mesh`, `pder12!`, `pder21!`,
`absorb_cerjan_1d`, `absorb_rate`, `ricker`, `kuepper`, `read_stf`, `delta_pulse`, `rect_mesh2d`.

## 4. Floating-point agreement with the Fortran programs

The fields are Float32 (Fortran `REAL`) and every sum is evaluated in the Fortran order. The
transcendental functions of the set-up (wavelets, tapers) call the C library's `expf`, `logf`,
`sinf`, `cosf`, `atanf`, as gfortran does; set `AGrid3D.USE_LIBM[] = false` (or the `AGrid2D`
equivalent) to use Julia's own functions instead. Julia never fuses multiply–add unless asked,
whereas gfortran does by default on CPUs with FMA; compile the Fortran code with
`-ffp-contract=off` for bit-identical results. With FMA the codes differ by round-off
(relative differences of 10⁻⁷–10⁻⁵ after thousands of steps), which is far below the
discretisation error.

## 5. Practical notes

- About 30 nodes per S wavelength at the peak frequency (20 m elements at 3 Hz for vs = 1732 m/s)
  give 7–14 % rms waveform error in 3D (Lamb test); halving the element size reduces the error
  by about 2.5×.
- Renumber large TetGen meshes for locality (e.g. Morton order); this speeds up the time loop
  several times through better cache use.
- Small slivers in a TetGen mesh limit the stable time step; use quality meshing (`-q`).
