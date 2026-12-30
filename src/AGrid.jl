"""
    AGrid

Elastic wave propagation on unstructured meshes with the velocity–stress grid method of
Zhang & Liu: `AGrid2D` (P-SV, triangles; port of F. Bethmann's Fortran 90 program agrid)
and `AGrid3D` (tetrahedra; port of agrid3d). Both read the parameter and mesh files of the
Fortran programs and write the same output files.
"""
module AGrid

include("AGrid2D.jl")
include("AGrid3D.jl")

using .AGrid2D: run_agrid
using .AGrid3D: Par3D, run_agrid3d, read_seis

export AGrid2D, AGrid3D, run_agrid, run_agrid3d, Par3D, read_seis

"""
    agrid2d(parfile; verbose=true) -> NamedTuple

Run a 2D simulation from an `agridpar` file (same format as the Fortran program) and return
`(t, seisx, seisz, dt, dts, irx, mesh, tloop)`.
"""
agrid2d(parfile::AbstractString; verbose::Bool = true) =
    AGrid2D.run_agrid(open(AGrid2D.read_par, parfile); verbose)

"""
    agrid3d(parfile; verbose=true) -> NamedTuple

Run a 3D simulation from a namelist file `&par3d ... /` (same format as `agrid3d.x`) and return
`(t, seis, dt, irec, mesh, tloop)`.
"""
agrid3d(parfile::AbstractString; verbose::Bool = true) =
    AGrid3D.run_agrid3d(AGrid3D.read_par(parfile); verbose)

export agrid2d, agrid3d

end # module
