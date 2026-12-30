# 3D driver:  julia --project=<AGrid.jl> -t auto bin/agrid3d.jl agrid3d.par
using AGrid
agrid3d(isempty(ARGS) ? "agrid3d.par" : ARGS[1])
