# 2D driver:  julia --project=<AGrid.jl> -t auto bin/agrid2d.jl agridpar   (or < agridpar)
using AGrid
p = isempty(ARGS) ? AGrid.AGrid2D.read_par(stdin) : open(AGrid.AGrid2D.read_par, ARGS[1])
AGrid.AGrid2D.run_agrid(p)
