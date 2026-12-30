# 2D P-SV example: moment-tensor source under a free surface, structured triangular mesh.
# Run:  julia --project=.. -t auto layer2d.jl
using AGrid
cd(mktempdir()) do
    AGrid2D.rect_mesh2d("rect"; nx = 201, nz = 101)        # 2 km x 1 km at dx = 10 m
    write("agridpar", """
===Parameters ================
seisfile      =ex
nodefile      =rect.1.node
cornerfile    =rect.1.ele
edgesfile     =rect.node
nt            =1500
dt            => will be calculated from stability criterion
dx            =10.
fac           =0.95
---Boundaries-----------------
ibound        =1
---Model ---------------------
model_type    =1
vs0           =1730.
vp0           =3000.
rho0          =2000.
---Source --------------------
xso           =1000.0
zso           =600.0
i_source_type =5
i_wavelet_type=1
f0            =10.
alpha         =20.
it0           =20
---Receivers------------------
irec          =4
---Seismograms----------------
isamp         =1
---Snapshots---- --------------
ssamp         =500
---Junk-----------------------
icheck        =500
---Optional-------------------
abs_side      =300.000000
abs_bottom    =300.000000
abs_refl      =1.E-4
snp_format    =1
seis_rot      =1
src_angle     =0.000000
mxx           =0.866025
mzz           =-0.866025
mxz           =-0.500000
src_file      =none
model_file    =none
q_damp        =0.
q_fref        =10.000000
""")
    agrid2d("agridpar")
    println("output in ", pwd(), ": ", join(readdir(), " "))
end
