# Lamb's problem in 3D: vertical point force on the surface of a homogeneous half-space.
# Run:  julia --project=.. -t auto lamb3d.jl     (about 1 minute on 8 cores, 0.9 M nodes)
# Compare with the analytical solution:  python3 ../validation/lamb_ref.py  (see validation/)
using AGrid
cd(mktempdir()) do
    AGrid3D.box_mesh3d("reg20"; x = (-1200, 1200), y = (-1200, 1200), zbot = -1200, h = 20)
    write("rec.txt", "400 0 0\n600 0 0\n800 0 0\n282.84 282.84 0\n424.26 424.26 0\n565.69 565.69 0\n")
    write("lamb.par", """
    &par3d
     nodefile='reg20.node', elefile='reg20.ele', outname='lamb', recfile='rec.txt'
     nt=420, fac=0.9, icheck=100
     vp0=3000., vs0=1732.05, rho0=2000.
     src_type=1, xso=0., yso=0., zso=0., fz=-1.e10
     wavelet=1, f0=3., t0=0.4
     abs_width=300., abs_refl=1.e-2
    /
    """)
    r = agrid3d("lamb.par")
    # vertical displacement at 400 m (integrate velocity)
    uz = cumsum(r.seis[3, 1, :]) .* r.dt
    println("peak |u_z| at 400 m: ", maximum(abs, uz), " m   (output in ", pwd(), ")")
end
