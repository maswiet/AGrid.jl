using AGrid
using Test

const DATA = joinpath(@__DIR__, "data")

# Reference outputs in test/data/ref* were produced by the Fortran programs (gfortran 16.2,
# -O3 -march=native -ffp-contract=off, macOS arm64) on the same meshes, generated here.
# On that platform the Julia results are bit-identical; elsewhere the C library's expf may
# round differently, so the tests require agreement to 1e-5 of the peak value and report
# whether the outputs are bitwise equal.

relerr(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))
readnum(f) = parse.(Float32, split(read(f, String)))
readf32(f) = reinterpret(Float32, read(f))

function quiet(f)
    redirect_stdout(devnull) do
        f()
    end
end

@testset "AGrid" begin

@testset "namelist parser" begin
    io = IOBuffer("""
    &par3d
     nodefile='a b.node', elefile="m.ele"   ! comment, with 'quote'
     nt=12  dt=1.5d-3, abs_top=.true., fz=-1.e10
     MXX=2.
    /
    ignored=3
    """)
    p = AGrid3D.read_par(io)
    @test p.nodefile == "a b.node" && p.elefile == "m.ele"
    @test p.nt == 12 && p.dt == 1.5f-3 && p.abs_top && p.fz == -1f10 && p.mxx == 2
    @test_throws ErrorException AGrid3D.read_par(IOBuffer("&par3d\n bogus=1\n/"))
end

@testset "3D geometry" begin
    mktempdir() do d
        b = joinpath(d, "b")
        nn, ne = AGrid3D.box_mesh3d(b; x = (0.0, 40.0), y = (0.0, 40.0), zbot = -40.0, h = 20.0)
        @test (nn, ne) == (27, 48)
        x, y, z, tet, reg, nbm = AGrid3D.read_mesh(b * ".node", b * ".ele")
        m = quiet(() -> AGrid3D.geometry(x, y, z, tet, reg, nbm))
        @test sum(m.vol) ≈ 40^3 rtol = 1e-6                  # volumes fill the box
        @test all(m.vol .> 0)
        for e in 1:m.nte          # Σ_a ∇N_a = 0 and ∇N_a · (p_b − p_1) = δ_ab − δ_a1
            @test maximum(abs, sum(m.g[:, :, e], dims = 2)) < 1f-6
            p(b) = (x[tet[b, e]], y[tet[b, e]], z[tet[b, e]])
            for a in 1:4, b in 2:4
                v = sum(m.g[k, a, e] * (p(b)[k] - p(1)[k]) for k in 1:3)
                @test v ≈ (a == b) - (a == 1) atol = 1e-5
            end
        end
        # rigid-body motion and uniform translation produce no stress and no force
        lam = fill(1f9, ne); mu = fill(1f9, ne); s = AGrid3D.Stress(ne)
        AGrid3D.strain_rate_to_stress!(s, ones(Float32, nn), zeros(Float32, nn), zeros(Float32, nn),
                                       1f0, m, lam, mu, ones(Float32, ne))
        @test maximum(abs, s.xx) < 1f-3
        # uniform stress: interior nodes are in equilibrium, the total force vanishes
        fill!(s.xx, 1f6); fill!(s.yz, 2f6)
        fx = zeros(Float32, nn); fy = similar(fx); fz = similar(fx)
        AGrid3D.nodal_force!(fx, fy, fz, s, m)
        centre = findfirst(i -> x[i] == 20 && y[i] == 20 && z[i] == -20, 1:nn)
        @test abs(fx[centre]) < 1 && abs(fy[centre]) < 1 && abs(fz[centre]) < 1
        @test abs(sum(fx)) < 1e-5 * sum(abs, fx) && abs(sum(fz)) < 1e-5 * sum(abs, fz)
    end
end

@testset "3D stable time step" begin
    mktempdir() do d
        b = joinpath(d, "b")
        AGrid3D.box_mesh3d(b; x = (0.0, 200.0), y = (0.0, 200.0), zbot = -200.0, h = 20.0)
        x, y, z, tet, reg, nbm = AGrid3D.read_mesh(b * ".node", b * ".ele")
        m = quiet(() -> AGrid3D.geometry(x, y, z, tet, reg, nbm))
        p = AGrid3D.Par3D(vp0 = 3000, vs0 = 1732, rho0 = 2000)
        lam, mu, rho, _ = AGrid3D.model(p, m)
        minv = AGrid3D.lumped_mass(m, rho)
        dt = quiet(() -> AGrid3D.stable_dt(m, lam, mu, minv, 1f0))
        # CFL-type bound: a regular Kuhn mesh is stable for dt ≈ 0.3–0.6 h/vp
        @test 0.2 * 20 / 3000 < dt < 0.8 * 20 / 3000
    end
end

@testset "3D vs Fortran agrid3d" begin
    mktempdir() do d
        for f in readdir(joinpath(DATA, "t3d")); cp(joinpath(DATA, "t3d", f), joinpath(d, f)); end
        cd(d) do
            AGrid3D.box_mesh3d("box"; x = (-200.0, 200.0), y = (-200.0, 200.0), zbot = -200.0,
                               h = 20.0, layer = 80.0)
            r = agrid3d("case.par"; verbose = false)
            @test size(r.seis) == (3, 4, 200)
            ref = joinpath(DATA, "ref3d")
            a = readnum("out_seis.txt"); b = readnum(joinpath(ref, "out_seis.txt"))
            @test relerr(a, b) < 1e-5
            @info "3D moment tensor: seismograms bitwise equal to Fortran: $(a == b)"
            @test relerr(readf32("out_grid.f32")[2:end], readf32(joinpath(ref, "out_grid.f32"))[2:end]) < 1e-5
            @test relerr(readf32("out_surf_vz.f32"), readf32(joinpath(ref, "out_surf_vz.f32"))) < 1e-5
            agrid3d("force.par"; verbose = false)
            a = readnum("force_seis.txt"); b = readnum(joinpath(ref, "force_seis.txt"))
            @test relerr(a, b) < 1e-5
            @info "3D point force, wavelet from file: bitwise equal to Fortran: $(a == b)"
        end
    end
end

@testset "2D vs Fortran agrid" begin
    mktempdir() do d
        cp(joinpath(DATA, "t2d", "agridpar"), joinpath(d, "agridpar"))
        cd(d) do
            AGrid2D.rect_mesh2d("rect"; nx = 61, nz = 31)
            r = agrid2d("agridpar"; verbose = false)
            ref = joinpath(DATA, "ref2d")
            for (f, mat) in (("out_x", r.seisx), ("out_z", r.seisz))
                a = readnum(f); b = readnum(joinpath(ref, f))
                @test length(a) == length(b) && a[1:3] == b[1:3]          # header nr, nt, dt
                @test relerr(a[4:end], b[4:end]) < 1e-5
                nr, nrt = Int(a[1]), Int(a[2])
                @test size(mat) == (nr, nrt)
                @test length(r.t) == nrt && r.dts == a[3]
                @test vec(permutedims(mat)) == a[4:end]
                @info "2D $f: bitwise equal to Fortran: $(a == b)"
            end
            @test relerr(readnum("out_src"), readnum(joinpath(ref, "out_src"))) < 1e-6
            @test relerr(readf32("out_x_snp.f32"), readf32(joinpath(ref, "out_x_snp.f32"))) < 1e-5
        end
    end
end

@testset "2D options (thin layer, attenuation, wavelets)" begin
    mktempdir() do d
        cd(d) do
            AGrid2D.rect_mesh2d("rect"; nx = 41, nz = 21)
            p = AGrid2D.Par(
                seisfile = "opt", nodefile = "rect.1.node", cornerfile = "rect.1.ele",
                edgefile = "rect.node", nt = 80, dx = 10f0, fac = 0.9f0, ibound = 1,
                model_type = 2, vs0 = 1730f0, vp0 = 3000f0, rho0 = 2000f0,
                xso = 200f0, zso = 100f0, i_source_type = 3, i_wavelet_type = 3,
                f0 = 10f0, alpha = 20f0, irec = 4, isamp = 2, ssamp = 0, icheck = 80,
                abs_side = 50f0, abs_bottom = 50f0, abs_refl = 1f-3, q_damp = 100f0, q_fref = 10f0
            )
            r_q = AGrid2D.run_agrid(p; verbose = false)
            @test all(isfinite, r_q.seisx) && all(isfinite, r_q.seisz)
            @test maximum(abs, r_q.seisz) > 0
            p.q_damp = 0f0
            r_noq = AGrid2D.run_agrid(p; verbose = false)
            # attenuation reduces peak amplitude relative to elastic run
            @test maximum(abs, r_q.seisz) < maximum(abs, r_noq.seisz)
        end
    end
end

end
