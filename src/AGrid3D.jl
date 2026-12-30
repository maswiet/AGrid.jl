#=
AGrid3D.jl — Julia port of agrid3d: 3D velocity–stress grid method on unstructured tetrahedral
meshes (3D extension of F. Bethmann's agrid after Zhang & Liu 2002, GJI 150, 780–799).

Scheme (as in agrid3d.f90):
  - velocities vx, vy, vz at the mesh nodes, the six stresses constant inside each tetrahedron
  - stress rate from the gradient of the linear (P1) velocity field in each tetrahedron
  - node acceleration from the integral equilibrium of the stresses around the node,
    lumped mass M_a = Σ ρV/4
  - natural free surface, leapfrog in time, Cerjan taper on sides and bottom
  - stable dt from the largest eigenvalue of M⁻¹K (power iteration) unless dt is given

The port follows the Fortran routine by routine in single precision (Float32, like Fortran REAL)
with the same summation order, so that results agree with the Fortran program to round-off.
Geometry (shape-function gradients, volumes) is computed in Float64 and rounded, as in Fortran.
It reads the same namelist parameter file (&par3d) and TetGen mesh, and writes the same outputs:
<outname>_seis.txt, _rec.txt, and optionally _surf_xyz.f32/_surf_vz.f32 and _grid.f32.

Usage:  julia -t auto bin/agrid3d.jl agrid3d.par
=#
module AGrid3D

using Printf
using Random

const R = Float32

# Setup-time transcendental functions (Ricker wavelet, Cerjan taper) call the C library's expf/logf,
# the same routines gfortran calls for REAL EXP/LOG, so the Julia and Fortran runs start from
# bit-identical source and taper arrays. Julia's own Float32 exp differs by 1 ulp for some arguments.
const USE_LIBM = Ref(true)
# fall back to Julia's functions where the C library does not export expf (checked at load time)
function __init__()
    USE_LIBM[] = try
        ccall(:expf, Float32, (Float32,), 1f0) == ccall(:expf, Float32, (Float32,), 1f0)
    catch
        false
    end
end
_exp(x::R) = USE_LIBM[] ? ccall(:expf, R, (R,), x) : exp(x)
_log(x::R) = USE_LIBM[] ? ccall(:logf, R, (R,), x) : log(x)

"""
    Par3D(; kwargs...)

Mutable parameter container for 3D elastic simulations (`AGrid3D`), mirroring the `&par3d`
Fortran namelist of `agrid3d`.
"""
Base.@kwdef mutable struct Par3D
    nodefile::String = "mesh.node"; elefile::String = "mesh.ele"
    outname::String = "out"; recfile::String = "receivers.txt"
    matfile::String = ""; stffile::String = ""; gridfile::String = ""
    gsamp::Int = 0
    nt::Int = 1000; isamp::Int = 1; ssamp::Int = 0; icheck::Int = 100
    dt::R = 0; fac::R = 0.9; scale::R = 1; tmax::R = 0
    model_type::Int = 1
    vp0::R = 3000; vs0::R = 1732; rho0::R = 2000
    src_type::Int = 1; wavelet::Int = 1
    xso::R = 0; yso::R = 0; zso::R = 0; f0::R = 5; t0::R = 0
    fx::R = 0; fy::R = 0; fz::R = -1
    mxx::R = 1; myy::R = 1; mzz::R = 1; myz::R = 0; mxz::R = 0; mxy::R = 0
    abs_width::R = 0; abs_refl::R = 1f-3
    abs_top::Bool = false
end

# ---------------------------------------------------------------- namelist input
"""
    read_par(io) -> Par3D

Read a Fortran namelist group `&par3d ... /` (comments with `!`, strings in quotes,
logicals `.true.`/`.false.`/`T`/`F`, separators comma or blank).
"""
function read_par(io::IO)
    txt = IOBuffer()
    for l in eachline(io)
        println(txt, _strip_comment(l))
    end
    s = String(take!(txt))
    i1 = findfirst(r"&par3d"i, s)
    i1 === nothing && error("namelist group &par3d not found")
    body = s[last(i1)+1:end]
    i2 = findfirst(r"(^|\s|,)/"m, body)          # terminator '/' outside quotes (none in values)
    i2 !== nothing && (body = body[1:first(i2)])
    p = Par3D()
    for m in eachmatch(r"(\w+)\s*=\s*('[^']*'|\"[^\"]*\"|[^\s,]+)", body)
        key = Symbol(lowercase(m.captures[1])); val = m.captures[2]
        hasfield(Par3D, key) || error("unknown namelist variable $(m.captures[1])")
        T = fieldtype(Par3D, key)
        v = T === String ? String(strip(strip(val, '\''), '"')) :
            T === Bool ? (lowercase(strip(val, '.'))[1] == 't') :
            T === Int ? parse(Int, val) :
            parse(R, replace(val, r"[dD]" => "e"))
        setfield!(p, key, v)
    end
    p
end
read_par(file::AbstractString) = open(read_par, file)

function _strip_comment(l)
    q = '\0'
    for (i, c) in pairs(l)
        if q == '\0'
            (c == '\'' || c == '"') && (q = c)
            c == '!' && return l[1:prevind(l, i)]
        elseif c == q
            q = '\0'
        end
    end
    l
end

# ---------------------------------------------------------------- mesh (read_mesh, geometry)
"""
    Mesh3D

Tetrahedral mesh geometry, shape-function gradients `g`, volumes `vol`, bounding box `box`,
and node-to-tetrahedron CSR adjacency (`nptr`, `nadj`).
"""
mutable struct Mesh3D
    nop::Int; nte::Int
    x::Vector{R}; y::Vector{R}; z::Vector{R}
    tet::Matrix{Int32}; region::Vector{Int32}; nbm::Vector{Int32}
    nptr::Vector{Int32}; nadj::Vector{Int32}          # node -> 4(e-1)+a, CSR
    g::Array{R,3}                                      # ∇N (3,4,nte)
    vol::Vector{R}
    box::NTuple{6,R}
end

function _next_line(f)
    while true
        l = strip(readline(f))
        eof(f) && isempty(l) && error("unexpected end of file")
        (isempty(l) || l[1] == '#') || return l
    end
end

"""
    read_mesh(nodefile, elefile; scale=1) -> (x, y, z, tet, region, nbm)

Read a TetGen `.node`/`.ele` pair (0- or 1-based indices, optional region attribute).
"""
function read_mesh(nodefile, elefile; scale::R = R(1))
    local x, y, z, nbm, base
    open(nodefile) do f
        h = split(_next_line(f))
        nop, ndim, nattr, nb = parse.(Int, h[1:4])
        ndim == 3 || error("node file is not 3D")
        x = Vector{R}(undef, nop); y = similar(x); z = similar(x); nbm = zeros(Int32, nop)
        base = 1
        for i in 1:nop
            t = split(_next_line(f))
            idx = parse(Int, t[1])
            x[i] = parse(R, t[2]); y[i] = parse(R, t[3]); z[i] = parse(R, t[4])
            nb == 1 && (nbm[i] = Int32(round(Int, parse(R, t[5+nattr]))))
            i == 1 && (base = idx)
        end
    end
    x .*= scale; y .*= scale; z .*= scale
    local tet, region
    open(elefile) do f
        h = split(_next_line(f))
        nte, nper, iattr = parse.(Int, h[1:3])
        nper == 4 || error("only linear tetrahedra (4 nodes) supported")
        tet = Matrix{Int32}(undef, 4, nte); region = ones(Int32, nte)
        for i in 1:nte
            t = split(_next_line(f))
            for a in 1:4
                tet[a, i] = Int32(parse(Int, t[1+a]) + (1 - base))
            end
            iattr > 0 && (region[i] = Int32(round(Int, parse(R, t[6]))))
        end
    end
    x, y, z, tet, region, nbm
end

_cross(a, b) = (a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1])
_dot(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
_sub(a, b) = (a[1]-b[1], a[2]-b[2], a[3]-b[3])

"""
    geometry(x, y, z, tet, region, nbm; verbose=true) -> Mesh3D

Shape-function gradients and volumes (Float64, rounded to Float32), orientation fix,
and the node → (tetrahedron, corner) adjacency in CSR form.
"""
function geometry(x, y, z, tet, region, nbm; verbose::Bool = true)
    nop = length(x); nte = size(tet, 2)
    g = Array{R,3}(undef, 3, 4, nte); vol = Vector{R}(undef, nte)
    @inbounds for e in 1:nte
        p = ntuple(a -> (Float64(x[tet[a, e]]), Float64(y[tet[a, e]]), Float64(z[tet[a, e]])), 4)
        d1 = _sub(p[2], p[1]); d2 = _sub(p[3], p[1]); d3 = _sub(p[4], p[1])
        det = _dot(d1, _cross(d2, d3))
        if det < 0                                    # fix orientation
            tet[3, e], tet[4, e] = tet[4, e], tet[3, e]
            d2 = _sub(p[4], p[1]); d3 = _sub(p[3], p[1]); det = -det
        end
        c23 = _cross(d2, d3); c31 = _cross(d3, d1); c12 = _cross(d1, d2)
        for k in 1:3
            g[k, 2, e] = R(c23[k] / det)
            g[k, 3, e] = R(c31[k] / det)
            g[k, 4, e] = R(c12[k] / det)
            g[k, 1, e] = -((g[k, 2, e] + g[k, 3, e]) + g[k, 4, e])
        end
        vol[e] = R(det / 6.0)
    end
    vmin = minimum(vol)
    verbose && @printf(" tet volume min %11.3E  max %11.3E\n", vmin, maximum(vol))
    vmin <= 0 && error("degenerate tetrahedron")

    cnt = zeros(Int32, nop)
    @inbounds for e in 1:nte, a in 1:4
        cnt[tet[a, e]] += 1
    end
    nptr = Vector{Int32}(undef, nop + 1); nptr[1] = 1
    for a in 1:nop; nptr[a+1] = nptr[a] + cnt[a]; end
    nadj = Vector{Int32}(undef, 4nte); fill!(cnt, 0)
    @inbounds for e in 1:nte, a in 1:4
        k = tet[a, e]
        nadj[nptr[k]+cnt[k]] = Int32(4(e - 1) + a); cnt[k] += 1
    end
    verbose && @printf(" tets per node: max%4d  mean%6.1f\n", maximum(diff(nptr)), R(4nte) / nop)
    box = (minimum(x), maximum(x), minimum(y), maximum(y), minimum(z), maximum(z))
    Mesh3D(nop, nte, x, y, z, tet, region, nbm, nptr, nadj, g, vol, box)
end

# ---------------------------------------------------------------- medium, mass
"""
    model(p, m; verbose=true) -> (lam, mu, rho, vpmax)

`model_type = 1`: homogeneous; `model_type = 2`: per region from `matfile` (lines `region vp vs rho`).
"""
function model(p::Par3D, m::Mesh3D; verbose::Bool = true)
    if p.model_type == 1
        rho = fill(p.rho0, m.nte); mu = fill(p.rho0 * (p.vs0 * p.vs0), m.nte)
        lam = fill(p.rho0 * (p.vp0 * p.vp0) - R(2) * (p.rho0 * (p.vs0 * p.vs0)), m.nte)
        return lam, mu, rho, p.vp0
    end
    tab = Dict{Int,NTuple{3,R}}()
    for l in eachline(p.matfile)
        t = split(l); length(t) < 4 && break
        v = tryparse.(R, t[2:4]); r = tryparse(Int, t[1])
        (r === nothing || any(isnothing, v)) && break
        tab[r] = (v[1], v[2], v[3])
    end
    all(r -> haskey(tab, r), m.region) || error("region without material in matfile")
    rho = R[tab[r][3] for r in m.region]
    mu = R[tab[r][3] * (tab[r][2] * tab[r][2]) for r in m.region]
    lam = R[tab[r][3] * (tab[r][1] * tab[r][1]) - R(2) * mu[e] for (e, r) in enumerate(m.region)]
    verbose && @printf(" model:%4d regions read\n", length(tab))
    lam, mu, rho, maximum(tab[r][1] for r in m.region)
end

"""
    lumped_mass(m::Mesh3D, rho) -> Vector{Float32}

Compute inverse lumped nodal masses `M_a^{-1}` with `M_a = ∑ ρ_e V_e / 4` over incident tetrahedra.
"""
function lumped_mass(m::Mesh3D, rho)
    minv = zeros(R, m.nop)
    @inbounds for e in 1:m.nte, a in 1:4
        minv[m.tet[a, e]] += R(0.25) * rho[e] * m.vol[e]
    end
    minv .= R(1) ./ minv
end

# ---------------------------------------------------------------- kernels
"""
    Stress(n)

Six element-wise symmetric stress-tensor components (`xx, yy, zz, yz, xz, xy`) stored as
`Vector{Float32}` of length `n`.
"""
struct Stress
    xx::Vector{R}; yy::Vector{R}; zz::Vector{R}; yz::Vector{R}; xz::Vector{R}; xy::Vector{R}
end
Stress(n::Int) = Stress((zeros(R, n) for _ in 1:6)...)

"""
    strain_rate_to_stress!(s, ux, uy, uz, dtf, m, lam, mu, wins)

σ ← (σ + dtf · C : ε(u)) · wins, element by element (3D `pder12`).
"""
function strain_rate_to_stress!(s::Stress, ux, uy, uz, dtf::R, m::Mesh3D, lam, mu, wins)
    g = m.g; tet = m.tet
    sxx, syy, szz, syz, sxz, sxy = s.xx, s.yy, s.zz, s.yz, s.xz, s.xy
    Threads.@threads :static for e in 1:m.nte
        @inbounds begin
            dxx = dxy = dxz = dyx = dyy = dyz = dzx = dzy = dzz = R(0)
            for a in 1:4
                n = tet[a, e]
                g1 = g[1, a, e]; g2 = g[2, a, e]; g3 = g[3, a, e]
                dxx += g1 * ux[n]; dxy += g2 * ux[n]; dxz += g3 * ux[n]
                dyx += g1 * uy[n]; dyy += g2 * uy[n]; dyz += g3 * uy[n]
                dzx += g1 * uz[n]; dzy += g2 * uz[n]; dzz += g3 * uz[n]
            end
            l = lam[e] * dtf; mm = mu[e] * dtf; w = wins[e]
            dv = (dxx + dyy) + dzz
            sxx[e] = ((sxx[e] + l * dv) + (R(2) * mm) * dxx) * w
            syy[e] = ((syy[e] + l * dv) + (R(2) * mm) * dyy) * w
            szz[e] = ((szz[e] + l * dv) + (R(2) * mm) * dzz) * w
            syz[e] = (syz[e] + mm * (dyz + dzy)) * w
            sxz[e] = (sxz[e] + mm * (dxz + dzx)) * w
            sxy[e] = (sxy[e] + mm * (dxy + dyx)) * w
        end
    end
    s
end

"""
    nodal_force!(fx, fy, fz, s, m)

f_a = −Σ_e V_e σ_e ∇N_a, gathered per node (3D `pder21`).
"""
function nodal_force!(fxn, fyn, fzn, s::Stress, m::Mesh3D)
    g = m.g; vol = m.vol; nptr = m.nptr; nadj = m.nadj
    sxx, syy, szz, syz, sxz, sxy = s.xx, s.yy, s.zz, s.yz, s.xz, s.xy
    Threads.@threads :static for n in 1:m.nop
        @inbounds begin
            sx = sy = sz = R(0)
            for k in nptr[n]:nptr[n+1]-1
                e = (nadj[k] - 1) ÷ 4 + 1
                a = nadj[k] - 4(e - 1)
                gx = g[1, a, e] * vol[e]; gy = g[2, a, e] * vol[e]; gz = g[3, a, e] * vol[e]
                sx = sx - ((sxx[e] * gx + sxy[e] * gy) + sxz[e] * gz)
                sy = sy - ((sxy[e] * gx + syy[e] * gy) + syz[e] * gz)
                sz = sz - ((sxz[e] * gx + syz[e] * gy) + szz[e] * gz)
            end
            fxn[n] = sx; fyn[n] = sy; fzn[n] = sz
        end
    end
end

"""
    stable_dt(m, lam, mu, minv, fac; rng, verbose=true) -> dt

dt = fac · 2/√(1.02 λmax), λmax of M⁻¹K from 60 power iterations with a random start vector.
"""
function stable_dt(m::Mesh3D, lam, mu, minv, fac::R; rng = Random.default_rng(), verbose::Bool = true)
    nop = m.nop
    ux = rand(rng, R, nop) .- R(0.5); uy = rand(rng, R, nop) .- R(0.5); uz = rand(rng, R, nop) .- R(0.5)
    fxn = zeros(R, nop); fyn = similar(fxn); fzn = similar(fxn)
    ones_s = ones(R, m.nte); s = Stress(m.nte)
    lmax = 0.0
    for _ in 1:60
        nrm = sqrt(sum(Float64(ux[i])^2 + Float64(uy[i])^2 + Float64(uz[i])^2 for i in 1:nop))
        ux .= R.(ux ./ nrm); uy .= R.(uy ./ nrm); uz .= R.(uz ./ nrm)
        foreach(v -> fill!(v, 0), (s.xx, s.yy, s.zz, s.yz, s.xz, s.xy))
        strain_rate_to_stress!(s, ux, uy, uz, R(1), m, lam, mu, ones_s)
        nodal_force!(fxn, fyn, fzn, s, m)
        @. fxn = -fxn * minv; @. fyn = -fyn * minv; @. fzn = -fzn * minv
        lmax = sqrt(sum(Float64(fxn[i])^2 + Float64(fyn[i])^2 + Float64(fzn[i])^2 for i in 1:nop))
        ux .= fxn; uy .= fyn; uz .= fzn
    end
    dt = R(fac * 2.0 / sqrt(1.02 * lmax))
    verbose && @printf(" stable dt =%11.4E s  (fac =%5.2f)\n", dt, fac)
    dt
end

# ---------------------------------------------------------------- absorbing zones (Cerjan)
"""
    absorbing(p::Par3D, m::Mesh3D, vpmax, dt; verbose=true) -> (winp, wins)

Compute Cerjan absorbing tapers for nodes (`winp`) and tetrahedra (`wins`).
"""
function absorbing(p::Par3D, m::Mesh3D, vpmax::R, dt::R; verbose::Bool = true)
    winp = ones(R, m.nop); wins = ones(R, m.nte)
    p.abs_width <= 0 && return winp, wins
    xmin, xmax, ymin, ymax, zmin, zmax = m.box
    aw = p.abs_width
    nc = aw / (vpmax * dt)
    beta = sqrt(-R(0.75) * _log(p.abs_refl) / nc)
    function dist(xx, yy, zz)
        d = min(xx - xmin, xmax - xx, yy - ymin, ymax - yy, zz - zmin)
        p.abs_top ? min(d, zmax - zz) : d
    end
    taper(dd) = dd >= aw ? R(1) : _exp(-((beta * (aw - dd)) / aw)^2)
    for i in 1:m.nop
        winp[i] = taper(dist(m.x[i], m.y[i], m.z[i]))
    end
    t = m.tet
    for e in 1:m.nte
        cx = (((m.x[t[1, e]] + m.x[t[2, e]]) + m.x[t[3, e]]) + m.x[t[4, e]]) / R(4)
        cy = (((m.y[t[1, e]] + m.y[t[2, e]]) + m.y[t[3, e]]) + m.y[t[4, e]]) / R(4)
        cz = (((m.z[t[1, e]] + m.z[t[2, e]]) + m.z[t[3, e]]) + m.z[t[4, e]]) / R(4)
        wins[e] = taper(dist(cx, cy, cz))
    end
    verbose && @printf(" absorbing zone%8.1f m, edge factor per step%7.4f\n", aw, minimum(winp))
    winp, wins
end

# ---------------------------------------------------------------- source, receivers
nearest_node(m::Mesh3D, xr, yr, zr) =
    argmin(((m.x[i] - xr)^2 + (m.y[i] - yr)^2) + (m.z[i] - zr)^2 for i in 1:m.nop)

function nearest_tet(m::Mesh3D, xs, ys, zs)
    t = m.tet; best = 1; dmin = floatmax(R)
    for e in 1:m.nte
        cx = (((m.x[t[1, e]] + m.x[t[2, e]]) + m.x[t[3, e]]) + m.x[t[4, e]]) / R(4)
        cy = (((m.y[t[1, e]] + m.y[t[2, e]]) + m.y[t[3, e]]) + m.y[t[4, e]]) / R(4)
        cz = (((m.z[t[1, e]] + m.z[t[2, e]]) + m.z[t[3, e]]) + m.z[t[4, e]]) / R(4)
        d = ((cx - xs)^2 + (cy - ys)^2) + (cz - zs)^2
        d < dmin && (dmin = d; best = e)
    end
    best
end

"""
    source_time_function(p, dt, nt) -> stf

Ricker wavelet (`wavelet = 1`, peak frequency f0, delay t0 = 1.2/f0 if t0 ≤ 0) or a linearly
interpolated file `stffile` (lines `t value`), sampled at t = (it-1)·dt.
"""
function source_time_function(p::Par3D, dt::R, nt::Int)
    stf = zeros(R, nt)
    t0 = p.t0 <= 0 ? R(1.2) / p.f0 : p.t0
    if p.wavelet == 1
        for i in 1:nt
            a = (R(3.14159265) * p.f0 * (R(i - 1) * dt - t0))^2
            stf[i] = (R(1) - R(2) * a) * _exp(-a)
        end
    else
        ts, vs = _read_xy(p.stffile)
        n = length(ts)
        for i in 1:nt
            t = R(i - 1) * dt
            if t <= ts[1] || t >= ts[n]
                stf[i] = 0
            else
                e = count(<=(t), ts)
                stf[i] = vs[e] + (vs[e+1] - vs[e]) * (t - ts[e]) / (ts[e+1] - ts[e])
            end
        end
    end
    stf, t0
end

function _read_xy(file; ncol = 2)
    cols = [R[] for _ in 1:ncol]
    for l in eachline(file)
        t = split(l); length(t) < ncol && break
        v = tryparse.(R, t[1:ncol]); any(isnothing, v) && break
        foreach(k -> push!(cols[k], v[k]), 1:ncol)
    end
    cols
end

# ---------------------------------------------------------------- driver
"""
    run_agrid3d(p::Par3D; rng=Random.default_rng(), verbose=true) -> NamedTuple

Run a 3D simulation and write the output files. Returns `(t, seis, dt, irec, mesh, tloop)`
where `seis[c, r, j]` is velocity component `c` (`x, y, z`) of receiver `r` at `t[j]`.
"""
function run_agrid3d(p::Par3D; rng = Random.default_rng(), verbose::Bool = true)
    verbose && println(" agrid3d (Julia): 3D grid method on tetrahedral meshes, threads: ", Threads.nthreads())
    tw = time()
    x, y, z, tet, region, nbm = read_mesh(p.nodefile, p.elefile; scale = p.scale)
    verbose && @printf(" nodes:%10d   tetrahedra:%11d\n", length(x), size(tet, 2))
    verbose && @printf(" box:%11.1f%11.1f%11.1f%11.1f%11.1f%11.1f\n", minimum(x), maximum(x),
                       minimum(y), maximum(y), minimum(z), maximum(z))
    m = geometry(x, y, z, tet, region, nbm; verbose)
    lam, mu, rho, vpmax = model(p, m; verbose)
    minv = lumped_mass(m, rho)
    dt = p.dt > 0 ? p.dt : stable_dt(m, lam, mu, minv, p.fac; rng, verbose)
    nt = p.tmax > 0 ? ceil(Int, p.tmax / dt) : p.nt
    winp, wins = absorbing(p, m, vpmax, dt; verbose)

    isrc_node = nearest_node(m, p.xso, p.yso, p.zso)
    isrc_tet = nearest_tet(m, p.xso, p.yso, p.zso)
    if verbose
        if p.src_type == 1
            @printf(" point force at node%10.2f%10.2f%10.2f\n", m.x[isrc_node], m.y[isrc_node], m.z[isrc_node])
        else
            @printf(" moment tensor in tetrahedron%10d\n", isrc_tet)
        end
    end
    stf, _ = source_time_function(p, dt, nt)

    xr, yr, zr = _read_xy(p.recfile; ncol = 3)
    nrec = length(xr)
    irec = [nearest_node(m, xr[i], yr[i], zr[i]) for i in 1:nrec]
    nsamp = (nt - 1) ÷ p.isamp + 1
    seis = zeros(R, 3, nrec, nsamp)
    verbose && @printf(" receivers:%5d\n", nrec)

    gio = nothing; igrid = Int[]
    if !isempty(p.gridfile) && p.gsamp > 0
        gx, gy, gz = _read_xy(p.gridfile; ncol = 3)
        igrid = [nearest_node(m, gx[i], gy[i], gz[i]) for i in eachindex(gx)]
        gio = open(p.outname * "_grid.f32", "w")
        write(gio, Int32(length(igrid)), Int32((nt - 1) ÷ p.gsamp + 1), R(R(p.gsamp) * dt),
              m.x[igrid], m.y[igrid], m.z[igrid])
        verbose && @printf(" grid points (reciprocal Green's functions):%8d\n", length(igrid))
    end
    sio = nothing; isurf = Int[]
    if p.ssamp > 0
        isurf = findall(==(1), m.nbm)
        open(p.outname * "_surf_xyz.f32", "w") do f
            write(f, Int32(length(isurf)), m.x[isurf], m.y[isurf], m.z[isurf])
        end
        sio = open(p.outname * "_surf_vz.f32", "w")
    end

    nop, nte = m.nop, m.nte
    vx = zeros(R, nop); vy = zeros(R, nop); vz = zeros(R, nop)
    fxn = zeros(R, nop); fyn = zeros(R, nop); fzn = zeros(R, nop)
    s = Stress(nte)
    gbuf = zeros(R, 9, length(igrid))
    st = isrc_tet; gs = m.g
    if verbose
        @printf(" time loop: nt =%8d  dt =%11.4E s  (T =%11.4E s)\n", nt, dt, R(nt) * dt)
        flush(stdout)
    end
    t1 = time()
    for it in 1:nt
        # ---- update_velocity
        nodal_force!(fxn, fyn, fzn, s, m)
        if p.src_type == 1
            n = isrc_node
            fxn[n] = fxn[n] + p.fx * stf[it]
            fyn[n] = fyn[n] + p.fy * stf[it]
            fzn[n] = fzn[n] + p.fz * stf[it]
        else
            for a in 1:4
                n = m.tet[a, st]
                g1 = gs[1, a, st]; g2 = gs[2, a, st]; g3 = gs[3, a, st]
                fxn[n] = fxn[n] + stf[it] * ((p.mxx * g1 + p.mxy * g2) + p.mxz * g3)
                fyn[n] = fyn[n] + stf[it] * ((p.mxy * g1 + p.myy * g2) + p.myz * g3)
                fzn[n] = fzn[n] + stf[it] * ((p.mxz * g1 + p.myz * g2) + p.mzz * g3)
            end
        end
        _update_velocity!(vx, vy, vz, fxn, fyn, fzn, minv, winp, dt)
        # ---- update_stress
        strain_rate_to_stress!(s, vx, vy, vz, dt, m, lam, mu, wins)
        # ---- record
        if (it - 1) % p.isamp == 0
            j = (it - 1) ÷ p.isamp + 1
            @inbounds for i in 1:nrec
                seis[1, i, j] = vx[irec[i]]; seis[2, i, j] = vy[irec[i]]; seis[3, i, j] = vz[irec[i]]
            end
        end
        sio !== nothing && it % p.ssamp == 0 && write(sio, vz[isurf])
        if gio !== nothing && (it - 1) % p.gsamp == 0
            _record_grid!(gbuf, igrid, s, vx, vy, vz, m)
            write(gio, gbuf)
        end
        if it % p.icheck == 0
            vmax = maximum(abs, vz)
            if verbose
                @printf(" it =%7d  max|v| =%11.3E  elapsed%8.1f s\n", it, vmax, time() - t1)
                flush(stdout)
            end
            isnan(vmax) && error("NaN -- unstable")
        end
    end
    tloop = time() - t1
    gio === nothing || close(gio)
    sio === nothing || close(sio)

    t = R[(R((j - 1) * p.isamp) + R(0.5)) * dt for j in 1:nsamp]
    write_output(p.outname, t, seis, irec, m)
    if verbose
        @printf(" time loop %.1f s, total %.1f s\n", tloop, time() - tw)
        println(" done")
    end
    (; t, seis, dt, irec, mesh = m, tloop)
end

function _update_velocity!(vx, vy, vz, fxn, fyn, fzn, minv, winp, dt::R)
    Threads.@threads :static for n in eachindex(vx)
        @inbounds begin
            vx[n] = (vx[n] + (dt * minv[n]) * fxn[n]) * winp[n]
            vy[n] = (vy[n] + (dt * minv[n]) * fyn[n]) * winp[n]
            vz[n] = (vz[n] + (dt * minv[n]) * fzn[n]) * winp[n]
        end
    end
end

# volume-weighted mean stress of the tets around each grid node + velocity
function _record_grid!(buf, igrid, s::Stress, vx, vy, vz, m::Mesh3D)
    Threads.@threads :static for i in eachindex(igrid)
        @inbounds begin
            n = igrid[i]; w = R(0)
            a1 = a2 = a3 = a4 = a5 = a6 = R(0)
            for k in m.nptr[n]:m.nptr[n+1]-1
                e = (m.nadj[k] - 1) ÷ 4 + 1; v = m.vol[e]
                a1 += v * s.xx[e]; a2 += v * s.yy[e]; a3 += v * s.zz[e]
                a4 += v * s.yz[e]; a5 += v * s.xz[e]; a6 += v * s.xy[e]
                w += v
            end
            buf[1, i] = a1 / w; buf[2, i] = a2 / w; buf[3, i] = a3 / w
            buf[4, i] = a4 / w; buf[5, i] = a5 / w; buf[6, i] = a6 / w
            buf[7, i] = vx[n]; buf[8, i] = vy[n]; buf[9, i] = vz[n]
        end
    end
end

# Fortran ESw.d edit descriptor (exponent with two digits)
_es(v, w, d) = (s = Printf.format(Printf.Format("%$(w).$(d)E"), v); s)

function write_output(outname, t, seis, irec, m::Mesh3D)
    open(outname * "_rec.txt", "w") do f
        println(f, "# receiver  node   x   y   z   (velocities at t=(it-1/2)*dt)")
        for (i, n) in enumerate(irec)
            @printf(f, "%10d%10d%12.2f%12.2f%12.2f\n", i, n, m.x[n], m.y[n], m.z[n])
        end
    end
    nrec = length(irec)
    open(outname * "_seis.txt", "w") do f
        buf = IOBuffer()
        for j in eachindex(t)
            @printf(buf, "%14.6E", t[j])
            for k in 1:nrec, c in 1:3
                @printf(buf, "%14.5E", seis[c, k, j])
            end
            write(buf, '\n')
            write(f, take!(buf))
        end
    end
end

"""
    read_seis(file, nrec) -> (t, seis)

Read an `<outname>_seis.txt` file into `t` and `seis[3, nrec, nsamp]`.
"""
function read_seis(file::AbstractString, nrec::Int)
    rows = [parse.(Float64, split(l)) for l in eachline(file) if !isempty(strip(l))]
    t = [r[1] for r in rows]
    seis = zeros(Float64, 3, nrec, length(rows))
    for (j, r) in enumerate(rows), k in 1:nrec, c in 1:3
        seis[c, k, j] = r[1+3(k-1)+c]
    end
    t, seis
end

include("meshes.jl")

end # module
