#=
AGrid2D.jl — Julia port of agrid (F. Bethmann 2001/2002): 2D P-SV grid method on unstructured
triangular meshes after Zhang & Liu (1999, GJI 136, 431-438), with the later additions
(rate-based absorbing zones, velocity-proportional attenuation, moment-tensor / inclined-force
sources, source-time function from file, heterogeneous model from file, binary/box snapshots).

The port follows the Fortran routine by routine (input, weights, model, init, evolution with
pder12/pder21, output) in single precision (Float32, like Fortran REAL). It reads the same agridpar
and mesh files and writes the same output files (<seis>_x, _z, _off, _src, _xp, _zp, snapshots).
Sign conventions are kept: internally w11 = -vx, w12 = -vz.

Usage:  julia -t auto bin/agrid2d.jl agridpar
=#
module AGrid2D

using Printf

const R = Float32

# Transcendental functions in the set-up (wavelets, tapers, source window, rotation angles) call the
# C library's single-precision routines (expf, logf, sinf, cosf, atanf), the same ones gfortran calls
# for REAL arguments, so the Julia and Fortran runs start from bit-identical arrays. Julia's own Float32
# versions differ by 1 ulp for some arguments. Set USE_LIBM[] = false to use Julia's functions.
const USE_LIBM = Ref(true)
# fall back to Julia's functions where the C library does not export expf (checked at load time)
function __init__()
    USE_LIBM[] = try
        ccall(:expf, Float32, (Float32,), 1f0) == ccall(:expf, Float32, (Float32,), 1f0)
    catch
        false
    end
end
for (f, c) in ((:_exp, :expf), (:_log, :logf), (:_sin, :sinf), (:_cos, :cosf), (:_atan, :atanf))
    jf = Symbol(string(f)[2:end])
    @eval $f(x::R) = USE_LIBM[] ? ccall($(QuoteNode(c)), R, (R,), x) : $jf(x)
end

"""
    Par(; kwargs...)

Mutable parameter container for 2D P-SV simulations (`AGrid2D`), mirroring the fixed-format
`agridpar` input file of the original Fortran `agrid` program.
"""
Base.@kwdef mutable struct Par
    seisfile::String = "seis"; nodefile::String = ""; cornerfile::String = ""; edgefile::String = ""
    nt::Int = 0; dx::R = 1; fac::R = 0.95
    ibound::Int = 1; model_type::Int = 1; vs0::R = 0; vp0::R = 0; rho0::R = 0
    xso::R = 0; zso::R = 0; i_source_type::Int = 3; i_wavelet_type::Int = 1
    f0::R = 10; alpha::R = 20; it0::Int = 20
    irec::Int = 1; isamp::Int = 1; ssamp::Int = 0; icheck::Int = 100
    abs_side::R = 0; abs_bottom::R = 0; abs_refl::R = 1f-4
    snp_format::Int = 0; seis_rot::Int = 1
    src_angle::R = 0; mxx::R = 1; mzz::R = 1; mxz::R = 0
    src_file::String = ""; model_file::String = ""
    q_damp::R = 0; q_fref::R = 10
    box_x1::R = 0; box_x2::R = 0; box_z1::R = 0; box_z2::R = 0
end

# ---------------------------------------------------------------- input (agrid_input.f90)
# Fortran reads each value line as (A15, value): the first 15 characters are a label.
_field(l) = length(l) > 15 ? l[16:end] : ""
_str(l) = String(strip(_field(l)))
_int(l) = parse(Int, strip(first(_field(l), 8)))
function _real(l)            # FORMAT F10.6: without a decimal point the value is scaled by 1e-6
    s = strip(first(_field(l), 10))
    v = parse(R, s)
    (occursin('.', s) || occursin(r"[eEdD]", s)) ? v : v * R(1e-6)
end

"""
    read_par(io::IO) -> Par

Parse a fixed-format `agridpar` parameter file into a [`Par`](@ref) struct.
"""
function read_par(io::IO)
    L = readlines(io)
    p = Par()
    k = Ref(0)
    nxt() = (k[] += 1; k[] <= length(L) ? L[k[]] : nothing)
    nxt()
    p.seisfile = _str(nxt()); p.nodefile = _str(nxt()); p.cornerfile = _str(nxt()); p.edgefile = _str(nxt())
    p.nt = _int(nxt()); nxt(); p.dx = _real(nxt()); p.fac = _real(nxt())
    nxt(); p.ibound = _int(nxt())
    nxt(); p.model_type = _int(nxt()); p.vs0 = _real(nxt()); p.vp0 = _real(nxt()); p.rho0 = _real(nxt())
    nxt(); p.xso = _real(nxt()); p.zso = _real(nxt()); p.i_source_type = _int(nxt())
    p.i_wavelet_type = _int(nxt()); p.f0 = _real(nxt()); p.alpha = _real(nxt()); p.it0 = _int(nxt())
    nxt(); p.irec = _int(nxt()); nxt(); p.isamp = _int(nxt()); nxt(); p.ssamp = _int(nxt())
    nxt(); p.icheck = _int(nxt())
    # optional block: stops at the first missing or unreadable line (IOSTAT in the Fortran)
    opt = ((:abs_side, _real), (:abs_bottom, _real), (:abs_refl, _real), (:snp_format, _int),
           (:seis_rot, _int), (:src_angle, _real), (:mxx, _real), (:mzz, _real), (:mxz, _real),
           (:src_file, _str), (:model_file, _str), (:q_damp, _real), (:q_fref, _real),
           (:box_x1, _real), (:box_x2, _real), (:box_z1, _real), (:box_z2, _real))
    if nxt() !== nothing
        for (f, g) in opt
            l = nxt(); l === nothing && break
            v = try g(l) catch; nothing end
            v === nothing && break
            setfield!(p, f, v)
        end
    end
    p.abs_refl <= 0 && (p.abs_refl = 1f-4)
    p
end

# ---------------------------------------------------------------- mesh and weights (agrid_weights.f90)
"""
    Mesh

Triangular mesh geometry and precomputed finite-volume/grid-method weights for 2D simulations.
"""
struct Mesh
    nop::Int; not::Int
    x::Vector{R}; z::Vector{R}; attr::Vector{R}
    a_tr::Vector{R}; xs::Vector{R}; zs::Vector{R}
    nptr::Vector{Int32}; ntri::Vector{Int32}; bn::Vector{R}; cn::Vector{R}   # node -> triangles
    tc::Matrix{Int32}; tb::Matrix{R}; tcc::Matrix{R}                         # triangle -> corners
    am::Vector{R}
    minlength::R; angle::R; nrec::Int
end

function readtable(file)
    rows = Vector{NTuple{4,R}}()
    open(file) do f
        n = parse(Int, split(readline(f))[1])
        sizehint!(rows, n)
        for _ in 1:n
            t = split(readline(f))
            push!(rows, (parse(R, t[1]), parse(R, t[2]), parse(R, t[3]), parse(R, t[4])))   # single precision, as Fortran READ
        end
    end
    rows
end

"""
    build_mesh(p::Par) -> Mesh

Read the Triangle `.1.node`, `.1.ele`, and input `.node` files referenced by `p` and compute
triangle areas, centroids, node-to-triangle CSR adjacency, and derivative weights.
"""
function build_mesh(p::Par)
    nd = readtable(p.nodefile)
    nop = length(nd)
    x = R[r[2] for r in nd]; z = R[r[3] for r in nd]; attr = R[r[4] for r in nd]
    # the edge (input) node file overwrites the first k nodes and carries the receiver flag 99
    ed = readtable(p.edgefile)
    nrec = 0; p1 = 0; p2 = 0
    for (i, r) in enumerate(ed)
        x[i] = r[2]; z[i] = r[3]; attr[i] = r[4]
        if attr[i] == 99
            nrec += 1
            nrec == 4 && (p1 = i); nrec == 5 && (p2 = i)
        end
    end
    angle = _atan(abs(z[p1] - z[p2]) / abs(x[p1] - x[p2]))
    x .*= p.dx; z .*= p.dx

    el = readtable(p.cornerfile)
    not = length(el)
    n = Matrix{Int32}(undef, 3, not)
    for (i, r) in enumerate(el); n[1, i] = Int32(r[2]); n[2, i] = Int32(r[3]); n[3, i] = Int32(r[4]); end
    a_tr = Vector{R}(undef, not); xs = similar(a_tr); zs = similar(a_tr)
    cnt = zeros(Int32, nop)
    @inbounds for i in 1:not
        i1, i2, i3 = n[1, i], n[2, i], n[3, i]
        cnt[i1] += 1; cnt[i2] += 1; cnt[i3] += 1
        a_tr[i] = R(1) / R(2) * (x[i1] * (z[i2] - z[i3]) + x[i2] * (z[i3] - z[i1]) + x[i3] * (z[i1] - z[i2]))
        xs[i] = (x[i1] + x[i2] + x[i3]) / R(3); zs[i] = (z[i1] + z[i2] + z[i3]) / R(3)
    end
    nptr = Vector{Int32}(undef, nop + 1); nptr[1] = 1
    for ip in 1:nop; nptr[ip+1] = nptr[ip] + cnt[ip]; end
    ntri = Vector{Int32}(undef, nptr[end] - 1); fill!(cnt, 0)
    for i in 1:not, k in 1:3                     # triangles in ascending order, as i_ntr
        ip = n[k, i]; ntri[nptr[ip] + cnt[ip]] = i; cnt[ip] += 1
    end
    bn = Vector{R}(undef, length(ntri)); cn = similar(bn)
    minlength = R(Inf); am = Vector{R}(undef, nop)
    @inbounds for ip in 1:nop
        s = R(0)
        for q in nptr[ip]:nptr[ip+1]-1
            t = ntri[q]; i1, i2, i3 = n[1, t], n[2, t], n[3, t]
            b = R(0); c = R(0)
            if ip == i1; b = (z[i3] - z[i2]) / R(2); c = (x[i3] - x[i2]) / R(2); end
            if ip == i2; b = (z[i1] - z[i3]) / R(2); c = (x[i1] - x[i3]) / R(2); end
            if ip == i3; b = (z[i2] - z[i1]) / R(2); c = (x[i2] - x[i1]) / R(2); end
            bn[q] = b; cn[q] = c
            minlength = min(minlength, sqrt((b * 2)^2 + (c * 2)^2))
            s += abs(a_tr[t])
        end
        am[ip] = s / (R(nptr[ip+1] - nptr[ip]) / R(2))
    end
    # gather form of pder12: corners sorted by node index = the Fortran summation order
    tc = Matrix{Int32}(undef, 3, not); tb = Matrix{R}(undef, 3, not); tcc = similar(tb)
    @inbounds for ip in 1:nop, q in nptr[ip]:nptr[ip+1]-1
        t = ntri[q]
        k = 1 + (n[1, t] < ip) + (n[2, t] < ip) + (n[3, t] < ip)
        tc[k, t] = ip; tb[k, t] = bn[q]; tcc[k, t] = cn[q]
    end
    Mesh(nop, not, x, z, attr, a_tr, xs, zs, nptr, ntri, bn, cn, tc, tb, tcc, am, minlength, R(angle), nrec)
end

# ---------------------------------------------------------------- derivatives (agrid_deriv.f90)
# pder12: node field f -> triangle field h (x: weights b, z: weights c)
"""
    pder12!(h, f, m, W, neg)

Compute element-wise spatial derivatives on triangles from nodal field `f` using precomputed
weights `W` (`m.tb` or `m.tcc`).
"""
function pder12!(h::Vector{R}, f::Vector{R}, m::Mesh, W::Matrix{R}, neg::Bool)
    tc = m.tc; a = m.a_tr
    Threads.@threads :static for t in 1:m.not
        @inbounds begin
            s = R(0)
            s += W[1, t] * f[tc[1, t]]
            s += W[2, t] * f[tc[2, t]]
            s += W[3, t] * f[tc[3, t]]
            v = s / a[t]
            h[t] = neg ? -v : v
        end
    end
    h
end

# pder21: triangle field f -> node field h  (x: +sum f b; z: -sum f c)
"""
    pder21!(h, f, m, W, sgn)

Gather stress derivatives from triangles onto mesh nodes using precomputed CSR weights `W`
(`m.bn` or `m.cn`).
"""
function pder21!(h::Vector{R}, f::Vector{R}, m::Mesh, W::Vector{R}, sgn::R)
    nptr = m.nptr; ntri = m.ntri; am = m.am
    Threads.@threads :static for ip in 1:m.nop
        @inbounds begin
            s = R(0)
            for q in nptr[ip]:nptr[ip+1]-1
                s = s + sgn * (f[ntri[q]] * W[q])
            end
            h[ip] = s / am[ip]
        end
    end
    h
end

# ---------------------------------------------------------------- absorbing zones
"""
    absorb_cerjan_1d(width, ibound, x, z) -> Vector{Float32}

Compute 1D Cerjan exponential damping tapers for the model boundaries.
"""
function absorb_cerjan_1d(width::R, ibound::Int, x::Vector{R}, z::Vector{R})
    a = R(0.5) * maximum(x); w = ones(R, length(x))
    bwx = width / R(100) * (maximum(x) + abs(minimum(x)))
    bwz = width / R(100) * (maximum(z) + abs(minimum(z)))
    lim1 = minimum(x) + bwx; lim2 = maximum(x) - bwx
    lim3 = minimum(z) + bwz; lim4 = maximum(z) - bwz
    for i in eachindex(x)
        if x[i] <= lim1; w[i] = _exp(-1 / a^2 * (x[i] - lim1)^2)
        elseif x[i] >= lim2; w[i] = _exp(-1 / a^2 * (x[i] - lim2)^2); end
        if z[i] <= lim3; w[i] = _exp(-1 / a^2 * (z[i] - lim3)^2) * w[i]
        elseif z[i] >= lim4 && ibound == 0; w[i] = _exp(-1 / a^2 * (z[i] - lim4)^2) * w[i]; end
    end
    w
end

"""
    absorb_rate(wside, wbot, refl, vref, dt, ibound, x, z) -> Vector{Float32}

Compute rate-based absorbing boundary tapers of width `wside` (sides) and `wbot` (bottom)
targeting reflection coefficient `refl`.
"""
function absorb_rate(wside::R, wbot::R, refl::R, vref::R, dt::R, ibound::Int, x::Vector{R}, z::Vector{R})
    xmin, xmax = extrema(x); zmin, zmax = extrema(z)
    gs = wside > 0 ? 3 * vref * _log(1 / refl) / wside : R(0)
    gb = wbot > 0 ? 3 * vref * _log(1 / refl) / wbot : R(0)
    w = similar(x)
    for i in eachindex(x)
        g = R(0)
        if wside > 0
            d = max(xmin + wside - x[i], x[i] - (xmax - wside), R(0)); g += gs * (d / wside)^2
        end
        if wbot > 0
            d = max(zmin + wbot - z[i], R(0)); g += gb * (d / wbot)^2
            if ibound == 0
                d = max(z[i] - (zmax - wbot), R(0)); g += gb * (d / wbot)^2
            end
        end
        w[i] = _exp(-g * dt)
    end
    w
end

# ---------------------------------------------------------------- wavelets
"""
    ricker(dt, nt, f0, itype) -> Vector{Float32}

Generate a Gauss (`itype=0`), Ricker (`itype=1`), or second-kind Ricker (`itype=2`) wavelet
with dominant frequency `f0`.
"""
function ricker(dt::R, nt::Int, f0::R, itype::Int)
    w0 = 2 * R(pi) * f0; arg = (w0 / 2)^2
    eps = 1 / (2 * arg) * R(0.01)
    it0 = trunc(Int, sqrt(-_log(eps) / arg) / dt)
    so = zeros(R, nt)
    for it in 1:nt
        it <= 2 * it0 || continue
        tt = (it - it0) * dt
        so[it] = itype == 0 ? 1 / (2 * arg) * _exp(-arg * tt^2) :
                 itype == 1 ? tt * _exp(-arg * tt^2) : -(1 - 2 * arg * tt^2) * _exp(-arg * tt^2)
    end
    so
end

"""
    kuepper(dt, nt, t0) -> Vector{Float32}

Generate a Küpper wavelet of duration `t0`.
"""
function kuepper(dt::R, nt::Int, t0::R)
    so = zeros(R, nt); rn = R(1)
    for i in 1:min(trunc(Int, 2 * t0 / dt), nt)
        t = i * dt
        t < t0 && (so[i] = _sin(rn * R(pi) * t / t0) - (rn / (rn + 2)) * _sin((rn + 2) * R(pi) * t / t0))
    end
    so
end

"""
    read_stf(file, dt, nt) -> Vector{Float32}

Read a tabulated source-time function from `file` (columns `t value`) and interpolate it
linearly onto `nt` time steps of size `dt`.
"""
function read_stf(file::String, dt::R, nt::Int)
    ts = R[]; vs = R[]
    for l in eachline(file)
        t = split(l); length(t) < 2 && break
        a = tryparse(R, t[1]); b = tryparse(R, t[2]); (a === nothing || b === nothing) && break
        push!(ts, a); push!(vs, b)
    end
    n = length(ts); so = zeros(R, nt); k = 1
    for i in 1:nt
        t = (i - 1) * dt
        (t < ts[1] || t > ts[n]) && continue
        while k < n - 1 && ts[k+1] < t; k += 1; end
        so[i] = vs[k] + (vs[k+1] - vs[k]) * (t - ts[k]) / (ts[k+1] - ts[k])
    end
    so
end

"""
    delta_pulse(nt, it0) -> Vector{Float32}

Generate a unit discrete impulse at time step `it0`.
"""
function delta_pulse(nt::Int, it0::Int)
    so = zeros(R, nt); so[it0] = 1; so
end

writecol(file, v) = open(f -> foreach(a -> println(f, a), v), file, "w")

# ---------------------------------------------------------------- time loop (agrid_evolution.f90 + output)
function timeloop!(p::Par, m::Mesh, dt::R, so::Vector{R}, gauss::Vector{R}, rho::Vector{R},
                   lam::Vector{R}, mu::Vector{R}, window_p::Vector{R}, window_s::Vector{R},
                   irx::Vector{Int}, boxn::Vector{Int}, boxt::Vector{Int}, fx, fz;
                   verbose::Bool = true)
    nop, not = m.nop, m.not; nr = length(irx); nrt = p.nt ÷ p.isamp
    w11 = zeros(R, nop); w12 = zeros(R, nop); w21 = zeros(R, nop); w22 = zeros(R, nop)
    w13 = zeros(R, not); w14 = zeros(R, not); w15 = zeros(R, not)
    w23 = zeros(R, not); w24 = zeros(R, not); w25 = zeros(R, not)
    hp = zeros(R, nop); ht = zeros(R, not); ht2 = zeros(R, not)
    seisx = zeros(R, nr * nrt); seisz = zeros(R, nr * nrt)
    l2m = lam .+ 2 .* mu
    ang = m.angle; sa = _sin(p.src_angle * R(pi) / 180); ca = _cos(p.src_angle * R(pi) / 180)
    rot = abs(ang) >= R(0.001)
    st = p.i_source_type; wt = p.i_wavelet_type
    mxx, mzz, mxz = p.mxx, p.mzz, p.mxz
    tl = time()
    @inbounds for it in 1:p.nt
        s = so[it]
        @. w11 = window_p * w11
        @. w12 = window_p * w12
        if st == 5
            @. w13 = w13 + mxx * gauss * s; @. w14 = w14 + mzz * gauss * s; @. w15 = w15 + mxz * gauss * s
        elseif st == 3
            @. w13 = w13 + gauss * s; @. w14 = w14 + gauss * s
        end
        # accelerations: v_x dot = (dsxx/dx + dsxz/dz)/rho, v_z dot = (dsxz/dx + dszz/dz)/rho
        pder21!(w21, w13, m, m.bn, R(1)); pder21!(hp, w15, m, m.cn, R(-1)); @. w21 = (w21 + hp) / rho * window_p
        pder21!(w22, w15, m, m.bn, R(1)); pder21!(hp, w14, m, m.cn, R(-1)); @. w22 = (w22 + hp) / rho * window_p
        if st == 1
            if rot && wt == 4
                @. w21 = w21 + (-gauss * s) * _sin(ang); @. w22 = w22 + (-gauss * s) * _cos(ang)
            else
                @. w21 = w21 + gauss * s
            end
        elseif st == 2
            if ang >= R(0.001) || (ang <= R(-0.001) && wt == 4)   # Fortran operator precedence kept
                @. w21 = w21 + (-gauss * s) * _sin(ang); @. w22 = w22 + (-gauss * s) * _cos(ang)
            else
                @. w22 = w22 - gauss * s
            end
        elseif st == 4
            @. w21 = w21 - sa * gauss * s; @. w22 = w22 - ca * gauss * s
        end
        @. w11 = w11 + w21 * dt
        @. w12 = w12 + w22 * dt
        # stresses
        pder12!(ht, w11, m, m.tb, true)          # -du/dx  (as in the Fortran)
        pder12!(ht2, w12, m, m.tcc, false)       #  dv/dz
        @. w23 = l2m * ht + lam * ht2
        @. w24 = l2m * ht2 + lam * ht
        pder12!(ht, w12, m, m.tb, true)          # -dv/dx
        pder12!(ht2, w11, m, m.tcc, false)       #  du/dz
        @. w25 = mu * ht + mu * ht2
        @. w13 = w13 + w23 * dt * window_s
        @. w14 = w14 + w24 * dt * window_s
        @. w15 = w15 + w25 * dt * window_s

        if it % p.isamp == 0
            k = it ÷ p.isamp
            for i in 1:nr
                seisx[(i-1)*nrt+k] = w11[irx[i]]; seisz[(i-1)*nrt+k] = -w12[irx[i]]
            end
        end
        if p.ssamp > 0 && it % p.ssamp == 0
            if p.snp_format == 2
                write(fx, w11[boxn], w12[boxn]); write(fz, w13[boxt], w14[boxt], w15[boxt])
            elseif p.snp_format == 1
                write(fx, w11); write(fz, w12)
            else
                for k in 1:nop; println(fx, w11[k]); println(fz, w12[k]); end
            end
        end
        if verbose && it % p.icheck == 0
            el = time() - tl
            @printf("    it %6d  max|v| %.3e   %.1f s elapsed, %.1f s predicted\n", it,
                    max(maximum(abs, w11), maximum(abs, w12)), el, el / it * p.nt)
            flush(stdout)
        end
    end
    seisx, seisz, time() - tl
end

# ---------------------------------------------------------------- main (agrid_main.f90)
"""
    run_agrid(p::Par; verbose=true) -> NamedTuple

Run a 2D P-SV simulation from parameter struct `p`, write the output files (`<seisfile>_x`,
`_z`, `_off`, `_src`, `_xp`, `_zp`, and optional snapshots), and return
`(t, seisx, seisz, dt, dts, irx, mesh, tloop)` where `seisx[r, j]` and `seisz[r, j]` are the
horizontal and vertical velocity seismograms of receiver `r` at time `t[j]`.
"""
function run_agrid(p::Par; verbose::Bool = true)
    verbose && println(" Grid Method Arbitrary Grid (Zhang & Liu 1999) - Julia port of agrid (F. Bethmann)")
    verbose && println(" threads: ", Threads.nthreads())
    tw = time()
    m = build_mesh(p)
    nop, not = m.nop, m.not
    nr = m.nrec ÷ p.irec; nrt = p.nt ÷ p.isamp
    verbose && @printf("    %d nodes, %d triangles, %d surface points, minlength %.4f m  (%.1f s)\n",
                       nop, not, m.nrec, m.minlength, time() - tw)

    # spatial source distribution
    onnodes = p.i_source_type < 3 || p.i_source_type == 4
    px = onnodes ? m.x : m.xs; pz = onnodes ? m.z : m.zs
    gauss = zeros(R, length(px))
    if p.alpha != 0
        for i in eachindex(px); gauss[i] = _exp(-1 / p.alpha^2 * ((px[i] - p.xso)^2 + (pz[i] - p.zso)^2)); end
    else
        gauss[argmin(sqrt.((px .- p.xso) .^ 2 .+ (pz .- p.zso) .^ 2))] = 1
    end
    # receivers: first node flagged 99, nr points in reverse order
    j99 = findfirst(==(R(99)), m.attr)
    irx = [j99 - 1 + (nr + 1 - i) * p.irec for i in 1:nr]
    if p.isamp < p.nt
        open(p.seisfile * "_off", "w") do f
            for i in irx; println(f, m.x[i] - p.xso, " ", m.z[i]); end
        end
    end
    if 0 <= p.ibound < 2
        wp0 = absorb_cerjan_1d(R(10), p.ibound, m.x, m.z)
        ws0 = absorb_cerjan_1d(R(10), p.ibound, m.xs, m.zs)
    else
        wp0 = zeros(R, nop); ws0 = zeros(R, not)
    end
    writecol(p.seisfile * "_xp", m.x); writecol(p.seisfile * "_zp", m.z)

    # model (agrid_model.f90)
    rho = zeros(R, nop); lam = zeros(R, not); mu = zeros(R, not)
    if p.model_type == 1 || p.model_type == 2
        rho .= p.rho0; mu .= p.rho0 * p.vs0^2; lam .= p.rho0 * p.vp0^2 .- 2 .* mu
        if p.model_type == 2
            mid = trunc(Int, (maximum(m.z) - minimum(m.z)) / 2)
            for i in 1:not
                if abs(m.zs[i] - mid) < R(100) / 2; lam[i] *= R(0.7); mu[i] *= R(0.7); end
            end
        end
    elseif p.model_type == 4
        a = Vector{R}(undef, 3 * not + nop)
        read!(p.model_file, a)
        vpt = a[1:not]; vst = a[not+1:2not]; rhot = a[2not+1:3not]; rho .= a[3not+1:end]
        mu .= rhot .* vst .^ 2; lam .= rhot .* vpt .^ 2 .- 2 .* mu
        verbose && println("    model from file: ", p.model_file, "  vp ", extrema(vpt), " vs ", extrema(vst))
    end

    # init (agrid_init.f90): dt from the stability criterion, rounded down to 2 digits
    rmin = minimum(rho)
    vpmax = maximum(sqrt.((lam .+ 2 .* mu) ./ rmin)); vsmax = maximum(sqrt.(mu ./ rmin))
    dt0 = p.fac * m.minlength / sqrt((R(5) / 3) * vpmax^2 + (R(1) / 3) * vsmax^2)
    ep = R(10)^(floor(Int, log10(dt0)) - 1)
    dt = floor(dt0 / ep) * ep
    verbose && println("    dt = ", dt, " s, stability factor ", sqrt((R(5) / 3) * vpmax^2 + (R(1) / 3) * vsmax^2) * dt / m.minlength)
    if (p.abs_side > 0 || p.abs_bottom > 0) && p.ibound < 2
        window_p = absorb_rate(p.abs_side, p.abs_bottom, p.abs_refl, vpmax, dt, p.ibound, m.x, m.z)
        window_s = absorb_rate(p.abs_side, p.abs_bottom, p.abs_refl, vpmax, dt, p.ibound, m.xs, m.zs)
    else
        window_p = wp0; window_s = ws0
    end
    if p.q_damp > 0
        window_p .*= _exp(-2 * R(pi) * p.q_fref / p.q_damp * dt)
        verbose && println("    attenuation: Q = ", p.q_damp, " at ", p.q_fref, " Hz")
    end
    t0 = p.f0 != 0 ? 1 / p.f0 : R(0)
    wt = p.i_wavelet_type
    so = wt in (0, 1, 2) ? ricker(dt, p.nt, p.f0, wt) :
         wt == 3 ? kuepper(dt, p.nt, t0) :
         wt == 4 ? delta_pulse(p.nt, p.it0) : read_stf(p.src_file, dt, p.nt)
    so ./= maximum(abs.(so))
    writecol(p.seisfile * "_src", so)

    boxn = Int[]; boxt = Int[]; fx = nothing; fz = nothing
    if p.ssamp > 0
        if p.snp_format == 2
            boxn = findall(i -> p.box_x1 <= m.x[i] <= p.box_x2 && p.box_z1 <= m.z[i] <= p.box_z2, 1:nop)
            boxt = findall(i -> p.box_x1 <= m.xs[i] <= p.box_x2 && p.box_z1 <= m.zs[i] <= p.box_z2, 1:not)
            open(p.seisfile * "_box_idx", "w") do f
                println(f, length(boxn), " ", length(boxt), " ", dt * p.ssamp)
                for k in boxn; println(f, k, " ", m.x[k], " ", m.z[k]); end
                for k in boxt; println(f, k, " ", m.xs[k], " ", m.zs[k], " ", lam[k], " ", mu[k]); end
            end
            fx = open(p.seisfile * "_box_v.f32", "w"); fz = open(p.seisfile * "_box_s.f32", "w")
        elseif p.snp_format == 1
            fx = open(p.seisfile * "_x_snp.f32", "w"); fz = open(p.seisfile * "_z_snp.f32", "w")
        else
            fx = open(p.seisfile * "_x_snp", "w"); fz = open(p.seisfile * "_z_snp", "w")
        end
    end

    if verbose
        println(" Starting time loop for ", p.nt, " time steps ...")
        flush(stdout)
    end
    seisx, seisz, tloop = timeloop!(p, m, dt, so, gauss, rho, lam, mu, window_p, window_s,
                                    irx, boxn, boxt, fx, fz; verbose)
    fx === nothing || (close(fx); close(fz))

    dts = dt * p.isamp; ang = m.angle
    vx_out = Vector{R}(undef, nr * nrt)
    vz_out = Vector{R}(undef, nr * nrt)
    for i in 1:nr*nrt
        sx = seisx[i]; sz = seisz[i]
        if p.seis_rot == 0
            vx_out[i] = -sx
            vz_out[i] = sz
        elseif abs(ang) < R(0.0001)
            vx_out[i] = sx
            vz_out[i] = sz
        else
            vx_out[i] = sx * _cos(ang) + sz * _sin(ang)
            vz_out[i] = -sx * _sin(ang) + sz * _cos(ang)
        end
    end
    for (c, arr) in (("_x", vx_out), ("_z", vz_out))
        open(p.seisfile * c, "w") do io
            println(io, nr); println(io, nrt); println(io, dts)
            for v in arr
                println(io, v)
            end
        end
    end
    verbose && @printf(" time loop %.1f s, total %.1f s\n", tloop, time() - tw)
    t = R[k * dts for k in 1:nrt]
    (; t,
       seisx = permutedims(reshape(vx_out, nrt, nr)),
       seisz = permutedims(reshape(vz_out, nrt, nr)),
       dt, dts, irx, mesh = m, tloop)
end

include("meshes2d.jl")

end # module
