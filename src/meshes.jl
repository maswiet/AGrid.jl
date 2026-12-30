# Simple structured meshes in the file formats of Triangle (2D) and TetGen (3D), for tests,
# examples and convergence studies. Real applications use meshes from Triangle or TetGen.

"""
    box_mesh3d(name; x=(-1200,1200), y=(-1200,1200), zbot=-1200, h=20, layer=0)

Write `<name>.node` and `<name>.ele` (TetGen format) for a box with its free surface at z = 0.
Each cube of the lattice is split into six tetrahedra (Kuhn split). Node marker 1 = top surface,
2 = other boundary, 0 = interior. With `layer > 0` elements whose centroid lies deeper than
`layer` get region 2, the others region 1. Returns `(nnodes, ntets)`.
"""
function box_mesh3d(name::AbstractString; x = (-1200.0, 1200.0), y = (-1200.0, 1200.0),
                    zbot = -1200.0, h = 20.0, layer = 0.0)
    nx = round(Int, (x[2] - x[1]) / h) + 1
    ny = round(Int, (y[2] - y[1]) / h) + 1
    nz = round(Int, -zbot / h) + 1
    xs = range(x[1], x[2], length = nx); ys = range(y[1], y[2], length = ny)
    zs = range(zbot, 0.0, length = nz)
    nid(i, j, k) = ((i - 1) * ny + (j - 1)) * nz + k
    tol = 1e-6h
    open(name * ".node", "w") do f
        println(f, nx * ny * nz, " 3 0 1")
        for i in 1:nx, j in 1:ny, k in 1:nz
            px, py, pz = xs[i], ys[j], zs[k]
            bm = abs(pz) < tol ? 1 :
                 (i == 1 || i == nx || j == 1 || j == ny || k == 1) ? 2 : 0
            @printf(f, "%d %.4f %.4f %.4f %d\n", nid(i, j, k), px, py, pz, bm)
        end
    end
    perms = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
    ntet = 6 * (nx - 1) * (ny - 1) * (nz - 1)
    open(name * ".ele", "w") do f
        println(f, ntet, " 4 1")
        e = 0
        for p in perms, i in 1:nx-1, j in 1:ny-1, k in 1:nz-1
            c = [0, 0, 0]; corners = Int[nid(i, j, k)]
            for a in p
                c[a] += 1
                push!(corners, nid(i + c[1], j + c[2], k + c[3]))
            end
            # centroid depth from the vertical lattice offsets of the four corners
            ks = (0, sum(p[1:1] .== 3), sum(p[1:2] .== 3), 1)
            zc = sum(zs[k+kk] for kk in ks) / 4
            reg = (layer > 0 && zc < -layer) ? 2 : 1
            e += 1
            println(f, e, " ", corners[1], " ", corners[2], " ", corners[3], " ", corners[4], " ", reg)
        end
    end
    nx * ny * nz, ntet
end
