"""
    rect_mesh2d(base; nx=41, nz=21)

Write a structured triangular mesh of a rectangle in the file layout agrid expects from
Triangle: `<base>.1.node`, `<base>.1.ele` and the input node file `<base>.node`.
Coordinates are in grid units (scaled by `dx` in `agridpar`), x = 1…nx, z = 0…nz-1, free
surface on top. The first nodes are the base (marker 10, left to right) followed by the
surface (marker 99, right to left, used as receivers), as in the agrid mesh generators.
Returns `(nnodes, ntriangles)`.
"""
function rect_mesh2d(base::AbstractString; nx::Int = 41, nz::Int = 21)
    # node numbering: bottom row, top row (reversed), then interior rows
    id = zeros(Int, nx, nz)
    order = Tuple{Int,Int,Int}[]
    for i in 1:nx; push!(order, (i, 1, 10)); end
    for i in nx:-1:1; push!(order, (i, nz, 99)); end
    for k in 2:nz-1, i in 1:nx; push!(order, (i, k, i == 1 || i == nx ? 1 : 0)); end
    for (n, (i, k, _)) in enumerate(order); id[i, k] = n; end
    open(base * ".1.node", "w") do f
        println(f, length(order), " 2 0 1")
        for (n, (i, k, a)) in enumerate(order)
            @printf(f, "%d %.4f %.4f %d\n", n, i, k - 1, a)
        end
    end
    open(base * ".node", "w") do f
        println(f, 2nx, " 2 0 1")
        for n in 1:2nx
            i, k, a = order[n]
            @printf(f, "%d %.4f %.4f %d\n", n, i, k - 1, a)
        end
    end
    ntri = 2 * (nx - 1) * (nz - 1)
    open(base * ".1.ele", "w") do f
        println(f, ntri, " 3 0")
        e = 0
        for k in 1:nz-1, i in 1:nx-1
            a, b, c, d = id[i, k], id[i+1, k], id[i+1, k+1], id[i, k+1]
            if isodd(i + k)          # alternate diagonals (isotropic pattern)
                e += 1; println(f, e, " ", a, " ", b, " ", c)
                e += 1; println(f, e, " ", a, " ", c, " ", d)
            else
                e += 1; println(f, e, " ", a, " ", b, " ", d)
                e += 1; println(f, e, " ", b, " ", c, " ", d)
            end
        end
    end
    length(order), ntri
end
