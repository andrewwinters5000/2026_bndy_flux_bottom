# Lagrange interpolation from the LGL nodes of each DG element onto a uniform grid of m×m points
using LinearAlgebra

function lgl_nodes(n)                       # n points, increasing in [-1, 1]
    N = n - 1; x = -cos.(pi .* (0:N) ./ N)
    for _ in 1:100                           # Newton on (1-x^2) P_N'(x) via Legendre recursion
        P = zeros(n, n)                      # P[k+1, i] = P_k(x_i)
        P[1, :] .= 1; P[2, :] .= x
        for k in 2:N; P[k+1, :] .= ((2k - 1) .* x .* P[k, :] .- (k - 1) .* P[k-1, :]) ./ k; end
        dx = (x .* P[n, :] .- P[n-1, :]) ./ (n .* P[n, :])
        x .-= dx; maximum(abs, dx) < 1e-15 && break
    end
    return x
end

function interp_matrix(xn, xu)               # barycentric Lagrange interpolation
    w = [1 / prod(xn[j] - xn[k] for k in eachindex(xn) if k != j) for j in eachindex(xn)]
    L = zeros(length(xu), length(xn))
    for (i, x) in enumerate(xu)
        k = findfirst(j -> abs(x - xn[j]) < 1e-14, eachindex(xn))
        if k !== nothing; L[i, k] = 1.0
        else; t = w ./ (x .- xn); L[i, :] .= t ./ sum(t); end
    end
    return L
end

# vals: vector ordered (i, j, element), i fastest; returns the same layout on the m×m uniform grid
function to_uniform(vals, n, ne, m)
    L = interp_matrix(lgl_nodes(n), collect(range(-1, 1, length = m)))
    V = reshape(vals, n, n, ne); out = Array{Float64}(undef, m, m, ne)
    for el in 1:ne; out[:, :, el] .= L * V[:, :, el] * L'; end
    return vec(out)
end

# triangles of the uniform grid and element boundary polylines
function uniform_faces(m, ne)
    F = Makie.GeometryBasics.TriangleFace{Int}[]
    for el in 1:ne, j in 1:m-1, i in 1:m-1
        k(i, j) = i + (j - 1) * m + (el - 1) * m * m
        push!(F, Makie.GeometryBasics.TriangleFace(k(i, j), k(i + 1, j), k(i + 1, j + 1)))
        push!(F, Makie.GeometryBasics.TriangleFace(k(i, j), k(i + 1, j + 1), k(i, j + 1)))
    end
    return F
end

function edge_paths(m, ne)
    paths = Vector{Vector{Int}}()
    for el in 1:ne
        k(i, j) = i + (j - 1) * m + (el - 1) * m * m
        append!(paths, [[k(i, 1) for i in 1:m], [k(m, j) for j in 1:m], [k(i, m) for i in m:-1:1], [k(1, j) for j in m:-1:1]])
    end
    return paths
end
