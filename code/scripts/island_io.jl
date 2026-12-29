# read the output of run_island.jl; fields are (5, 5, element), snapshots are indexed by 10 t
function read_island(dir)
    X, Y, B = open(joinpath(dir, "coords.bin")) do io
        n = read(io, Int64); ntuple(_ -> read!(io, zeros(5, 5, n)), 3)
    end
    n = size(X, 3); h = Dict{Int,Array{Float64,3}}()
    open(joinpath(dir, "fields.bin")) do io
        while !eof(io)
            k = round(Int, 10 * read(io, Float64)); h[k] = read!(io, zeros(5, 5, n)); skip(io, 2 * 25n * 8)
        end
    end
    return (; X, Y, B, h)
end
