# RMS (quadrature weighted) difference of h to the reference in [-1,1]^2 -> out/island_error.dat
# usage: julia scripts/island_error.jl
include("island_io.jl"); using Printf

const OUT = joinpath(@__DIR__, "..", "out")
const VARIANTS = ("novel", "hll", "wall", "sealevel")

w = [1/10, 49/90, 32/45, 49/90, 1/10]; W = w .* w' ./ 4
r = read_island(joinpath(OUT, "island_ref"))
q = [read_island(joinpath(OUT, "island_$v")) for v in VARIANTS]

for a in q; @assert a.X ≈ r.X && a.Y ≈ r.Y; end
open(joinpath(OUT, "island_error.dat"), "w") do io
    println(io, "# t ", join(VARIANTS, " "))
    for k in 0:30
        println(io, k / 10, " ", join((@sprintf("%.4e", sqrt(sum(W .* (a.h[k] .- r.h[k]) .^ 2) / size(r.X, 3))) for a in q), " "))
    end
end

print(read(joinpath(OUT, "island_error.dat"), String))
