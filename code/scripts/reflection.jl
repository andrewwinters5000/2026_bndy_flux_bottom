using Printf
# RMS difference of h to the reference solution in [-10,10]^2 (element-interior nodes) for the
# variants outflow, switch, classic, and wall. Writes out/reflection.dat.
# usage: julia scripts/reflection.jl      (needs only Base Julia and Printf)
const D = joinpath(@__DIR__, "..", "out")

function read_geo(dir)
    c = open(joinpath(D, dir, "coords.bin")); M, n = read(c, Int64), read(c, Int64)
    x = Vector{Float64}(undef, M); y = similar(x); b = similar(x); read!(c, x); read!(c, y); read!(c, b); close(c)
    f = open(joinpath(D, dir, "fields.bin")); snaps = Dict{Int,Vector{Float64}}()
    while !eof(f)
        t = read(f, Float64); h = Vector{Float64}(undef, M)
        try; read!(f, h); catch; break; end
        skip(f, 2M * 8); snaps[round(Int, t)] = h
    end
    close(f); (; M, n, x, y, b, snaps)
end

r = read_geo("geo_ref")
onface(z) = abs(mod(z + 10, 0.625)) < 1e-8 || abs(mod(z + 10, 0.625) - 0.625) < 1e-8
key(x, y) = (round(Int, x * 1e7), round(Int, y * 1e7))
rindex = Dict(key(r.x[i], r.y[i]) => i for i in 1:r.M if !onface(r.x[i]) && !onface(r.y[i]))
res = Dict{String,Any}()

for v in ("outflow", "switch", "classic", "wall")
    d = read_geo("geo_$v")
    sidx = [i for i in 1:d.M if !onface(d.x[i]) && !onface(d.y[i])]; ridx = [rindex[key(d.x[i], d.y[i])] for i in sidx]
    ts = sort(collect(keys(d.snaps)))
    res[v] = [(t, sqrt(sum(abs2, d.snaps[t][sidx] .- r.snaps[t][ridx]) / length(sidx))) for t in ts]
    if v == "outflow"
        global amp = [(t, sqrt(sum(abs2, r.snaps[t][ridx] .+ r.b[ridx] .- 1) / length(ridx))) for t in sort(collect(keys(r.snaps)))]
    end
end

open(joinpath(D, "reflection.dat"), "w") do io
    println(io, "# t amp_ref rms(h-h_ref): outflow switch classic wall")
    for k in 1:101
        g(v) = k <= length(res[v]) ? @sprintf("%.4e", res[v][k][2]) : "NaN"
        println(io, amp[k][1], " ", @sprintf("%.4e", amp[k][2]), " ", g("outflow"), " ", g("switch"), " ", g("classic"), " ", g("wall"))
    end
end

for t in (3, 5, 8, 10, 12, 13, 15, 20, 30, 40, 55, 75, 100)
    g(v) = t + 1 <= length(res[v]) ? @sprintf("%.2e", res[v][t+1][2]) : "   --   "
    println("t=$(lpad(t,3)) amp=", @sprintf("%.2e", amp[t+1][2]), "  outflow=", g("outflow"), " switch=", g("switch"), " classic=", g("classic"), " wall=", g("wall"))
end
