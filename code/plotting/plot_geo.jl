using CairoMakie, Printf
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "interp.jl"))
const MU = 17   # uniform points per direction and element for visualization
# Figures of the geostrophic adjustment test (snapshots, comparison at t = 15, 20, reflection plot).
# usage: julia --project=plotting plotting/plot_geo.jl [figure_dir]
const OUT = length(ARGS) > 0 ? ARGS[1] : joinpath(@__DIR__, "..", "figures"); mkpath(OUT)
const D = joinpath(@__DIR__, "..", "out")
const CMAP = cgrad(["#eaf5fb", "#a9c3d3", "#55697f", "#26314a", "#2a211c", "#7d705f",
                    "#e7e2c8", "#f7e08a", "#f0a12a", "#c4520f", "#6e0d12"])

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

d = read_geo("geo_outflow"); n = d.n; ne = d.M ÷ (n * n)
up(v) = to_uniform(v, n, ne, MU)
xu, yu = up(d.x), up(d.y); bu = up(d.b)
pts = [Point2f(xu[i], yu[i]) for i in eachindex(xu)]
F = uniform_faces(MU, ne)
grid = vcat([[Point2f(-10 + 0.625m, -10), Point2f(-10 + 0.625m, 10), Point2f(-10, -10 + 0.625m), Point2f(10, -10 + 0.625m)] for m in 0:32]...)

function field(file, val, crange; label = L"\text{total water height } H", fmt = "{:.2f}")
    fig = Figure(size = (660, 640), fontsize = 18, figure_padding = 2)
    ax = Axis(fig[2, 1], aspect = DataAspect()); hidedecorations!(ax); hidespines!(ax)
    mesh!(ax, pts, F, color = clamp.(up(val), crange...), colormap = CMAP, colorrange = crange, shading = NoShading)
    linesegments!(ax, grid, color = (:paleturquoise, 0.8), linewidth = 0.5)
    Colorbar(fig[1, 1], colormap = CMAP, colorrange = crange, vertical = false, flipaxis = true, label = label,
             width = Relative(0.6), ticks = LinearTicks(5), tickformat = fmt)
    rowgap!(fig.layout, 4); limits!(ax, -10, 10, -10, 10)
    save(file, fig, px_per_unit = 2)
end

# novel outflow flux on all boundaries at four times
for t in (25, 50, 75, 100)
    field(joinpath(OUT, "geo_novel_t$(t).png"), d.snaps[t] .+ d.b, (0.99, 1.16))
end

# comparison at t = 20: reference (restricted to [-10,10]^2), novel, slip wall
r = read_geo("geo_ref"); w = read_geo("geo_wall")
key(x, y) = (round(Int, x * 1e7), round(Int, y * 1e7))
rmap = Dict(key(r.x[i], r.y[i]) => i for i in 1:r.M)
ridx = [rmap[key(d.x[i], d.y[i])] for i in 1:d.M]
for t in (15, 20)
    field(joinpath(OUT, "geo_cmp_ref_t$(t).png"), r.snaps[t][ridx] .+ d.b, (0.99, 1.07))
    field(joinpath(OUT, "geo_cmp_novel_t$(t).png"), d.snaps[t] .+ d.b, (0.99, 1.07))
    field(joinpath(OUT, "geo_cmp_wall_t$(t).png"), w.snaps[t] .+ d.b, (0.99, 1.07))
end

# RMS difference to the reference
dat = [parse.(Float64, split(l)) for l in eachline(joinpath(D, "reflection.dat")) if !startswith(l, "#")]
t = getindex.(dat, 1)
fig = Figure(size = (720, 380), fontsize = 16)
ax = Axis(fig[1, 1], yscale = log10, yticks = DECADES, xlabel = L"t", ylabel = L"\text{RMS of } h - h_{\mathrm{ref}} \text{ in } [-10,10]^2")
lines!(ax, t, getindex.(dat, 6), linewidth = 2, color = :gray40, label = "slip walls (fully reflecting)")
cl = getindex.(dat, 5); m = .!isnan.(cl)
lines!(ax, t[m], cl[m], linewidth = 2, color = :darkorange, linestyle = :dashdot, label = "classic outflow (HLL), crashed")
scatter!(ax, [t[m][end]], [cl[m][end]], marker = :xcross, markersize = 14, color = :black)
lines!(ax, t, getindex.(dat, 3), linewidth = 2, color = :royalblue, label = "novel outflow flux")
vlines!(ax, [55.0], color = :black, linestyle = :dot)
xlims!(ax, 0, 100); ylims!(ax, 1e-5, 1e-1)
axislegend(ax, position = :rb, labelsize = 13)
save(joinpath(OUT, "geo_reflection.pdf"), fig)
