# Figures of the split island test (wetting and drying at an open boundary).
# usage: julia --project=plotting plotting/plot_island.jl [figure_dir]
using CairoMakie
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "interp.jl")); include(joinpath(@__DIR__, "..", "scripts", "island_io.jl"))

const OUT = joinpath(@__DIR__, "..", "out")
const FIG = length(ARGS) > 0 ? ARGS[1] : joinpath(@__DIR__, "..", "figures"); mkpath(FIG)

r, a, d = (read_island(joinpath(OUT, "island_$v")) for v in ("ref", "novel", "hll"))
m = 9; ne = size(r.X, 3); up(v) = to_uniform(vec(v), 5, ne, m); F = uniform_faces(m, ne)
pts = [Point2f(p) for p in zip(up(r.X), up(r.Y))]; bu = up(r.B)

const CR = (0.25, 0.6)

fig = Figure(size = (1080, 1030), fontsize = 20)
for (i, k) in enumerate((5, 10, 20)), (j, (q, l)) in enumerate(((r, "reference"), (a, "novel fluxes"), (d, "HLL")))
    ax = Axis(fig[i, j], aspect = DataAspect(), title = L"\text{%$l, } t = %$(k / 10)"); hidedecorations!(ax)
    h = up(q.h[k])
    mesh!(ax, pts, F, color = bu, colormap = [:burlywood, :saddlebrown], colorrange = (0.3, 1.0), shading = NoShading)
    mesh!(ax, pts, F, color = [h[p] > 5e-3 ? h[p] + bu[p] : NaN for p in eachindex(h)], colormap = :blues, colorrange = CR,
          nan_color = :transparent, highclip = :midnightblue, lowclip = :white, shading = NoShading)
    limits!(ax, -1, 1, -1, 1)
end

Colorbar(fig[1:3, 4], colormap = :blues, colorrange = CR, highclip = :midnightblue, lowclip = :white, label = L"\text{total water height } H \;\text{ (brown: } h < 0.005 \text{)}")
save(joinpath(FIG, "island_comparison.png"), fig, px_per_unit = 2)
dat = [parse.(Float64, split(l)) for l in eachline(joinpath(OUT, "island_error.dat")) if !startswith(l, "#")][4:end]
fig = Figure(size = (720, 420), fontsize = 16)
ax = Axis(fig[1, 1], yscale = log10, yticks = DECADES, xlabel = L"t", ylabel = L"\text{RMS of } h - h_{\mathrm{ref}} \text{ in } [-1,1]^2")
ylims!(ax, 1e-3, 3e-1)

for (c, col, st, l) in ((4, :gray40, :solid, "slip walls"), (3, :darkorange, :dashdot, "external state with HLL"), (2, :royalblue, :solid, "novel fluxes"))
    lines!(ax, getindex.(dat, 1), getindex.(dat, c), linewidth = 2, color = col, linestyle = st, label = l)
end

Legend(fig[2, 1], ax, orientation = :horizontal, framevisible = false); save(joinpath(FIG, "island_error.pdf"), fig); save(joinpath(FIG, "island_error.png"), fig)
