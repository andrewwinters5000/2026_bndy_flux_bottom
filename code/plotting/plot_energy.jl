# Energy history of the geostrophic adjustment (novel outflow flux), from run_geo_diagnostics.jl
# usage: julia --project=plotting plotting/plot_energy.jl [figure_dir]
using CairoMakie
include(joinpath(@__DIR__, "theme.jl"))
const D = joinpath(@__DIR__, "..", "out")
const OUT = length(ARGS) > 0 ? ARGS[1] : joinpath(@__DIR__, "..", "figures"); mkpath(OUT)

rd(f) = (d = [parse.(Float64, split(l)) for l in eachline(f)]; (first.(d), last.(d)))
to, eo = rd(joinpath(D, "geodiag_outflow_A0.5", "energy.dat"))

fig = Figure(size = (720, 400), fontsize = 16)
ax = Axis(fig[1, 1], xlabel = L"t", ylabel = L"\bar{\mathcal{E}}(t) - \bar{\mathcal{E}}(0)")
lines!(ax, to, eo .- eo[1], linewidth = 2, color = :royalblue)
xlims!(ax, 0, 100)
save(joinpath(OUT, "geo_bottom_energy.pdf"), fig)
