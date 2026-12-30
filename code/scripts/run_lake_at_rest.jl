# Lake at rest over the sloping bottom (A_0 = 0 in the geostrophic adjustment, t = 10, CFL = 0.5):
# maximum and L2 errors per variable for
#   novel          novel subcritical outflow flux on all boundaries (the run in the paper)
#   wall           slip walls on all boundaries
#   exact_metrics  as novel, but with the exact metric terms of the Cartesian mesh
# The P4estMesh is treated as a general curvilinear mesh: its metric terms are computed by
# differentiating the node coordinates and therefore contain round-off errors, which dominate
# the errors of the first two runs.
#
# usage: julia -t <threads> --project=. scripts/run_lake_at_rest.jl
#   output: out/lake_at_rest/errors.txt
using Trixi, OrdinaryDiffEqLowStorageRK, TrixiShallowWater, Printf
const REPO = normpath(joinpath(@__DIR__, ".."))
outdir = joinpath(REPO, "out", "lake_at_rest"); mkpath(outdir)
src = read(joinpath(REPO, "elixirs", "elixir_shallowwater_geostrophic_adjustment_nonlinear_bcs_with_bottom.jl"), String)
novel_bc = "=> boundary_condition_subcritical_outflow_novel"
@assert occursin("const A_0 = 0.5", src) && occursin(novel_bc, src)
src = replace(src, "const A_0 = 0.5" => "const A_0 = 0.0")

lines = ["# variant  metric_error  Linf(h)  Linf(hv1)  Linf(hv2)  L2(h)  L2(hv1)  L2(hv2)   (L2 errors are domain averaged)"]
for variant in ("novel", "wall", "exact_metrics")
    tmp = joinpath(outdir, "elixir_$variant.jl")
    write(tmp, variant == "wall" ? replace(src, novel_bc => "=> boundary_condition_slip_wall") : src)
    trixi_include(tmp; tspan = (0.0, 10.0), sol = nothing, analysis_interval = 10^8,
                  save_solution = Trixi.TrivialCallback(), alive_callback = Trixi.TrivialCallback(),
                  analysis_callback = Trixi.TrivialCallback())
    elements = semi.cache.elements
    # square elements of size 20/32: the scaled contravariant vectors are a * I and J = a^2
    a = 20 / 32 / 2
    exact = [a 0.0; 0.0 a]
    Ja = elements.contravariant_vectors
    if variant == "exact_metrics"
        for i in 1:2, d in 1:2
            Ja[d, i, :, :, :] .= exact[d, i]
        end
        elements.inverse_jacobian .= 1 / a^2
    end
    metric_error = maximum(maximum(abs, Ja[d, i, :, :, :] .- exact[d, i]) for d in 1:2, i in 1:2)
    u0 = copy(ode.u0)
    sol = solve(ode, CarpenterKennedy2N54(williamson_condition = false); dt = 1.0, adaptive = false,
                save_everystep = false, callback = stepsize_callback)
    diff = Trixi.wrap_array_native(sol.u[end] .- u0, semi)
    linf = [maximum(abs, view(diff, v, :, :, :)) for v in 1:3]
    l2 = sqrt.(Trixi.integrate((u, equations) -> Trixi.SVector(u[1]^2, u[2]^2, u[3]^2), sol.u[end] .- u0, semi))
    push!(lines, @sprintf("%-13s  %.1e  %.1e  %.1e  %.1e  %.1e  %.1e  %.1e", variant, metric_error, linf..., l2...))
end

foreach(println, lines)
write(joinpath(outdir, "errors.txt"), join(lines, "\n") * "\n")
