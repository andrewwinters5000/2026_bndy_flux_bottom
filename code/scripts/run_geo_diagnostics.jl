# Geostrophic adjustment over the sloping bottom with the CFL = 0.5 time step of the elixir:
# diagnostics over time (min h, max |v|, max Froude number, boundary node samples with v_n < 0)
# and the history of the domain averaged total energy (every 0.5 time units).
#
# usage: julia -t <threads> --project=. scripts/run_geo_diagnostics.jl <outflow|switch> [A0] [t_end]
#   A0 = 0 gives the lake at rest (well-balancedness check), default A0 = 0.5, t_end = 100
#   output: out/geodiag_<variant>_A<A0>/energy.dat, summary.txt
using Trixi, OrdinaryDiffEqLowStorageRK, TrixiShallowWater, Printf
const REPO = normpath(joinpath(@__DIR__, ".."))

variant = ARGS[1]
a0 = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.5
tend = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 100.0
outdir = joinpath(REPO, "out", "geodiag_$(variant)_A$(a0)"); mkpath(outdir)
elixir = joinpath(REPO, "elixirs", variant == "switch" ?
                  "elixir_shallowwater_geostrophic_adjustment_nonlinear_bcs_with_bottom_switch.jl" :
                  "elixir_shallowwater_geostrophic_adjustment_nonlinear_bcs_with_bottom.jl")

src = read(elixir, String)
@assert occursin("const A_0 = 0.5", src)
src = replace(src, "const A_0 = 0.5" => "const A_0 = $a0")
tmp = joinpath(outdir, "elixir.jl"); write(tmp, src)
trixi_include(tmp; tspan = (0.0, tend), sol = nothing, analysis_interval = 10^8,
              save_solution = Trixi.TrivialCallback(), alive_callback = Trixi.TrivialCallback())

stats = Dict(:minh => Inf, :maxFr => 0.0, :maxv => 0.0, :nb => 0, :nneg => 0, :minvn => 0.0)
X = semi.cache.elements.node_coordinates
function diag!(u_ode)
    u = Trixi.wrap_array_native(u_ode, semi)
    for el in axes(u, 4), j in axes(u, 3), i in axes(u, 2)
        h = u[1, i, j, el]; v1 = u[2, i, j, el] / h; v2 = u[3, i, j, el] / h
        stats[:minh] = min(stats[:minh], h)
        stats[:maxv] = max(stats[:maxv], hypot(v1, v2))
        stats[:maxFr] = max(stats[:maxFr], hypot(v1, v2) / sqrt(equations.gravity * h))
        x, y = X[1, i, j, el], X[2, i, j, el]
        for (onb, vn) in ((isapprox(x, 10.0; atol = 1e-10), v1), (isapprox(x, -10.0; atol = 1e-10), -v1),
                          (isapprox(y, 10.0; atol = 1e-10), v2), (isapprox(y, -10.0; atol = 1e-10), -v2))
            onb || continue
            stats[:nb] += 1
            if vn < 0
                stats[:nneg] += 1; stats[:minvn] = min(stats[:minvn], vn)
            end
        end
    end
end

energy_hist = Tuple{Float64,Float64}[]
function diag_affect!(i)
    diag!(i.u)
    if isempty(energy_hist) || i.t - energy_hist[end][1] >= 0.5
        push!(energy_hist, (i.t, Trixi.integrate(energy_total, i.u, semi)))   # domain averaged
    end
    u_modified!(i, false)
end

diag_cb = DiscreteCallback((u, t, i) -> true, diag_affect!, save_positions = (false, false))
u0 = copy(ode.u0)
sol = solve(ode, CarpenterKennedy2N54(williamson_condition = false); dt = 1.0, adaptive = false,
            save_everystep = false, callback = CallbackSet(stepsize_callback, diag_cb))
open(joinpath(outdir, "energy.dat"), "w") do io
    for (t, e) in energy_hist; println(io, t, " ", e); end
end

s = @sprintf("""variant=%s A0=%g retcode=%s t_final=%.4f
min h = %.6f  max |v| = %.6f  max Fr = %.6f
boundary node samples with v_n < 0: %d / %d  (most negative v_n = %.6f)
max |u(t_end) - u0| = %.4e
energy: E(0) = %.6f  E(end) = %.6f""",
             variant, a0, sol.retcode, sol.t[end], stats[:minh], stats[:maxv], stats[:maxFr],
             stats[:nneg], stats[:nb], stats[:minvn], maximum(abs, sol.u[end] .- u0),
             energy_hist[1][2], energy_hist[end][2])
println(s); write(joinpath(outdir, "summary.txt"), s * "\n")
