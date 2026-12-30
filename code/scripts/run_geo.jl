# Geostrophic adjustment over the sloping bottom: run one variant and store h, v1, v2 at
# t = 0, 1, ..., 100 at the nodes inside [-10,10]^2 (out/<dir>/fields.bin, coords.bin).
#
# usage: julia -t <threads> --project=. scripts/run_geo.jl <variant> [outdir]
#   variant: outflow (novel subcritical outflow flux on all boundaries)
#            switch  (pointwise switch between novel subcritical outflow/inflow on the sign of v_n)
#            classic (water height from the data, velocity from inside, HLL flux)
#            wall    (slip walls on all boundaries)
#            ref     (novel outflow flux on the large domain [-40,40]^2 with a 128x128 mesh)
#   environment variable FIXDT: fixed time step (default 0.01); FIXDT=0 uses the CFL = 0.5
#   time step of the elixir instead
#   default outdir: out/geo_<variant>
using Trixi, TrixiShallowWater, OrdinaryDiffEqLowStorageRK, Printf
const REPO = normpath(joinpath(@__DIR__, ".."))
variant = ARGS[1]
outdir = length(ARGS) >= 2 ? abspath(ARGS[2]) : joinpath(REPO, "out", "geo_$(variant)"); mkpath(outdir)
const FIXDT = parse(Float64, get(ENV, "FIXDT", "0.01"))
const CODE = joinpath(REPO, "elixirs")

src = read(joinpath(CODE, variant == "switch" ?
               "elixir_shallowwater_geostrophic_adjustment_nonlinear_bcs_with_bottom_switch.jl" :
               "elixir_shallowwater_geostrophic_adjustment_nonlinear_bcs_with_bottom.jl"), String)
# same bottom for every domain size (identical to the elixir on [-10,10]^2)
old = "B_MAX * (x[1] - coordinates_min[1]) / (coordinates_max[1] - coordinates_min[1])"
@assert occursin(old, src); src = replace(src, old => "B_MAX * (x[1] + 10.0) / 20.0")

if variant == "ref"
    for (o, n) in ("coordinates_min = (-10.0, -10.0)" => "coordinates_min = (-40.0, -40.0)",
                   "coordinates_max = (10.0, 10.0)" => "coordinates_max = (40.0, 40.0)",
                   "trees_per_dimension = (32, 32)" => "trees_per_dimension = (128, 128)")
        @assert occursin(o, src); global src = replace(src, o => n)
    end
end

if variant in ("wall", "classic")
    oldbc = "boundary_conditions = Dict(:x_neg => boundary_condition_subcritical_outflow_novel,\n                           :x_pos => boundary_condition_subcritical_outflow_novel,\n                           :y_neg => boundary_condition_subcritical_outflow_novel,\n                           :y_pos => boundary_condition_subcritical_outflow_novel)"
    @assert occursin(oldbc, src)
    newbc = variant == "wall" ? "boundary_conditions = Dict(k => boundary_condition_slip_wall for k in (:x_neg, :x_pos, :y_neg, :y_pos))" : """
# classic subcritical outflow: water height from the external data, velocity from inside, HLL flux
@inline function boundary_condition_classic_outflow(u_inner, normal_direction::AbstractVector, x, t,
                                                    surface_flux_functions, equations::ShallowWaterEquations2D)
    _, nonconservative_flux_function = surface_flux_functions
    u_boundary = initial_condition_geostrophic_adjustment(x, t, equations)
    u_outer = SVector(u_boundary[1], u_boundary[1] * u_inner[2] / u_inner[1],
                      u_boundary[1] * u_inner[3] / u_inner[1], u_inner[4])
    return flux_hll(u_inner, u_outer, normal_direction, equations),
           nonconservative_flux_function(u_inner, u_outer, normal_direction, equations)
end
boundary_conditions = Dict(k => boundary_condition_classic_outflow for k in (:x_neg, :x_pos, :y_neg, :y_pos))"""
    global src = replace(src, oldbc => newbc)
end

tmp = joinpath(outdir, "elixir.jl"); write(tmp, src)
trixi_include(tmp; sol = nothing, analysis_interval = 10^8,
              save_solution = Trixi.TrivialCallback(), alive_callback = Trixi.TrivialCallback())

X = semi.cache.elements.node_coordinates
xs = vec(X[1, :, :, :]); ys = vec(X[2, :, :, :])
mask = findall(i -> max(abs(xs[i]), abs(ys[i])) <= 10 + 1e-9, eachindex(xs))
u0 = Trixi.wrap_array_native(ode.u0, semi)
open(joinpath(outdir, "coords.bin"), "w") do io
    write(io, Int64(length(mask)), Int64(size(X, 2)), xs[mask], ys[mask], vec(u0[4, :, :, :])[mask])
end

snap_times = collect(0.0:1.0:100.0)
io = open(joinpath(outdir, "fields.bin"), "w")
next = Ref(1); maxmis = Ref(0.0)
function affect!(integrator)
    t = integrator.t
    while next[] <= length(snap_times) && t >= snap_times[next[]] - 1e-8
        u = Trixi.wrap_array_native(integrator.u, semi)
        h = vec(u[1, :, :, :])[mask]
        write(io, Float64(t), h, vec(u[2, :, :, :])[mask] ./ h, vec(u[3, :, :, :])[mask] ./ h); flush(io)
        maxmis[] = max(maxmis[], abs(t - snap_times[next[]])); next[] += 1
    end
    # shorten the next step so that the snapshot times are hit exactly
    if next[] <= length(snap_times)
        base = FIXDT > 0 ? FIXDT : get_proposed_dt(integrator)
        set_proposed_dt!(integrator, min(base, snap_times[next[]] - t))
    end
    u_modified!(integrator, false)
end

rec = DiscreteCallback((u, t, i) -> true, affect!, save_positions = (false, false))
cbs = FIXDT > 0 ? CallbackSet(rec) : CallbackSet(stepsize_callback, rec)
t0 = time()
sol = solve(ode, CarpenterKennedy2N54(williamson_condition = false); dt = FIXDT > 0 ? FIXDT : 1.0, adaptive = false,
            save_everystep = false, tstops = snap_times, maxiters = 10^9,
            callback = cbs)
close(io)
s = @sprintf("fixdt=%g variant=%s retcode=%s snapshots=%d max_time_mismatch=%.2e nodes_in_inner=%d threads=%d walltime=%.0fs",
             FIXDT, variant, sol.retcode, next[] - 1, maxmis[], length(mask), Threads.nthreads(), time() - t0)
println(s); write(joinpath(outdir, "summary.txt"), s * "\n")
