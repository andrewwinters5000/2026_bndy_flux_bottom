# Split island test (wetting and drying at an open boundary): run one variant and store
# h, hv1, hv2 at t = 0, 0.1, ..., 3 at the nodes inside [-1,1]^2.
#
# usage: julia --project=. scripts/run_island.jl <variant> [cells per direction, default 32]
#   novel            novel boundary fluxes, regime selected pointwise
#   hll              external state imposed with the HLL flux and hydrostatic reconstruction
#   wall             slip walls
#   ref              novel fluxes on [-4,4]^2 with the same element size
#   rest, rest_wall  lake at rest, novel fluxes / slip walls
#   sealevel         heights measured from the still water level (b < 0), B_REF = min b in the flux
#   sealevel_noref   the same with B_REF = 0; stops when alpha becomes complex (expected)
#   curved, curved_hll, rest_curved
#                    novel / hll / lake at rest (novel) with the curved right boundary
#                    x = 1 + 0.1 sin(2 pi y), which still splits the second island (no reference)
# Run with ONE thread: with several threads the positivity limiter fails on Apple Silicon
# ("cfunction: closures are not supported on this platform").
using Trixi, TrixiShallowWater, OrdinaryDiffEqSSPRK, Printf

const REPO = normpath(joinpath(@__DIR__, ".."))
variant = ARGS[1]; ncells = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 32
outdir = joinpath(REPO, "out", "island_$(variant)" * (ncells == 32 ? "" : "_n$ncells")); mkpath(outdir)
src = read(joinpath(REPO, "elixirs", "elixir_shallowwater_split_island_nonlinear_bcs_wet_dry.jl"), String)

function swap!(old, new)
    @assert count(old, src) == 1 "pattern not found exactly once: $old"
    global src = replace(src, old => new)
end

ncells == 32 || swap!("trees_per_dimension = (32, 32)", "trees_per_dimension = ($ncells, $ncells)")
if variant == "ref"
    swap!("coordinates_min = (-1.0, -1.0)", "coordinates_min = (-4.0, -4.0)")
    swap!("coordinates_max = (1.0, 1.0)", "coordinates_max = (4.0, 4.0)")
    swap!("trees_per_dimension = ($ncells, $ncells)", "trees_per_dimension = ($(4ncells), $(4ncells))")
end

if occursin("curved", variant)
    swap!("mesh = P4estMesh(trees_per_dimension, polydeg = 1, initial_refinement_level = 0,\n                 coordinates_min = coordinates_min, coordinates_max = coordinates_max,",
          "mapping_curved(xi, eta) = SVector(xi + 0.05 * (1 + xi) * sinpi(2 * eta), eta)\n" *
          "mesh = P4estMesh(trees_per_dimension, polydeg = 4, initial_refinement_level = 0,\n                 mapping = mapping_curved,")
end

startswith(variant, "rest") && swap!("const H_COLUMN = 1.4", "const H_COLUMN = H_STILL")
startswith(variant, "sealevel") && swap!("const DATUM_SHIFT = 0.0", "const DATUM_SHIFT = -0.4")
variant == "sealevel" && swap!("const B_REF = 0.0", "const B_REF = -0.3")
bc = variant in ("hll", "curved_hll") ? "BoundaryConditionDirichlet(boundary_data_split_island)" :
     variant in ("wall", "rest_wall") ? "boundary_condition_slip_wall" : "boundary_condition_recorded"
swap!("boundary_condition = boundary_condition_novel", "boundary_condition = $bc")
swap!("\nsol = solve(", "\n#= sol = solve("); src *= "\n=#\n"
write(joinpath(outdir, "elixir.jl"), src)

# novel boundary condition that also records the regimes and the slack of the entropy bound
const REGIME = zeros(Int, 5)   # supercritical outflow, sub. outflow, sub. inflow, super. inflow, dry
const SLACK = Ref(Inf)

@inline function boundary_condition_recorded(u, normal, x, t, sf, equations)
    s = Trixi.norm(normal); n1, n2 = normal[1] / s, normal[2] / s
    _, slack = novel_boundary_flux(u, boundary_data_split_island(x, t, equations), n1, n2, equations)
    vn = (u[2] * n1 + u[3] * n2) / u[1]; c = sqrt(equations.gravity * u[1])
    REGIME[vn >= c ? 1 : vn >= 0 ? 2 : vn > -c ? 3 : 4] += 1
    u[1] < 1e-6 && (REGIME[5] += 1); SLACK[] = min(SLACK[], slack)
    return boundary_condition_novel(u, normal, x, t, sf, equations)
end
include(joinpath(outdir, "elixir.jl"))

X = semi.cache.elements.node_coordinates
els = [e for e in axes(X, 4) if variant != "ref" || maximum(abs, view(X, :, :, :, e)) <= 1 + 1e-9]
sort!(els, by = e -> (round(X[2, 3, 3, e], digits = 6), round(X[1, 3, 3, e], digits = 6)))
u0 = copy(Trixi.wrap_array_native(ode.u0, semi))
open(joinpath(outdir, "coords.bin"), "w") do io
    write(io, Int64(length(els)), X[1, :, :, els], X[2, :, :, els], u0[4, :, :, els])
end

fio = open(joinpath(outdir, "fields.bin"), "w")
snap_times = collect(0:0.1:3); next = Ref(1); t0 = time()
function record!(integrator)
    while next[] <= length(snap_times) && integrator.t >= snap_times[next[]] - 1e-10
        u = Trixi.wrap_array_native(integrator.u, semi)
        write(fio, Float64(snap_times[next[]]), u[1, :, :, els], u[2, :, :, els], u[3, :, :, els]); flush(fio)
        next[] += 1
    end
    u_modified!(integrator, false)
end

rec = DiscreteCallback((u, t, i) -> true, record!, save_positions = (false, false),
                       initialize = (c, u, t, i) -> record!(i))
status = try
    sol = solve(ode, SSPRK43(; stage_limiter!); ode_default_options()..., tstops = snap_times, callback = rec)
    u = Trixi.wrap_array_native(sol.u[end], semi)
    @sprintf("status=%s t=%.3f steps=%d max|h-h0|=%.2e", sol.retcode, sol.t[end], sol.stats.naccept,
             maximum(abs, view(u, 1, :, :, :) .- view(u0, 1, :, :, :)))
catch err
    "status=crashed after t=$(snap_times[next[] - 1]) ($(first(split(sprint(showerror, err), '\n'))))"
end

close(fio)
s = "variant=$variant cells=$ncells $status" * (bc == "boundary_condition_recorded" ?
    " regimes(sup.out,sub.out,sub.in,sup.in)=$(REGIME[1:4]) dry=$(REGIME[5]) min_slack=$(SLACK[])" : "") *
    " walltime=$(round(Int, time() - t0))s"
println(s); write(joinpath(outdir, "summary.txt"), s * "\n")
