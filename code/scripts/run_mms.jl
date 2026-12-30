# Manufactured solution in the channel over a variable bottom: run one variant and write data.
#
# usage: julia --project=. scripts/run_mms.jl <variant> <regime> [outdir]
#   variant: novel  (novel boundary fluxes, entropy conservative (EC) interior)
#            hll    (HLL with linearized boundary states, HLL interior)
#            llf    (LLF with linearized boundary states, LLF interior)
#            hll_ec (HLL with linearized boundary states, EC interior)
#            llf_ec (LLF with linearized boundary states, EC interior)
#   regime:  sub (H0 = 5, A0 = 1) | super (H0 = 0.5, A0 = H0/5)
#   environment variables: CFL (default 0.9), H0SUPER (default 0.5)
#   default outdir: out/mms_<regime>_<variant>
include(joinpath(@__DIR__, "common.jl"))
const REPO = normpath(joinpath(@__DIR__, ".."))
variant, regime = ARGS[1], ARGS[2]
outdir = length(ARGS) >= 3 ? ARGS[3] : joinpath(REPO, "out", "mms_$(regime)_$(variant)")
mkpath(outdir)
const CODE = joinpath(REPO, "elixirs")
H0val = regime == "sub" ? 5.0 : parse(Float64, get(ENV, "H0SUPER", "0.5"))
A0val = regime == "sub" ? 1.0 : H0val / 5

trixi_include(joinpath(CODE, "elixir_shallowwater_novel_fluxes_with_bottom.jl");
              equations = ShallowWaterEquations2D(gravity = 9.81, H0 = H0val), A0 = A0val,
              mesh_file = joinpath(CODE, "mesh_swe_channel_wiggles.inp"),
              sol = nothing, analysis_interval = 10^8,
              save_solution = Trixi.TrivialCallback(), alive_callback = Trixi.TrivialCallback(),
              stepsize_callback = StepsizeCallback(cfl = parse(Float64, get(ENV, "CFL", "0.9"))))

# Supercritical outflow: everything from inside (fixed version; the bottom jump is zero)
function bc_supercritical_outflow_fixed(u_inner, normal_direction::AbstractVector, x, t,
                                        surface_flux_functions, equations::ShallowWaterEquations2D)
    _, nonconservative_flux_function = surface_flux_functions
    return Trixi.flux(u_inner, normal_direction, equations),
           nonconservative_flux_function(u_inner, u_inner, normal_direction, equations)
end

# Classic (linear analysis) boundary states sent into a Riemann solver
function make_classic(flux_fn)
    sub_out = function (u_inner, nd::AbstractVector, x, t, sff, equations::ShallowWaterEquations2D)
        _, ncf = sff
        u_b = initial_condition_moving_blob(x, t, equations)
        u_outer = SVector(u_b[1], u_inner[2], u_inner[3], u_inner[4])   # height outside, velocity inside
        return flux_fn(u_inner, u_outer, nd, equations), ncf(u_inner, u_outer, nd, equations)
    end
    sub_in = function (u_inner, nd::AbstractVector, x, t, sff, equations::ShallowWaterEquations2D)
        _, ncf = sff
        u_b = initial_condition_moving_blob(x, t, equations)
        v1_b, v2_b = velocity(u_b, equations)
        u_outer = SVector(u_inner[1], u_inner[1] * v1_b, u_inner[1] * v2_b, u_inner[4])  # velocity outside
        return flux_fn(u_inner, u_outer, nd, equations), ncf(u_inner, u_outer, nd, equations)
    end
    super_in = function (u_inner, nd::AbstractVector, x, t, sff, equations::ShallowWaterEquations2D)
        _, ncf = sff
        u_b = initial_condition_moving_blob(x, t, equations)
        u_outer = SVector(u_b[1], u_b[2], u_b[3], u_inner[4])            # everything outside
        return flux_fn(u_inner, u_outer, nd, equations), ncf(u_inner, u_outer, nd, equations)
    end
    return sub_in, sub_out, super_in
end

# Normal Froude number monitor at the open boundaries (wraps the boundary conditions)
const FR = Dict(:Bottom => [Inf, -Inf], :Top => [Inf, -Inf])
function monitored(bc, side)
    return function (u_inner, nd::AbstractVector, x, t, sff, equations::ShallowWaterEquations2D)
        h = waterheight(u_inner, equations); v1, v2 = velocity(u_inner, equations)
        frn = (v1 * nd[1] + v2 * nd[2]) / Trixi.norm(nd) / sqrt(equations.gravity * h)
        FR[side][1] = min(FR[side][1], frn); FR[side][2] = max(FR[side][2], frn)
        return bc(u_inner, nd, x, t, sff, equations)
    end
end

interior = Dict("novel" => flux_wintermeyer_etal, "hll" => flux_hll, "llf" => flux_lax_friedrichs,
                "hll_ec" => flux_wintermeyer_etal, "llf_ec" => flux_wintermeyer_etal)[variant]
if variant == "novel"
    bc_in  = regime == "sub" ? boundary_condition_subcritical_inflow_novel : boundary_condition_supercritical_inflow_novel
    bc_out = regime == "sub" ? boundary_condition_subcritical_outflow_novel : bc_supercritical_outflow_fixed
else
    fl = startswith(variant, "hll") ? flux_hll : flux_lax_friedrichs
    sub_in, sub_out, super_in = make_classic(fl)
    bc_in  = regime == "sub" ? sub_in : super_in
    bc_out = regime == "sub" ? sub_out : bc_supercritical_outflow_fixed
end

bcs = Dict(:Left => boundary_condition_slip_wall, :Right => boundary_condition_slip_wall,
           :Bottom => monitored(bc_in, :Bottom), :Top => monitored(bc_out, :Top))
solver = DGSEM(polydeg = 5, surface_flux = (interior, flux_nonconservative_wintermeyer_etal),
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                    boundary_conditions = bcs, source_terms = source_term_moving_blob)
ode = semidiscretize(semi, (0.0, 11.0))
write_coords(joinpath(outdir, "coords.bin"), semi)

# L2 error of the total water height against the manufactured solution
X = semi.cache.elements.node_coordinates
errs = NTuple{2,Float64}[]
function err_extra(u_ode, t)
    (isempty(errs) || t - errs[end][1] >= 0.05) || return
    u = Trixi.wrap_array_native(u_ode, semi); s = 0.0
    for el in axes(u, 4), j in axes(u, 3), i in axes(u, 2)
        ue = initial_condition_moving_blob(SVector(X[1, i, j, el], X[2, i, j, el]), t, equations)
        s += (u[1, i, j, el] - ue[1])^2
    end
    push!(errs, (t, sqrt(s / length(u[1, :, :, :]))))
end

snapio = open(joinpath(outdir, "snapshots.bin"), "w")
rec = Recorder([0.0, 2.0, 4.0, 4.1, 6.0, 8.0, 11.0], 1, snapio, NTuple{2,Float64}[],
               similar(ode.u0), 0.0, err_extra)
status = "completed"
try
    global sol = solve(ode, CarpenterKennedy2N54(williamson_condition = false); dt = 1.0,
                       adaptive = false, save_everystep = false, maxiters = 10^8,
                       callback = CallbackSet(stepsize_callback, recorder_callback(rec, semi)))
    sol.retcode == SciMLBase.ReturnCode.Success || (global status = "failed: $(sol.retcode)")
catch e
    global status = "crashed: $(typeof(e))"; showerror(stderr, e); println(stderr)
end

# always store the last valid state (for crashed runs this is the state just before the crash)
write_snapshot(snapio, rec.last_u, semi, rec.last_t); close(snapio)
open(joinpath(outdir, "energy.dat"), "w") do io; for (t, e) in rec.energy; println(io, t, " ", e); end; end
open(joinpath(outdir, "error.dat"), "w") do io; for (t, e) in errs; println(io, t, " ", e); end; end
summary = @sprintf("cfl=%s variant=%s regime=%s status=%s t_last=%.4f FrN_bottom=[%.3f, %.3f] FrN_top=[%.3f, %.3f] L2err_last=%.3e",
                   get(ENV, "CFL", "0.9"), variant, regime, status, rec.last_t, FR[:Bottom]..., FR[:Top]..., isempty(errs) ? NaN : errs[end][2])
println(summary); write(joinpath(outdir, "summary.txt"), summary * "\n")
