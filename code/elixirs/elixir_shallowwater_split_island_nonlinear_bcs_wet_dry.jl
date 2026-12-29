# Wetting and drying at an open boundary with the novel boundary fluxes.
#
# Modified from `elixir_shallowwater_conical_island.jl` of TrixiShallowWater.jl. A water column
# collapses around a conical island in the middle of the domain. A second conical island is split
# by the open boundary x = 1, so that a moving shoreline crosses the open boundary.
using OrdinaryDiffEqSSPRK
using Trixi
using TrixiShallowWater

###############################################################################
# semidiscretization of the shallow water equations

equations = ShallowWaterEquations2D(gravity = 9.81, H0 = 1.4)

const H_STILL = 0.4        # still water level away from the column (measured from the datum b = 0)
const H_COLUMN = 1.4       # total water height of the column; H_COLUMN = H_STILL is a lake at rest
const DATUM_SHIFT = 0.0    # added to b and H; -0.4 measures all heights from the still water level
const B_REF = 0.0          # reference level used inside the boundary flux; needs B_REF <= b on the boundary

@inline function bottom_split_island(x)
    return max(0.1, 1 - 4 * sqrt(x[1]^2 + x[2]^2), 1 - 2 * sqrt((x[1] - 1)^2 + x[2]^2))
end

@inline function split_island_state(x, h_column, equations::ShallowWaterEquations2D)
    b = bottom_split_island(x)
    # column of water, smoothed by a logistic function
    H = H_STILL + (h_column - H_STILL) / (1 + exp(25 * (sqrt(x[1]^2 + x[2]^2) - 0.3)))
    # dry areas carry a tiny water height, see the original elixir
    H = max(H, b + equations.threshold_limiter)
    return SVector(H - b, 0.0, 0.0, b + DATUM_SHIFT)
end

@inline function initial_condition_split_island(x, t, equations::ShallowWaterEquations2D)
    return split_island_state(x, H_COLUMN, equations)
end

# External data: undisturbed lake at rest, dry on the island
@inline function boundary_data_split_island(x, t, equations::ShallowWaterEquations2D)
    return split_island_state(x, H_STILL, equations)
end

initial_condition = initial_condition_split_island

###############################################################################
# Novel boundary flux for all flow regimes in the compact form of the paper,
#   F* = F_n + 2 N^T M^{-T} S T I^- sqrt|Lambda| (sqrt|Lambda| W^- - G).
# It is identical to the explicit subcritical outflow, subcritical inflow and supercritical inflow
# fluxes, but has no division by the total water height, and |lambda^ext| is a true modulus such
# that the internal and external states may be in different regimes. The regime is selected
# pointwise from the internal eigenvalues.
#
# Returns the flux in the unit normal direction and the slack V^T(F* - F_n) + F^eps_n + G^T G of the
# entropy bound, which is nonnegative by construction.
@inline function novel_boundary_flux(u_inner, u_ext, n1, n2, equations::ShallowWaterEquations2D)
    g = equations.gravity
    h, hv1, hv2, b_inner = u_inner
    v1, v2 = hv1 / h, hv2 / h
    h_ext = u_ext[1]
    v1_ext, v2_ext = u_ext[2] / h_ext, u_ext[3] / h_ext

    # The bottom is continuous across the boundary, so only the internal value is used. It is
    # measured from B_REF; this changes the entropy only by the conserved quantity g * B_REF * h.
    b = b_inner - B_REF
    H, H_ext = h + b, h_ext + b

    c, c_ext = sqrt(g * h), sqrt(g * h_ext)
    v_n, v_t = v1 * n1 + v2 * n2, -v1 * n2 + v2 * n1
    v_n_ext, v_t_ext = v1_ext * n1 + v2_ext * n2, -v1_ext * n2 + v2_ext * n1

    # rationalized scaling, real for b >= -3h/2
    alfa = 2 / (1 + sqrt(3 + 2 * b / h))

    lambda = (v_n - c, v_n, v_n + c)
    lambda_ext = (v_n_ext - c_ext, v_n_ext, v_n_ext + c_ext)
    s = 1 / (2 * sqrt(g))
    W = (s * (alfa * g * H - c * v_n), s * sqrt(2) * c * v_t, s * (alfa * g * H + c * v_n))
    W_ext = (s * (alfa * g * H_ext - c_ext * v_n_ext), s * sqrt(2) * c_ext * v_t_ext,
             s * (alfa * g * H_ext + c_ext * v_n_ext))

    # penalty for the incoming characteristic variables only
    P = ntuple(Val(3)) do i
        lambda[i] < 0 ? abs(lambda[i]) * W[i] - sqrt(abs(lambda[i] * lambda_ext[i])) * W_ext[i] : zero(h)
    end
    GtG = sum(ntuple(i -> lambda[i] < 0 ? abs(lambda_ext[i]) * W_ext[i]^2 : zero(h), Val(3)))

    p1 = alfa * (P[1] + P[3]) / sqrt(g)
    p_n = 0.5 * v_n * p1 + c * (P[3] - P[1]) / sqrt(g)
    p_t = 0.5 * v_t * p1 + sqrt(2) * c * P[2] / sqrt(g)
    p2, p3 = n1 * p_n - n2 * p_t, n2 * p_n + n1 * p_t

    flux = SVector(h * v_n + p1,
                   h * v1 * v_n + 0.5 * g * h^2 * n1 + p2,
                   h * v2 * v_n + 0.5 * g * h^2 * n2 + p3,
                   zero(h))
    slack = (h * v_n * (0.5 * (v1^2 + v2^2) + g * H) + (g * H - 0.5 * (v1^2 + v2^2)) * p1 +
             v1 * p2 + v2 * p3 + GtG)
    return flux, slack
end

@inline function boundary_condition_novel(u_inner, normal_direction::AbstractVector, x, t,
                                          surface_flux_functions,
                                          equations::ShallowWaterEquations2D)
    s_hat = Trixi.norm(normal_direction)
    n1, n2 = normal_direction[1] / s_hat, normal_direction[2] / s_hat
    u_ext = boundary_data_split_island(x, t, equations)
    flux, _ = novel_boundary_flux(u_inner, u_ext, n1, n2, equations)
    # The nonconservative part vanishes because the bottom is continuous across the boundary
    return flux * s_hat, zero(u_inner)
end

boundary_condition = boundary_condition_novel

###############################################################################
# Get the DG approximation space

volume_flux = (flux_wintermeyer_etal, flux_nonconservative_wintermeyer_etal)
surface_flux = (FluxHydrostaticReconstruction(flux_hll_chen_noelle,
                                              hydrostatic_reconstruction_chen_noelle),
                flux_nonconservative_chen_noelle)

basis = LobattoLegendreBasis(4)
indicator_sc = IndicatorHennemannGassnerShallowWater(equations, basis,
                                                     alpha_max = 0.5,
                                                     alpha_min = 0.001,
                                                     alpha_smooth = true,
                                                     variable = waterheight_pressure)
volume_integral = VolumeIntegralShockCapturingHG(indicator_sc;
                                                 volume_flux_dg = volume_flux,
                                                 volume_flux_fv = surface_flux)
solver = DGSEM(basis, surface_flux, volume_integral)

###############################################################################
# Create the P4estMesh

coordinates_min = (-1.0, -1.0)
coordinates_max = (1.0, 1.0)
trees_per_dimension = (32, 32)
mesh = P4estMesh(trees_per_dimension, polydeg = 1, initial_refinement_level = 0,
                 coordinates_min = coordinates_min, coordinates_max = coordinates_max,
                 periodicity = false)

semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                    boundary_conditions = Dict(k => boundary_condition
                                                               for k in (:x_neg, :x_pos,
                                                                         :y_neg, :y_pos)))

###############################################################################
# ODE solver

tspan = (0.0, 3.0)
ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()
analysis_callback = AnalysisCallback(semi, interval = 1000)
alive_callback = AliveCallback(analysis_interval = 1000)
callbacks = CallbackSet(summary_callback, analysis_callback, alive_callback)

stage_limiter! = PositivityPreservingLimiterShallowWater(variables = (waterheight,))

###############################################################################
# run the simulation

sol = solve(ode, SSPRK43(; stage_limiter!);
            ode_default_options()..., callback = callbacks);
