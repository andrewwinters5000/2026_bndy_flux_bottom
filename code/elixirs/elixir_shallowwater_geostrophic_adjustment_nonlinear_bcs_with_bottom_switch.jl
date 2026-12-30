
using OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# semidiscretization of the shallow water equations with Coriolis source term
# over a planar (sloping) bottom topography

equations = ShallowWaterEquations2D(gravity = 1.0)

# Physical domain (also used to define the bottom slope)
coordinates_min = (-10.0, -10.0)
coordinates_max = (10.0, 10.0)

# Parameters of the test case
const H_BACKGROUND = 1.0  # background total water height H = h + b (lake-at-rest level)
const B_MAX = 0.2         # bottom rises linearly in x from 0 at x = -10 to B_MAX at x = 10
const A_0 = 0.5           # amplitude of the elliptical perturbation; set A_0 = 0.0 to run a
                          # lake at rest test (well-balancedness incl. the open boundaries)

# Planar bottom topography that only varies in the x-direction. So it is constant along the
# boundaries x = ±10 and varies linearly along the boundaries y = ±10.
# With H_BACKGROUND = 1 and B_MAX = 0.2 the water height stays in 0.8 <= h <= 1.25, i.e., the
# flow remains fully wet and (with velocities from the adjustment of order 0.1) subcritical.
@inline function bottom_topography(x)
    return B_MAX * (x[1] - coordinates_min[1]) / (coordinates_max[1] - coordinates_min[1])
end

# Initial condition for a geostrophic adjustment test with an elliptical mass imbalance.
# OBS! The perturbation is put on the total water height H = h + b and not on h. Otherwise the
# sloping bottom itself would launch gravity waves at t = 0.
function initial_condition_geostrophic_adjustment(x, t, equations::ShallowWaterEquations2D)
    # Parameters of the initial perturbation
    r_e = 0.1    # edge width
    r_i = 1.0    # radius
    lambda = 2.5 # aspect ratio

    H = H_BACKGROUND +
        A_0 / 2 * (1 - tanh((sqrt((sqrt(lambda) * x[1])^2 + (x[2] / sqrt(lambda))^2) - r_i) / r_e))
    v1 = 0.0
    v2 = 0.0
    b = bottom_topography(x)

    return prim2cons(SVector(H, v1, v2, b), equations)
end

initial_condition = initial_condition_geostrophic_adjustment

"""
    source_terms_coriolis(u, x, t, equations::ShallowWaterEquations2D)

This source term can used to account for the Coriolis forces in the [`ShallowWaterEquations2D`](@ref).
The Coriolis parameter `f` is computed with a beta-plane approximation (f ≈ f0 + beta * x[2]), where
`f` is approximated by the first two terms of its Taylor expansion around x[2] = 0.
"""
@inline function source_terms_coriolis(u, x, t, equations::ShallowWaterEquations2D)
    # Compute the Coriolis parameter with a beta-plane approximation
    beta = 0.0
    f0 = 1.0

    f = f0 + beta * x[2]
    return SVector(0, f * u[3], -f * u[2], 0)
end

# Novel boundary flux for subcritical outflow with a nonconstant bottom topography.
@inline function boundary_condition_subcritical_outflow_novel(u_inner, normal_direction::AbstractVector,
                                                              x, t,
                                                              surface_flux_functions,
                                                              equations::ShallowWaterEquations2D)
    _, nonconservative_flux_function = surface_flux_functions
    # Use the `normal_vector` to match how derived
    s_hat = Trixi.norm(normal_direction)
    # Normalize the vector without using `normalize` since we need to multiply by the `s_hat` later
    normal = normal_direction / s_hat

    # Pull the gravity constant and compute some convenience constants
    g = equations.gravity
    s2g = 1 / (2 * g)
    s4g = 1 / (4 * g)

    # Get the boundary data. Far from the perturbation this is the lake at rest state
    # H_ext = H_BACKGROUND with zero velocity over the local bottom.
    u_boundary = initial_condition_geostrophic_adjustment(x, t, equations)
    h_ext = waterheight(u_boundary, equations)
    u_ext, v_ext = velocity(u_boundary, equations)

    # Compute wave speed and normal velocity
    c_ext = sqrt(g * h_ext)
    u_n_ext = u_ext * normal[1] + v_ext * normal[2]

    # Extract the internal data
    # OBS! We assume that the bottom point value is the same on the left and right.
    # Thus, we only use the internal value.
    h = waterheight(u_inner, equations)
    u, v = velocity(u_inner, equations)
    b = u_inner[4]

    c = sqrt(g * h)
    u_n = u * normal[1] + v * normal[2]

    # Scaling variable, rationalized form of the positive root alfa = h (-1 + sqrt(3 + 2b/h)) / (h+b)
    alfa = 2 / (1 + sqrt(3 + 2 * b / h))

    # Geometric mean of the water height and the eigenvalue
    h_geom = sqrt(h * h_ext)
    lambda1_geom = sqrt((c - u_n) * (c_ext - u_n_ext))

    # Compute numerical flux components
    f1 = (0.5 * alfa * h * u_n + (1 - alfa) * h * c + alfa * c * u_n^2 * s2g
          - 0.5 * lambda1_geom * alfa^2 * (h_ext + b)
          + lambda1_geom * alfa * c_ext * u_n_ext * s2g)

    f2 = ((0.25 * alfa + 0.5) * h * u * u_n + 0.5 * (1 - alfa) * h * u * c + alfa * c * u * u_n^2 * s4g
          + 0.5 * (1 - alfa) * g * h^2 * normal[1] + 0.5 * h * u_n * ((1 + alfa) * c - u_n) * normal[1]
          - 0.5 * alfa * c * b * (c - u_n) * normal[1]
          - 0.25 * lambda1_geom * alfa^2 * u * (h_ext + b)
          + lambda1_geom * alfa * c_ext * u * u_n_ext * s4g
          + 0.5 * lambda1_geom * alfa * c * (h_ext + b) * normal[1]
          - 0.5 * lambda1_geom * h_geom * u_n_ext * normal[1])

    f3 = ((0.25 * alfa + 0.5) * h * v * u_n + 0.5 * (1 - alfa) * h * v * c + alfa * c * v * u_n^2 * s4g
          + 0.5 * (1 - alfa) * g * h^2 * normal[2] + 0.5 * h * u_n * ((1 + alfa) * c - u_n) * normal[2]
          - 0.5 * alfa * c * b * (c - u_n) * normal[2]
          - 0.25 * lambda1_geom * alfa^2 * v * (h_ext + b)
          + lambda1_geom * alfa * c_ext * v * u_n_ext * s4g
          + 0.5 * lambda1_geom * alfa * c * (h_ext + b) * normal[2]
          - 0.5 * lambda1_geom * h_geom * u_n_ext * normal[2])

    # Compute the nonconservative piece; zero because the bottom is continuous
    # across the physical boundary
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary, normal_direction,
                                                 equations)

    # Return the novel version of the flux
    return SVector(f1, f2, f3, zero(eltype(u_inner))) * s_hat, noncons_flux
end

# Novel boundary flux for subcritical inflow with a nonconstant bottom topography.
@inline function boundary_condition_subcritical_inflow_novel(u_inner, normal_direction::AbstractVector,
                                                             x, t,
                                                             surface_flux_functions,
                                                             equations::ShallowWaterEquations2D)
    _, nonconservative_flux_function = surface_flux_functions
    # Use the `normal_vector` to match how derived
    s_hat = Trixi.norm(normal_direction)
    # Normalize the vector without using `normalize` since we need to multiply by the `s_hat` later
    normal = normal_direction / s_hat

    # Pull the gravity constant and compute some convenience constants
    g = equations.gravity
    s2g = 1 / (2 * g)
    s4g = 1 / (4 * g)

    # Get the boundary data
    u_boundary = initial_condition_geostrophic_adjustment(x, t, equations)
    h_ext = waterheight(u_boundary, equations)
    u_ext, v_ext = velocity(u_boundary, equations)

    # Compute wave speed as well as normal and tangential velocities
    c_ext = sqrt(g * h_ext)
    u_n_ext = u_ext * normal[1] + v_ext * normal[2]
    u_t_ext = -u_ext * normal[2] + v_ext * normal[1]

    # Extract the internal data
    # OBS! We assume that the bottom point value is the same on the left and right.
    # Thus, we only use the internal value.
    h = waterheight(u_inner, equations)
    u, v = velocity(u_inner, equations)
    b = u_inner[4]

    c = sqrt(g * h)
    u_n = u * normal[1] + v * normal[2]

    # Scaling variable, rationalized form of the positive root alfa = h (-1 + sqrt(3 + 2b/h)) / (h+b)
    alfa = 2 / (1 + sqrt(3 + 2 * b / h))

    # Geometric mean of the water height and the eigenvalues
    h_geom = sqrt(h * h_ext)
    lambda1_geom = sqrt((abs(u_n) + c) * (abs(u_n_ext) + c_ext))
    lambda2_geom = sqrt(abs(u_n) * abs(u_n_ext))

    # Compute numerical flux components
    f1 = (0.5 * alfa * h * u_n + (1 - alfa) * h * c + alfa * c * u_n^2 * s2g
          - 0.5 * lambda1_geom * alfa^2 * (h_ext + b)
          + lambda1_geom * alfa * c_ext * u_n_ext * s2g)

    f2 = ((0.25 * alfa - 0.5) * h * u * u_n + 0.5 * (1 - alfa) * h * u * c + alfa * c * u * u_n^2 * s4g
          + 0.5 * (1 - alfa) * g * h^2 * normal[1] + 0.5 * h * u_n * ((1 + alfa) * c + u_n) * normal[1]
          - 0.5 * alfa * c * b * (c - u_n) * normal[1]
          - 0.25 * lambda1_geom * alfa^2 * u * (h_ext + b)
          + lambda1_geom * alfa * c_ext * u * u_n_ext * s4g
          + 0.5 * lambda1_geom * alfa * c * (h_ext + b) * normal[1]
          - 0.5 * lambda1_geom * h_geom * u_n_ext * normal[1]
          + lambda2_geom * h_geom * u_t_ext * normal[2])

    f3 = ((0.25 * alfa - 0.5) * h * v * u_n + 0.5 * (1 - alfa) * h * v * c + alfa * c * v * u_n^2 * s4g
          + 0.5 * (1 - alfa) * g * h^2 * normal[2] + 0.5 * h * u_n * ((1 + alfa) * c + u_n) * normal[2]
          - 0.5 * alfa * c * b * (c - u_n) * normal[2]
          - 0.25 * lambda1_geom * alfa^2 * v * (h_ext + b)
          + lambda1_geom * alfa * c_ext * v * u_n_ext * s4g
          + 0.5 * lambda1_geom * alfa * c * (h_ext + b) * normal[2]
          - 0.5 * lambda1_geom * h_geom * u_n_ext * normal[2]
          - lambda2_geom * h_geom * u_t_ext * normal[1])

    # Compute the nonconservative piece; zero because the bottom is continuous
    # across the physical boundary
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary, normal_direction,
                                                 equations)

    # Return the novel version of the flux
    return SVector(f1, f2, f3, zero(eltype(u_inner))) * s_hat, noncons_flux
end

# Pointwise switch between the subcritical inflow and outflow boundary fluxes depending on the
# sign of the internal normal velocity at each boundary LGL node.
# - The entropy bound of each novel flux holds pointwise, and the boundary quadrature of the
#   DGSEM is diagonal (LGL nodes). Hence, neighboring nodes in different regimes do not
#   destroy the bound on the boundary integral.
# - For boundary data with u_n_ext = 0 (here: lake at rest) the two fluxes coincide at u_n = 0,
#   i.e., the switch is continuous. For general data there is a jump of order |u_n_ext|.
# OBS! Only the subcritical regimes are considered, i.e., |u_n| < c is assumed.
@inline function boundary_condition_subcritical_switch_novel(u_inner, normal_direction::AbstractVector,
                                                             x, t,
                                                             surface_flux_functions,
                                                             equations::ShallowWaterEquations2D)
    v1, v2 = velocity(u_inner, equations)
    u_n = v1 * normal_direction[1] + v2 * normal_direction[2]
    if u_n >= 0
        return boundary_condition_subcritical_outflow_novel(u_inner, normal_direction, x, t,
                                                            surface_flux_functions, equations)
    else
        return boundary_condition_subcritical_inflow_novel(u_inner, normal_direction, x, t,
                                                           surface_flux_functions, equations)
    end
end

# Use the switching novel boundary flux everywhere
boundary_conditions = Dict(:x_neg => boundary_condition_subcritical_switch_novel,
                           :x_pos => boundary_condition_subcritical_switch_novel,
                           :y_neg => boundary_condition_subcritical_switch_novel,
                           :y_pos => boundary_condition_subcritical_switch_novel)

###############################################################################
# Get the DG approximation space

volume_flux = (flux_wintermeyer_etal, flux_nonconservative_wintermeyer_etal)
surface_flux = (flux_wintermeyer_etal, flux_nonconservative_wintermeyer_etal)
polydeg = 8
solver = DGSEM(polydeg = polydeg,
               surface_flux = surface_flux,
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))

###############################################################################
# Create the P4estMesh

trees_per_dimension = (32, 32)
mesh = P4estMesh(trees_per_dimension,
                 polydeg = 1, initial_refinement_level = 0,
                 coordinates_min = coordinates_min, coordinates_max = coordinates_max,
                 periodicity = false)

# Create the semi discretization object
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                    boundary_conditions = boundary_conditions,
                                    source_terms = source_terms_coriolis)

###############################################################################
# ODE solver

tspan = (0.0, 100.0)
ode = semidiscretize(semi, tspan)

###############################################################################
# Callbacks

summary_callback = SummaryCallback()

analysis_interval = 1000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     extra_analysis_integrals = (lake_at_rest_error, energy_total),
                                     save_analysis = true)

alive_callback = AliveCallback(analysis_interval = analysis_interval)

save_solution = SaveSolutionCallback(dt = 1.0,
                                     save_initial_solution = true,
                                     save_final_solution = true)

stepsize_callback = StepsizeCallback(cfl = 0.5)

callbacks = CallbackSet(summary_callback,
                        analysis_callback,
                        alive_callback,
                        save_solution,
                        stepsize_callback)

###############################################################################
# run the simulation

sol = solve(ode, CarpenterKennedy2N54(williamson_condition = false);
            ode_default_options()..., callback = callbacks,
            adaptive = false, dt = 1.0);
