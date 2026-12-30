
using OrdinaryDiffEqLowStorageRK
using Trixi
using TrixiShallowWater

###############################################################################
# semidiscretization of the shallow water equations

equations = ShallowWaterEquations2D(gravity = 9.81, H0 = 5.0)

###############################################################################
# routines for the MMS

@inline function initial_condition_moving_blob(x, t, equations::ShallowWaterEquations2D)
    # Parameters for the manufactured solution
    H0 = equations.H0
    g = equations.gravity

    A0 = 1.0 # amplitude of perturbation to water height

    sigma = 8 # sharpness of Gaussian blob

    # pi/4 Rotated blob center where the Cartesian center was [-2.0; 1.5]
    x0 = -2.0 * sqrt(2.0)
    y0 = -1.0 / sqrt(2.0)

    # Calculate primitive variables

    # Constant velocities (original) # for subcritical
    v1 = 1.0 / sqrt(2.0)
    v2 = 1.0 / sqrt(2.0)

    # OBS! the scaling by 1/(2g) to make controlling the Froude number easier
    c = 1.0 / (2.0 * g)

    # For moving blob testcase
    H = (H0 + A0 * exp(-sigma * ((x[1] - v1 * t - x0)^2 + (x[2] - v2 * t - y0)^2))) * c
    b = 0.75*(0.125 * H0 * (3 + sin(pi * x[1]) * cos(pi * x[2]) + sin(x[1] + x[2]) + cos(x[1] - x[2]))) * c

    # Always set the MMS at the boundary
    return prim2cons(SVector(H, v1, v2, b), equations)
end

initial_condition = initial_condition_moving_blob

function source_term_moving_blob(u, x, t, equations::ShallowWaterEquations2D)
    # Parameters for the manufactured solution
    # OBS! must match those from the initial condition routine
    H0 = equations.H0
    g = equations.gravity

    A0 = 1.0 # amplitude of perturbation to water height

    sigma = 8 # sharpness of Gaussian blob

    # pi/4 Rotated blob center where the Cartesian center was [-2.0; 1.5]
    x0 = -2.0 * sqrt(2.0)
    y0 = -1.0 / sqrt(2.0)

    # Constant velocities (original) # for subcritical
    v1 = 1.0 / sqrt(2.0)
    v2 = 1.0 / sqrt(2.0)

    # Convenience variable for the common term across H and its derivatives
    funk = -sigma * ((x[1] - v1 * t - x0)^2 + (x[2] - v2 * t - y0)^2)

    # OBS! the scaling by 1/(2g) to make controlling the Froude number easier
    c = 1.0 / (2.0 * g)

    # Bottom function and its derivatives
    b = 0.75*(0.125 * H0 * (3 + sin(pi * x[1]) * cos(pi * x[2]) + sin(x[1] + x[2]) + cos(x[1] - x[2]))) * c
    b_x = 0.75*(0.125 * H0 * (pi * cos(pi * x[1]) * cos(pi * x[2]) + cos(x[1] + x[2]) - sin(x[1] - x[2]))) * c
    b_y = 0.75*(0.125 * H0 * (-pi * sin(pi * x[1]) * sin(pi * x[2]) + cos(x[1] + x[2]) + sin(x[1] - x[2]))) * c

    # Water height and its derivatives
    h = (H0 + A0 * exp(funk)) * c - b
    h_x = (-2.0 * A0 * sigma * (x[1] - v1 * t - x0) * exp(funk)) * c - b_x
    h_y = (-2.0 * A0 * sigma * (x[2] - v2 * t - y0) * exp(funk)) * c - b_y

    # MMS source terms assuming that velocity field are constants
    s1 = -v1 * b_x - v2 * b_y
    s2 = v1 * (-v1 * b_x - v2 * b_y) + g * h * h_x + g * h * b_x
    s3 = v2 * (-v1 * b_x - v2 * b_y) + g * h * h_y + g * h * b_y

    return SVector(s1, s2, s3, zero(eltype(u)))
end

###############################################################################
# "standard" boundary condition routines that are not provably stable
# for the nonlinear problem.

# Outflow boundary condition for the shallow water equations in allegedly "free";
# however, this appears to only be true for the supercritical case where everything
# comes from the internal solution. In the subcritical case there are stability issues
# if everything comes from inside.
@inline function boundary_condition_supercritical_outflow(u_inner, normal_direction::AbstractVector,
                                                          x, t,
                                                          surface_flux_functions,
                                                          equations::ShallowWaterEquations2D)
    surface_flux_function, nonconservative_flux_function = surface_flux_functions
    # Calculate the boundary flux entirely from the internal solution state.
    flux = Trixi.flux(u_inner, normal_direction, equations)
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary, normal_direction,
                                                 equations)
    return flux, noncons_flux
end

@inline function boundary_condition_supercritical_inflow(u_inner, normal_direction::AbstractVector,
                                                         x, t,
                                                         surface_flux_functions,
                                                         equations::ShallowWaterEquations2D)
    surface_flux_function, nonconservative_flux_function = surface_flux_functions
    # Calculate the boundary flux entirely from the external solution state.
    u_boundary = initial_condition_moving_blob(x, t, equations)
    flux = Trixi.flux(u_boundary, normal_direction, equations)
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary, normal_direction,
                                                 equations)
    return flux, noncons_flux
end

# Subcritical outflow boundary according to the linear analysis.
# Basic idea comes from Section 5.2 of the book from Vreugdenhil
function boundary_condition_subcritical_outflow(u_inner, normal_direction::AbstractVector,
                                                x, t,
                                                surface_flux_functions,
                                                equations::ShallowWaterEquations2D)
    surface_flux_function, nonconservative_flux_function = surface_flux_functions
    # Velocity from inside, height from outside
    u_boundary = initial_condition_moving_blob(x, t, equations)
    u_outer = SVector(u_boundary[1], u_inner[2], u_inner[3], u_inner[4])

    # Force the use of HLL
    flux = flux_hll(u_inner, u_outer, normal_direction, equations)

    noncons_flux = nonconservative_flux_function(u_inner, u_outer, normal_direction,
                                                 equations)

    return flux, noncons_flux
end

# Subcritial inflow boundary according to the linear analysis.
# Basic idea comes from Section 5.2 of the book from Vreugdenhil but originally
# comes from the normal mode analysis of Oliger & Sundström.
function boundary_condition_subcritical_inflow(u_inner, normal_direction::AbstractVector,
                                               x, t,
                                               surface_flux_functions,
                                               equations::ShallowWaterEquations2D)
    surface_flux_function, nonconservative_flux_function = surface_flux_functions
    # Velocity from outside, height from inside
    u_boundary = initial_condition_moving_blob(x, t, equations)
    v1_b, v2_b = Trixi.velocity(u_boundary, equations)
    u_outer = SVector(u_inner[1], u_inner[1] * v1_b, u_inner[1] * v2_b, u_inner[4])

    # Force the use of HLL
    flux = flux_hll(u_inner, u_outer, normal_direction, equations)

    noncons_flux = nonconservative_flux_function(u_inner, u_outer, normal_direction,
                                                 equations)

    return flux, noncons_flux
end

###############################################################################
# Novel subcritical outflow and inflow boundary conditions designed
# to mimic the strategy from Nordström. This uses my new variable formulation
# such that the eigenvalue switching is identical to the linear case
#   - 2 BCs at inflow and 1 BC at outflow when abs(un) < c
#   - 3 BCs at inflow and 0 BC at outflow when abs(un) > c

# Novel subcritical outflow boundary condition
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

    # Get the boundary data
    u_boundary = initial_condition_moving_blob(x, t, equations)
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

    # Compute the nonconservative piece; zero because bottom is assumed continuous
    # across the physical boundary
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary, normal_direction,
                                                 equations)

    # Return the novel version of the flux
    return SVector(f1, f2, f3, zero(eltype(u_inner))) * s_hat, noncons_flux
end

# Novel subcritical inflow boundary condition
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
    u_boundary = initial_condition_moving_blob(x, t, equations)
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

    # Compute the nonconservative piece; zero because bottom is assumed continuous
    # across the physical boundary
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary, normal_direction,
                                                 equations)

    # Return the novel version of the flux
    return SVector(f1, f2, f3, zero(eltype(u_inner))) * s_hat, noncons_flux
end

# Novel supercritical inflow boundary condition
@inline function boundary_condition_supercritical_inflow_novel(u_inner, normal_direction::AbstractVector,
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
    u_boundary = initial_condition_moving_blob(x, t, equations)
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

    # Geometric mean of the water height and the eigenvalue
    h_geom = sqrt(h * h_ext)
    lambda1_geom = sqrt((abs(u_n) + c) * (abs(u_n_ext) + c_ext))
    lambda2_geom = sqrt(abs(u_n) * abs(u_n_ext))
    lambda3_geom = sqrt((abs(u_n) - c) * (abs(u_n_ext) - c_ext))

    # Compute numerical flux components
    f1 = ((alfa - 1) * h * u_n
          + (lambda1_geom - lambda3_geom) * alfa * c_ext * u_n_ext * s2g
          - 0.5 * (lambda1_geom + lambda3_geom) * alfa^2 * (h_ext + b))

    f2 = ((0.5 * alfa - 1) * h * u * u_n
          + 0.5 * g * h^2 * normal[1] - alfa * g * h * (h + b) * normal[1]
          + (lambda1_geom - lambda3_geom) * alfa * c_ext * u * u_n_ext * s4g
          - 0.25 * (lambda1_geom + lambda3_geom) * alfa^2 * u * (h_ext + b)
          + 0.5 * (lambda1_geom - lambda3_geom) * alfa * c * (h_ext + b) * normal[1]
          - 0.5 * (lambda1_geom + lambda3_geom) * h_geom * u_n_ext * normal[1]
          + lambda2_geom * h_geom * u_t_ext * normal[2])

    f3 = ((0.5 * alfa - 1) * h * v * u_n
          + 0.5 * g * h^2 * normal[2] - alfa * g * h * (h + b) * normal[2]
          + (lambda1_geom - lambda3_geom) * alfa * c_ext * v * u_n_ext * s4g
          - 0.25 * (lambda1_geom + lambda3_geom) * alfa^2 * v * (h_ext + b)
          + 0.5 * (lambda1_geom - lambda3_geom) * alfa * c * (h_ext + b) * normal[2]
          - 0.5 * (lambda1_geom + lambda3_geom) * h_geom * u_n_ext * normal[2]
          - lambda2_geom * h_geom * u_t_ext * normal[1])

    # Compute the nonconservative piece; zero because bottom is assumed continuous
    # across the physical boundary
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary, normal_direction,
                                                 equations)

    # Return the novel version of the flux
    return SVector(f1, f2, f3, zero(eltype(u_inner))) * s_hat, noncons_flux
end
# END the different boundary conditions block
###############################################################################

# Setup the boundary conditions
boundary_condition = Dict(:Right  => boundary_condition_slip_wall,
                          :Left   => boundary_condition_slip_wall,
                          :Bottom => boundary_condition_subcritical_inflow_novel,
                          :Top    => boundary_condition_subcritical_outflow_novel)

###############################################################################
# Get the DG approximation space

volume_flux = (flux_wintermeyer_etal, flux_nonconservative_wintermeyer_etal)
polydeg = 5
solver = DGSEM(polydeg = polydeg,
               surface_flux = (flux_wintermeyer_etal, flux_nonconservative_wintermeyer_etal),
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))

###############################################################################
# Get the unstructured quad mesh from a file

# For ABAQUS format which has some additional callbacks available
mesh_file = joinpath(@__DIR__, "mesh_swe_channel_wiggles.inp") # extreme wiggles

mesh = P4estMesh{2}(mesh_file)

# Create the semi discretization object

# For MMS testing
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                    boundary_conditions = boundary_condition,
                                    source_terms = source_term_moving_blob)

###############################################################################
# ODE solvers, callbacks, etc.

# Ideally this will propagate the blob across the entire channel length testing
# the inflow and outflow BCs
tspan = (0.0, 11.0)
ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()

analysis_interval = 10000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     extra_analysis_errors = (:conservation_error,),
                                     save_analysis = true)

alive_callback = AliveCallback(analysis_interval = 10000)

save_solution = SaveSolutionCallback(dt = 0.5,
                                     save_initial_solution = true,
                                     save_final_solution = true)

stepsize_callback = StepsizeCallback(cfl=0.9)

callbacks = CallbackSet(summary_callback,
                        analysis_callback,
                        alive_callback,
                        save_solution,
                        stepsize_callback)

###############################################################################
# run the simulation

sol = solve(ode, CarpenterKennedy2N54(williamson_condition = false);
            ode_default_options()..., callback = callbacks,
            adaptive = false, dt = 1.0, maxiters=100000000);
