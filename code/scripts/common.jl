# Shared helpers: snapshot output in a simple binary format + diagnostics
#
# NOTE: Use `Trixi.wrap_array_native` when slicing whole arrays out of the ODE state, e.g., `u[1, :, :, :]`.
# Slicing the result of `Trixi.wrap_array` gave wrong values in an earlier version of these scripts.
using Trixi, TrixiShallowWater, OrdinaryDiffEqLowStorageRK, Printf

function write_coords(file, semi)
    X = semi.cache.elements.node_coordinates
    n = size(X, 2); ne = size(X, 4)
    u0 = Trixi.wrap_array_native(Trixi.compute_coefficients(0.0, semi), semi)
    open(file, "w") do io
        write(io, Int64(n), Int64(ne))
        write(io, vec(X[1, :, :, :])); write(io, vec(X[2, :, :, :]))
        write(io, vec(u0[4, :, :, :]))   # bottom topography
    end
end

# returns (h, v1, v2) arrays from the ODE state
function primitive_fields(u_ode, semi)
    u = Trixi.wrap_array_native(u_ode, semi)
    h = u[1, :, :, :]
    return vec(h), vec(u[2, :, :, :] ./ h), vec(u[3, :, :, :] ./ h)
end

# Callback that writes snapshots at (approximately) the requested times, a time series
# of the total energy, and keeps a copy of the last state (for crash snapshots)
mutable struct Recorder
    times::Vector{Float64}; next::Int; io::IO
    energy::Vector{NTuple{2,Float64}}; last_u::Vector{Float64}; last_t::Float64
    extra::Function   # extra per-step diagnostic f(u_ode, t)
end

function recorder_callback(rec::Recorder, semi; energy_dt = 0.05)
    condition(u, t, integrator) = true
    function affect!(integrator)
        t = integrator.t; u = integrator.u
        copyto!(rec.last_u, u); rec.last_t = t
        rec.extra(u, t)
        if isempty(rec.energy) || t - rec.energy[end][1] >= energy_dt
            push!(rec.energy, (t, Trixi.integrate(energy_total, u, semi; normalize = false)))
        end
        while rec.next <= length(rec.times) && t >= rec.times[rec.next] - 1e-12
            write_snapshot(rec.io, u, semi, t); rec.next += 1
        end
        u_modified!(integrator, false)
    end
    DiscreteCallback(condition, affect!, save_positions = (false, false))
end

function write_snapshot(io, u_ode, semi, t)
    h, v1, v2 = primitive_fields(u_ode, semi)
    write(io, Float64(t), h, v1, v2); flush(io)
end
