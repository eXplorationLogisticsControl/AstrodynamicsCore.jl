"""Analytical orbit transfer expressions"""


"""
    tangential_circularize(kep, μ)

ΔV required for tangential circularization at true anomaly `θ = kep[6]`.

Returns ``v_{circ} - v_{vis}`` at the current radius. A purely tangential burn only
circularizes at an apsis, so `θ` must be 0 (periapsis) or π (apoapsis) unless the orbit
is already circular; otherwise an `ArgumentError` is thrown.
"""
function tangential_circularize(kep::Array{<:Real,1}, μ::Real)
    a,e,_,_,_,θ = kep
    if !iszero(e) && abs(sin(θ)) > 1e-8
        throw(ArgumentError("tangential_circularize: θ must be at an apsis (0 or π) for a non-circular orbit"))
    end
    r = a * (1 - e^2) / (1 + e * cos(θ))
    v_vis  = sqrt(μ*(2/r - 1/a))
    v_circ = sqrt(μ/r)
    return v_circ - v_vis
end

