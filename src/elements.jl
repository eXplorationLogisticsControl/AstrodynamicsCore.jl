"""Elements functions"""


"""
    perifocal2geocentric(vec_pf, ω, i, Ω)

Rotate a 3-vector from perifocal to inertial coordinates using argument of perigee `ω`,
inclination `i`, and RAAN `Ω` (all radians).
"""
function perifocal2geocentric(vec_pf::Vector, ω::Real, i::Real, Ω::Real)
    # rotate by ω
    v1 = _rotmat_ax3(-ω) * vec_pf
    # rotate by inclination
    v2 = _rotmat_ax1(-i) * v1
    # rotate by Ω
    v_gec = _rotmat_ax3(-Ω) * v2
    return v_gec
end


"""
    kep2rv_perifocal(kep, μ)

Convert Keplerian elements to position and velocity in the perifocal frame.

Returns a 6-vector ``[r_x, r_y, r_z, v_x, v_y, v_z]`` with ``z = 0``.
"""
function kep2rv_perifocal(kep::Array{<:Real,1}, μ::Real)
	# unpack
	a, e, i, Ω, ω, θ = kep
    # angular momentum
    if e <= 1.0
        h = sqrt(a * μ * (1 - e^2))
    else
        h = sqrt(abs(a) * μ * (e^2 - 1))   # hyperbolic case
    end
    # perifocal vector
    x = (h^2 / μ) * (1 / (1 + e * cos(θ))) * cos(θ)
    y = (h^2 / μ) * (1 / (1 + e * cos(θ))) * sin(θ)
    vx = (μ / h) * (-sin(θ))
    vy = (μ / h) * (e + cos(θ))
    rpf = [x, y, 0.0]
    vpf = [vx, vy, 0.0]
    return [rpf; vpf]
end


"""
    kep2rv(kep, μ)

Convert Keplerian elements to inertial position and velocity.

`kep = [a, e, i, Ω, ω, θ]` uses semimajor axis `a`, eccentricity `e`, inclination `i`,
right ascension of ascending node `Ω`, argument of perigee `ω`, and true anomaly `θ` (rad).
"""
function kep2rv(kep::Array{<:Real,1}, μ::Real)
	# unpack
	a, e, i, Ω, ω, θ = kep
    # angular momentum
    if e <= 1.0
        h = sqrt(a * μ * (1 - e^2))
    else
        h = sqrt(abs(a) * μ * (e^2 - 1))   # hyperbolic case
    end
    # perifocal vector
    x = (h^2 / μ) * (1 / (1 + e * cos(θ))) * cos(θ)
    y = (h^2 / μ) * (1 / (1 + e * cos(θ))) * sin(θ)
    vx = (μ / h) * (-sin(θ))
    vy = (μ / h) * (e + cos(θ))
    rpf = [x, y, 0.0]
    vpf = [vx, vy, 0.0]

    r_rot3 = perifocal2geocentric(rpf, ω, i, Ω)
    v_rot3 = perifocal2geocentric(vpf, ω, i, Ω)

    # save inertial state
    state_inr = vcat(r_rot3, v_rot3)[:]
    return state_inr
end


"""
    rv2kep(rv, μ)

Convert inertial position and velocity to Keplerian elements.

`rv` is `[r_x, r_y, r_z, v_x, v_y, v_z]`; returns `[a, e, i, Ω, ω, θ]`.
"""
function rv2kep(rv::Array{<:Real,1}, μ::Real)
    rvec = rv[1:3]
    vvec = rv[4:6]
    hvec = cross(rvec, vvec)
    r, v, h = norm(rvec), norm(vvec), norm(hvec)
    evec = (1/μ) * cross(vvec, hvec) - rvec / r
    e = norm(evec)
    i = acos(hvec[3] / h)
    if 0 < i < π
        ndir = cross([0,0,1], hvec/h)
    else
        ndir = [1,0,0]
    end
    Ω = atan(ndir[2], ndir[1])
    a = (r * μ) / (2*μ - r*v^2)
    θ = atan(h*dot(rvec, vvec)/r, h^2/r - μ)
    px = dot(rvec, ndir)
    py = dot(rvec, cross(hvec, ndir))/h
    ω = atan(py, px) - θ
    return [a,e,i,Ω,ω,θ]
end


"""
    kep2mee(kep)

Convert Keplerian elements to modified equinoctial elements (MEE).

Returns `[p, f, g, h, k, l]` with ``l = Ω + ω + θ``.
"""
function kep2mee(kep::Array{<:Real,1})
    # unpack
    a, e, i, Ω, ω, θ = kep
    # compute MEEs
    p = a * (1 - e^2)
    f = e*cos(Ω+ω)
    g = e*sin(Ω+ω)
    h = tan(i/2)*cos(Ω)
    k = tan(i/2)*sin(Ω)
    l = Ω + ω + θ
    return [p,f,g,h,k,l]
end


"""
    mee2kep(mee)

Convert modified equinoctial elements to Keplerian elements.
"""
function mee2kep(mee::Array{<:Real,1})
    # unpack
    p, f, g, h, k, l = mee
    # compute Keplerian elements
    e = sqrt(f^2 + g^2)
    a = p / (1 - e^2)
    i = atan(2*sqrt(h^2+k^2), 1-h^2-k^2)
    if iszero(h) && iszero(k)
        # equatorial: Ω is undefined, take Ω = 0 so ω is the longitude of periapsis
        Ω = zero(i)
        ω = atan(g, f)
    else
        Ω = atan(k,h)
        ω = atan(g*h-f*k, f*h+g*k)
    end
    θ = l - Ω - ω
    return [a,e,i,Ω,ω,θ]
end


"""
    mee2rv(mee, μ)

Convert modified equinoctial elements to inertial position and velocity.
"""
function mee2rv(mee::Array{<:Real,1}, μ::Real)
    p, f, g, h, k, l = mee
    sinL, cosL = sin(l), cos(l)
    α2 = h^2 - k^2
    s2 = 1 + h^2 + k^2
    w = 1 + f * cosL + g * sinL
    r = p / w
    sqrt_mup = sqrt(μ / p)

    r = [r/s2 * (cosL + α2 * cosL + 2 * h * k * sinL);
         r/s2 * (sinL - α2 * sinL + 2 * h * k * cosL);
         2r/s2 * (h * sinL - k * cosL)]
    v = [-1/s2 * sqrt_mup * ( sinL + α2 * sinL - 2 * h * k * cosL + g - 2*f*h*k + α2 * g);
         -1/s2 * sqrt_mup * (-cosL + α2 * cosL + 2 * h * k * sinL - f + 2*g*h*k + α2 * f);
         2/s2 * sqrt_mup * (h * cosL + k * sinL + f * h + g * k)]
    return [r; v]
end


"""
    rv2mee(rv, μ, retrograde=false)

Convert inertial state to modified equinoctial elements.

Set `retrograde=true` for retrograde equinoctial parameterization.
"""
function rv2mee(rv::Array{<:Real,1}, μ::Real, retrograde::Bool = false)
    rvec = rv[1:3]
    vvec = rv[4:6]
    hvec = cross(rvec, vvec)
    r, v, h = norm(rvec), norm(vvec), norm(hvec)
    w = hvec / h
    evec = (1/μ) * cross(vvec, hvec) - rvec / r

    # compute h, k
    h,k = hvec[1:2]

    # compute equinoctial frame
    is_retro = retrograde ? -1 : 1
    k =  w[1] / (1 + is_retro * w[3]);
    h = -w[2] / (1 + is_retro * w[3]);
    den = k * k + h * h + 1;
    fv = [(1. - k * k + h * h) / den;
          (2. * k * h) / den;
          (-2. * is_retro * k) / den]

    gv = [(2. * is_retro * k * h) / den;
          (1. + k * k - h * h) * is_retro / den;
          (2. * h) / den]

    # compute f, g
    g = dot(evec, gv)
    f = dot(evec, fv)

    # compute L
    det1 = (gv[2]*fv[1]-fv[2]*gv[1])    # xy
    det2 = (gv[3]*fv[1]-fv[3]*gv[1])    # xz
    det3 = (gv[3]*fv[2]-fv[3]*gv[2])    # yz
    max_det = max(abs(det1), abs(det2), abs(det3));

    if abs(det1) == max_det
        X = ( gv[2]*rvec[1] - gv[1] * rvec[2]) / det1
        Y = (-fv[2]*rvec[1] + fv[1] * rvec[2]) / det1
    elseif abs(det2) == max_det
        X = ( gv[3]*rvec[1] - gv[1] * rvec[3]) / det2
        Y = (-fv[3]*rvec[1] + fv[1] * rvec[3]) / det2
    else
        X = ( gv[3]*rvec[2] - gv[2] * rvec[3]) / det3
        Y = (-fv[3]*rvec[2] + fv[2] * rvec[3]) / det3
    end
    L = atan(Y/r, X/r)

    # compute p
    p = r * (1 + f * cos(L) + g * sin(L))
    return [p,f,g,h,k,L]
end


function _validate_equinoctial_elliptic(a, f, g, h, k)
    a > zero(a) || throw(DomainError(a, "equinoctial semimajor axis must be positive"))
    e2 = f^2 + g^2
    e2 < one(e2) || throw(DomainError(e2, "ordinary equinoctial elements require eccentricity less than one"))
    all(isfinite, (a, f, g, h, k)) || throw(DomainError((a, f, g, h, k), "equinoctial elements must be finite"))
    return e2
end


"""
    kep2eq(kep)

Convert elliptic Keplerian elements `[a, e, i, raan, argp, ta]` to ordinary
equinoctial elements `[a, f, g, h, k, lambda]`, where mean longitude is
`lambda = raan + argp + M`. Angles are radians and are not wrapped to a
prescribed interval.
"""
function kep2eq(kep::Array{<:Real,1})
    a, e, i, raan, argp, ta = kep
    a > zero(a) || throw(DomainError(a, "ordinary equinoctial elements require a positive semimajor axis"))
    zero(e) <= e < one(e) || throw(DomainError(e, "ordinary equinoctial elements require 0 <= e < 1"))
    zero(i) <= i < oftype(i, pi) || throw(DomainError(i, "prograde equinoctial elements require 0 <= i < pi"))

    longitude_periapsis = raan + argp
    f = e * cos(longitude_periapsis)
    g = e * sin(longitude_periapsis)
    h = tan(i / 2) * cos(raan)
    k = tan(i / 2) * sin(raan)
    lambda = longitude_periapsis + ta2ma(ta, e)
    return [a, f, g, h, k, lambda]
end


"""
    eq2kep(eq)

Convert ordinary equinoctial elements `[a, f, g, h, k, lambda]` to elliptic
Keplerian elements `[a, e, i, raan, argp, ta]`. Circular or equatorial
classical angles use a consistent representative of the nonunique state.
"""
function eq2kep(eq::Array{<:Real,1})
    a, f, g, h, k, lambda = eq
    e2 = _validate_equinoctial_elliptic(a, f, g, h, k)
    e = sqrt(e2)
    inclination_component = sqrt(h^2 + k^2)
    i = 2 * atan(inclination_component)
    raan = iszero(inclination_component) ? zero(i) : atan(k, h)
    longitude_periapsis = iszero(e) ? zero(e) : atan(g, f)
    argp = longitude_periapsis - raan
    mean_anomaly = lambda - longitude_periapsis
    ta = ma2ta(mean_anomaly, e)
    return [a, e, i, raan, argp, ta]
end


"""
    mee2eq(mee)

Convert prograde modified equinoctial elements `[p, f, g, h, k, L]` to
ordinary equinoctial elements `[a, f, g, h, k, lambda]` for an elliptic orbit.
"""
function mee2eq(mee::Array{<:Real,1})
    p, f, g, h, k, L = mee
    p > zero(p) || throw(DomainError(p, "MEE semi-latus rectum must be positive"))
    e2 = f^2 + g^2
    e2 < one(e2) || throw(DomainError(e2, "ordinary equinoctial elements require eccentricity less than one"))
    all(isfinite, (p, f, g, h, k, L)) || throw(DomainError(mee, "orbital elements must be finite"))

    e = sqrt(e2)
    longitude_periapsis = iszero(e) ? zero(e) : atan(g, f)
    true_anomaly = L - longitude_periapsis
    a = p / (one(e2) - e2)
    lambda = longitude_periapsis + ta2ma(true_anomaly, e)
    return [a, f, g, h, k, lambda]
end


"""
    eq2mee(eq)

Convert ordinary equinoctial elements `[a, f, g, h, k, lambda]` to prograde
modified equinoctial elements `[p, f, g, h, k, L]` for an elliptic orbit.
"""
function eq2mee(eq::Array{<:Real,1})
    a, f, g, h, k, lambda = eq
    e2 = _validate_equinoctial_elliptic(a, f, g, h, k)
    e = sqrt(e2)
    longitude_periapsis = iszero(e) ? zero(e) : atan(g, f)
    mean_anomaly = lambda - longitude_periapsis
    true_anomaly = ma2ta(mean_anomaly, e)
    p = a * (one(e2) - e2)
    L = longitude_periapsis + true_anomaly
    return [p, f, g, h, k, L]
end


"""
    rv2eq(rv, mu)

Convert an inertial Cartesian state to prograde ordinary equinoctial elements.
The orbit must be elliptic and use units consistent with `mu`.
"""
rv2eq(rv::Array{<:Real,1}, mu::Real) = mee2eq(rv2mee(rv, mu))


"""
    eq2rv(eq, mu)

Convert prograde ordinary equinoctial elements to an inertial Cartesian state.
The orbit must be elliptic and use units consistent with `mu`.
"""
eq2rv(eq::Array{<:Real,1}, mu::Real) = mee2rv(eq2mee(eq), mu)


"""
    ma2ea(M, e; maxiter=20, tol=1e-14)

Solve Kepler's equation and return eccentric anomaly `E` (rad) for mean anomaly `M` (rad).
"""
function ma2ea(M::Real, e::Real; maxiter::Int=20, tol::Float64=1e-14)
    # Initialize starting values
    M = mod(M, 2.0*pi)
    if e < 0.8
        E = M
    else
        E = pi
    end

    # Initialize working variable
    f = E - e*sin(E) - M
    i = 0

    # Iterate until convergence
    for it in 1:maxiter
        if abs(f) < tol
            break
        end
        f = E - e*sin(E) - M
        E = E - f / (1.0 - e*cos(E))
    end
    return E
end


"""
    ma2ta(M, e)

Convert mean anomaly `M` (rad) to true anomaly (rad).
"""
function ma2ta(M::Real, e::Real)
	EA = ma2ea(M, e)  # in radians
	ta = 2*atan(sqrt((1+e)/(1-e))*tan(EA/2))
    return ta
end


"""
    ta2ea(ta, e)

Convert true anomaly `ta` (rad) to eccentric anomaly (rad).
"""
function ta2ea(ta::Real, e::Real)
	E = 2*atan(tan(ta/2) / sqrt((1+e)/(1-e)))
    return E
end


"""
    ta2ma(ta, e)

Convert true anomaly `ta` (rad) to mean anomaly (rad).
"""
function ta2ma(ta::Real, e::Real)
	E = ta2ea(ta, e)
    return E - e*sin(E)
end