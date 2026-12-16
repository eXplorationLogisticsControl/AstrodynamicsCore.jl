"""Tests for Planet, transfer, and time-to-anomaly helpers."""

using LinearAlgebra
using Test

if !@isdefined AstrodynamicsCore
    include(joinpath(@__DIR__, "..", "src", "AstrodynamicsCore.jl"))
end

const MU_pt = 398600.435507
const RV_pt = [
    -4022.024182950954
    -6221.706935396668
    -4255.655925778433
    -1.519176635355084
    -3.564858730446071
    5.33536331860247
]

@testset "Planet" begin
    planet = AstrodynamicsCore.Planet(MU_pt, 0.0, RV_pt, "test")
    @test planet.name == "test"
    @test planet.period > 0
    io = IOBuffer()
    show(io, planet)
    @test occursin("test", String(take!(io)))
    rv = AstrodynamicsCore.eph(planet, 500.0)
    @test length(rv) == 6
    @test norm(rv[1:3]) > 0
end

@testset "time_until_θ" begin
    kep = AstrodynamicsCore.rv2kep(RV_pt, MU_pt)
    @test AstrodynamicsCore.time_until_θ(kep, kep[6], MU_pt) ≈ 0.0 atol = 1e-12
    tf = AstrodynamicsCore.time_until_θ(kep, kep[6] + deg2rad(45), MU_pt)
    @test tf > 0
end

@testset "tangential_circularize" begin
    kep = AstrodynamicsCore.rv2kep(RV_pt, MU_pt)
    kep_apo = copy(kep)
    kep_apo[6] = π
    ΔV = AstrodynamicsCore.tangential_circularize(kep_apo, MU_pt)
    @test ΔV > 0
    kep_circ = copy(kep)
    kep_circ[2] = 0.0
    kep_circ[6] = 0.0
    @test AstrodynamicsCore.tangential_circularize(kep_circ, MU_pt) ≈ 0.0 atol = 1e-10
end

@testset "eph with nonzero epoch" begin
    t0 = 1000.0
    planet = AstrodynamicsCore.Planet(MU_pt, t0, RV_pt, "epoch")
    @test AstrodynamicsCore.eph(planet, t0) ≈ RV_pt rtol = 1e-12
    @test AstrodynamicsCore.eph(planet, t0 + 500.0) ≈
          AstrodynamicsCore.propagate_lagrangian(MU_pt, RV_pt, 0.0, 500.0) rtol = 1e-12
    # integer epoch/time
    planet_int = AstrodynamicsCore.Planet(MU_pt, 0, RV_pt)
    @test AstrodynamicsCore.eph(planet_int, 100) ≈
          AstrodynamicsCore.propagate_lagrangian(MU_pt, RV_pt, 0.0, 100.0)
end

@testset "Planet non-elliptic period" begin
    rv_hyp = AstrodynamicsCore.kep2rv([-25000.0, 1.4, 0.4, 0.7, 0.3, 0.1], MU_pt)
    planet = AstrodynamicsCore.Planet(MU_pt, 0.0, rv_hyp, "hyp")
    @test planet.period == Inf
end

@testset "time_until_θ wraps forward" begin
    kep = [8000.0, 0.12, 0.0, 0.0, 0.0, deg2rad(10)]
    period = 2π * sqrt(kep[1]^3 / MU_pt)
    t_fwd = AstrodynamicsCore.time_until_θ(kep, deg2rad(300), MU_pt)
    kep_back = copy(kep); kep_back[6] = deg2rad(300)
    t_back = AstrodynamicsCore.time_until_θ(kep_back, deg2rad(10), MU_pt)
    @test 0 < t_fwd < period
    @test t_fwd + t_back ≈ period rtol = 1e-12
    kep[6] = deg2rad(170)
    @test 0 < AstrodynamicsCore.time_until_θ(kep, deg2rad(190), MU_pt) < period / 2
end

@testset "tangential_circularize at perigee" begin
    a, e = 8000.0, 0.12
    rp = a * (1 - e)
    ΔV = AstrodynamicsCore.tangential_circularize([a, e, 0.0, 0.0, 0.0, 0.0], MU_pt)
    @test ΔV ≈ sqrt(MU_pt / rp) - sqrt(MU_pt * (2 / rp - 1 / a)) rtol = 1e-12
    @test ΔV < 0
    @test_throws ArgumentError AstrodynamicsCore.tangential_circularize(
        [a, e, 0.0, 0.0, 0.0, deg2rad(45)], MU_pt)
end

@testset "time_until_θ same angle up to round-off" begin
    for θ0 in (0.0, 0.3, 1.7, 2.9, -2.0)
        kep = [8000.0, 0.12, 0.0, 0.0, 0.0, θ0]
        @test AstrodynamicsCore.time_until_θ(kep, θ0 + 2π, MU_pt) ≈ 0.0 atol = 1e-9
        @test AstrodynamicsCore.time_until_θ(kep, θ0 - 2π, MU_pt) ≈ 0.0 atol = 1e-9
    end
end

@testset "tangential_circularize on numerically circular orbits" begin
    for φ in range(0, 2π, length = 37)
        r = 7000.0
        rv = [r * cos(φ), r * sin(φ), 0.0, -sqrt(MU_pt / r) * sin(φ), sqrt(MU_pt / r) * cos(φ), 0.0]
        kep = AstrodynamicsCore.rv2kep(rv, MU_pt)   # e is round-off, θ arbitrary
        @test AstrodynamicsCore.tangential_circularize(kep, MU_pt) ≈ 0.0 atol = 1e-8
    end
end
