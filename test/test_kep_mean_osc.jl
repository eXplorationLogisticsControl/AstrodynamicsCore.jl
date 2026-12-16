"""Tests for Keplerian mean / osculating conversions under J2."""

using Test

if !@isdefined AstrodynamicsCore
    include(joinpath(@__DIR__, "..", "src", "AstrodynamicsCore.jl"))
end

const Re_test = 6378.1363
const J2_test = 1082.63e-6

@testset "kep_osc2mean" begin
    osc_coe = [
        42164.0
        0.0003
        deg2rad(0.14)
        deg2rad(30)
        0.0
        0.0
    ]
    mean_coe = AstrodynamicsCore.kep_osc2mean(osc_coe, Re_test, J2_test)
    mean_coe_check = [
        4.216399905013438e4
        2.628234529136558e-4
        0.002443415535344
        0.523598775598787
        3.644373691713554e-11
        -3.693134686955091e-11
    ]
    @test mean_coe ≈ mean_coe_check rtol = 1e-12
end

@testset "kep_mean2osc roundtrip" begin
    osc_coe = [
        42165.727783078
        0.0003
        0.1389338295990
        deg2rad(30)
        0.0
        0.0
    ]
    mean_coe = AstrodynamicsCore.kep_osc2mean(osc_coe, Re_test, J2_test)
    osc_coe_back = AstrodynamicsCore.kep_mean2osc(mean_coe, Re_test, J2_test)
    @test osc_coe_back[1] ≈ osc_coe[1] rtol = 1e-7
    @test osc_coe_back[2:end] ≈ osc_coe[2:end] atol = 1e-7
end

@testset "kep mean/osc equatorial and critical inclination" begin
    for f in (AstrodynamicsCore.kep_osc2mean, AstrodynamicsCore.kep_mean2osc)
        k0 = f([7000.0, 0.01, 0.0, 0.1, 0.2, 0.3], Re_test, J2_test)
        k1 = f([7000.0, 0.01, 1e-9, 0.1, 0.2, 0.3], Re_test, J2_test)
        @test all(isfinite, k0)
        @test k0[1:3] ≈ k1[1:3] atol = 1e-8
        # Ω is undefined at i = 0, but the longitude of periapsis is continuous
        @test mod(k0[4] + k0[5] - k1[4] - k1[5] + π, 2π) - π ≈ 0 atol = 1e-8
        @test k0[6] ≈ k1[6] atol = 1e-8
        @test_throws DomainError f([7000.0, 0.01, acos(sqrt(1 / 5)), 0.1, 0.2, 0.3], Re_test, J2_test)
    end
end

@testset "kep mean/osc inclination domain" begin
    for f in (AstrodynamicsCore.kep_osc2mean, AstrodynamicsCore.kep_mean2osc)
        # retrograde equatorial is singular in this element set: must not silently return i = 0
        @test_throws DomainError f([7000.0, 0.01, π, 0.4, 0.5, 0.6], Re_test, J2_test)
        @test_throws DomainError f([7000.0, 0.01, -0.1, 0.4, 0.5, 0.6], Re_test, J2_test)
        @test_throws DomainError f([7000.0, 0.01, 3.5, 0.4, 0.5, 0.6], Re_test, J2_test)
        # ordinary retrograde orbits still work
        k = f([7000.0, 0.01, deg2rad(98), 0.4, 0.5, 0.6], Re_test, J2_test)
        @test all(isfinite, k) && k[3] > π / 2
    end
end
