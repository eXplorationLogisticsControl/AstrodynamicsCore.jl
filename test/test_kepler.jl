"""Test Kepler problem function"""

using LinearAlgebra
using Test

if !@isdefined AstrodynamicsCore
    include(joinpath(@__DIR__, "..", "src", "AstrodynamicsCore.jl"))
end

@testset "kepler" begin
    MU = 398600.435507
    R_CHECK = [-4022.024182950954, -6221.706935396668, -4255.655925778433]
    V_CHECK = [-1.519176635355084, -3.564858730446071, 5.33536331860247]
    RV_CHECK = [R_CHECK; V_CHECK]

    Δt = 1000.0
    RV_final = AstrodynamicsCore.propagate_lagrangian(MU, RV_CHECK, 0.0, Δt)

    RV0_back = AstrodynamicsCore.propagate_lagrangian(MU, RV_final, Δt, 0.0)
    Δr = RV0_back[1:3] - RV_CHECK[1:3]
    Δv = RV0_back[4:6] - RV_CHECK[4:6]
    @test norm(Δr) < 1e-11
    @test norm(Δv) < 1e-11
end

@testset "hypertrig" begin
    @test isfinite(AstrodynamicsCore.hypertrig_s(1.0))
    @test isfinite(AstrodynamicsCore.hypertrig_s(-1.0))
    @test isfinite(AstrodynamicsCore.hypertrig_s(1e-10))
    @test isfinite(AstrodynamicsCore.hypertrig_c(1.0))
    @test isfinite(AstrodynamicsCore.hypertrig_c(-1.0))
    @test isfinite(AstrodynamicsCore.hypertrig_c(1e-10))
end

@testset "propagate_lagrangian stm" begin
    MU = 398600.435507
    R_CHECK = [-4022.024182950954, -6221.706935396668, -4255.655925778433]
    V_CHECK = [-1.519176635355084, -3.564858730446071, 5.33536331860247]
    RV_CHECK = [R_CHECK; V_CHECK]
    Δt = 1000.0
    state1, Φ = AstrodynamicsCore.propagate_lagrangian(
        MU,
        RV_CHECK,
        0.0,
        Δt,
        1e-12,
        20,
        false,
        true,
    )
    @test length(state1) == 6
    @test size(Φ) == (6, 6)
    rv_prop = AstrodynamicsCore.propagate_lagrangian(MU, RV_CHECK, 0.0, Δt)
    @test state1 ≈ rv_prop rtol = 1e-10
end

@testset "propagate_lagrangian batch" begin
    MU = 398600.435507
    RV_CHECK = [
        -4022.024182950954
        -6221.706935396668
        -4255.655925778433
        -1.519176635355084
        -3.564858730446071
        5.33536331860247
    ]
    ts = LinRange(0.0, 500.0, 4)
    rvs = AstrodynamicsCore.propagate_lagrangian(MU, RV_CHECK, 0.0, ts)
    @test size(rvs) == (6, length(ts))
    @test rvs[:, 1] ≈ RV_CHECK rtol = 1e-10
end

@testset "propagate_lagrangian verbose" begin
    MU = 398600.435507
    RV_CHECK = [
        -4022.024182950954
        -6221.706935396668
        -4255.655925778433
        -1.519176635355084
        -3.564858730446071
        5.33536331860247
    ]
    redirect_stdout(devnull) do
        rv = AstrodynamicsCore.propagate_lagrangian(
            MU,
            RV_CHECK,
            0.0,
            1000.0,
            1e-12,
            20,
            true,
            false,
        )
        @test length(rv) == 6
    end
end

@testset "propagate_lagrangian hyperbolic" begin
    MU = 398600.435507
    kep_hyp = [-25000.0, 1.4, deg2rad(25), deg2rad(40), deg2rad(15), deg2rad(5)]
    rv0 = AstrodynamicsCore.kep2rv(kep_hyp, MU)
    rv1 = AstrodynamicsCore.propagate_lagrangian(MU, rv0, 0.0, 200.0)
    @test length(rv1) == 6
    @test norm(rv1[1:3]) > 0
end


@testset "hypertrig_c hyperbolic branch" begin
    for z in (-4.0, -1e-3, -25.0)
        @test AstrodynamicsCore.hypertrig_c(z) ≈ (cosh(sqrt(-z)) - 1) / (-z) rtol = 1e-14
    end
    # continuity across the series/closed-form switch
    @test AstrodynamicsCore.hypertrig_c(-1.0001e-6) ≈ AstrodynamicsCore.hypertrig_c(-0.9999e-6) rtol = 1e-9
end

@testset "propagate_lagrangian hyperbolic accuracy" begin
    MU = 398600.435507
    kep_hyp = [-25000.0, 1.4, deg2rad(25), deg2rad(40), deg2rad(15), deg2rad(5)]
    rv0 = AstrodynamicsCore.kep2rv(kep_hyp, MU)
    Δt = 2000.0
    rv1 = AstrodynamicsCore.propagate_lagrangian(MU, rv0, 0.0, Δt)

    # independent solution via the hyperbolic Kepler equation
    a, e, θ0 = kep_hyp[1], kep_hyp[2], kep_hyp[6]
    H0 = 2atanh(sqrt((e - 1) / (e + 1)) * tan(θ0 / 2))
    N1 = e * sinh(H0) - H0 + sqrt(MU / (-a)^3) * Δt
    H = N1
    for _ in 1:50
        H -= (e * sinh(H) - H - N1) / (e * cosh(H) - 1)
    end
    θ1 = 2atan(sqrt((e + 1) / (e - 1)) * tanh(H / 2))
    rv_ref = AstrodynamicsCore.kep2rv([kep_hyp[1:5]; θ1], MU)
    @test rv1 ≈ rv_ref rtol = 1e-10

    energy(rv) = norm(rv[4:6])^2 / 2 - MU / norm(rv[1:3])
    @test energy(rv1) ≈ energy(rv0) rtol = 1e-12
end

@testset "propagate_lagrangian stm vs finite differences" begin
    MU = 398600.435507
    J = [zeros(3, 3) I; -I zeros(3, 3)]
    cases = [
        ([8000.0, 0.12, deg2rad(85), deg2rad(240), deg2rad(200), deg2rad(130)], 1000.0),
        ([8000.0, 0.12, deg2rad(85), deg2rad(240), deg2rad(200), deg2rad(130)], 5000.0),
        ([-25000.0, 1.4, deg2rad(25), deg2rad(40), deg2rad(15), deg2rad(5)], 2000.0),
    ]
    for (kep, Δt) in cases
        rv0 = AstrodynamicsCore.kep2rv(kep, MU)
        _, Φ = AstrodynamicsCore.propagate_lagrangian(MU, rv0, 0.0, Δt, 1e-14, 20, false, true)
        Φfd = zeros(6, 6)
        for j in 1:6
            h = j <= 3 ? 1e-3 : 1e-6
            rp = copy(rv0); rp[j] += h
            rm = copy(rv0); rm[j] -= h
            Φfd[:, j] = (AstrodynamicsCore.propagate_lagrangian(MU, rp, 0.0, Δt) -
                         AstrodynamicsCore.propagate_lagrangian(MU, rm, 0.0, Δt)) / (2h)
        end
        for blk in ((1:3, 1:3), (1:3, 4:6), (4:6, 1:3), (4:6, 4:6))
            @test Φ[blk...] ≈ Φfd[blk...] rtol = 1e-6
        end
        @test Φ' * J * Φ ≈ J atol = 1e-8
    end
end

@testset "propagate_lagrangian accepts non-Float64 times" begin
    MU = 398600.435507
    rv0 = AstrodynamicsCore.kep2rv([8000.0, 0.12, 0.3, 0.4, 0.5, 0.6], MU)
    @test AstrodynamicsCore.propagate_lagrangian(MU, rv0, 0, 100) ≈
          AstrodynamicsCore.propagate_lagrangian(MU, rv0, 0.0, 100.0)
    @test size(AstrodynamicsCore.propagate_lagrangian(MU, rv0, 0, [0, 50, 100])) == (6, 3)
end

@testset "propagate_lagrangian hyperbolic long arcs" begin
    MU = 398600.435507
    # reference: hyperbolic Kepler equation solved in BigFloat
    function hyp_ref(kep, dt)
        a, e, θ0 = big(kep[1]), big(kep[2]), big(kep[6])
        H0 = 2atanh(sqrt((e - 1) / (e + 1)) * tan(θ0 / 2))
        N1 = e * sinh(H0) - H0 + sqrt(big(MU) / (-a)^3) * dt
        H = asinh(N1 / e)
        for _ in 1:200
            H -= (e * sinh(H) - H - N1) / (e * cosh(H) - 1)
        end
        θ1 = 2atan(sqrt((e + 1) / (e - 1)) * tanh(H / 2))
        return AstrodynamicsCore.kep2rv([kep[1:5]; Float64(θ1)], MU)
    end
    cases = [
        ([-25000.0, 1.4, deg2rad(25), deg2rad(40), deg2rad(15), deg2rad(5)], (1e5, 1e6, -1e6, 3.15e7)),
        ([6678 / (1 - 1.25), 1.25, 0.5, 0.2, 0.3, 0.0], (8.64e5, 2.592e6, -8.64e5, 3.15e7)),
        ([6678 / (1 - 1.5), 1.5, 0.5, 0.2, 0.3, 0.0], (8.64e5, -8.64e5)),
    ]
    for (kep, dts) in cases
        rv0 = AstrodynamicsCore.kep2rv(kep, MU)
        for dt in dts
            rv1 = AstrodynamicsCore.propagate_lagrangian(MU, rv0, 0.0, dt)
            @test rv1 ≈ hyp_ref(kep, dt) rtol = 1e-9
        end
    end
end

@testset "propagate_lagrangian continuous across parabolic" begin
    # states and STMs either side of e = 1 must agree to O(δ); a bad starting guess on the
    # hyperbolic side shows up as an O(1) jump
    MU = 398600.435507
    rp = 6678.0
    for δ in (1e-7, 1e-6), dt in (600.0, 3600.0, -3600.0)
        rv_ell = AstrodynamicsCore.kep2rv([rp / δ, 1 - δ, 0.5, 0.1, 0.2, 0.3], MU)
        rv_hyp = AstrodynamicsCore.kep2rv([-rp / δ, 1 + δ, 0.5, 0.1, 0.2, 0.3], MU)
        s_ell, Φ_ell = AstrodynamicsCore.propagate_lagrangian(MU, rv_ell, 0.0, dt, 1e-14, 20, false, true)
        s_hyp, Φ_hyp = AstrodynamicsCore.propagate_lagrangian(MU, rv_hyp, 0.0, dt, 1e-14, 20, false, true)
        @test norm(s_hyp - s_ell) / norm(s_ell) < 1e-4
        @test norm(Φ_hyp - Φ_ell) / norm(Φ_ell) < 1e-3
    end
end
