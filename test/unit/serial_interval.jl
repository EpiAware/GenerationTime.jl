@testitem "serial_interval convolves GT and incubation difference" begin
    using Distributions
    using StableRNGs: StableRNG

    gt = Gamma(2.5, 2.0)
    inc = LogNormal(1.6, 0.5)
    si = serial_interval(gt, inc)

    @test si isa UnivariateDistribution
    @test mean(si) == mean(gt)
    @test var(si) ≈ var(gt) + 2var(inc)
    @test minimum(si) == -Inf

    rng = StableRNG(1)
    n = 200_000
    draws = [rand(rng, gt) + rand(rng, inc) - rand(rng, inc) for _ in 1:n]
    for x in (-2.0, 0.0, 3.0, 5.0, 10.0)
        @test cdf(si, x) ≈ count(<=(x), draws) / n atol = 5.0e-3
    end
end

@testitem "serial_interval with no incubation is the GT" begin
    using Distributions

    gt = Gamma(2.5, 2.0)
    si = serial_interval(gt, Dirac(0))
    for x in (0.5, 3.0, 5.0, 12.0)
        @test cdf(si, x) ≈ cdf(gt, x)
    end
end

@testitem "serial_interval logpdf gradient matches finite differences" begin
    using Distributions
    using ForwardDiff: ForwardDiff

    inc = LogNormal(1.6, 0.5)
    f(θ) = logpdf(serial_interval(Gamma(θ[1], θ[2]), inc), 3.0)
    θ = [2.5, 2.0]
    g = ForwardDiff.gradient(f, θ)
    h = 1.0e-5
    fd = map(eachindex(θ)) do i
        e = [j == i ? h : 0.0 for j in eachindex(θ)]
        (f(θ .+ e) - f(θ .- e)) / (2h)
    end
    @test all(isfinite, g)
    @test g ≈ fd rtol = 1.0e-5
end
