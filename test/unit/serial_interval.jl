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

@testitem "serial_interval is right for awkward incubation periods" begin
    using Distributions

    # Reference values from numerical integration over the GT and the two
    # incubation periods, for heavy tails and for a density with a pole at
    # zero. The serial interval comes from ConvolvedDistributions, so a
    # failure here points there: these cases came in with its heavy-tail fix.
    gt = Gamma(2.5, 2.0)
    cases = (
        (Gamma(0.5, 2.0), -3.0, 0.0081650341),
        (Gamma(0.5, 2.0), 3.0, 0.3146568107),
        (Gamma(0.5, 2.0), 6.0, 0.6622542027),
        (Gamma(0.5, 6.0), 3.0, 0.3608589363),
        (Gamma(0.5, 6.0), 6.0, 0.6056723912),
        (LogNormal(1.0, 7.0), -3.0, 0.3395551567),
        (LogNormal(1.0, 7.0), 3.0, 0.4422368104),
        (LogNormal(1.0, 7.0), 50.0, 0.7191943068),
        (LogNormal(1.0, 4.0), 3.0, 0.4339271533),
        (LogNormal(1.0, 4.0), 50.0, 0.7962300978),
    )
    for (inc, x, p) in cases
        @test cdf(serial_interval(gt, inc), x) ≈ p rtol = 1.0e-6
    end

    # The far right tail, from direct integration.
    si = serial_interval(gt, LogNormal(1.6, 0.5))
    @test logpdf(si, 100.0) ≈ -22.7935 atol = 1.0e-3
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

@testitem "serial_interval accepts duck-typed distributions" begin
    using Distributions

    # A wrapper that implements the univariate interface without
    # subtyping `UnivariateDistribution`.
    struct Duck{D}
        d::D
    end
    for f in (:pdf, :logpdf, :cdf, :logcdf, :ccdf, :logccdf, :quantile)
        @eval Distributions.$f(x::Duck, t::Real) = $f(x.d, t)
    end
    for f in (:minimum, :maximum, :mean, :var, :std)
        @eval Distributions.$f(x::Duck) = $f(x.d)
    end
    Distributions.insupport(x::Duck, t::Real) = insupport(x.d, t)
    Base.rand(rng::Distributions.AbstractRNG, x::Duck) = rand(rng, x.d)
    Base.eltype(x::Duck) = eltype(x.d)

    gt = Gamma(2.5, 2.0)
    inc = LogNormal(1.6, 0.5)
    ref = serial_interval(gt, inc)
    for (g, i) in ((Duck(gt), inc), (gt, Duck(inc)), (Duck(gt), Duck(inc)))
        si = serial_interval(g, i)
        for x in (-2.0, 0.0, 3.0, 10.0)
            @test cdf(si, x) ≈ cdf(ref, x) rtol = 1.0e-6
        end
    end
end

@testitem "serial_interval rejects non-distribution inputs" begin
    using Distributions

    struct BareStruct end
    gt = Gamma(2.5, 2.0)
    for bad in (1.0, 2, [1.0, 2.0], nothing, missing, BareStruct())
        @test_throws ArgumentError serial_interval(bad, gt)
        @test_throws ArgumentError serial_interval(gt, bad)
    end
    # A number points to `Dirac` for a fixed delay.
    err = try
        serial_interval(gt, 5.0)
    catch e
        e
    end
    @test occursin("the incubation period", err.msg)
    @test occursin("Dirac(5.0)", err.msg)
end

@testitem "serial_interval with a duck-typed discrete law" begin
    using Distributions

    struct DiscreteDuck end
    for f in (:pdf, :logpdf, :cdf, :logcdf, :ccdf, :logccdf, :quantile)
        @eval Distributions.$f(::DiscreteDuck, x::Real) = $f(Poisson(3.0), x)
    end
    Distributions.minimum(::DiscreteDuck) = 0
    Distributions.maximum(::DiscreteDuck) = Inf
    Distributions.insupport(::DiscreteDuck, x::Real) =
        insupport(Poisson(3.0), x)
    Base.eltype(::Type{DiscreteDuck}) = Int

    gt = Gamma(2.5, 2.0)
    # As the generation time it would be integrated as a density.
    @test_throws ArgumentError serial_interval(DiscreteDuck(), gt)
    # As the incubation period its difference is an exact lattice fold.
    si = serial_interval(gt, DiscreteDuck())
    ref = serial_interval(gt, Poisson(3.0))
    for x in (-2.0, 0.0, 3.0, 10.0)
        @test cdf(si, x) ≈ cdf(ref, x) rtol = 1.0e-10
    end
end
