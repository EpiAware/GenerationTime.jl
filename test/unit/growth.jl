@testitem "backward at r = 0 matches the GT" begin
    using Distributions

    gt = Gamma(2.5, 2.0)
    d = GenerationTime.backward(gt, 0.0)
    @test shape(d) == shape(gt)
    @test scale(d) ≈ scale(gt)
end

@testitem "backward of a Gamma GT stays Gamma" begin
    using Distributions

    α, θ, r = 2.5, 2.0, 0.15
    b = GenerationTime.backward(Gamma(α, θ), r)
    @test b isa Gamma
    @test shape(b) == α
    @test scale(b) ≈ θ / (1 + r * θ)
end

@testitem "backward shortens during growth and lengthens in decline" begin
    using Distributions

    gt = Gamma(2.5, 2.0)
    @test mean(GenerationTime.backward(gt, 0.15)) < mean(gt)
    @test mean(GenerationTime.backward(gt, -0.1)) > mean(gt)
end

@testitem "backward needs a finite moment generating function" begin
    using Distributions

    @test_throws DomainError GenerationTime.backward(Gamma(2.5, 2.0), -1.0)
end

@testitem "backward in decline needs a heavy-tailed GT truncated" begin
    using Distributions

    gt = LogNormal(1.5, 0.5)
    @test_throws DomainError GenerationTime.backward(gt, -0.1)
    capped = truncated(gt; upper = 60)
    b = GenerationTime.backward(capped, -0.1)
    @test cdf(b, 5.0) < cdf(capped, 5.0)
end

@testitem "backward at -r recovers the GT from a backward GT" begin
    using Distributions, QuadGK

    r = 0.12
    for gt in (Gamma(2.5, 2.0), LogNormal(1.5, 0.5))
        b = GenerationTime.backward(gt, r)
        g = GenerationTime.backward(b, -r)
        for t in (0.5, 2.0, 5.0, 12.0)
            @test pdf(g, t) ≈ pdf(gt, t) rtol = 1.0e-6
            @test cdf(g, t) ≈ cdf(gt, t) rtol = 1.0e-6
        end
    end
end

@testitem "backward matches the tilted density for a non-closed-form GT" begin
    using Distributions, QuadGK

    gt = LogNormal(1.5, 0.5)
    r = 0.1
    b = GenerationTime.backward(gt, r)
    M = quadgk(t -> pdf(gt, t) * exp(-r * t), 0, Inf)[1]
    for t in (1.0, 4.0, 10.0)
        @test pdf(b, t) ≈ pdf(gt, t) * exp(-r * t) / M rtol = 1.0e-6
    end
end

@testitem "a backward GT gives too small an R, and inverting it fixes R" begin
    using Distributions, ReproductionNumber
    using ReproductionNumber: GrowthRate

    gt = Gamma(2.5, 2.0)
    r = 0.1
    b = GenerationTime.backward(gt, r)
    R = reproduction_number(GrowthRate(gt), r)
    @test reproduction_number(GrowthRate(b), r) < R
    @test reproduction_number(
        GrowthRate(GenerationTime.backward(b, -r)), r
    ) ≈ R
end
