@testitem "backward and forward at r = 0 match the GT" begin
    using Distributions

    gt = Gamma(2.5, 2.0)
    for d in (GenerationTime.backward(gt, 0.0), GenerationTime.forward(gt, 0.0))
        @test shape(d) == shape(gt)
        @test scale(d) ≈ scale(gt)
    end
end

@testitem "backward of a Gamma GT stays Gamma" begin
    using Distributions

    α, θ, r = 2.5, 2.0, 0.15
    b = GenerationTime.backward(Gamma(α, θ), r)
    @test b isa Gamma
    @test shape(b) == α
    @test scale(b) ≈ θ / (1 + r * θ)
end

@testitem "backward shortens and forward lengthens during growth" begin
    using Distributions

    gt = Gamma(2.5, 2.0)
    @test mean(GenerationTime.backward(gt, 0.15)) < mean(gt)
    @test mean(GenerationTime.forward(gt, 0.15)) > mean(gt)
    @test mean(GenerationTime.backward(gt, -0.1)) > mean(gt)
end

@testitem "forward needs a finite moment generating function" begin
    using Distributions

    @test_throws DomainError GenerationTime.forward(Gamma(2.5, 2.0), 1.0)
    @test_throws DomainError GenerationTime.backward(Gamma(2.5, 2.0), -1.0)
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
