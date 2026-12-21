@testitem "realised density is the GT thinned by the blocker" begin
    using Distributions, QuadGK
    using ComposedDistributions: compete, probs

    gt = Gamma(2.5, 2.0)
    iso = Gamma(3.0, 1.0)
    d = GenerationTime.realised(gt, iso)
    retained = probs(compete(:transmit => gt, :isolate => iso)).transmit
    expected = quadgk(t -> pdf(gt, t) * ccdf(iso, t), 0, Inf)[1]
    @test retained ≈ expected rtol = 1.0e-6
    @test retained ≈ 0.296 atol = 0.01
    for t in (0.5, 1.0, 2.0, 4.0, 8.0)
        @test pdf(d, t) ≈ pdf(gt, t) * ccdf(iso, t) / retained rtol = 1.0e-6
    end
    @test mean(d) < mean(gt)
end

@testitem "realised with a blocker that never fires is the GT" begin
    using Distributions

    gt = Gamma(2.5, 2.0)
    d = GenerationTime.realised(gt, Gamma(50.0, 10.0))
    for t in (0.5, 2.0, 5.0, 12.0)
        @test pdf(d, t) ≈ pdf(gt, t) rtol = 1.0e-5
        @test cdf(d, t) ≈ cdf(gt, t) rtol = 1.0e-5
    end
end

@testitem "realised with two blockers thins by both" begin
    using Distributions, QuadGK

    gt = Gamma(2.5, 2.0)
    b1 = Gamma(3.0, 1.0)
    b2 = Exponential(5.0)
    d = GenerationTime.realised(gt, b1, b2)
    w(t) = pdf(gt, t) * ccdf(b1, t) * ccdf(b2, t)
    M = quadgk(w, 0, Inf)[1]
    for t in (0.5, 2.0, 4.0)
        @test pdf(d, t) ≈ w(t) / M rtol = 1.0e-6
    end
end

@testitem "realised needs a blocker" begin
    using Distributions

    @test_throws ArgumentError GenerationTime.realised(Gamma(2.5, 2.0))
end
