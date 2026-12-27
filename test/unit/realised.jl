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

@testitem "a GT from contact data is latent plus a cut-short contact" begin
    using Distributions, QuadGK
    using ConvolvedDistributions: convolved

    latent = Gamma(3.0, 1.0)
    contact = Exponential(2.0)
    infectious = Gamma(4.0, 1.0)
    gt = convolved(latent, GenerationTime.realised(contact, infectious))
    # The contact interval given that it ends before the infectious period.
    Z = quadgk(c -> pdf(contact, c) * ccdf(infectious, c), 0, Inf)[1]
    f(c) = pdf(contact, c) * ccdf(infectious, c) / Z
    for t in (1.0, 3.0, 6.0, 10.0)
        expected = quadgk(c -> f(c) * pdf(latent, t - c), 0, t)[1]
        @test pdf(gt, t) ≈ expected rtol = 1.0e-6
    end
end

@testitem "realised refuses a number for a delay" begin
    using Distributions

    gt = Gamma(2.5, 2.0)
    msg(f) = try
        f()
        ""
    catch e
        e isa ArgumentError ? e.msg : ""
    end
    @test occursin("Dirac(3.0)", msg(() -> GenerationTime.realised(gt, 3.0)))
    @test occursin(
        "the generation time",
        msg(() -> GenerationTime.realised(5.0, Gamma(3.0, 1.0)))
    )
    # A fixed delay as a Dirac truncates the GT at that time.
    d = GenerationTime.realised(gt, Dirac(3.0))
    @test cdf(d, 2.0) ≈ cdf(truncated(gt; upper = 3.0), 2.0)
end
