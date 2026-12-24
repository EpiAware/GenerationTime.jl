@testsnippet DownstreamGTs begin
    using CensoredDistributions, Distributions, LoweredDistributions

    # GTs built by this package: the backward GT during growth, the GT
    # realised under isolation and the GT of a compartmental model.
    gt = Gamma(2.5, 2.0)
    gts = (
        GenerationTime.backward(gt, 0.1),
        GenerationTime.realised(gt, Gamma(3.0, 1.0)),
        generation_time(Coxian([0.2, 0.25], [1.0, 1.0]), [0.0, 0.5]),
    )
end

@testitem "delay_masses covers lags 0 to L - 1" setup = [DownstreamGTs] begin
    using ComposableRecurrences: delay_masses

    lags = 15
    for gt in gts
        w = delay_masses(gt, lags)
        dic = double_interval_censored(gt, Uniform(0, 1); interval = 1)
        @test length(w) == lags
        @test all(>=(0), w)
        @test sum(w) ≈ cdf(dic, lags - 1)
    end
end

@testitem "Recurrence takes a GT directly" setup = [DownstreamGTs] begin
    using ComposableRecurrences: Recurrence, delay_masses

    # A GT's lag 0 mass is same-day transmission, and the rest is the
    # kernel from lag 1. Both forms give the same incidence for the same Rt
    # path and history.
    R = [1.5 - 0.02t for t in 1:30]
    history = fill(10.0, 14)
    for gt in gts
        from_gt = Recurrence(gt; lags = 15)(R; history)
        w = delay_masses(gt, 15)
        from_masses = Recurrence(w[2:end]; same_day = w[1])(R; history)
        @test from_gt ≈ from_masses
        @test length(from_gt) == length(R)
    end
end

@testitem "lower gives a compartment chain for a GT" begin
    using Distributions, LoweredDistributions
    using LoweredDistributions: lowering_to_distribution

    # The backward GT of a Gamma GT is a Gamma, which lowers to stages.
    b = GenerationTime.backward(Gamma(3.0, 1.5), 0.1)
    chain = lower(b)
    @test chain isa ErlangChain
    @test only(chain.stages).stages == 3
    @test mean(lowering_to_distribution(chain)) ≈ mean(b)

    # Truncation is a change of measure, not a dwell time, so it is refused.
    gt = Gamma(2.5, 2.0)
    @test_throws ArgumentError lower(truncated(gt; upper = 20))
    @test mean(lowering_to_distribution(lower(gt))) ≈ mean(gt)
end
