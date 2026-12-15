@testsnippet DownstreamGTs begin
    using ADTypes: AutoForwardDiff
    using Bijectors, CensoredDistributions, ConvolvedDistributions
    using Distributions, DistributionsInference, Optim
    using ForwardDiff: ForwardDiff

    # GT expressions a user can build today: a plain family, a sum of
    # stages and a GT fitted from censored, truncated pairs.
    pairs = [
        (delay = 4, upper = 12),
        (delay = 6, upper = 9),
        (delay = 3, upper = 10),
        (delay = 5, upper = 14),
    ]
    function pair_loglik(d, pairs)
        dic = double_interval_censored(
            d, Uniform(0, 1); upper = [p.upper for p in pairs], interval = 1
        )
        return logpdf(dic, [p.delay for p in pairs])
    end
    prob = distribution_to_logdensity(
        Gamma(2.0, 2.0), pairs; loglik = pair_loglik
    )
    res = Optim.optimize(
        logdensity_to_objective(prob), zeros(2), Optim.LBFGS();
        autodiff = AutoForwardDiff()
    )
    fitted = objective_to_distribution(prob, Optim.minimizer(res))
    stages = convolved(Gamma(1.5, 1.0), Exponential(2.0))
    gts = (Gamma(2.5, 2.0), stages, fitted)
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

    # A renewal kernel starts at lag 1, so the lag 0 mass is dropped.
    # Both forms give the same incidence for the same Rt path and history.
    R = [1.5 - 0.02t for t in 1:30]
    history = fill(10.0, 14)
    for gt in gts
        from_gt = Recurrence(gt; lags = 15)(R; history)
        from_masses = Recurrence(delay_masses(gt, 15)[2:end])(R; history)
        @test from_gt ≈ from_masses
        @test length(from_gt) == length(R)
    end
end

@testitem "lower gives a compartment chain for a GT" begin
    using Distributions, LoweredDistributions
    using LoweredDistributions: lowering_to_distribution

    chain = lower(Gamma(3.0, 1.5))
    @test chain isa ErlangChain
    @test only(chain.stages).stages == 3
    @test mean(lowering_to_distribution(chain)) ≈ mean(Gamma(3.0, 1.5))

    # Truncation is a change of measure, not a dwell time, so it is refused.
    gt = Gamma(2.5, 2.0)
    @test_throws ArgumentError lower(truncated(gt; upper = 20))
    @test mean(lowering_to_distribution(lower(gt))) ≈ mean(gt)
end
