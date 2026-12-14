@testsnippet DownstreamGTs begin
    using ADTypes: AutoForwardDiff
    using Bijectors, CensoredDistributions, ConvolvedDistributions
    using Distributions, DistributionsInference, Optim
    using ForwardDiff: ForwardDiff

    # GT expressions a user can build today: a plain family, a sum of
    # stages and a GT fitted with `pairs_loglik`.
    pairs = [
        (delay = 4, upper = 12),
        (delay = 6, upper = 9),
        (delay = 3, upper = 10),
        (delay = 5, upper = 14),
    ]
    prob = distribution_to_logdensity(
        Gamma(2.0, 2.0), pairs; loglik = pairs_loglik(; interval = 1)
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
        dic = double_interval_censored(gt; interval = 1)
        @test length(w) == lags
        @test all(>=(0), w)
        @test sum(w) ≈ cdf(dic, lags - 1)
    end
end

@testitem "Recurrence takes a GT directly" setup = [DownstreamGTs] begin
    using ComposableRecurrences: Recurrence, delay_masses

    # A renewal kernel starts at lag 1, so the lag 0 mass is dropped.
    for gt in gts
        r = Recurrence(gt; lags = 15)
        r_masses = Recurrence(delay_masses(gt, 15)[2:end])
        @test r.kernel == r_masses.kernel
        @test r.coupling == r_masses.coupling
        @test r.modifiers == r_masses.modifiers
    end
end

@testitem "lower gives a compartment chain for a GT" begin
    using Distributions, LoweredDistributions

    chain = lower(Gamma(3.0, 1.5))
    @test chain isa ErlangChain
    @test only(chain.stages).stages == 3
    @test mean(lowering_to_distribution(chain)) ≈ mean(Gamma(3.0, 1.5))

    # Truncation is a change of measure, not a dwell time, so it is refused.
    gt = Gamma(2.5, 2.0)
    @test_throws ArgumentError lower(truncated(gt; upper = 20))
    @test mean(lowering_to_distribution(lower(gt))) ≈ mean(gt)
end
