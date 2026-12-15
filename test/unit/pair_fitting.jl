@testsnippet PairFitting begin
    using ADTypes: AutoForwardDiff
    using Bijectors, CensoredDistributions, Distributions
    using DistributionsInference, Optim
    using ForwardDiff: ForwardDiff
    using StableRNGs: StableRNG

    # Pairs with a uniform primary time in the first day, daily reporting
    # and follow-up ending `upper` days after the primary interval starts.
    function simulate_pairs(rng, gt, n)
        pairs = NamedTuple{(:delay, :upper), Tuple{Int, Int}}[]
        while length(pairs) < n
            upper = rand(rng, 5:15)
            delay = floor(Int, rand(rng) + rand(rng, gt))
            delay < upper && push!(pairs, (delay = delay, upper = upper))
        end
        return pairs
    end

    # The pair likelihood: one per-record censored and truncated law.
    function pair_loglik(d, pairs)
        uppers = [p.upper for p in pairs]
        delays = [p.delay for p in pairs]
        dic = double_interval_censored(
            d, Uniform(0, 1); upper = uppers, interval = 1
        )
        return logpdf(dic, delays)
    end

    # Maximum a posteriori fit through the DistributionsInference objective.
    function fit_pairs(template, pairs; loglik = pair_loglik)
        prob = distribution_to_logdensity(template, pairs; loglik)
        z0 = zeros(DistributionsInference.flat_dimension(template))
        res = Optim.optimize(
            logdensity_to_objective(prob), z0, Optim.LBFGS();
            autodiff = AutoForwardDiff()
        )
        return objective_to_distribution(prob, Optim.minimizer(res))
    end
end

@testitem "The per-record law scores each pair" setup = [PairFitting] begin
    pairs = [
        (delay = 4, upper = 12),
        (delay = 6, upper = 9),
        (delay = 3, upper = 10),
    ]
    d = Gamma(2.5, 2.0)
    manual = sum(pairs) do p
        dic = double_interval_censored(
            d, Uniform(0, 1); upper = p.upper, interval = 1
        )
        logpdf(dic, p.delay)
    end
    @test pair_loglik(d, pairs) ≈ manual
end

@testitem "Pair fitting recovers a truncated GT" setup = [PairFitting] begin
    truth = Gamma(2.5, 2.0)
    pairs = simulate_pairs(StableRNG(1), truth, 500)
    fit = fit_pairs(Gamma(2.0, 2.0), pairs)
    @test fit isa Gamma
    @test mean(fit) ≈ mean(truth) rtol = 0.1

    # Ignoring truncation shortens the estimated GT.
    no_truncation(d, ps) = sum(ps) do p
        dic = double_interval_censored(d, Uniform(0, 1); interval = 1)
        logpdf(dic, p.delay)
    end
    naive = fit_pairs(Gamma(2.0, 2.0), pairs; loglik = no_truncation)
    @test mean(naive) < mean(fit) - 0.5
end

@testitem "Pair fitting works for other templates" setup = [PairFitting] begin
    cases = (
        (LogNormal(1.5, 0.5), LogNormal(1.0, 1.0)),
        (Weibull(2.0, 6.0), Weibull(1.5, 5.0)),
    )
    for (truth, template) in cases
        fit = fit_pairs(template, simulate_pairs(StableRNG(2), truth, 500))
        @test fit isa typeof(template)
        @test median(fit) ≈ median(truth) rtol = 0.1
    end
end

@testitem "Pair fitting with a composed template" setup = [PairFitting] begin
    using ConvolvedDistributions

    # Incubation plus a delay: the stages are not separately identified,
    # but the law of their sum is.
    truth = convolved(Gamma(2.0, 1.0), Exponential(2.0))
    template = convolved(Gamma(1.5, 1.5), Exponential(1.0))
    fit = fit_pairs(template, simulate_pairs(StableRNG(4), truth, 500))
    @test fit isa typeof(template)
    @test mean(fit) ≈ mean(truth) rtol = 0.1
    @test median(fit) ≈ median(truth) rtol = 0.1
end

@testitem "Pair fitting runs through each PPL verb" setup = [PairFitting] begin
    using DynamicPPL, Turing, Wren
    using DynamicPPL: VarName
    using FlexiChains: FlexiChain
    using Random: Xoshiro

    pairs = simulate_pairs(StableRNG(3), Gamma(2.5, 2.0), 50)
    template = Gamma(2.0, 2.0)

    prob = distribution_to_logdensity(template, pairs; loglik = pair_loglik)
    @test prob isa DistributionsInference.FitLogDensity

    model = distribution_to_turing(template, pairs; loglik = pair_loglik)
    @test model isa DynamicPPL.Model
    θ = (; d = (; alpha = 2.5, theta = 2.0))
    @test DynamicPPL.loglikelihood(model, θ) ≈
        pair_loglik(Gamma(2.5, 2.0), pairs)
    turing_chain = sample(
        Xoshiro(1), model, NUTS(), 100;
        chain_type = FlexiChain{VarName}, progress = false
    )
    @test inference_to_distribution(template, turing_chain, mean) isa Gamma

    wren_model = distribution_to_wren(template, pairs; loglik = pair_loglik)
    wren_chain = Wren.nuts(
        Xoshiro(1), wren_model, 100; adtype = AutoForwardDiff()
    )
    @test inference_to_distribution(template, wren_chain, mean) isa Gamma
end
