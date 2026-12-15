@testitem "SEIR generation time is latent plus infectious wait" begin
    using Distributions, LoweredDistributions
    using ConvolvedDistributions: convolved

    σ, γ, β = 0.2, 0.25, 0.5
    gt = generation_time(Coxian([σ, γ], [1.0, 1.0]), [0.0, β])
    ref = convolved(Exponential(1 / σ), Exponential(1 / γ))

    @test gt isa UnivariateDistribution
    @test mean(gt) ≈ 1 / σ + 1 / γ
    for t in (0.5, 2.0, 5.0, 9.0, 20.0)
        @test pdf(gt, t) ≈ pdf(ref, t) atol = 1.0e-10
        @test cdf(gt, t) ≈ cdf(ref, t) atol = 1.0e-10
    end
end

@testitem "Erlang infectious stages match the stage-sum mixture" begin
    using Distributions, LoweredDistributions
    using ConvolvedDistributions: convolved

    σ, γ, β = 0.2, 0.25, 0.5
    rates = [σ, 3γ, 3γ, 3γ]
    v = [0.0, β, β, β]
    gt = generation_time(Coxian(rates, ones(4)), v)

    # Transmission from infectious stage k is the latent wait plus k
    # exponential waits at rate 3γ, weighted by the infectiousness spent in
    # stage k.
    sums = [convolved(Exponential(1 / σ), Erlang(k, 1 / (3γ))) for k in 1:3]
    w = v[2:4] ./ rates[2:4]
    oracle = MixtureModel(sums, w ./ sum(w))
    for t in (0.5, 2.0, 5.0, 9.0, 20.0)
        @test pdf(gt, t) ≈ pdf(oracle, t) atol = 1.0e-10
        @test cdf(gt, t) ≈ cdf(oracle, t) atol = 1.0e-10
    end

    # Latent mean plus the mean residual infectious time.
    D = Erlang(3, 1 / (3γ))
    @test mean(gt) ≈ 1 / σ + (var(D) + mean(D)^2) / (2mean(D))
end

@testitem "Generation time satisfies Euler-Lotka at the growth rate" begin
    using Distributions, LoweredDistributions, LinearAlgebra
    using LoweredDistributions: subgenerator

    σ, γ, β = 0.2, 0.25, 0.5
    rates = [σ, 3γ, 3γ, 3γ]
    v = [0.0, β, β, β]
    stages = Coxian(rates, ones(4))
    gt = generation_time(stages, v)

    # Linearised infected dynamics: stage flows plus new infections into
    # the first stage. The growth rate is the dominant eigenvalue.
    inflow = [i == 1 ? v[j] : 0.0 for i in 1:4, j in 1:4]
    J = transpose(subgenerator(stages)) + inflow
    r = maximum(real, eigvals(J))
    R0 = sum(v ./ rates)

    # Trapezoid rule for the Laplace transform of the GT at r.
    h = 0.01
    ts = 0:h:400
    laplace = h * sum(t -> exp(-r * t) * pdf(gt, t), ts) - h / 2 * pdf(gt, 0.0)
    @test R0 * laplace ≈ 1 atol = 1.0e-5
end

@testitem "Lowered GT round trips through an SIR model" begin
    using Distributions, LoweredDistributions
    using LoweredDistributions: initial_distribution

    # An SIR model with an Erlang infectious period and constant
    # infectiousness has the equilibrium residual of that period as its GT.
    period = Gamma(3.0, 1.5)
    stages = lower(period)
    k = length(initial_distribution(stages))
    gt = generation_time(stages, ones(k))
    for t in (0.5, 2.0, 4.5, 9.0, 15.0)
        @test pdf(gt, t) ≈ ccdf(period, t) / mean(period) atol = 1.0e-10
    end
end

@testitem "generation_time is differentiable in rates and infectiousness" begin
    using Distributions, LoweredDistributions
    using ForwardDiff: ForwardDiff

    f = θ -> logpdf(
        generation_time(Coxian(θ[1:2], [1.0, 1.0]), [0.0, θ[3]]), 6.0
    )
    θ = [0.2, 0.25, 0.5]
    grad = ForwardDiff.gradient(f, θ)
    @test all(isfinite, grad)
    fd = map(eachindex(θ)) do i
        e = [j == i ? 1.0e-6 : 0.0 for j in eachindex(θ)]
        (f(θ + e) - f(θ - e)) / 2.0e-6
    end
    @test grad ≈ fd rtol = 1.0e-5
end

@testitem "Normalising constant is R0 from the next-generation matrix" begin
    using Distributions, LoweredDistributions, ReproductionNumber
    using LoweredDistributions: subgenerator

    σ, γ, β = 0.2, 0.25, 0.5
    for (rates, v) in (
            ([σ, γ], [0.0, β]),
            ([σ, 3γ, 3γ, 3γ], [0.0, β, β, β]),
        )
        k = length(rates)
        stages = Coxian(rates, ones(k))
        R0 = sum(v ./ rates)

        # New infections enter the first stage at rate v from each stage.
        F = [i == 1 ? v[j] : 0.0 for i in 1:k, j in 1:k]
        V = -permutedims(subgenerator(stages))
        @test reproduction_number(NextGeneration(V), F) ≈ R0
        @test reproduction_number(NextGeneration(stages), F) ≈ R0
        @test mean(generation_time(stages, v)) > 0
    end
end

@testitem "generation_time points to its extension when unloaded" begin
    # A fresh process with only GenerationTime loaded, so the extension is
    # missing and the hint fires.
    root = pkgdir(GenerationTime)
    code = """
    using GenerationTime
    try
        generation_time(1.0, [1.0])
    catch err
        print(sprint(showerror, err))
    end
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$root -e $code`
    msg = read(cmd, String)
    @test occursin("using LoweredDistributions", msg)
end
