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

    # The Laplace transform of the GT at r is its mgf at -r.
    @test R0 * mgf(gt, -r) ≈ 1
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
    using ReproductionNumber: NextGeneration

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
        # Latent mean plus the mean residual of an Erlang(n, nγ) period.
        n = k - 1
        @test mean(generation_time(stages, v)) ≈ 1 / σ + (n + 1) / (2n * γ)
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

@testitem "generation_time from F and V matches the stage form" begin
    using Distributions, LoweredDistributions
    using LoweredDistributions: subgenerator

    σ, γ, β = 0.2, 0.25, 0.5
    rates = [σ, 3γ, 3γ, 3γ]
    v = [0.0, β, β, β]
    stages = Coxian(rates, ones(4))
    F = [i == 1 ? v[j] : 0.0 for i in 1:4, j in 1:4]
    V = -permutedims(subgenerator(stages))

    gt = generation_time(F, V)
    ref = generation_time(stages, v)
    @test mean(gt) ≈ mean(ref)
    for t in (0.5, 2.0, 5.0, 9.0, 20.0)
        @test pdf(gt, t) ≈ pdf(ref, t)
        @test cdf(gt, t) ≈ cdf(ref, t)
    end
end

@testitem "generation_time from F and V handles an early exit" begin
    using Distributions, LoweredDistributions
    using ConvolvedDistributions: convolved

    # SEIR where the latent stage also exits at rate μ without becoming
    # infectious. Only those reaching I transmit, and their latent time is
    # exponential with rate σ + μ.
    σ, μ, γ, β = 0.2, 0.1, 0.25, 0.5
    F = [0.0 β; 0.0 0.0]
    V = [σ + μ 0.0; -σ γ]
    gt = generation_time(F, V)
    ref = convolved(Exponential(1 / (σ + μ)), Exponential(1 / γ))
    for t in (0.5, 2.0, 5.0, 9.0, 20.0)
        @test pdf(gt, t) ≈ pdf(ref, t) atol = 1.0e-10
    end
end

@testitem "generation_time from F and V normalises to R0" begin
    using Distributions, LoweredDistributions, ReproductionNumber
    using LinearAlgebra: LinearAlgebra

    σ, μ, γ, β = 0.2, 0.1, 0.25, 0.5
    F = [0.0 β; 0.0 0.0]
    V = [σ + μ 0.0; -σ γ]
    R0 = reproduction_number(ReproductionNumber.NextGeneration(V), F)
    @test R0 ≈ σ / (σ + μ) * β / γ

    # The density is the infectiousness profile divided by R0.
    gt = generation_time(F, V)
    profile = t -> F[1, :]' * LinearAlgebra.exp(-V * t)[:, 1]
    @test pdf(gt, 4.0) ≈ profile(4.0) / R0 rtol = 1.0e-8
end

@testitem "generation_time from F and V checks its inputs" begin
    using LoweredDistributions

    @test_throws ArgumentError generation_time(zeros(2, 2), [0.2 0.0; 0.0 0.25])
    @test_throws DimensionMismatch generation_time(ones(2, 2), ones(1, 1))
    F, V = [0.6 -0.1; 0.3 0.3], [0.4 0.0; 0.0 0.4]
    @test_throws "F[1, 2] = -0.1" generation_time(F, V)
    @test_throws "F[2, 1] = NaN" generation_time([0.6 0.2; NaN 0.3], V)
end

@testitem "Several entry stages need ReproductionNumber" begin
    # A fresh process with LoweredDistributions but not ReproductionNumber,
    # in the environment the tests run in, which has LoweredDistributions.
    env = Base.active_project()
    code = """
    using GenerationTime, LoweredDistributions
    try
        generation_time([0.5 0.0; 0.0 0.5], [0.2 0.0; 0.0 0.25])
    catch err
        print(sprint(showerror, err))
    end
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$env -e $code`
    @test occursin("using ReproductionNumber", read(cmd, String))
end

@testitem "generation_time from F and V is differentiable" begin
    using Distributions, LoweredDistributions
    using ForwardDiff: ForwardDiff

    f = function (θ)
        σ, μ, γ, β = θ
        F = [0.0 β; 0.0 0.0]
        V = [σ + μ 0.0; -σ γ]
        return logpdf(generation_time(F, V), 6.0)
    end
    θ = [0.2, 0.1, 0.25, 0.5]
    grad = ForwardDiff.gradient(f, θ)
    fd = map(eachindex(θ)) do i
        e = [j == i ? 1.0e-6 : 0.0 for j in eachindex(θ)]
        (f(θ + e) - f(θ - e)) / 2.0e-6
    end
    @test grad ≈ fd rtol = 1.0e-5
    @test grad[4] ≈ 0 atol = 1.0e-8
end

@testitem "Several entry stages give the eigenvector-weighted GT" begin
    using Distributions, LoweredDistributions, ReproductionNumber
    using LinearAlgebra: LinearAlgebra, dot

    # Two groups, each infecting both, each with a latent-free infectious
    # stage and a small flow from group 1 to group 2.
    F = [0.4 0.1; 0.2 0.3]
    V = [0.25 0.0; -0.05 0.35]
    gt = generation_time(F, V)
    _, w, u = ReproductionNumber.next_generation_eigen(F, V)
    profile = t -> dot(u, F * LinearAlgebra.exp(-V * t) * w)
    norm = dot(u, F * (V \ w))
    for t in (0.5, 2.0, 5.0, 10.0)
        @test pdf(gt, t) ≈ profile(t) / norm rtol = 1.0e-8
    end
    @test norm ≈ reproduction_number(ReproductionNumber.NextGeneration(V), F)
end

@testitem "Several entry stages satisfy Euler-Lotka at the growth rate" begin
    using Distributions, LoweredDistributions, ReproductionNumber
    using LinearAlgebra: dot, eigvals

    F = [0.4 0.1; 0.2 0.3]
    V = [0.25 0.0; -0.05 0.35]
    r = maximum(real, eigvals(F - V))
    @test r > 0
    λ, w, u = ReproductionNumber.next_generation_eigen(F, V; r)
    @test λ ≈ 1
    gt = generation_time(F, V; r)

    # The normalising constant times the Laplace transform at r is one.
    norm = dot(u, F * (V \ w))
    @test norm * mgf(gt, -r) ≈ 1

    # That constant, R_r, is not R0, because the weights depend on r.
    R0 = reproduction_number(ReproductionNumber.NextGeneration(V), F)
    @test abs(norm - R0) > 1.0e-3
end

@testitem "One entry stage does not depend on r" begin
    using Distributions, LoweredDistributions, ReproductionNumber

    F = [0.0 0.5; 0.0 0.0]
    V = [0.3 0.0; -0.2 0.25]
    w, v = GenerationTime._entry_weights(F, V, 0.1)
    @test w ≈ [1.0, 0.0] atol = 1.0e-12
    @test v / v[2] ≈ F[1, :] / F[1, 2]
    for r in (0.0, 0.1)
        @test mean(generation_time(F, V; r)) ≈ 1 / 0.3 + 1 / 0.25
    end
end

@testitem "Several entry stages are differentiable" begin
    using Distributions, LoweredDistributions, ReproductionNumber
    using ForwardDiff: ForwardDiff

    f = function (θ)
        x = exp.(θ)
        F = [x[1] x[2]; x[3] x[4]]
        V = [x[5] zero(x[5]); -0.05 x[5] + 0.1]
        return logpdf(generation_time(F, V; r = 0.05), 3.0)
    end
    θ = log.([0.4, 0.1, 0.2, 0.3, 0.25])
    grad = ForwardDiff.gradient(f, θ)
    fd = map(eachindex(θ)) do i
        e = [j == i ? 1.0e-6 : 0.0 for j in eachindex(θ)]
        (f(θ + e) - f(θ - e)) / 2.0e-6
    end
    @test grad ≈ fd rtol = 1.0e-5
end

@testitem "Identical groups that do not mix give an informative error" begin
    using LoweredDistributions, ReproductionNumber

    # Two identical groups that never infect each other: the mix of new
    # infections across them is not determined.
    F = [0.5 0.0; 0.0 0.5]
    V = [0.25 0.0; 0.0 0.25]
    @test_throws "is repeated" generation_time(F, V)
end

@testitem "generation_time(F, V) checks the growth rate" begin
    using Distributions, LoweredDistributions, ReproductionNumber

    # Several entry stages: ReproductionNumber checks that r is above minus
    # the slowest exit rate of V, here 0.2.
    F = [0.6 0.2; 0.3 0.3]
    V = [0.4 0.0; 0.0 0.2]
    for r in (-0.2, -0.25, -0.5, Inf, NaN)
        @test_throws ArgumentError generation_time(F, V; r)
    end
    @test mean(generation_time(F, V; r = -0.1)) > 0

    # One entry stage: r does not change the GT, and with ReproductionNumber
    # loaded it has the same lower bound, here minus 0.2.
    F1 = [0.0 0.5; 0.0 0.0]
    V1 = [0.2 0.0; -0.2 0.25]
    @test mean(generation_time(F1, V1; r = -0.1)) ≈ 9.0
    @test mean(generation_time(F1, V1; r = 0.3)) ≈ 9.0
    @test_throws ArgumentError generation_time(F1, V1; r = -0.3)
    @test_throws ArgumentError generation_time(F1, V1; r = Inf)
end

@testitem "generation_time(F, V) differentiates through a zero entry of F" begin
    using Distributions, LoweredDistributions, ReproductionNumber
    using ForwardDiff: ForwardDiff

    # A second entry rate p at exactly zero: new infections enter one stage,
    # but the gradient in p is that of the two-entry GT. A rate cannot be
    # negative, so the difference is one-sided. With ReproductionNumber
    # loaded the eigenvector path is taken whatever the values of F, which
    # the growth-rate test above also shows, so every backend sees it.
    V = [0.4 0.0; -0.1 0.2]
    f(p) = logpdf(generation_time([0.0 0.5; p[1] 0.0], V), 3.0)
    h = 1.0e-7
    fd = (f([h]) - f([0.0])) / h
    @test abs(fd) > 1
    @test ForwardDiff.gradient(f, [0.0])[1] ≈ fd rtol = 1.0e-4
end

@testitem "generation_time follows rates that change after infection" begin
    using LoweredDistributions, Distributions, LinearAlgebra
    using LoweredDistributions: ctmc
    chain = ctmc(:e => (:i => 0.5,), :i => (:r => 0.5,))
    faster = PiecewiseCTMC(chain, [4.0], [1.0, 3.0])
    v = [0.0, 1.0]
    gt = generation_time(faster, v)

    # By hand: the stage probabilities are e₁ᵀ exp(Q₁ t) up to day 4 and then
    # follow Q₂ = 3 Q₁, so the integrals of exp(Q t) and t exp(Q t) on each
    # piece give the infectiousness-weighted mass and first moment.
    Q1 = [-0.5 0.5; 0.0 -0.5]
    Q2 = 3 .* Q1
    E = exp(4 .* Q1)
    mass = inv(Q1) * (E - I) - E * inv(Q2)
    moment = 4 .* inv(Q1) * E - inv(Q1)^2 * (E - I) +
        E * (inv(Q2)^2 - 4 .* inv(Q2))
    e1 = [1.0, 0.0]
    @test mean(gt) ≈ (e1' * moment * v) / (e1' * mass * v) rtol = 1.0e-6
    @test mean(generation_time(chain, v)) ≈ 4.0
    @test cdf(GenerationTime.backward(gt, 0.1), 3.0) > cdf(gt, 3.0)
end

@testitem "generation_time hints at stages and a vector of rates" begin
    using Distributions, LoweredDistributions

    function hint(args...)
        err = try
            generation_time(args...)
        catch e
            e
        end
        return sprint(showerror, err)
    end
    @test occursin("`lower(d)`", hint(Exponential(4.0), [1.0]))
    seir = Coxian([0.2, 0.25], [1.0, 1.0])
    @test occursin("one rate per stage", hint(seir, 0.5))
end
