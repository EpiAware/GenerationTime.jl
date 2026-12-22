# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# AD-fixture registry implementing the EpiAwarePackageTools `ADRegistry`
# contract: scenarios (each with a ForwardDiff reference), a backend list,
# and broken/skip bookkeeping, consumed by the shared harness
# (`test/ad/setup.jl`). Each package log density gets one scenario here.
module ADFixtures

using ADTypes: AutoForwardDiff, AutoReverseDiff, AutoEnzyme, AutoMooncake,
    AutoMooncakeForward
using DifferentiationInterface: DifferentiationInterface, Constant
import DifferentiationInterfaceTest as DIT
import ForwardDiff, ReverseDiff, Enzyme, Mooncake
using CensoredDistributions: double_interval_censored
using ComposableRecurrences: delay_masses
using Distributions: Gamma, LogNormal, Uniform, logpdf
using GenerationTime: serial_interval, generation_time, backward, realised
using LoweredDistributions: Coxian
using ReproductionNumber: ReproductionNumber

export scenarios, backends, broken_scenario_names,
    backend_broken_scenarios, backend_skip_scenarios

# ForwardDiff reference gradient for a scenario function.
function _reference(f, θ, contexts)
    return DifferentiationInterface.gradient(
        f, AutoForwardDiff(), θ, contexts...
    )
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios. Each is a `DIT.Scenario{:gradient, :out}` whose
`res1` carries a ForwardDiff reference when `with_reference = true`. Fixed
inputs, such as the incubation parameters, are numeric `Constant` contexts.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    out = DIT.Scenario{:gradient, :out}[]
    category === :marginal || return out

    # Serial interval log density in the log GT parameters. The log
    # scale keeps the zeroed input some backends prepare with valid.
    θ = log.([2.5, 2.0])
    contexts = (Constant([1.6, 0.5]), Constant(3.0))
    f = function (θ, inc, x)
        gt = Gamma(exp(θ[1]), exp(θ[2]))
        si = serial_interval(gt, LogNormal(inc[1], inc[2]))
        return logpdf(si, x)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            f, θ, contexts...; name = "serial_interval logpdf",
            res1 = with_reference ? _reference(f, θ, contexts) : nothing
        )
    )

    # Censored, right-truncated pair log-likelihood in the log GT
    # parameters: one per-record law from the vector of upper bounds.
    contexts = (Constant([4.0, 6.0, 3.0]), Constant([12.0, 9.0, 10.0]))
    g = function (θ, delays, uppers)
        dic = double_interval_censored(
            Gamma(exp(θ[1]), exp(θ[2])), Uniform(0.0, 1.0);
            upper = uppers, interval = 1
        )
        return logpdf(dic, delays)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            g, θ, contexts...; name = "pair log-likelihood",
            res1 = with_reference ? _reference(g, θ, contexts) : nothing
        )
    )

    # Daily GT masses for a renewal kernel in the log GT parameters.
    lags = 15
    h = (θ, n) -> sum(delay_masses(Gamma(exp(θ[1]), exp(θ[2])), n))
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            h, θ, Constant(lags); name = "delay_masses sum",
            res1 = with_reference ? _reference(h, θ, (Constant(lags),)) :
                nothing
        )
    )

    # Compartmental GT log density in the log stage rates and the log
    # infectiousness of the infectious stage, for an SEIR model.
    ϕ = log.([0.2, 0.25, 0.5])
    k = function (ϕ, t)
        r = exp.(ϕ[1:2])
        gt = generation_time(Coxian(r, [1.0, 1.0]), [0.0, exp(ϕ[3])])
        return logpdf(gt, t)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            k, ϕ, Constant(6.0); name = "generation_time logpdf",
            res1 = with_reference ? _reference(k, ϕ, (Constant(6.0),)) :
                nothing
        )
    )

    # Compartmental GT from next-generation matrices in the log rates (σ, μ,
    # γ) and log transmission rate β of an SEIR model with an early exit.
    ψ = log.([0.2, 0.1, 0.25, 0.5])
    fv = function (ψ, t)
        σ, μ, γ, β = exp.(ψ)
        F = [0.0 β; 0.0 0.0]
        V = [σ + μ 0.0; -σ γ]
        return logpdf(generation_time(F, V), t)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            fv, ψ, Constant(6.0); name = "generation_time(F, V) logpdf",
            res1 = with_reference ? _reference(fv, ψ, (Constant(6.0),)) :
                nothing
        )
    )

    # Two groups that both receive new infections, at a positive growth
    # rate, in the log transmission rates and log recovery rate.
    ϕ2 = log.([0.4, 0.1, 0.2, 0.3, 0.25])
    multi = function (ϕ, t)
        x = exp.(ϕ)
        F = [x[1] x[2]; x[3] x[4]]
        V = [x[5] zero(x[5]); -0.05 x[5] + 0.1]
        return logpdf(generation_time(F, V; r = 0.05), t)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            multi, ϕ2, Constant(3.0);
            name = "generation_time(F, V; r) several entries logpdf",
            res1 = with_reference ? _reference(multi, ϕ2, (Constant(3.0),)) :
                nothing
        )
    )

    # Compartmental GT from next-generation matrices with a second entry
    # rate at exactly zero: the gradient in that rate must still flow.
    p0 = [0.0]
    zero_entry = function (p, t)
        F = [0.0 0.5; p[1] 0.0]
        V = [0.4 0.0; -0.1 0.2]
        return logpdf(generation_time(F, V), t)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            zero_entry, p0, Constant(3.0);
            name = "generation_time(F, V) zero entry logpdf",
            res1 = with_reference ?
                _reference(zero_entry, p0, (Constant(3.0),)) : nothing
        )
    )

    # Backward GT during growth, in the log Gamma parameters and the
    # growth rate.
    η = [log(2.5), log(2.0), 0.15]
    bwd = function (η, t)
        return logpdf(backward(Gamma(exp(η[1]), exp(η[2])), η[3]), t)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            bwd, η, Constant(3.0); name = "backward logpdf",
            res1 = with_reference ? _reference(bwd, η, (Constant(3.0),)) :
                nothing
        )
    )

    # Realised GT under one blocker, in the log Gamma parameters.
    ζ = [log(2.5), log(2.0)]
    rlsd = function (ζ, t)
        gt = Gamma(exp(ζ[1]), exp(ζ[2]))
        return logpdf(realised(gt, Gamma(3.0, 1.0)), t)
    end
    push!(
        out,
        DIT.Scenario{:gradient, :out}(
            rlsd, ζ, Constant(3.0); name = "realised logpdf",
            res1 = with_reference ? _reference(rlsd, ζ, (Constant(3.0),)) :
                nothing
        )
    )
    return out
end

@doc raw"""
    backends()

The AD backends to test, as `(; name, backend)` named tuples. Seeded to match
every backend `test/ad/scenarios.jl` emits a testitem for, so a fresh package
passes its AD suite out of the box; trim to the subset the package actually
supports.
"""
function backends()
    return [
        (name = "ForwardDiff", backend = AutoForwardDiff()),
        (
            name = "ReverseDiff (tape)",
            backend = AutoReverseDiff(compile = false),
        ),
        (
            name = "ReverseDiff (compiled)",
            backend = AutoReverseDiff(compile = true),
        ),
        (name = "Enzyme forward", backend = AutoEnzyme(mode = Enzyme.Forward)),
        (name = "Enzyme reverse", backend = AutoEnzyme(mode = Enzyme.Reverse)),
        (name = "Mooncake reverse", backend = AutoMooncake(config = nothing)),
        (name = "Mooncake forward", backend = AutoMooncakeForward()),
    ]
end

"Scenario names broken on every backend."
broken_scenario_names() = String[]

"Per-backend broken scenario names (`Dict{String, Set{String}}`)."
backend_broken_scenarios() = Dict{String, Set{String}}()

"Per-backend scenario names too unstable to run at all."
backend_skip_scenarios() = Dict{String, Set{String}}()

end # module ADFixtures
