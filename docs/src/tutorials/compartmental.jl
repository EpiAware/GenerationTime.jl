# # [Generation times of compartmental models](@id compartmental)
#
# A compartmental model moves each infected individual through stages, such as latent then infectious.
# Its generation time (GT) is the time from infection to an onward infection.
# `generation_time` reads it off the stages, and `lower` from LoweredDistributions goes the other way.
#
# ## From an SEIR model to its GT
#
# An SEIR model has an exponential latent stage at rate σ and an exponential infectious stage at rate γ.
# Only the infectious stage transmits, at rate β.
# The stages are a `Coxian` that always moves on from the latent stage.

using GenerationTime, LoweredDistributions, Distributions
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

σ, γ, β = 0.2, 0.25, 0.5
seir = Coxian([σ, γ], [1.0, 1.0])
gt = generation_time(seir, [0.0, β])
mean(gt)

# The mean GT is the mean latent period plus the mean infectious period, 5 + 4 = 9 days.
# The model's basic reproduction number is the expected infectiousness, β / γ = 2.
#
# ## Stages change the GT
#
# Splitting the infectious period into three Erlang stages with the same mean makes its duration less variable.
# Fewer infections happen late, so the mean GT falls from 9 to about 7.7 days.

seir3 = Coxian([σ, 3γ, 3γ, 3γ], ones(4))
gt3 = generation_time(seir3, [0.0, β, β, β])
(mean(gt3), round(std(gt3); digits = 2), round(std(gt); digits = 2))

# The Erlang stages concentrate the GT around its peak and thin its tail.

ts = 0:0.1:30
one, three = "One infectious stage", "Three infectious stages"
stage_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), model = one),
    DataFrame(t = ts, density = pdf.(gt3, ts), model = three)
)
draw(
    data(stage_df) *
        mapping(:t, :density, color = :model) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)

# ## Growth rate and R
#
# A GT links the growth rate ``r`` of an epidemic to ``R`` through the Euler-Lotka equation, ``R = 1 / \int e^{-r t} g(t) \, dt``.
# The integral is the moment generating function of the GT at ``-r``, which `mgf` gives in closed form.
# At the same growth rate, the model with the narrower GT needs a smaller ``R``.

euler_lotka_R(gt, r) = 1 / mgf(gt, -r)

rs = 0.0:0.01:0.2
R_df = vcat(
    DataFrame(r = rs, R = euler_lotka_R.(Ref(gt), rs), model = one),
    DataFrame(r = rs, R = euler_lotka_R.(Ref(gt3), rs), model = three)
)
draw(
    data(R_df) *
        mapping(:r, :R, color = :model) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Growth rate r (per day)", ylabel = "R"),
    legend = (position = :bottom,)
)

# ## From a GT to compartments
#
# `lower` turns a GT into a chain of compartments with the same mean.
# A gamma GT with shape 3 becomes three compartments.

stages = lower(Gamma(3.0, 1.5))

# Reading the chain back with constant infectiousness gives the GT of an SIR model whose infectious period is that gamma.
# It is the equilibrium residual of the infectious period, not the gamma itself, because infection can happen at any point in the infectious period.

back = generation_time(stages, ones(3))
(mean(back), mean(Gamma(3.0, 1.5)))

# The GT from the chain lies on the equilibrium residual ``P(D > t) / E[D]`` of the gamma infectious period ``D``.

period = Gamma(3.0, 1.5)
residual = ccdf.(period, ts) ./ mean(period)
back_df = vcat(
    DataFrame(t = ts, density = pdf.(back, ts), curve = "GT from the chain"),
    DataFrame(t = ts, density = residual, curve = "Equilibrium residual"),
    DataFrame(t = ts, density = pdf.(period, ts), curve = "Infectious period")
)
draw(
    data(back_df) *
        mapping(:t, :density, color = :curve, linestyle = :curve) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)

# ## From next-generation matrices
#
# Models are often written as the matrices of a next-generation calculation, as for `reproduction_number(NextGeneration(V), F)` in ReproductionNumber.
# The matrix `F` holds the rates of new infections into the infected stages, and
# `V` holds the transitions between and out of them.
# From those matrices, `generation_time(F, V)` gives the same GT when new
# infections all enter one stage.
# Here the latent stage also has an exit at rate μ that never becomes infectious.

μ = 0.1
F = [0.0 β; 0.0 0.0]
V = [σ + μ 0.0; -σ γ]
gt_exit = generation_time(F, V)
mean(gt_exit)

# Only those who reach the infectious stage transmit, and their latent period is exponential with rate σ + μ, so the mean GT is 1 / (σ + μ) + 1 / γ.

1 / (σ + μ) + 1 / γ

# The early exit removes people before they become infectious and shortens the latent period of those who do, so the GT moves towards zero.

exit_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), model = "No early exit"),
    DataFrame(
        t = ts, density = pdf.(gt_exit, ts), model = "Early exit at rate μ"
    )
)
draw(
    data(exit_df) *
        mapping(:t, :density, color = :model) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)

# ## From a Catalyst model
#
# A model written as a Catalyst reaction system gives its `F` and `V` through `next_generation_matrices` in LoweredDistributions.
# It linearises the infected species at the disease-free state, given a value for every parameter and every non-infected species, keyed by the network's own symbols.

using Catalyst
using LoweredDistributions: next_generation_matrices

seir_rs = @reaction_network begin
    β, S + I --> E + I
    σ, E --> I
    γ, I --> R
end
dfe = Dict(
    seir_rs.β => β, seir_rs.σ => σ, seir_rs.γ => γ,
    seir_rs.S => 1.0, seir_rs.R => 0.0
)
F_rs, V_rs = next_generation_matrices(seir_rs, [seir_rs.E, seir_rs.I], dfe)

# These are the matrices of the plain SEIR model from the first section, without the early exit, so the GT is the SEIR GT from there.

gt_rs = generation_time(F_rs, V_rs)
(mean(gt_rs), mean(gt))

# ## Several entry stages
#
# In a model with two groups, new infections enter both groups, so `F` has two non-zero rows.
# Here group 1 has a shorter infectious period and both groups infect each other.
# The GT then depends on which group new infections enter and how much each group goes on to transmit.
# `generation_time` weights the groups by the dominant eigenvectors of ``F (rI + V)^{-1}``, which ReproductionNumber supplies when it is loaded.

using ReproductionNumber
using LinearAlgebra: eigvals

F2 = [0.6 0.2; 0.3 0.3]
V2 = [0.4 0.0; 0.0 0.2]
R0 = reproduction_number(ReproductionNumber.NextGeneration(V2), F2)

# At `r = 0` the groups are weighted as in a cohort at ``R_0``.
# At the epidemic's growth rate they are weighted as new infections are actually distributed while the epidemic grows, which gives the intrinsic generation interval.

r_growth = maximum(real, eigvals(F2 - V2))
gt_R0 = generation_time(F2, V2)
gt_r = generation_time(F2, V2; r = r_growth)
(
    r = round(r_growth; digits = 3), mean_R0 = round(mean(gt_R0); digits = 2),
    mean_r = round(mean(gt_r); digits = 2),
)

# Euler-Lotka with this GT gives back the normalising constant at the growth rate, ``R_r = u^\top F V^{-1} w``, not ``R_0``.
# The weights ``u`` and ``w`` depend on `r`, so the two differ when new infections enter several stages.

(R_r = round(1 / mgf(gt_r, -r_growth); digits = 3), R0 = round(R0; digits = 3))

# Growth shifts new infections towards the group that transmits sooner, so the intrinsic GT is shorter.

entry_df = vcat(
    DataFrame(t = ts, density = pdf.(gt_R0, ts), weighting = "At r = 0"),
    DataFrame(
        t = ts, density = pdf.(gt_r, ts), weighting = "At the growth rate"
    )
)
draw(
    data(entry_df) *
        mapping(:t, :density, color = :weighting) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
