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
# At the same growth rate, the model with the narrower GT needs a smaller ``R``.

function euler_lotka_R(gt, r; h = 0.01, tmax = 300)
    grid = 0:h:tmax
    weighted = sum(t -> exp(-r * t) * pdf(gt, t), grid)
    laplace = h * weighted - h / 2 * pdf(gt, 0.0)
    return 1 / laplace
end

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
