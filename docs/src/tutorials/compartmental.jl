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

# ## From a GT to compartments
#
# `lower` turns a GT into a chain of compartments with the same mean.
# A gamma GT with shape 3 becomes three compartments.

stages = lower(Gamma(3.0, 1.5))

# Reading the chain back with constant infectiousness gives the GT of an SIR model whose infectious period is that gamma.
# It is the equilibrium residual of the infectious period, not the gamma itself, because infection can happen at any point in the infectious period.

back = generation_time(stages, ones(3))
(mean(back), mean(Gamma(3.0, 1.5)))

# ## From next-generation matrices
#
# Models are often written as the matrices of a next-generation calculation, as for `reproduction_number(NextGeneration(V), F)` in ReproductionNumber.
# `F` holds the rates of new infections into the infected stages and `V` the transitions between and out of them.
# `generation_time(F, V)` gives the same GT from those matrices when new infections all enter one stage.
# Here the latent stage also has an exit at rate μ that never becomes infectious.

μ = 0.1
F = [0.0 β; 0.0 0.0]
V = [σ + μ 0.0; -σ γ]
gt_exit = generation_time(F, V)
mean(gt_exit)

# Only those who reach the infectious stage transmit, and their latent period is exponential with rate σ + μ, so the mean GT is 1 / (σ + μ) + 1 / γ.

1 / (σ + μ) + 1 / γ
