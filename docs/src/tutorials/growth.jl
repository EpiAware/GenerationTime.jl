# # [Growth and the backward generation time](@id growth)
#
# A generation time (GT) seen during an epidemic depends on which way you look.
# Looking back from people infected today, recent infectors are over-represented when incidence grows, because there were more infections recently.
# `GenerationTime.backward` gives that backward GT from the GT and the growth rate.
#
# ## Looking back shortens the GT
#
# During steady growth at rate ``r``, the backward GT has density proportional to ``g(\tau) e^{-r \tau}``, where ``g`` is the density of the GT.

using GenerationTime, Distributions, ReproductionNumber
using ReproductionNumber: GrowthRate
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

gt = Gamma(2.5, 2.0)
r = 0.1
b = GenerationTime.backward(gt, r)
(mean(gt), mean(b))

# The backward GT puts more weight on short intervals.

ts = 0:0.1:20
growth_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), gt = "Generation time"),
    DataFrame(t = ts, density = pdf.(b, ts), gt = "Backward, r = 0.1")
)
draw(
    data(growth_df) * mapping(:t, :density, color = :gt) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)

# ## Why it matters for R
#
# Transmission pairs traced back from recent cases give backward GTs.
# The reproduction number from a growth rate uses the GT itself, through ``R = 1 / E[e^{-r T}]``.
# Using a backward GT in its place gives too small an ``R``, and more so the faster the epidemic grows.

rates = [0.05, 0.1, 0.2]
R_df = DataFrame(
    r = rates,
    R = [reproduction_number(GrowthRate(gt), ρ) for ρ in rates],
    R_from_backward = [
        reproduction_number(GrowthRate(GenerationTime.backward(gt, ρ)), ρ)
            for ρ in rates
    ]
)

# ## Recovering the GT
#
# The tilt inverts, so `backward(b, -r)` turns a backward GT seen during growth at rate ``r`` back into the GT, and gives the right ``R``.

recovered = GenerationTime.backward(b, -r)
(reproduction_number(GrowthRate(recovered), r), reproduction_number(GrowthRate(gt), r))

# ## The forward GT
#
# Looking forward from a cohort of infectors during steady growth, the GT is the GT itself.
# It changes only as susceptibles are depleted (Champredon and Dushoff, 2015, [doi:10.1098/rspb.2015.2026](https://doi.org/10.1098/rspb.2015.2026)), so there is no forward version of `backward`.
#
# This rests on three assumptions:
#
# - the epidemic grows at a steady rate ``r`` over the GT;
# - the growth rate is known;
# - the backward GTs are sampled by looking back from infectees at one time.
