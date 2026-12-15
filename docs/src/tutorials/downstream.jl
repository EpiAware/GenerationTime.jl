# # [Using a generation time downstream](@id downstream)
#
# A generation time (GT) from this package is a plain distribution.
# It passes straight into renewal kernels in ComposableRecurrences and into
# compartmental chains in LoweredDistributions, with no conversion step.
#
# ## Daily masses for a renewal kernel
#
# `delay_masses` discretises a continuous GT by double interval censoring.
# CensoredDistributions must be loaded for this.
# The masses cover lags 0 to `lags - 1`.

using GenerationTime, ComposableRecurrences, CensoredDistributions
using LoweredDistributions, Distributions
using LoweredDistributions: lowering_to_distribution

gt = Gamma(2.5, 2.0)
w = ComposableRecurrences.delay_masses(gt, 15)
sum(w)

# ## A renewal recurrence
#
# `Recurrence` takes the GT directly.
# A renewal kernel starts at lag 1, so it uses the masses from lag 1 on.

renewal = Recurrence(gt; lags = 15)

# Run it on a reproduction number that falls from 1.5 to 0.9 over 30 days,
# seeded with 10 infections a day for the previous 14 days.

R = [1.5 - 0.02t for t in 1:30]
infections = renewal(R; history = fill(10.0, 14))
round.(infections[[1, 10, 20, 30]]; digits = 1)

# ## A compartmental chain
#
# `lower` turns the GT into a chain of compartments with the same mean.

chain = lower(gt)
(chain, mean(lowering_to_distribution(chain)), mean(gt))

# `lower` refuses a truncated GT, because truncation is a change of measure
# rather than a dwell time.
# Lower the untruncated GT instead.

try
    lower(truncated(gt; upper = 20))
catch err
    sprint(showerror, err)
end
