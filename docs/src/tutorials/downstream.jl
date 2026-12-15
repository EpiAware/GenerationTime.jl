# # [Using a generation time downstream](@id downstream)
#
# A generation time (GT) from this package is a plain distribution.
# It passes straight into renewal kernels in ComposableRecurrences and into compartmental chains in LoweredDistributions, with no conversion step.
#
# ## Daily masses for a renewal kernel
#
# `delay_masses` discretises a continuous GT by double interval censoring.
# CensoredDistributions must be loaded for this.
# The masses cover lags 0 to `lags - 1`.

using GenerationTime, ComposableRecurrences, CensoredDistributions
using LoweredDistributions, Distributions
using LoweredDistributions: lowering_to_distribution
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

gt = Gamma(2.5, 2.0)
w = ComposableRecurrences.delay_masses(gt, 15)
sum(w)

# The masses track the continuous density, smoothed by the day-level censoring of both event times.

mass_df = DataFrame(lag = 0:14, mass = w)
density_df = DataFrame(lag = 0:0.1:14, mass = pdf.(gt, 0:0.1:14))
draw(
    data(mass_df) * mapping(:lag, :mass) * visual(BarPlot, alpha = 0.6) +
        data(density_df) * mapping(:lag, :mass) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Lag (days)", ylabel = "Probability mass or density")
)

# ## A renewal recurrence
#
# `Recurrence` takes the GT directly.
# A renewal kernel starts at lag 1, so it uses the masses from lag 1 on.

renewal = Recurrence(gt; lags = 15)

# Run it on a reproduction number that falls from 1.5 to 0.9 over 30 days, seeded with 10 infections a day for the previous 14 days.

R = [1.5 - 0.02t for t in 1:30]
infections = renewal(R; history = fill(10.0, 14))
round.(infections[[1, 10, 20, 30]]; digits = 1)

# Infections peak while ``R`` is still above one.
# Each day's infections are ``R`` times a GT-weighted sum of earlier infections, and while infections grow that sum is smaller than the previous day's infections, so growth stops before ``R`` reaches one.

peak = argmax(infections)
(peak_day = peak, R_at_peak = round(R[peak]; digits = 2))

renewal_df = DataFrame(day = 1:30, infections = infections)
draw(
    data(renewal_df) * mapping(:day, :infections) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Day", ylabel = "Infections")
)

# ## A compartmental chain
#
# `lower` turns the GT into a chain of compartments with the same mean.

chain = lower(gt)
(chain, mean(lowering_to_distribution(chain)), mean(gt))

# `lower` refuses a truncated GT, because truncation is a change of measure rather than a dwell time.
# Lower the untruncated GT instead.

try
    lower(truncated(gt; upper = 20))
catch err
    sprint(showerror, err)
end
