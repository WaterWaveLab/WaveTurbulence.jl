<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When do the high waves come?

Count the starts of high-wave groups and include the time spent waiting after the last start. This short synthetic record has five high readings, three groups and two complete returns.

For a step-by-step comparison of high samples, crossings and bursts, try the [gauge tutorial](gauge.md).

## Check the clock

[waits](@example)

[The final group begins at eight seconds. Four seconds pass without another start.](@drawing:waits)

The [sample record](@data:waits) starts at zero seconds and ends at twelve. With `event = :sample` every reading strictly above one metre counts. Consecutive events at most `together` seconds apart belong to the same group. The starts are at 1, 4 and 8 seconds. The complete waits are 3 and 4 seconds. The unfinished interval contributes another 4 seconds of exposure. For an exponential model the mean estimate is therefore `(3 + 4 + 4)/2 = 5.5` seconds. The first second precedes the first event and is excluded.

By default [`waiting_times`](@ref) interpolates upward crossings between samples, following the level-crossing theory of [Rice1945](@cite), pp. 53–55, and [Leadbetter1983](@cite), pp. 102 and 152. Grouping consecutive events within `together` performs runs declustering in the sense of [Ferro2003](@cite), pp. 545–546. Use the same units for `dt` and `together`. See [events](@manual) for the duration identity and [fit](@manual) for the likelihood.

## Read the steps

A stationary sequence with marks of probability `p` and an almost surely finite forward recurrence has mean return time `1/p` samples. The mean alone cannot reveal clustering, since long-term correlations reshape the return-time distribution while leaving its mean unchanged, as shown by [Bunde2005](@cite), pp. 1–2, and [Altmann2005](@cite), pp. 3–4. Count group starts when studying returns to groups. See [Kac1947](@cite), p. 1004, and [return](@manual).

The function [`survival_curve`](@ref) gives the estimated chance of waiting longer than each completed duration. After three and four seconds the estimates are `2/3` and `1/3`. Treat an unfinished interval as right censored. The errors assume independent waits and uninformative censoring. See [Kaplan1958](@cite), pp. 461–463 and 466, and [survival](@manual).

For a histogram use [`log_density`](@ref). Give `step = dt` only for waits on the sampling grid. The [law comparison](laws.md) uses the individual durations.

[waits](@notation)
