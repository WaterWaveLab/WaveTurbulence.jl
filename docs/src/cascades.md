<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Where do action and energy go?

Add the transfers across a wavenumber cut to measure the net exchange between long and short waves. A fitted slope cannot determine the direction.

[cascades](@example)

## Follow a transfer

[The source at four feeds shells one and sixteen. The two outward fluxes coincide at −8 below four. Above four they are 4 for action and 16 for energy.](@drawing:cascades)

In this [dimensionless example](@data:cascades) the two modes at ±4 each lose six units of action per unit time. Each mode at ±1 receives four and each at ±16 receives two. Multiply by `ω = √|k|` to obtain quadratic energy transfers. Both totals vanish. The program prints the two fluxes at cuts 0, 2, 8 and 16.

For canonical amplitudes `a` with action `abs2.(a)`, introduced for surface waves by [Zakharov1968](@cite), pp. 190–191, isolate the interaction part `R` of their time derivative. The gain is `T = 2 .* real.(conj.(a) .* R)`. An elevation spectrum alone cannot supply it. Give [`cumulative_flux`](@ref) a rate of gain for each mode. The result at `κ` is minus the sum of rates over `|k| ⩽ κ`. A sustained positive plateau indicates transfer to shorter waves. For a steady state give positive losses to [`cascade_split`](@ref) with a cut strictly between shells, testing the dual-cascade action and energy balance derived in [Nazarenko2011](@cite), pp. 126–127, and [Zakharov2004](@cite), pp. 15–16. The loss at zero stands apart. Check the hypotheses for the two balances in [cas-flux](@manual).

## Predict slopes

For `ω = |k|^α` with `0 < α < 1` the coupling has a factor `|k|^(−β/4)` per wave. See [Majda1997](@cite), p. 11, Eq. (2.1). The sign of `β` is reversed in [Zakharov2001](@cite), p. 575, Eq. (2.1).

For weak random waves [`cascade_slopes`](@ref) gives the Kolmogorov–Zakharov action-spectrum exponents `−1 + (2β + α)/3` and `−1 + 2β/3` for constant action and energy flux respectively, following the kinetic theory of [Zakharov1967](@cite), [Zakharov1992](@cite), pp. 86 and 95, [Nazarenko2011](@cite), p. 140, and [Zakharov2004](@cite), pp. 13–14. The field `possible` requires negative action flux, positive energy flux and convergence after grouping the four roles of a resonant wave. The intervals are `4α − 6 < β < 3/2 − 2α` or `3/2 < β < 9 − 8α`. Use rational parameters at exact boundaries. See [cas-theorem](@manual) for the proof and [cas-misprints](@manual) for the equilibrium check on the printed integrals.

[cascades](@notation)
