<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on diagnosing dual wave-turbulence cascades

Predict Kolmogorov–Zakharov exponents, verify dual action and energy fluxes across inertial ranges, and avoid mistaking a biased slope or a zero-flux spectrum for a turbulent cascade.

Start Julia as in [the first example](index.md). Run the five steps in order in one session. You need only WaveTurbulence and the standard `Random` library. The complete script is `docs/examples/tut_cascades.jl` under the directory returned by `pkgdir(WaveTurbulence)` after `using WaveTurbulence`. See [tutorial-cascades](@manual) for the printed version.

## Predict slopes and check exact admissibility boundaries

For one-dimensional four-wave turbulence with dispersion `ω = |k|^α` and coupling weight `|k|^(−β/4)` per wave, following [Majda1997](@cite), p. 11, and [Zakharov2001](@cite), p. 579, the Kolmogorov–Zakharov action-spectrum slopes are `s_Q = −1 + (2β + α)/3` and `s_P = −1 + 2β/3`. Call [`cascade_slopes`](@ref) with rational arguments at `α = 1//2` to check both the classical gravity-like case `β = 0` and the strict open-interval boundaries `β = 1//2` and `β = 3//2` proved in [cas-theorem](@manual).

[tut_cascades-1](@example)

At `α = 1/2` and `β = 0` the library gives `−5/6` for constant action flux and `−1` for constant energy flux, with `possible = true`. Using exact rationals keeps both endpoints `β = 1/2` and `β = 3/2` strictly outside the admissible intervals while confirming the rising-spectrum branch at `β = 2`.

## Verify a steady dual cascade across two inertial ranges

Build a steady forced–damped exchange on wavenumbers `k = −96:96` with `ω = √|k|`, forcing action at rate `F = 14` on shell `|k| = 16` (`ω_f = 4`), long-wave damping on `|k| = 1` (`ω_− = 1`), and short-wave damping on `|k| = 64` (`ω_+ = 8`). By the Fjørtoft balance derived in [cas-flux](@manual), following [Zakharov2004](@cite), pp. 15–16, and [Nazarenko2011](@cite), pp. 126–127, conservation fixes the sinks at `Q_− = 14 (8 − 4)/(8 − 1) = 8` and `Q_+ = 14 (4 − 1)/(8 − 1) = 6`, predicting constant outward action flux `−8` on `1 ⩽ κ < 16` and constant outward energy flux `+48` on `16 ⩽ κ < 64`. Check both plateaus with [`cumulative_flux`](@ref) and [`cascade_split`](@ref).

[The nonlinear exchange takes action and energy from shell 16. Shell 1 receives more action than shell 64, yet shell 64 receives six times as much energy as shell 1.](@drawing:shell_exchange)

Sum the [signed shell gains](@data:shell_gains) separately for action and energy.

[tut_cascades-2](@example)

Both fluxes vanish to machine precision at the largest shell (confirming exact conservation of action and quadratic energy), the inverse action flux holds flat at `−8.0`, the direct energy flux holds flat at `+48.0`, and [`cascade_split`](@ref) recovers the exact dissipation split `(8.0, 6.0)` for action and `(8.0, 48.0)` for energy.

[The curves accumulate the steady flux across each cut, divided by one time unit of the corresponding input. Negative values indicate transfer towards long waves. Only the accumulated amounts change with time.](@animation:cascade_fill)

## Catch a zero-flux slope and logarithmic amplitude bias

Two errors frequently mislead cascade analyses. First, a power-law spectrum does not imply nonlinear flux: construct 400 random snapshots of a linear wave field with a `k^(−1)` wavenumber spectrum and inspect both [`wavenumber_spectrum`](@ref) and [`cumulative_flux`](@ref), recalling the distinction between weak-turbulence cascades in [Zakharov1967](@cite) and [Zakharov1992](@cite) and equilibrium spectra in [Phillips1958](@cite). Second, fitting a single-segment chi-square (`ν = 2`) power-law spectrum `3 k^(−1)` with `method = :logarithms` shifts the amplitude downward by `exp(ψ(1)) ≈ 0.561` as proved in [slopes-estimators](@manual) and [Percival2020a](@cite), p. 409. Also verify that [`cascade_split`](@ref) refuses a separator landing directly on an active wavenumber shell.

[tut_cascades-3](@example)

The linear field exhibits a clean `−1.0` spectral slope despite having identically zero flux everywhere, the logarithmic fit drops the estimated amplitude to `1.243` (far below the true `3.0`), and placing `at = 16` directly on the forcing shell is rejected cleanly with `ArgumentError`.

## Recover unbiased slopes and pair them with flux plateaus

Switch [`power_law`](@ref) to its default `method = :likelihood`, verify that the residual scatter matches the theoretical value `√(2/ν) = 1.0` for `ν = 2` degrees of freedom, and compare the slope uncertainty over the full band `1..200` against the narrower inertial subrange `16..64`.

[tut_cascades-4](@example)

[Flat negative action flux and positive energy flux occupy the two shaded inertial ranges on the left, while the likelihood fit on the right removes the downward amplitude bias of logarithmic least squares.](@drawing:tut_cascades)

Download the [dual-cascade fluxes](@data:tut_cascades_flux) and the [chi-square spectrum fits](@data:tut_cascades_spec). Likelihood estimation restores the exponent (`−0.971`), unbiased amplitude (`2.644`), and expected scatter (`0.976`), while illustrating how restricting to fewer bins (`16..64`) widens the standard error from `0.072` to `0.382`. See [slopes-error](@manual) and [slopes-kz](@manual).

## Check a resonant quartet and connect your own solver

In any canonical-variable solver following [Zakharov1968](@cite), pp. 190–191, modal action transfers come from `T_k = 2 Re(conj(a_k) R_k)`, where `R_k` is the nonlinear interaction rate without forcing or damping. Test this formula on an exact integer one-dimensional deep-water resonant quartet, `k = (−4, 9, 36, 49)` with `ω = √|k| = (2, 3, 6, 7)`, where `−4 + 49 = 9 + 36 = 45` and `2 + 7 = 3 + 6 = 9`.

[tut_cascades-5](@example)

Transferring unit action from `(−4, 49)` to `(9, 36)` gives exact zero total action flux and exact zero total energy flux at the largest shell (`κ = 49`). When diagnosing a real simulation, verify total conservation at `flux[end]` before plotting inertial ranges, keep the forcing and damping bands outside the fitted `from..to` interval, place the separator `at` of [`cascade_split`](@ref) strictly between active wavenumbers, compare `power_law` residual scatter against `√(2/freedom)`, and pair every fitted spectral exponent with a sustained flux plateau of the right sign.
