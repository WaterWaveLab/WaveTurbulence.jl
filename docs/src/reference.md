<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Look up the inputs, assumptions and named results for every call, with short examples that run in Julia.

## Records and comparisons

See [surrogates](@manual) for the hypotheses behind the rank test, drawing on Gaussian synthesis from [Rice1944](@cite) and surrogate methods from [Theiler1992](@cite), [Schreiber1996](@cite), [Schreiber2000](@cite) and [Lancaster2018](@cite).

```@docs
WaveTurbulence.WaveTurbulence
gaussian_signal
surrogate
comparison_rank
matched_ends
```

## Spectra and slopes

See [spectra](@manual) for normalisation and [slopes](@manual) for the error of a fitted exponent, following [Welch1967](@cite), [Percival2020a](@cite), [Cobelli2009a](@cite), [Herbert2010](@cite) and [Zakharov1992](@cite).

```@docs
spectrum
wavenumber_spectrum
space_time_spectrum
power_law
```

## Scales and memory

See [scales](@manual) for the scaling laws and [variance](@manual) for the choice of window, building on [Mandelbrot1968](@cite), [DAVIES1987](@cite), [Peng1994](@cite), [Kantelhardt2001](@cite), [Castaing1990](@cite), [Beck2003](@cite) and [Beck2005](@cite).

```@docs
fractional_noise
structure_functions
detrended_fluctuation
lognormal_mixture
correlation_time
variance_memory
local_kurtosis
variance_time
local_precisions
fit_precisions
```

## High waves and their waits

See [waits](@manual) for grouping and [laws](@manual) for the probability models, following [Rice1945](@cite), [Kac1947](@cite), [Kaplan1958](@cite), [Ferro2003](@cite), [Self1987](@cite), [Vuong1989](@cite) and [Clauset2009](@cite).

```@docs
WaitingTimes
waiting_times
survival_curve
log_density
WaitFit
fit_waits
random_waits
fitted_density
fitted_survival
compare_fits
goodness_of_fit
```

## Action and energy

See [cascades](@manual) for the signs of the fluxes and the assumptions behind the slopes, following [Zakharov1968](@cite), [Majda1997](@cite), [Zakharov2001](@cite), [Zakharov2004](@cite) and [Nazarenko2011](@cite).

```@docs
cumulative_flux
cascade_split
cascade_slopes
```

## Phase locking, dispersion and timescales

See [coupling](@manual) for higher-order coherence, dispersion ridge tracking, bound–free separation and physical timescale separation, following [Kim1979](@cite), [Elgar1985](@cite), [Herbert2010](@cite), [Aubourg2017](@cite), [Pan2017](@cite) and [Falcon2022](@cite).

```@docs
bicoherence
tricoherence
dispersion_ridge
spectral_broadening
bound_free_split
turbulence_timescales
```

## Two-dimensional spectra and analytical benchmarks

See [spatial2d](@manual) for radial and directional spectra, two-dimensional fluxes and physical Kolmogorov–Zakharov, Phillips, thermal-equilibrium and breakdown laws, following [Longuet-Higgins1957](@cite), [Phillips1958](@cite), [Zakharov1967](@cite), [Zakharov1992](@cite), [Newell1992](@cite), [Biven2003](@cite), [Holthuijsen2007](@cite), [Nazarenko2011](@cite) and [Falcon2022](@cite).

```@docs
isotropic_spectrum
directional_distribution
space_time_spectrum_2d
cumulative_flux_2d
kz_slopes
phillips_spectrum
thermal_equilibrium
nonlinearity_ratio
```

## Random phases, multifractality and wavelets

See [rpa](@manual) for mode-intensity laws, circular uniformity tests, cumulants, extended self-similarity, multifractal singularity spectra and Morlet wavelet intermittency, following [Rayleigh1880](@cite), [Kuiper1960](@cite), [Farge1992](@cite), [Benzi1993](@cite), [Frisch1995](@cite), [Choi2005d](@cite), [Nazarenko2011](@cite) and [Eyink2012](@cite).

```@docs
mode_amplitude_pdf
phase_uniformity
mode_cumulants
extended_self_similarity
multifractal_spectrum
wavelet_intermittency
```

## Free decay, fronts, groups and clustering

See [nonstationary](@manual) for algebraic versus viscous decay, propagating cascade fronts, self-similar collapse, burstiness, counting fluctuations, Hilbert envelopes, wave groupiness and rescaled waiting times, following [Fano1947](@cite), [Funke1980](@cite), [Marple1999](@cite), [Goda2000](@cite), [Connaughton2003a](@cite), [Corral2004](@cite), [Bunde2005](@cite), [Goh2008](@cite), [Deike2012](@cite), [Bedard2013](@cite), [Deike2015](@cite) and [Kim2016](@cite).

```@docs
decay_exponent
cascade_front
self_similar_collapse
burstiness
fano_factor
hilbert_envelope
groupiness_factor
rescaled_waits
```

## Phase singularities, winding and protection

See [singularities](@manual) for analytic lifting, bilinear and triangulated zero detection, periodic vortex tracking, exact crest conservation, Gaussian winding variance and topological protection, following [Nye1974](@cite), [Freund1994a](@cite), [Marple1999](@cite), [Berry2000](@cite), [Edelsbrunner2010](@cite), [Wang2013i](@cite) and [Buckley2017](@cite).

```@docs
analytic_field
phase_singularities
track_singularities
winding_number
winding_statistics
charged_persistence
protected_zeros
```

## Wave-zero density, screening and excursion topology

See [zeros](@manual) for anisotropic Kac–Rice zero density, dispersion-versus-broadening splitting, ultraviolet cutoff scaling, Berry–Dennis and anisotropic charge screening, slow-spectrum Minkowski decomposition, excursion Euler curves with coherent offsets and fourth-order non-Gaussian topology, following [Berry1978](@cite), [Adler1981](@cite), [Worsley1994](@cite), [Majda1997](@cite), [Berry2000](@cite), [Dennis2003](@cite), [Foltin2003](@cite), [Wilkinson2004](@cite), [Taylor2006a](@cite), [Adler2007](@cite), [Azais2008](@cite), [Matsubara2010](@cite), [Horn2012](@cite) and [Gay2012](@cite).

```@docs
gaussian_complex_field
zero_density_gaussian
zero_density_cutoff
gaussian_charge_correlation
singularity_correlations
local_spectral_decomposition
euler_characteristic_curve
fourth_order_topology
```
