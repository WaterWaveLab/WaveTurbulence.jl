# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WaveTurbulence

Ask a wave record or a wave field how it fluctuates. When do the high waves
come, and in groups? Could a linear random sea do the same? Which waves are
phase-locked, and how much energy sits in bound harmonics versus free waves?
How does energy spread in two dimensions against Kolmogorov–Zakharov, Phillips,
and thermal-equilibrium benchmarks? Are Fourier modes circular Gaussian and
monofractal, or bursty and multifractal? How do spectra decay and advance as
fronts? Every function takes plain arrays, from a gauge or from a solver.

The methods build on surrogate data tests from
[Theiler et al. (1992)](@cite:Theiler1992) and
[Schreiber and Schmitz (2000)](@cite:Schreiber2000), tapered spectral
estimation from [Welch (1967)](@cite:Welch1967) and
[Percival and Walden (2020)](@cite:Percival2020a), higher-order phase
coherence and dispersion diagnostics from [Kim and Powers (1979)](@cite:Kim1979),
[Elgar and Guza (1985)](@cite:Elgar1985),
[Herbert et al. (2010)](@cite:Herbert2010),
[Aubourg et al. (2017)](@cite:Aubourg2017) and
[Falcon and Mordant (2022)](@cite:Falcon2022), turbulence scaling,
multifractality, wavelets and superstatistics from
[Frisch (1995)](@cite:Frisch1995), [Benzi et al. (1993)](@cite:Benzi1993),
[Farge (1992)](@cite:Farge1992) and [Beck and Cohen (2003)](@cite:Beck2003),
and wave-turbulence cascade, random-phase and non-stationary theory from
[Zakharov et al. (1992)](@cite:Zakharov1992),
[Choi et al. (2005)](@cite:Choi2005d), [Nazarenko (2011)](@cite:Nazarenko2011)
and [Deike et al. (2015)](@cite:Deike2015).

```jldoctest
julia> using WaveTurbulence

julia> x = [0, 3, 0, 0, 0, 3, 3, 0, 0, 3, 0];

julia> waiting_times(x, 1; dt = 0.5).waits
2-element Vector{Float64}:
 2.0
 2.0
```
"""
module WaveTurbulence

using FFTW: fft, ifft, irfft, plan_fft, rfft
using LinearAlgebra: qr
using Random: AbstractRNG, TaskLocalRNG, shuffle
using SpecialFunctions: digamma, erf, erfc, gamma_inc, gamma_inc_inv, loggamma, trigamma

export gaussian_signal, fractional_noise, random_waits
export WaitingTimes, waiting_times, survival_curve, log_density
export WaitFit, fit_waits, fitted_density, fitted_survival, compare_fits, goodness_of_fit
export surrogate, comparison_rank, matched_ends
export spectrum, wavenumber_spectrum, space_time_spectrum, power_law
export structure_functions, detrended_fluctuation, lognormal_mixture
export correlation_time, variance_memory, local_kurtosis, variance_time, local_precisions, fit_precisions
export cumulative_flux, cascade_split, cascade_slopes
export bicoherence, tricoherence
export dispersion_ridge, spectral_broadening, bound_free_split, turbulence_timescales
export isotropic_spectrum, directional_distribution, space_time_spectrum_2d, cumulative_flux_2d
export kz_slopes, phillips_spectrum, thermal_equilibrium, nonlinearity_ratio
export mode_amplitude_pdf, phase_uniformity, mode_cumulants
export extended_self_similarity, multifractal_spectrum, wavelet_intermittency
export decay_exponent, cascade_front, self_similar_collapse
export burstiness, fano_factor, hilbert_envelope, groupiness_factor, rescaled_waits
export analytic_field, phase_singularities, track_singularities
export winding_number, winding_statistics, charged_persistence, protected_zeros
export gaussian_complex_field, zero_density_gaussian, zero_density_cutoff
export gaussian_charge_correlation, singularity_correlations
export local_spectral_decomposition, euler_characteristic_curve, fourth_order_topology

include("signals.jl")
include("waits.jl")
include("laws.jl")
include("surrogates.jl")
include("spectra.jl")
include("scales.jl")
include("variance.jl")
include("cascades.jl")
include("higher_order.jl")
include("dispersion.jl")
include("spatial2d.jl")
include("benchmarks_wt.jl")
include("rpa.jl")
include("multifractal.jl")
include("nonstationary.jl")
include("clustering.jl")
include("singularities.jl")
include("wave_zeros.jl")

end
