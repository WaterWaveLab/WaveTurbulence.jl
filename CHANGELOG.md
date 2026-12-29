<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.1

- Add eleven new static SVG illustrations (`gauge_clock`, `travel_gauge`, `sensor_crests`, `return_curves`, `variance_blocks`, `shell_exchange`, `phase_offsets`, `plane_fields`, `phase_sectors`, `decay_laws`, and `wait_order`) and ten synchronized animations (`gauge_count`, `travel_alias`, `sensor_join`, `wait_clusters`, `variance_scan`, `cascade_fill`, `locked_scan`, `plane_rotation`, `packet_scan`, and `decay_front`) as looping GIFs for the online documentation paired with multi-panel static key-frame SVG montages in the Typst manual across all ten tutorials.
- Correct the waiting-time legend in `tut_laws` and refine the phase-locking caption in `tut_coupling` to match the plotted data exactly.

## 0.1.0

- Follow ten progressive, assertion-checked tutorials in the manual and on the searchable pages: [gauge](docs/examples/gauge.jl), [travelling wave](docs/examples/travel.jl), [surrogates and endpoint matching](docs/examples/tut_surrogates.jl), [waiting-time law selection](docs/examples/tut_laws.jl), [roughness, intermittency, and wandering variance](docs/examples/tut_intermittency.jl), [dual wave-turbulence cascades](docs/examples/tut_cascades.jl), [phase locking, bound waves, and timescales](docs/examples/tut_coupling.jl), [two-dimensional spectra and benchmarks](docs/examples/tut_spatial2d.jl), [random phases, multifractality, and wavelets](docs/examples/tut_rpa.jl), and [free decay, cascade fronts, and wave clustering](docs/examples/tut_nonstationary.jl).
- Draw linear random seas with `gaussian_signal`, noise with a long memory with `fractional_noise` and waits from five laws with `random_waits`.
- Find high waves, their groups and the times between them with `waiting_times`. The final unfinished interval starts when the last group begins. Draw the results with `survival_curve` and `log_density`.
- Fit exponential, stretched, Weibull, q-exponential and power laws on a chosen interval with `fit_waits`. Judge them with `compare_fits` and `goodness_of_fit`.
- Compare any statistic of a record with four kinds of `surrogate` by `comparison_rank`. Choose the part that continues itself best with `matched_ends`.
- Estimate densities with errors by `spectrum` and `wavenumber_spectrum`. Resolve direction with `space_time_spectrum` and fit slopes over wide ranges with `power_law`.
- Measure the growth of fluctuations with scale by `structure_functions` and `detrended_fluctuation`, and the mixture of Castaing, Gagne and Hopfinger by `lognormal_mixture`.
- Follow a variance that wanders with `variance_memory`, `local_kurtosis`, `variance_time`, `local_precisions` and `fit_precisions`. Find the memory of a record with `correlation_time`.
- Add up fluxes along the spectrum with `cumulative_flux` and `cascade_split`. Predict the slopes of both cascades with `cascade_slopes`.
- Quantify three-wave and four-wave phase locking with `bicoherence` and `tricoherence`, extract space–time dispersion ridges and spectral broadening with `dispersion_ridge`, `spectral_broadening`, and `bound_free_split`, and classify weak-turbulence regimes with `turbulence_timescales`.
- Measure two-dimensional wave fields with `isotropic_spectrum`, `directional_distribution`, `space_time_spectrum_2d`, and `cumulative_flux_2d`, and compare them against exact theoretical benchmarks from `kz_slopes`, `phillips_spectrum`, `thermal_equilibrium`, and `nonlinearity_ratio`.
- Test random-phase Gaussianity, multifractal scaling, and localised wave bursts with `mode_amplitude_pdf`, `phase_uniformity`, `mode_cumulants`, `extended_self_similarity`, `multifractal_spectrum`, and `wavelet_intermittency`.
- Diagnose nonstationary decay, advancing cascade fronts, wave groups, and event clustering with `decay_exponent`, `cascade_front`, `self_similar_collapse`, `burstiness`, `fano_factor`, `hilbert_envelope`, `groupiness_factor`, and `rescaled_waits`.
