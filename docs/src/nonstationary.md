<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# How do waves decay and cluster in groups?

Unforced wave turbulence decays through competing nonlinear and viscous regimes while spectral fronts advance self-similarly across scales, and large waves arrive in modulated groups and clustered event trains rather than isolated peaks. See [nonstationary](@manual) for the derivations.

[nonstationary](@example)

The first printed line identifies algebraic free decay of exponent `1.5`, tracks the advancing front `k_f ∝ t^0.5`, and recovers the self-similar amplitude exponent `a = −1.0`. The second line measures the burstiness of a clustered interval train and the energy groupiness factor of a slowly modulated wave carrier.

## Free decay, cascade fronts and self-similar collapse

The function [`decay_exponent`](@ref) fits both algebraic decay `A(t + t0)^(−exponent)` (with optional fitted virtual origin `t0`) and viscous exponential decay `E₀ exp(−2γt)` to positive energy time series and selects the preferred model by small-sample corrected AICc, following laboratory decay studies in [Deike2012](@cite), [Bedard2013](@cite), [Deike2015](@cite), Fig. 13, and [Falcon2022](@cite), Section 7.2.

For evolving spectra `S(k, t)`, [`cascade_front`](@ref) tracks the advancing or retreating front wavenumber `k_f(t)` by `:threshold`, `:quantile`, or `:moment` definitions and fits `k_f ∝ t^exponent` following [Nazarenko2011](@cite), Section 9.2.3. To test dynamic scaling `n(k, t) = t^a f(k t^b)`, [`self_similar_collapse`](@ref) rescales snapshots onto the common variable `ξ = k t^b`, evaluates the normalised collapse mismatch, and optionally optimises free exponents `(a, b)`, following [Connaughton2003a](@cite) and [Nazarenko2011](@cite), Eq. (9.39). See [nonstat-decay](@manual).

## Burstiness, counting, envelopes and wave groups

Given waiting times or a [`WaitingTimes`](@ref) record, [`burstiness`](@ref) computes the burstiness index `B = (σ − μ)/(σ + μ)` and lag-one memory `M` of [Goh2008](@cite) together with the finite-sample adjusted index `B_n` of [Kim2016](@cite), Eq. (22). Partitioning event times across disjoint complete counting windows over a fixed span, [`fano_factor`](@ref) measures the variance-to-mean ratio `F(T)` of [Fano1947](@cite), with conditional expectation `1` for nonempty Poisson counts, `0` for uniform-count regular arrivals, and values above `1` for clustered bursts. To test universal waiting-time shape across thresholds, [`rescaled_waits`](@ref) rescales completed waits by their mean wait and reports the largest pairwise Kolmogorov–Smirnov distance, adapting [Corral2004](@cite) and [Bunde2005](@cite).

For continuous wave records, [`hilbert_envelope`](@ref) builds the discrete-time analytic signal via the FFT algorithm of [Marple1999](@cite) and [Percival2020a](@cite), p. 562, returning exact real-part-preserving complex amplitude, envelope, phase, and locally unwrapped instantaneous frequency. From the squared Hilbert envelope, [`groupiness_factor`](@ref) evaluates the energy groupiness factor `GF` and amplitude groupiness factor `GF_A` of [Funke1980](@cite) and [Goda2000](@cite), pp. 239 and 270 (equal to `1` and `√(4/π − 1)` for a narrowband Rayleigh envelope, `0` for an interior periodic cosine), together with envelope run lengths above a threshold. See [nonstat-clustering](@manual) and [nonstat-groups](@manual).

[nonstationary](@notation)
