<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Could a linear sea do this?

Compare a gauge record with random seas that have exactly the same Fourier amplitudes. We sharpen the crests of a synthetic sea and ask whether random phases alone can explain its skewness.

## Start in Julia

Start Julia 1.10 or later in any directory. Run these lines once to create an environment called `turbulence`.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("turbulence"; shared = true)
Pkg.add("WaveTurbulence")
```

For later sessions start Julia with `julia --project=@turbulence`. The example below generates its own data.

## Choose a tutorial

Twelve progressive, assertion-checked tutorials cover every public tool in the library. Start with [a gauge record](gauge.md) to count high waves and right-censored waits, or [a moving crest](travel.md) to diagnose space–time direction and aliasing. Continue with [nonlinearity and endpoint matching](tutorial-surrogates.md), [choosing a waiting-time law](tutorial-laws.md), [roughness, intermittency, and wandering variance](tutorial-intermittency.md), [dual wave-turbulence cascades](tutorial-cascades.md), [phase locking, bound waves, and timescales](tutorial-coupling.md), [two-dimensional spectra and wave-turbulence benchmarks](tutorial-spatial2d.md), [random phases, multifractality, and wavelet bursts](tutorial-rpa.md), [free decay, cascade fronts, and wave clustering](tutorial-nonstationary.md), [phase singularities, crest conservation, and protected zeros](tutorial-singularities.md), and [wave-zero density, charge screening, and fourth-order topology](tutorial-zeros.md). Each tutorial builds its own synthetic data, checks your predictions step by step, and ends with a real-data transfer checklist.

## Run the test

[crests](@example)

[The traces share a spectrum. The diamond marks the skewness of the sharpened record. The circles show all 39 replacements.](@drawing:crests)

The original has skewness [observed](@number). The replacements range from [minimum](@number) to [maximum](@number). All times and heights in this example are dimensionless. Download the [first 120 time units](@data:crests) and [all forty skewness values](@data:ranks).

Choose the statistic, direction and number of trials in advance. Under independent uniform phases, conditional on the Fourier amplitudes, each record has the same chance to rank first if there are no ties. The one-sided probability here is `1/40`. The test counts ties against rejection. If the burst drew your attention first, repeat the search for a burst on every replacement of the full record. Treat a statistic chosen after seeing the outcome as exploratory. A distorted gauge could also explain the result. See [surrogates](@manual) for the synthesis and [rank-test](@manual) for the proof.

## Choose what to preserve

Pass a real, equally spaced vector without gaps. Use `dt` for the sampling interval and specify a spectrum per unit angular frequency when drawing a linear Gaussian sea by random-phase harmonic superposition, as formulated by [Rice1944](@cite), p. 328, [Longuet-Higgins1957](@cite), pp. 325–327, and [Holthuijsen2007](@cite), pp. 34–35. The default `:phases` in [`surrogate`](@ref) preserves circular covariance. A shuffle keeps the values and discards their order. See [Theiler1992](@cite), p. 81, [Schreiber2000](@cite), pp. 352–353, and the review by [Lancaster2018](@cite), pp. 10–17.

The options `:adjusted` and `:iterated` preserve the observed values and approximate the spectrum of a sea seen through a monotone distortion. Neither ensures an exact rank test. The iteration starts with the adjusted record, whereas [Schreiber1996](@cite) start with a shuffle on the second page.

[As the spectra get closer, the flatness of the shortest increments can reject more often. The dotted line gives the nominal ten per cent.](@drawing:surrogates)

The default of three iterations balances the two effects in [these experiments](@data:surrogates). Check calibration with a model for your instrument. A bad join across the ends creates spurious power, a boundary effect analysed by [Schreiber2000](@cite), pp. 357–358, and [Lancaster2018](@cite), p. 10. Inspect the interval returned by [`matched_ends`](@ref) before testing and allow for this selection when calibrating. See the [endpoint measurements](@data:ends), [join-ends](@manual) and [false-alarms](@manual).

[surrogates](@notation)
