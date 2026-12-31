<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaveTurbulence.jl

Several high waves have passed a gauge, close together. Could a linear random
sea have made them? WaveTurbulence tests a chosen feature of a record against
random seas. When do the high waves come? How do the
fluctuations change with scale? Does the variance wander? Where do action and
energy go?

Every function takes plain arrays from a gauge, file or solver. Estimates carry
their errors, and fitted laws can be compared directly. See the
[online documentation](https://waterwavelab.org/docs/WaveTurbulence/),
[API reference](https://waterwavelab.org/docs/WaveTurbulence/reference.html)
and [mathematical manual](https://waterwavelab.org/docs/WaveTurbulence/manual.pdf).

## Install WaveTurbulence

Use Julia 1.10 or later. Run the following command once in any directory.

```sh
julia --project=@turbulence -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add("WaveTurbulence")'
```

Start Julia with `julia --project=@turbulence`.

## Try a tutorial

Twelve tutorials cover all 75 public tools on synthetic data:
[waves](https://waterwavelab.org/docs/WaveTurbulence/gauge.html),
[crests](https://waterwavelab.org/docs/WaveTurbulence/travel.html),
[nonlinearity](https://waterwavelab.org/docs/WaveTurbulence/tutorial-surrogates.html),
[waits](https://waterwavelab.org/docs/WaveTurbulence/tutorial-laws.html),
[intermittency](https://waterwavelab.org/docs/WaveTurbulence/tutorial-intermittency.html),
[cascades](https://waterwavelab.org/docs/WaveTurbulence/tutorial-cascades.html),
[coupling](https://waterwavelab.org/docs/WaveTurbulence/tutorial-coupling.html),
[two-dimensional benchmarks](https://waterwavelab.org/docs/WaveTurbulence/tutorial-spatial2d.html),
[random phases](https://waterwavelab.org/docs/WaveTurbulence/tutorial-rpa.html),
[decay and groups](https://waterwavelab.org/docs/WaveTurbulence/tutorial-nonstationary.html),
[phase singularities](https://waterwavelab.org/docs/WaveTurbulence/tutorial-singularities.html), and
[wave zeros](https://waterwavelab.org/docs/WaveTurbulence/tutorial-zeros.html).
Run the first two below (or all twelve via `make tutorials`).

```sh
julia --project=@turbulence -e '
  using WaveTurbulence
  include(joinpath(pkgdir(WaveTurbulence), "docs", "examples", "gauge.jl"))'
julia --project=@turbulence -e '
  using WaveTurbulence
  include(joinpath(pkgdir(WaveTurbulence), "docs", "examples", "travel.jl"))'
```

## Could a linear sea have made this record?

The synthetic sea below has periods near `2π` and expected variance close to
one. We sharpen its crests and test for positive skewness.

```julia
using WaveTurbulence, Random
rng = Xoshiro(2026)
sea = gaussian_signal(ω -> 4exp(-50(ω - 1)^2), 20_000; dt=0.5, rng)
x = sea .+ 0.1 .* sea .^ 2
function skewness(y)
    z = y .- sum(y)/length(y)
    sum(z.^3)*sqrt(length(z))/sum(abs2, z)^1.5
end
test = comparison_rank(skewness, x; trials=39, side=:larger, rng)
@assert test.p == 1/40
```

The function draws 39 records with the spectrum of `x` and random phases. None
of them is as skew as `x`. With exchangeable phases and no ties the chance
of ranking first is one in 40. A distorted gauge can also give a high rank.
Choose the statistic before looking at the result. The largest value, the
longest calm and the number of high waves are common choices.

## When do the high waves come?

An event is an upward crossing of a level, here roughly two standard deviations.
The high waves of a narrow sea come in groups. With `together=10` crossings
within ten units of time count as one group.

```julia
using WaveTurbulence, Random
x = gaussian_signal(ω -> 4exp(-50(ω - 1)^2), 100_000; dt=0.5, rng=Xoshiro(2026))
waves = waiting_times(x, 2; dt=0.5)
groups = waiting_times(x, 2; dt=0.5, together=10)
@assert length(groups.times) < length(waves.times)
f = fit_waits(groups, :weibull)
g = fit_waits(groups, :exponential)
compare_fits(f, g)
```

A homogeneous Poisson process has independent exponential waits. Under that
hypothesis the comparison estimates how often a gain this large would occur.
Clustering and imposed gaps can invalidate the calibration. The last group
contributes the time from its start to the end of observation.
Use `goodness_of_fit` to ask whether a single law can have produced the waits,
and `survival_curve` to draw them without any law.

## How do the fluctuations change with scale?

```julia
using WaveTurbulence, Random
steps = fractional_noise(1/3, 20_000; rng=Xoshiro(2026))
h = detrended_fluctuation(steps, 2 .^ (3:10))
@assert abs(h.exponent - 1/3) < 5h.error
s = structure_functions(cumsum(steps), 2 .^ (0:6))
@assert abs(s.exponents[3] - 1) < 5s.errors[3]
```

For a fractional Brownian path the absolute moment of order `p` of its
increments grows as scale to the power `pH`. Slower growth at high orders
can suggest intermittency.
The number `λ²` of `lognormal_mixture` then measures how much the variance of
the increments wanders. For the time over which it wanders use
`variance_memory`.

## From a record to a field

The function `spectrum` spreads variance over angular frequencies, and
`power_law` finds a slope with its error. For field snapshots take
`wavenumber_spectrum` or `space_time_spectrum`. The call `cumulative_flux`
sums modal exchanges into fluxes, and `cascade_slopes` predicts
one-dimensional slopes. Higher-order spectra, two-dimensional fields,
random-phase tests, wavelets, decay fronts, clustering, phase singularities
and wave-zero topology live in the
[API reference](https://waterwavelab.org/docs/WaveTurbulence/reference.html).

Real signals have one-sided frequency densities per unit angular frequency.
Give the last frequency half weight for even segment lengths. For transforms
beyond `Float64` load GenericFFT as well. See the
[mathematical manual](https://waterwavelab.org/docs/WaveTurbulence/manual.pdf),
[online documentation](https://waterwavelab.org/docs/WaveTurbulence/), and
[build instructions](docs/README.md) for conventions and measurements behind
the defaults.

## Checks and licence

See [validation](VALIDATION.md) for a known wave, [contributing](CONTRIBUTING.md)
to report an error, [support](SUPPORT.md) and [commercial licensing](COMMERCIAL.md).

Run all checks from any directory. The [test project](AGENTS.md#checks)
also lets you run individual groups from a source checkout.

```sh
julia --project=@turbulence -e 'using Pkg; Pkg.test("WaveTurbulence")'
```

The library grew out of joint research with Dr. Francesco Carbone (CNR, Rende),
listed among the [contributors](CONTRIBUTORS.md). Dr. Denys Dutykh releases
WaveTurbulence under [AGPL-3.0-only](LICENSE).
