<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with WaveTurbulence

Give a record as a vector of real numbers with equal steps in time, and a field
as a matrix with one snapshot in each column. Cut out or fill the gaps first,
since every function refuses `NaN`. The step `dt` is one by default, and all
frequencies and wavenumbers are angular. The density of a real record belongs
to positive frequencies. Weight the last frequency by one half for even
segment lengths. The integral averages the centred, tapered segment powers
with zero frequency omitted. Complex fields keep both signs and the mean.

For guided checks with expected outputs and assertions, run the twelve
progressive tutorials: [counting high waves](docs/src/gauge.md),
[tracking a moving crest](docs/src/travel.md),
[testing a gauge for nonlinearity](docs/src/tutorial-surrogates.md),
[choosing a waiting-time law](docs/src/tutorial-laws.md),
[roughness and wandering variance](docs/src/tutorial-intermittency.md),
[dual wave-turbulence cascades](docs/src/tutorial-cascades.md),
[phase locking and timescales](docs/src/tutorial-coupling.md),
[two-dimensional spectra and benchmarks](docs/src/tutorial-spatial2d.md),
[random phases, multifractality, and wavelets](docs/src/tutorial-rpa.md),
[free decay, cascade fronts, and clustering](docs/src/tutorial-nonstationary.md),
[phase singularities and protected zeros](docs/src/tutorial-singularities.md),
and [wave-zero density and excursion topology](docs/src/tutorial-zeros.md).

## Test one question at a time

The `kind` of the surrogates sets what `comparison_rank` tests. The default
`:phases` stands for a linear Gaussian sea with the spectrum of the record. A
record whose values are not Gaussian may fail it for this reason alone. To ask
for more take `:iterated`, a linear sea seen through a distorted scale. This
test is approximate. At the level of one tenth it rejects up to three tenths
of such seas by the flatness of the smallest steps and nearly all of them by
their mean square. Check the false alarm rate on synthetic records first.

All kinds but `:shuffled` take the record for periodic. Cut it with
`matched_ends` first, or a jump between its ends passes for high frequencies.

```julia
using WaveTurbulence
x = gaussian_signal(ω -> 4exp(-50(ω - 1)^2), 8192; dt=0.5)[1000:7000]
part = x[matched_ends(x).range]
crossings(y) = length(waiting_times(y, 1).times)
test = comparison_rank(crossings, part; trials=39)
@assert test.p >= 2/40
```

Choose the statistic, the side and the number of trials before looking at the
result. The smallest `p` is one over the number of all records on one side and
twice this on both.

## Measure a variance that wanders

Start with `lognormal_mixture` on the increments or on the record itself. Its
`p` counts the values as independent, so thin out a record with a memory. Then
`variance_memory` gives the spread of the logarithm of the standard deviation
and an estimate of its duration under the Gaussian carrier model.
Compare the spread with that of surrogates. For the law of the precision take
windows of the width `variance_time`, side by side, and `fit_precisions`. This
width estimates a useful averaging interval. The variance can persist
several times longer.

## Trust an error only as far as it goes

The errors of `structure_functions` and `detrended_fluctuation` come from
leaving out one part of the record at a time. Each part must outlast the
memory of what is measured. The error of `power_law` comes from the scatter of
the points about the law. With six points it holds the truth in 83 to 87 of 100
cases instead of 95, and it knows nothing of a law that does not hold. Structure
functions lose their precision for exponents near one. The matched
`detrended_fluctuation` keeps it.

## Checks

Follow the README to install the library. To test the installed version
from any directory, run the following command.

```sh
julia --project=@turbulence -e 'using Pkg; Pkg.test("WaveTurbulence")'
```

To test a source checkout or reproduce the measurements, start in the
WaveTurbulence source directory with a fresh test project for each Julia
version. The first command prepares the project and the second runs the tests.

```sh
julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=test test/runtests.jl
```

Name one or more groups to run a part. They are `signals`, `waits`, `laws`,
`surrogates`, `spectra`, `scales`, `variance`, `cascades`, `higher_order`,
`dispersion`, `spatial2d`, `benchmarks_wt`, `rpa`, `multifractal`,
`nonstationary`, `clustering`, `singularities`, `wave_zeros`, `precision`,
`messages` and `readers`. Each
compares the library with exact values, with sums and integrals written in the
test, or with draws of a known law. The draws have fixed seeds. Limits for them
follow from the variance of the mean and leave five standard deviations.

A change of a default needs its [measurement](docs/README.md) first. Run one
table with `make tapers`, all of them with `make measure`.
