<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Check a travelling wave

A single gauge cannot distinguish the two fields `cos(4x − 2t)` and
`cos(−4x − 2t)` at the origin. Both give `cos(2t)`. The crests move in
opposite directions at half a metre per second. A space and time spectrum
can tell the directions apart if both grids resolve the waves.

## Measure the error

Start Julia as in the [first example](docs/src/index.md). Run the five
blocks of the [travelling wave tutorial](docs/src/travel.md) in order.
Keep that session open and paste these lines.

```julia
speed_error = maximum(abs, [p.ω / p.k - 1/2, q.ω / q.k + 1/2,
                            alias.ω / alias.k + 1/6,
                            resolved.ω / resolved.k - 1/2])
alias_error = maximum(abs, coarse - other)
edge_error = maximum(abs, edge - west[:, 1:8:end])
@assert speed_error < 1e-12
@assert max(alias_error, edge_error) < 1e-12
println((speed_error, alias_error, edge_error))
```

The first error is in metres per second and the other two are in metres.
The speed comparison uses the floating point value of each predicted speed.
The tolerances apply to this synthetic example on a periodic grid.

| Snapshots retained | Prediction | Quantity checked |
|---|---|---|
| All | The two directions give +0.5 and −0.5 m/s. | Both signed peak velocities |
| Every twelfth | The apparent velocity is −1/6 m/s. | Every elevation against the slower westward wave |
| Every fourth | The eastward velocity returns to +0.5 m/s. | Peak velocity after resampling the original field |
| Every eighth | Opposite directions give the same measurements. | Every elevation against the reversed wave |

At every twelfth snapshot the two phases sum to a whole number of turns.
Their cosines coincide. At every eighth snapshot the temporal phase advances
by half a turn, so reversing the spatial direction leaves the same readings.
These are sampling identities. No analysis of those samples alone can
recover the missing direction. The derivations appear in the travelling-wave
and sampling tutorials of the [manual](docs/manual/tutorials.typ).

## Results for version 0.1.0

Two automated trials used the installation instructions and the examples
from the generated HTML and its plain text copy. Each used a new Julia
project and installed by name from a local mirror of the release registry.
The HTML trial used Julia 1.13.5 and the plain text trial used Julia 1.10.14.
Both reproduced the printed output of the first example and every step of
the [gauge](docs/src/gauge.md) and travelling wave tutorials.

On both versions the computed speeds agreed with the floating point
predictions. The maximum absolute errors in elevation were 1.08 × 10⁻¹⁴ m
for the westward alias and 2.67 × 10⁻¹⁴ m at the half-turn limit, rounded
to three significant digits. The trials checked execution and numerical
agreement. They did not measure how easily a new human reader could follow
the instructions.

For the statistical estimators, see [the eight numerical experiments](docs/README.md).
For example, with seven segments and changing variance the pooled spectral
interval covered its target in 81.7 % of the simulated cases at a nominal
95 % level. The travelling wave above tests the sign convention and sampling
limits. It gives no guarantee of interval coverage in a random sea.
