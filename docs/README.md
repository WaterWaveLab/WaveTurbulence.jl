<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Read the manual and reproduce the measurements

The [manual](manual/manual.typ) explains the mathematics. The [short pages](src/index.md) give one experiment per question. Both editions run the same programs in [examples](examples), show the same figures and share their numbers, notation and bibliography.

## Build both editions

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) and export `TOOL` with its absolute path. With Julia, Typst and Make available, run the following commands from the WaveTurbulence source directory.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project="$TOOL" -e 'using Pkg; Pkg.instantiate()'
make docs check
```

Open `docs/build/manual.pdf` or `docs/build/index.html`. A plain Markdown copy accompanies each web page. The directory `docs/build/manual-source` contains the complete Typst source. Run `typst compile --root . manual/manual.typ manual.pdf` there to typeset it again.

The stored measurements suffice for a build. To regenerate the example data and redraw all figures run `make figures` with Python 3.10 or later, NumPy, Matplotlib 3.7 or later, Pillow 9.1 or later and gifsicle. The plotting style travels with the sources. The [tutorial measurements](plots/tutorial_records.jl) extend the example records with the data for the animations. The [plotting program](plots/tutorial_visuals.py) draws both the online animations and the printed frames from those same records. The examples use fixed seeds. For matching random draws use Julia 1.13.5, since random streams can change between Julia versions.

## Run the tutorials

Twelve progressive tutorials use only the library (plus `Random`) and synthetic data: [counting high waves](src/gauge.md), [tracking a moving crest](src/travel.md), [testing a gauge for nonlinearity](src/tutorial-surrogates.md), [choosing a waiting-time law](src/tutorial-laws.md), [roughness and wandering variance](src/tutorial-intermittency.md), [dual wave-turbulence cascades](src/tutorial-cascades.md), [phase locking, bound waves, and timescales](src/tutorial-coupling.md), [two-dimensional spectra and benchmarks](src/tutorial-spatial2d.md), [random phases, multifractality, and wavelet bursts](src/tutorial-rpa.md), [free decay, cascade fronts, and wave clustering](src/tutorial-nonstationary.md), [phase singularities and protected zeros](src/tutorial-singularities.md), and [wave-zero density and excursion topology](src/tutorial-zeros.md). Run `make tutorials` in the library directory after instantiating its project. To work in steps open any script in `docs/examples/` and run the blocks separated by `##` in order. Each script checks its predictions with Julia assertions.

## Measurements behind the defaults

The defaults of WaveTurbulence were chosen on records whose answer is known. The program [measure.jl](measure.jl) draws these records with fixed seeds and writes one table for each choice into the folder [data](data). Prepare the [test project](../AGENTS.md#checks) and run `make measure` for all tables, or `make tapers` for one of them. The table of the surrogates takes half an hour on one processor, the others about ten minutes together.

A default is judged by its worst case. The other choices stay in the library, since a record may differ from all those below.

## Taper, overlap and length of the segments

The table [tapers.csv](data/tapers.csv) gives the error of the logarithm of the density for five spectra and three lengths of the record, over the least error in the same case. Without a taper the error grows to more than ten times the least one, even with the best length of the segments, because the steep spectrum of a sea leaks into its own tail. At the default length of about `8√n` samples the taper of Hann with an overlap of two thirds is at most 17 % worse than the best choice of taper and overlap. The cosine comes to 20 %, the parabola to 26 % and the taper of Blackman to 33 %, which it loses on short records and partly regains on long ones. An overlap of one half costs a little, no overlap costs much, and three quarters bring nothing more.

Among the lengths `8√n` is the best for this taper, with a ratio of 1.72 in the worst case and of 1.23 on average. A length fitted to the record lowers them to 1.24 and 1.06. Try a longer segment for narrow peaks and a shorter one for smooth spectra.

## Error of a density

The table [bars.csv](data/bars.csv) counts how often the density plus or minus 1.96 estimated standard errors covers the ensemble mean of the estimates. The nominal target is 95 of 100 cases. This experiment measures scatter and leaves systematic bias out. The Gaussian approximation falls to 77 when the variance wanders. The scatter at each frequency alone is a poor guide when there are few segments. The library multiplies the theoretical variance by one factor found from the scatter at all frequencies together. Coverage reaches 89, 92 and 94 cases for 7, 15 and 63 segments of a steady sea, and 82, 87 and 92 cases when the variance wanders. No other choice has a better worst case in this experiment.

## Slope of a power law

The table [slopes.csv](data/slopes.csv) compares the greatest likelihood with a straight line through the logarithms. For the unsmoothed spectrum of one long segment the likelihood gives a spread of 0.059 instead of 0.070, and for 200 points of two degrees of freedom 0.075 instead of 0.095. With twenty degrees of freedom the two agree. The likelihood is the default. Intervals of radius 1.96 estimated standard errors covered the true slope in about 95 of 100 cases for 200 independent points, in 90 or more for 20 points and in 83 to 87 for six.

## Exponent of a path or a noise

The table [exponents.csv](data/exponents.csv) gives the error of the exponent `H` of fractional noise between 0.2 and 0.9. For 10 000 samples the default `:matched` errs by 0.005 to 0.009, the slope with its correction by 0.013 to 0.020 and the plain slope by 0.018 to 0.025. Structure functions are as good up to `H = 0.5` and three times worse at 0.9. A fit to the spectrum errs by 0.023 to 0.040. Removing parabolas instead of straight lines changes little. For the matched fit, intervals of radius 1.96 estimated standard errors cover the truth in 87 to 96 of 100 cases, whether the record is cut into 8, 16 or 32 parts.

## Surrogates and their iterations

The table [surrogates.csv](data/surrogates.csv) asks how often a test raises a false alarm. Its four records are linear seas seen through a distorted scale, among them one with the bound second harmonics of steep waves. The kinds `:adjusted` and `:iterated` suppose just this, so that at the level of one tenth 10 of 100 such records should fail. By the number of crossings and by the skewness of the steps 5 to 15 of them do. By the flatness of the smallest steps the rate grows with the number of iterations. Averaged over the four records it is 15 for one iteration, 16 for three, 21 for ten, 24 for thirty and about 26 for a hundred. Three iterations bring the spectrum about four times closer than none and raise hardly more false alarms than one, which makes them the default.

The mean square of the smallest steps fails nearly always after any number of iterations up to ten, since the exchange of values roughens the record near its extremes. The kind `:phases` supposes Gaussian values and rejects all four records by their flatness, as it should.

## Ends of a record

The table [ends.csv](data/ends.csv) gives the squared Fourier moduli at high frequencies over their true mean, which a jump from the end of the record to its beginning raises. For a sea with 80 samples in each period the whole record is 15 times too high in the median and 127 times in the worst case. The published rule compares the values and slopes at the two ends themselves and comes to 1.07 and 1.36. The rule of `matched_ends` continues the record by one step and comes to 1.01 and 1.16.

## Mixture of Gaussian laws

The table [mixtures.csv](data/mixtures.csv) compares three ways to find `λ²` from independent values. The likelihood has the least error from `λ² = 0.1` on, by a factor that grows from 1.1 to more than 20 over the flatness. For smaller `λ²` the flatness is as good, and better by a quarter for 300 Gaussian values. The variance of the logarithms is always worse. Intervals of radius 1.96 estimated standard errors covered the truth in 89.6 to 99.6 per cent of trials. At a nominal five per cent the comparison with a Gaussian fitted to the same cells rejected 3.6, 5.2 and 5.0 per cent of Gaussian samples of 300, 3,000 and 30,000 values respectively.

## Windows for a wandering variance

The table [windows.csv](data/windows.csv) follows records whose variance takes a new value every `L` samples. Each column marked `±` gives the standard deviation of the preceding quantity across twelve records. In seven of eight cases the mean crossing width lies within a third of the mean width that minimises the error. In the remaining case the best width itself varies widely. The crossing width ranges from 0.092 to 2.15 times `L`. For this block model the covariance is triangular. Divide the decay time from `variance_memory` by `1 − exp(−1)` to infer `L` and multiply the spread by four to infer the variance of the log variance. Both averages agree with their prescribed values to within 5 % in this table.
