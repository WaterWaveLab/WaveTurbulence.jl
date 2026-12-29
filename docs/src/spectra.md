<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Measure a spectrum in time and space

A gauge can pick out the two frequencies of a pair of waves. To tell which wave runs to the left, give the library a series of snapshots.

Try the [tutorial on tracking a moving crest](travel.md) to see what happens when snapshots are too far apart.

[spectra](@example)

The longer wave travels to the right. The first line gives the dominant angular frequency in rad/s and the tapered mean square in m². The second gives the dominant angular wavenumber in rad/m. The last locates the strongest peak in both variables.

[The gauge sees both peaks. The wave near 2 rad/s travels right with k = 3 rad/m. The weaker wave near 3 rad/s travels left with k = −5 rad/m.](@drawing:direction)

The [two mode spectra](@data:direction) give the joint density times the wavenumber spacing of 1 rad/m. Both panels use the same scale.

## Keep track of the units

Pass a real, equally spaced record to [`spectrum`](@ref) with `dt` in seconds. The default uses the Hann taper on segments of about `8√n` samples with two thirds overlap, combining the overlapped segment averaging of [Welch1967](@cite), pp. 70–72, with data tapering to curb spectral leakage as analysed in [Percival2020a](@cite), pp. 185–192 and 412–414. See also the [taper comparison](@data:tapers) and [spectra-welch](@manual). A longer segment resolves closer peaks.

The sum over positive bins times `Δω` gives the average tapered mean square after centring, with zero frequency omitted. Give the last bin half weight for even segment lengths. The same rule applies to the positive wavenumbers from [`wavenumber_spectrum`](@ref) for real periodic snapshots, following the spatial-spectral conventions of [Longuet-Higgins1957](@cite), pp. 325–327, and [Holthuijsen2007](@cite), pp. 34–35. Give one column per snapshot and the spatial period as `length`.

The matrix in [`space_time_spectrum`](@ref) has signed wavenumbers in rows and angular frequencies in columns. For a real field, `cos(kx − ωt)` with `ω > 0` appears at `(k, ω)`. Complex fields retain both signs of frequency. See [spectra-spacetime](@manual), [Cobelli2009a](@cite), Fig. 2, and [Herbert2010](@cite), p. 2, Fig. 1, for space–time spectra separating propagation directions and dispersion branches.

## Interpret the errors

[Coverage of the ensemble mean in 2,000 synthetic records at four frequencies. With changing variance the pooled estimate reaches 92.3% at 63 segments.](@drawing:spectra)

The field `error` estimates one standard error. The Nyquist bin is real and uses half the interior degrees of freedom. The [coverage measurements](@data:bars) use half overlap. With seven segments and changing variance the nominal 95% interval covers the ensemble mean in only 81.7% of cases. This test measures scatter and does not detect leakage bias. See [spectra-variance](@manual) and [spectra-pooled](@manual).

[spectra](@notation)
