// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#show: manual.with(subtitle:"Could a linear sea do this?",opening:[
  Two traces have the same Fourier amplitudes. Only one has crests that we sharpened deliberately. How can a gauge tell us which one?

  #drawing("crests",placement:none,width:99%,caption:[The two traces show the first 120 time units of synthetic records with identical Fourier moduli. The diamond gives the skewness of the full sharpened record, #number("observed"). The circles give the skewness of 39 records with new phases, from #number("minimum") to #number("maximum").]) <fig-crests>

  Even the most asymmetric of the random seas falls short. With independent uniform phases and no ties, each record has one chance in forty of having the largest skewness in a test chosen in advance.

  WaveTurbulence helps you choose a comparison and measure its uncertainty. We start with one gauge, then ask how fluctuations depend on frequency, scale and time. With the gains of the modes we can ask how much energy crosses a chosen scale, test three-wave and four-wave phase locking, separate bound harmonics from free dispersion ridges, measure two-dimensional spectra against Kolmogorov--Zakharov and Phillips benchmarks, check random-phase Gaussianity and multifractality, track free decay and cascade fronts, compare laws for extreme wave waits and wave groups, and locate, track, protect and statistically model phase singularities and amplitude excursion topology.
],verso:[
  #text(size:20pt,fill:navy)[Reproduce the comparison]

  The program draws a Gaussian sea and sharpens its crests. It keeps the Fourier amplitudes fixed and draws new phases 39 times. These comparison records are called surrogates, following @Theiler1992 and @Schreiber2000. Before generating the records we choose skewness and ask whether the sharpened record has unusually high skewness. The amplitudes and times are dimensionless.

  Start Julia 1.10 or later and run these commands once.

  ```julia
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.activate("turbulence"; shared = true)
  Pkg.add("WaveTurbulence")
  ```

  For later sessions start Julia with `julia --project=@turbulence`. The numerical examples here use Julia 1.13.5.

#example("crests")

  The largest skewness has rank forty because ranks increase from the smallest value. Here rank forty gives a one-sided probability of $1/40=0.025$ under the random-phase hypothesis. The test includes the observation itself among the forty candidates. It does not give the probability that the sea is linear.

  To try your own data, replace the assignment to `x` by a real vector of equally spaced elevations with no gaps. Check the join between the last and first observations as explained in @join-ends. A distorted gauge can change skewness too.

],guide:[
  *Twelve guided tutorials.* Start with @tutorials: count bursts at a gauge (@tutorial-gauge), track a moving crest and diagnose aliasing (@tutorial-travel), test a wave gauge for nonlinearity without endpoint false alarms (@tutorial-surrogates), choose among five waiting-time laws (@tutorial-laws), separate persistent roughness from wandering variance (@tutorial-intermittency), diagnose dual wave-turbulence cascades (@tutorial-cascades), measure phase locking, bound harmonics and timescale regimes (@tutorial-coupling), compare two-dimensional spectra with Kolmogorov--Zakharov and Phillips benchmarks (@tutorial-spatial2d), test random-phase Gaussianity, multifractality and wavelet bursts (@tutorial-rpa), track free decay, cascade fronts and wave clustering (@tutorial-nonstationary), locate, track and protect phase singularities with exact winding statistics (@tutorial-singularities), and predict wave-zero density, charge screening, slow-spectrum reversals and fourth-order excursion topology (@tutorial-zeros).
])
#include "surrogates.typ"
#include "spectra.typ"
#include "slopes.typ"
#include "scales.typ"
#include "variance.typ"
#include "waits.typ"
#include "cascades.typ"
#include "laws.typ"
#include "coupling.typ"
#include "spatial2d.typ"
#include "rpa.typ"
#include "nonstationary.typ"
#include "singularities.typ"
#include "zeros.typ"
#include "tutorials.typ"
#pagebreak(weak:true)
= Calls and sources <calls>
#block[
  #set text(size:10pt)
  #reference()
]
#pagebreak(weak:true)
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
