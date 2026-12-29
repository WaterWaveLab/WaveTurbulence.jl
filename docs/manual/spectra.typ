// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Which way does the wave travel? <spectra>

Two wave trains cross a gauge. One has wavenumber three and angular frequency two, the other wavenumber five and angular frequency three. Which runs to the left? Reversing the direction of either cosine leaves the record at the origin unchanged. We need a second position to recover the missing sign.

#example("spectra")

The domain has length $2π$ metres and the snapshots are $0.2$ seconds apart. The first pair gives the dominant angular frequency in radians per second and an estimate of the mean square elevation in square metres. Averaging over the phases and the noise would give $1/2+0.5^2/2+0.2^2=0.665$. The next line gives the strongest positive wavenumber in radians per metre. Only the final pair retains the direction. The stronger wave runs right. Look near $ω=3$ for a second peak at $k=-5$.

== Segments, tapers and the area under a spectrum <spectra-welch>

A longer segment resolves closer frequencies. A shorter one leaves more segments to average. Following @Welch1967, pp. 70–72, and @Percival2020a, pp. 185–192 and 412–414, we average squared Fourier amplitudes over overlapping segments. Each segment is multiplied by a taper that controls leakage into nearby frequencies while trading sidelobe suppression against central-lobe width.

For $n$ observations at spacing $Δ t$, choose $4 lt.eq.slant m lt.eq.slant n$ samples per segment. For overlap fraction $α$ put $d=max(1,floor((1-α)m))$ and $K=1+ceil((n-m)/d)$. Round the $K$ equally spaced starts between zero and $n-m$ to the nearest sample. A single segment begins at zero. The default uses $α=2/3$ and takes the smallest product of powers of two, three and five at least $8 floor(sqrt(n))$, capped at $n$.

In one segment with samples $x_j$, $0 lt.eq.slant j<m$, write $w_j$ for the taper and $W=sum_j w_j^2>0$. Subtract the mean $c=(sum_j w_j x_j)/(sum_j w_j)$. If $abs(sum_j w_j) lt.eq.slant 10^(-3) sum_j abs(w_j)$, use the ordinary mean. Multiplying all weights by the same nonzero number leaves the answer unchanged. Write
$ z_j=w_j (x_j-c), quad Z_r=sum_(j=0)^(m-1) z_j exp(-2π i r j\/m). $
At $ω_r=2π r/(m Δ t)$ the segment contributes $I_r=Δ t abs(Z_r)^2/(π W)$ for $1 lt.eq.slant r lt.eq.slant floor(m/2)$. The function #name("spectrum") averages these contributions.

#proposition[With bin width $Δ ω=2π/(m Δ t)$ and half weight at the Nyquist frequency for even $m$, the area under one segment spectrum is
$ Δ ω sum_(r>0)^′ I_r = (sum_j z_j^2)/W - abs(Z_0)^2/(m W). $]
#proof[
Summing $exp(2π i r(j-k)\/m)$ over a full set of residues gives $m$ if $j=k$ and zero otherwise by the geometric sum. Expansion therefore gives $sum_r abs(Z_r)^2=m sum_j z_j^2$. Omit zero and pair conjugate modes. The Nyquist mode is its own partner and must be counted only once.
]

With the weighted mean $Z_0=0$. Even then a high wave near the edge of a segment contributes less than one near its centre under the default Hann taper $w_j=sin^2 (π j\/m)$. The area need not equal the variance of the whole record.

*Where leakage comes from.* Suppose first that the population mean is known and removed. Define the two-sided density $S$ on the sampling band by $E[x_j x_k]=integral S(ω) exp(i ω(j-k)Δ t) dif ω$. Put $D(v)=sum_j w_j exp(-i v j Δ t)$. Expanding the square and substituting the covariance gives
$ E[I_r]=(Δ t)/(π W) integral_(-π\/Δ t)^(π\/Δ t) S(ω) abs(D(ω_r-ω))^2 dif ω. $
The same derivation with the weighted mean replaces $D(ω_r-ω)$ by $D(ω_r-ω)-D(ω_r)D(-ω)/D(0)$. This matters near zero. The Hann taper is a sum of a constant and two complex exponentials. Its transform is a sum of three shifted geometric sums and first vanishes at two bin widths on either side of the origin for $m gt.eq.slant 5$. A strong peak can still elevate the tail of a steep spectrum.

In tests with five spectra and three record lengths, the worst ratio of the logarithmic error to the best at the same segment length was $1.17$ for the default taper and overlap at $m$ near $8 sqrt(n)$. The untapered estimate could lose a factor of ten even after adjusting the length. These measurements concern broad spectra as well as a narrow peak. To separate particular lines choose $m$ for their spacing.

== How many independent measurements? <spectra-variance>

Let $Z_a,Z_b$ now denote the transforms at one frequency in segments starting at $s_a,s_b$. For centred jointly Gaussian data, pairing the four factors in $Z_a overline(Z_a) Z_b overline(Z_b)$ gives
$ "Cov"(abs(Z_a)^2,abs(Z_b)^2)
  =abs(E[Z_a overline(Z_b)])^2+abs(E[Z_a Z_b])^2. $
Indeed the fourth derivative at zero of the Gaussian moment generating function $exp(t^T Σ t/2)$ gives the three pairings for real coordinates. Multilinearity extends this to the complex transforms. The product of means cancels the third pairing.

For white data of variance $σ^2$, without sample centring, the first expectation has modulus $σ^2 abs(sum_j w_j w_(j+d))$ with $d=abs(s_a-s_b)$ and weights extended by zero. Only shared observations survive. The second expectation has an extra oscillation at twice the frequency. It can be comparable at the ends of the band. Neglecting it and approximating the density by a constant across the taper bandwidth gives the working relative variance
$ F_0=1/K^2 sum_(a,b=1)^K ((sum_j w_j w_(j+abs(s_a-s_b)))/W)^2. $
Disjoint segments give $1/K$. At the Nyquist bin the coefficients are real and both terms in the covariance coincide. The library therefore doubles the relative variance there.

At different bins in one segment, the surviving white-noise covariance instead contains the Fourier transform of $w_j^2$ at the bin separation. Under the same approximation the relative variance of a broad band average is inflated by the sum of the squared moduli of these transforms divided by $W^2$. The geometric-sum calculation above gives the reciprocal factor
$ q=W^2/(m sum_j w_j^4). $
For the periodic Hann taper with $m gt.eq.slant 5$, the averages of $sin^4$ and $sin^8$ equal their constant coefficients $6/16$ and $70/256$ by orthogonality. Hence $q=18/35$. The Julia field `s.independent` gives this effective fraction for the spectrum `s`. It is an approximation for a fit on a finite band.

== When the variance changes <spectra-pooled>

At one frequency let $A$ be the mean of the $K$ contributions and $B$ the mean of their squares. The ratio $B/A^2-1$ measures scatter between segments without giving the highest peak all the weight.

#proposition[For $K$ independent exponential contributions of the same mean, the expectation of $B/A^2-1$ is $(K-1)/(K+1)$.]
#proof[
The case $K=1$ is immediate. Otherwise write the contributions as their sum $T$ times shares $U_j$. The Jacobian in $T$ and the first $K-1$ shares is $T^(K-1)$, by factoring $T$ from the share columns and adding all rows to the last. The joint density depends only on $T$. The shares are thus uniform on the simplex. Slicing at $U_1=u$ leaves a simplex scaled by $1-u$ in $K-2$ dimensions. The density is $(K-1)(1-u)^(K-2)$. Two integrations by parts give $E[U_1^2]=2/(K(K+1))$. Use $B/A^2=K sum_j U_j^2$.
]

For $K>1$ average the ratio over interior bins with $A$ above machine precision times the largest $A$. Call this average $R$. The library uses
$ F=F_0 max(R,0) (1+F_0)/(1-F_0), quad ν=2/F. $
For one segment or no retained bin use $F=F_0$. The factor cancels the mean of the ratio for independent exponential contributions before selection. Substituting an effective count $1/F_0$ for overlapping segments is an approximation. The reported error is $A sqrt(F)$ in the interior and $A sqrt(2F)$ at the Nyquist frequency. Identical segment powers can give zero scatter and infinite degrees of freedom. This is a property of the repeated data and cannot establish certainty about a random sea. A chi-square variable divided by its degrees of freedom $ν$ has unit mean and variance $2/ν$, which explains the field `freedom`.

#drawing("spectra",width:98%,placement:none,caption:[The Gaussian curve uses the taper and overlap alone. The pooled curve also uses the observed scatter between segments. Both intervals extend 1.96 estimated standard errors on each side. Each point uses four frequencies in 2,000 synthetic records with Hann segments of 512 samples and half overlap. The target is the measured ensemble mean at each frequency. Leakage bias is outside this test.]) <fig-spectra>

The frequencies are the bins closest to $0.8$, $1$, $1.5$ and $2.5$ radians per second. In the second experiment a slowly varying lognormal multiplier modulates the sea. With seven segments, pooling raises coverage from $77.4$ to $81.7$ per cent. With 63 segments it raises coverage from $78.9$ to $92.3$ per cent. The error bar still falls short.

== Waves in space and time <spectra-spacetime>

Let $N$ evenly spaced points cover a period $L$ without repeating the endpoint. The wavenumber spacing is $Δ k=2π/L$. Representing the random wave surface in wavenumber and frequency follows @Longuet-Higgins1957, pp. 325–327, and @Holthuijsen2007, pp. 34–35. The function #name("wavenumber_spectrum") takes the spatial transform $U_p=sum_j u_j exp(-2π i p j\/N)$ of every snapshot. For a complex field average $abs(U_p)^2/(N^2 Δ k)$ over snapshots. For a real field keep positive indices and double the density. Give the last bin half weight for even $N$. The same orthogonality proof gives the mean square for complex fields and the spatial variance for real fields. To see how the uncertainty depends on duration, split $J$ snapshots into $B$ consecutive groups with counts $n_b$, group mean densities $G_b$ and grand mean $G$. The squared standard error is
$ (sum_b n_b (G_b-G)^2)/(J(B-1)). $
For independent snapshots of common variance $v$ in a bin, the expectation of the numerator is $B v-v$ by subtracting $J$ times the variance of the grand mean from the sum of the group contributions. This gives $v/J$ as required. With correlated snapshots the groups should outlast the memory of the waves. The field `error` is `NaN` for one snapshot.

The joint transform separates directions and dispersion branches, as illustrated for a vibrating plate by @Cobelli2009a, Fig. 2, and for surface gravity–capillary waves on a fluid by @Herbert2010, p. 2, Fig. 1. The function #name("space_time_spectrum") first computes $U_p$ and then sums over a segment in time with the *opposite* sign,
$ V_(p,r)=sum_(j=0)^(m-1) w_j (U_p (j)-c_p)exp(2π i r j\/m). $
For complex data put $c_p=0$ and keep both signs on both axes. The density is $Δ t abs(V_(p,r))^2/(2π W N^2 Δ k)$ averaged over segments. Multiplying by the two bin widths and applying orthogonality twice gives the tapered mean square. For real data centre each spatial coefficient in time as for the gauge. Modes at $(p,r)$ and $(-p,-r)$ are conjugates. Keep both signs of wavenumber but only positive frequencies, double the density and integrate with the same Nyquist rule. The pair at a temporal Nyquist frequency cannot resolve direction.

#drawing("direction",width:98%,placement:none,caption:[The gauge at the origin sees both waves in the synthetic record at the start of this chapter. The spatial modes separate the rightward wave near $2$ radians per second from the weaker leftward wave near $3$. Each curve on the right gives the joint density multiplied by the bin width $Δ k=1$ radian per metre. The gauge also picks up noise in the other modes.]) <fig-direction>

#notation(key:"spectra")
