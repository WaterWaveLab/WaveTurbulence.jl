// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Where do action and energy go? <cascades>

A spectrum can be steep while very little energy crosses it. To see where the energy goes, measure the rate at which each wave gains it from the others. Then add the gains on one side of a cut. This determines net exchange across the cut. Many different exchanges between individual waves have the same sum.

*From a solver to a transfer.* Suppose the complex canonical amplitudes $a_k$, introduced for deep-water surface waves by @Zakharov1968, pp. 190–191, are normalised so that the action of a mode is $abs(a_k)^2$ and its quadratic energy is $ω_k abs(a_k)^2$. If $R_k$ is the interaction part of the time derivative of $a_k$, differentiation gives
$ T_k=2 "Re"(overline(a_k) R_k). $
The free rotation $-i ω_k a_k$ contributes zero. Omit forcing and loss when forming $R_k$. In Julia, `2 .* real.(conj.(a) .* R)` gives the array `T` below. For example, at a mode with $a_k=1+i$ and $R_k=-1-2i$ the gain is $-6$. A snapshot of elevation does not supply both these quantities. Even the two travelling waves in @spectra can have strong peaks and zero transfer if they are freely propagating linear waves.

== A balance you can check by hand <cas-flux>

Take a dimensionless example. Two modes at $k=±4$ each give up six units of action per unit time. Each mode at $±1$ receives four and each at $±16$ receives two. Action balances. For $ω(k)=sqrt(abs(k))$ the three frequencies are one, two and four. Multiplying the gains by these frequencies shows that quadratic energy also balances.

#drawing("cascades",placement:none,width:96%,caption:[A synthetic exchange in dimensionless units. The upper panel adds both signs of each wavenumber. The lower panel gives outward action flux as a solid line with circles and energy flux as a dashed line with squares. Both curves equal $-8$ between shells one and four. The larger share of the action goes left and the larger share of the energy goes right.]) <fig-cascades>

#example("cascades")

The first two lines give action and energy flux at cuts $0,2,8,16$. The third gives two predictions for the slope of *action*, one for each conserved flux. The last tests the sign and convergence conditions at the two parameter choices in the program. For each distinct modulus $κ$ the function #name("cumulative_flux") returns
$ Π(κ)=-sum_(abs(k) lt.eq.slant κ) T_k, $ <eq-cas-flux>
where $T_k$ is the gain by mode $k$ per unit time. A negative sum of gains means a positive outward flux. The largest cut gives zero for a conserved exchange. A sustained plateau across a range free of sources and sinks is evidence for a cascade. The three active shells above only illustrate the accounting.

In a statistically steady state the mean transfers obey $T_k + F_k - L_k=0$ with input $F_k$ and loss $L_k$. Thus @eq-cas-flux equals the enclosed input minus the enclosed losses. With forcing near a single shell, take one cut below it and one above. The flux below is minus the losses on the long-wave side, including any mean loss. Above, it equals the losses still farther out, by conservation. The function #name("cascade_split") assigns losses to the two sides of a separator between shells, keeping the mean $k=0$ apart. It does not subtract forcing. In the example the source has no loss.

Suppose action enters at rate $F$ at frequency $ω_f$ and leaves at rates $Q_-$ and $Q_+$ at $0<ω_-<ω_f<ω_+$. Conservation gives $Q_-+Q_+=F$ and $ω_- Q_-+ω_+ Q_+=ω_f F$. Eliminating one unknown at a time yields
$ Q_-/F = (ω_+ - ω_f)/(ω_+ - ω_-), quad
  Q_+/F = (ω_f - ω_-)/(ω_+ - ω_-). $ <eq-cas-fjortoft-q>
When $ω_- \/ ω_f$ and $ω_f \/ ω_+$ tend to zero, $Q_- \/ F$ and $ω_+ Q_+ \/ (ω_f F)$ both tend to one. This is the Fjørtoft dual-cascade argument for four-wave action and energy conservation, set out in @Nazarenko2011, pp. 126–127, Section 8.2.1, and written for one-dimensional steady sinks in @Zakharov2004, pp. 15–16, Eqs. (2.60)–(2.63). It explains the two directions when the sinks are far apart. For finite-amplitude Hamiltonian waves check the interaction energy as well. The quadratic part alone need not be conserved.

== A prediction for a one-dimensional field <cas-kinetic>

In `cascade_slopes` the dispersion is $ω=abs(k)^α$ and the coupling of four waves has one factor $abs(k)^(-β\/4)$ per wave. This is the convention in @Majda1997, p. 11, Eqs. (2.1)–(2.3). The exponent in both @Zakharov2001, p. 575, Eq. (2.1), and @Zakharov2004, p. 13, has the opposite sign, $β_"Z"=-β$. The kinetic description assumes weak interaction, nearly random phases, spectra symmetric in $k$ and a continuum of resonances. It cannot distinguish focusing from defocusing through the sign of the coupling, since the kinetic rate contains its square.

#theorem[Let $0<α<1$. In this description the two constant-flux candidates for the action spectrum $n(k) prop abs(k)^s$ have exponents
$ s_Q=-1+(2β+α)/3, quad s_P=-1+2β/3. $ <eq-cas-slopes>
Group the four ways a mode can occur in the same resonant exchange before taking the limit of arbitrarily long waves. The resulting flux integrals converge with negative action flux and positive energy flux precisely when
$ 4α-6 < β < 3/2-2α quad "or" quad 3/2 < β < 9-8α. $ <eq-cas-domain>
] <cas-theorem>

The exponents are the Kolmogorov–Zakharov constant-flux solutions of the four-wave kinetic equation, following the method of @Zakharov1967, pp. 37 and 39, @Zakharov1992, pp. 86 and 95, and @Nazarenko2011, p. 140, and agree with @Majda1997, p. 22, Eqs. (3.18)–(3.19), @Zakharov2001, p. 579, Eqs. (4.7)–(4.10), and @Zakharov2004, pp. 13–14, Table 2. The Boolean `possible` checks @eq-cas-domain. At $α=1/2$ and $β=0$ it gives the two action-spectrum slopes $-5/6$ and $-1$. The second interval gives rising spectra and is empty for $α gt.eq.slant 15/16$. The inequalities are strict. Give rational inputs to distinguish endpoints exactly.

*The resonance curve.* The two pairs must have equal sums of wavenumber and of frequency. Fix their total wavenumber $K>0$, reversing signs if necessary. The frequency sum $abs(x)^α+abs(K-x)^α$ decreases up to zero, increases on $(0,K/2)$ and is symmetric about $K/2$. This follows by differentiation. Distinct unordered pairs with the same sum must therefore have one member outside $[0,K]$ in one pair and both inside in the other. For $K=0$ only permutations occur. For $α>1$ strict convexity leaves only permutations, while $α=1$ gives a degenerate interval.

Order the four frequencies as $M(1,N,A,B)$ with $M$ the largest frequency and $A gt.eq.slant B$. The mode with frequency $M N$ runs against the other three. Write $a=1/α$. The equations become
$ 1+N=A+B, quad 1-N^a=A^a+B^a, quad 0<N<B lt.eq.slant A<1. $ <eq-cas-res>
Indeed the negative mode has smaller modulus than its partner, and the first two equations force $A<1$ and $B>N$. At fixed $N$, the sum $A^a+(1+N-A)^a$ increases strictly from its value at the midpoint to $1+N^a$ at $A=1$. Hence the ordered pair is unique until $N$ reaches the unique root of $2((1+N)/2)^a+N^a=1$.

*Gather the four roles of the observed mode.* Start from the kinetic equation of @Zakharov2001, p. 577, Eqs. (3.5)–(3.6). In the frequency variable set $n(ω)=C ω^(-γ)$, $C>0$, for the occupation of a mode. The action density includes the Jacobian $dif abs(k) \/ dif ω = a ω^(a-1)$. For the quartet $r=(1,N,A,B)$ put
$ f(z)=1+N^z-A^z-B^z, quad h=(1-β/2)a-1. $
The four Jacobians and the squared coupling supply a factor $product_i (M r_i)^h$ apart from a positive constant. The gain minus loss is the product of the four occupations times the sum of their reciprocals with signs $(+,+,-,-)$. Thus it contributes $C^3 M^(-3γ) (N A B)^(-γ) f(γ)$ for either of the first pair, with reversed sign for the other two.

The change to the largest frequency and three ratios gives $M^3$. The frequency and wavenumber constraints remove factors $M$ and $M^a$. Eliminate $B$ by the first equation of @eq-cas-res. The derivative in $A$ of the remaining constraint has modulus $a(A^(a-1)-B^(a-1))$. Before fixing the observed frequency the power of $M$ is therefore
$ 3-1-a+4h-3γ = -y-1, quad y=3γ+1-(3-2β)a. $
For role $i$ put $M=ω/r_i$ and multiply by $1/r_i$. This leaves $ω^(-y-1) r_i^y$. Summing the four signed roles gives $f(y)$. Up to a common positive constant, the rate of change of the action density is $C^3 ω^(-y-1) I$ with
$ I = integral_0^(N_*) ((N A B)^(h-γ) f(γ) f(y))/(a(A^(a-1)-B^(a-1))) dif N. $ <eq-cas-I>
Here $N_*$ denotes the endpoint above. This derivation combines the four roles before removing the cutoff at small $N$.

*Flux and sign.* The identities $f(0)=f(1)=0$ follow from counting and frequency balance. Taking $γ=0,1$ gives thermal equilibria. Taking $y=0,1$ and using $s=-α γ$ gives @eq-cas-slopes. To obtain a flux, integrate minus the rate up to $ω$, multiplying by frequency for energy, as in @Majda1997, p. 23, Eq. (3.22), and @Zakharov2001, p. 580, Eqs. (5.1)–(5.2). In the continuous model each flux involves a power integral starting at zero. In a simulation the smallest nonzero mode cuts off this limit. Approach $y=0$ from below for action or $y=1$ from below for energy. The integrals have factors $ω^(-y) I/y$ and $ω^(1-y) I/(y-1)$. In the limit only the derivative of $f(y)$ survives because the factor itself vanishes.

The pair $(1,N)$ is more spread out than $(A,B)$ with the same sum. Strict convexity of $x^γ$ gives $f(γ)>0$ for $γ<0$ or $γ>1$. Strict concavity gives the opposite sign between zero and one. Similarly $f'(0)=ln(N/(A B))<0$ and $f'(1)>0$ by strict convexity of $x ln x$. Both desired signs therefore require either $γ_Q>1$ or $γ_P<0$, since $γ_P-γ_Q=1/3$. These give the upper bound on the first branch and the lower bound on the second.

*Convergence.* At $N_*$ the two roots meet. The second derivative in $A$ is positive and the derivative of the minimum with respect to $N$ is positive, so Taylor expansion gives a denominator proportional to $sqrt(N_*-N)$. This singularity is integrable. At the other end set $A=1-δ$ and $B=N+δ$. The mean value theorem in the second constraint gives $a(ξ^(a-1)-η^(a-1))δ=2N^a$ for $A<ξ<1$ and $N<η<B$. Consequently $δ$ is asymptotic to $2N^a/a$.

A further application to $x^γ$ gives $f(γ)$ of order $N^a$ for $γ>1$ and $N^(a+γ-1)$ for $γ<0$. For $ln x$ and $x ln x$ the orders of $f'(0)$ and $f'(1)$ are $N^(a-1)$ and $N^a abs(ln N)$. The remaining weight is of order $N^(2h-2γ)$. Adding exponents gives the following powers of $N$, with an extra $abs(ln N)$ in the energy column.

#table(columns:(1fr,1fr,1fr),align:center,
 table.header([*Branch*],[*Action*],[*Energy*]),
 [$γ_Q>1$],[$(2+β/3)a-7/3$],[$(2+β/3)a-2$],
 [$γ_P<0$],[$(3-β/3)a-11/3$],[$(3-β/3)a-3$])

Both exponents must exceed $-1$. The action condition is stronger in each row. With strict inequalities there is room to perturb $y$ slightly, since the same mean value bounds then cost at most an arbitrarily small extra negative power of $N$ and a logarithm. Dominated convergence justifies the flux limits. Combining with the signs proves @eq-cas-domain. These bounds concern grouped fluxes. They do not assert absolute convergence of each separate term in the collision integral.

== A check on the printed reduction <cas-misprints>

For $α=1/2$ there is a short independent check on @eq-cas-I. In the notation of @Zakharov2001, pp. 578–579, below Eq. (3.11), use $β_"Z"=-β$. Put $H=1+u$, $D=1+u+u^2$ and $q=(D,u,H,u H)$ for $0<u<1$. These frequencies satisfy $D+u=H+u H$ and $D^2-u^2=H^2+(u H)^2$. Their ratio of the two outgoing frequencies is $u$, which parametrises the ordered curve.

For unit observed frequency divide by the fixed member $q_i$. Integrating out the two constraints gives the following factors. For the first two roles the derivative of the squared constraint contributes twice the frequency difference of the outgoing pair. For the other two it gives twice the sum of the opposed pair. The two permutations cancel the two in either derivative.

#table(columns:(auto,1fr,1fr,1fr),align:center,
 table.header([*Fixed*],[*Differential*],[*Divisor*],[*Ratio*]),
 [$D$],[$abs(dif (u/D))$],[$H(1-u)/D$],[$dif u/D$],
 [$u$],[$abs(dif (D/u))$],[$H(1-u)/u$],[$dif u/u$],
 [$H$],[$dif u$],[$H$],[$dif u/H$],
 [$u H$],[$abs(dif (1/u))$],[$H/u$],[$dif u/(u H)$])

Here $S_i$ means the contribution when the observed frequency occupies position $i$ in the quartet. One formula reconstructs all four corrected expressions. For a power law $n(ω)=ω^(-γ)$ at unit observed frequency, put $B(z)=D^z+u^z-H^z-(u H)^z$, $R=product_i q_i$ and $ε=(1,1,-1,-1)$. The gain minus loss supplies $ε_i R^(-γ) q_i^(3γ) B(γ)$. Multiplying by the measure and coupling gives, in common units,
$ S_i=integral_0^1 ε_i R^(β_"Z"+1-γ) q_i^(3γ-4β_"Z"-5) B(γ) dif u. $
This notation uses a common cutoff before summing if separate integrals diverge. At equilibrium $B(1)=0$. At the two cascade powers the signed sum of the powers of $q_i$ is $B(0)$ or $B(1)$ and again vanishes.

For a general occupation the frequency product is $R/q_i^4$. Hence the four weights are $R^(β_"Z"+1)/q_i^(4β_"Z"+5)$. In the printed $S_1$ remove the leading two. In $S_1$ and $S_2$ raise $H$ to $2β_"Z"+2$ in the numerator. In $S_4$ its denominator power is $2β_"Z"+3$. The weight of $S_3$ agrees.

The second positive term in $S_4$ needs $n(ω/H)$ in place of $n(ω/u)$. At equilibrium $n(ω)=1/ω$ every bracket must vanish by frequency balance. For $ω=1$ and $β_"Z"=-1$ the printed term instead leaves $(u-H) u H/(D u)=-H/D$, negative throughout the interval. Correcting the argument restores balance without changing either slope. In Eqs. (5.6)–(5.7) on p. 581 the two disjoint ranges must be joined by “or”, as the sign argument shows.

#notation(key:"cascades")
