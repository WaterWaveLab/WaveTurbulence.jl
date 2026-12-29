// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Which law describes a wait? <laws>

A long wait can make a second parameter look attractive. Measure how much it improves the likelihood and ask whether the gain exceeds what fitting an extra parameter can buy by chance. Here the data are six illustrative complete durations in seconds.

#example("laws")

The Weibull likelihood is higher. Under the exponential hypothesis a gain at least this large has an approximate probability of 0.27. Six waits are few for this approximation. The last number measures a different discrepancy, the largest vertical gap between the fitted exponential distribution and the empirical steps.

#drawing("laws",width:91%,placement:none,caption:[Each observation lowers the survival estimate by one sixth. The Weibull curve follows the initial drop more closely. The same two fits give quite different estimates for the chance of waiting longer than six seconds.]) <fig-laws>

== Five densities on the same interval <families>

Choose the cutoffs $0 lt.eq.slant a<b$ in advance and use the same interval for every comparison. Denote the unnormalised density by $g$. For $a lt.eq.slant t lt.eq.slant b$ put $Z(t)=integral_t^b g(u) dif u$. The density is $g(t)/Z(a)$ and survival is $Z(t)/Z(a)$. The following shapes use $τ,c,β>0$.

#block(breakable:false)[
#table(columns:(auto,1fr,auto),align:left,
  table.header([*Law*],[*Shape*],[*Condition*]),
  [Exponential],[$exp(-t/τ)$],[$a gt.eq.slant 0$],
  [Stretched],[$exp(-(t/τ)^c)$],[$a gt.eq.slant 0$],
  [Weibull],[$t^(c-1) exp(-(t/τ)^c)$],[$a gt.eq.slant 0$],
  [Power],[$t^(-γ)$],[$a>0$],
  [#emph[q]-exponential],[$(1+(q-1)β t)^(-1/(q-1))$],[$1<q lt.eq.slant 2$])
]

An infinite upper endpoint requires $γ>1$ or $q<2$ for the respective tails. The exponential density is the high-threshold Poisson baseline of @Leadbetter1983, p. 102. The two shapes containing $c$ coincide at one. Elsewhere the factor $t^(c-1)$ matters. The Weibull survival on the full half-line is a stretched exponential, whereas its density is a different function. In long-term correlated records the stretched-exponential density is studied by @Bunde2005, pp. 1–2, and @Altmann2005, p. 4, Eqs. (9)–(10), and the Weibull return-interval law by @Santhanam2008, p. 4, Eqs. (18)–(19). For the #emph[q]-exponential shape and its superstatistical link to gamma-distributed rates see @Beck2003, p. 271, Eqs. (11)–(13), and @Manshour2016, p. 2, Eq. (1). A density fit does not identify its physical mechanism.

== Normalisation and draws <transform-laws>

Four laws reduce to a single calculation. Choose an increasing $v$ vanishing at $a$, and write $V=v(b)$. The variable $v$ has density proportional to $exp(-r v)$. Multiplication by $v'(t)$ returns the density in time. The choices follow by differentiating the middle column.

#table(columns:(auto,1fr,auto),align:left,
  table.header([*Law*],[$v(t)$],[$r$]),
  [Exponential],[$t-a$],[$1/τ$],
  [Weibull],[$t^c-a^c$],[$τ^(-c)$],
  [Power],[$log(t/a)$],[$γ-1$],
  [#emph[q]-exponential],[$log(1+w(t-a))$],[$(2-q)/(q-1)$])

In the last row $w=(q-1)β/(1+(q-1)β a)$. Its derivative factor contributes one additional inverse power, giving $r+1=1/(q-1)$. For nonzero $r$ integration gives
$ f(t)=(r v'(t) exp(-r v(t)))/(1-exp(-r V)), quad
  S(t)=(exp(-r v(t))-exp(-r V))/(1-exp(-r V)). $

Equating $1-S$ to a uniform draw $U$ gives $v=-log(1-U(1-exp(-r V)))/r$. When $r=0$ the draw is $U V$. For $r<0$ reflect a draw of rate $-r$ about $V/2$ to avoid an exponentially large intermediate value. A zero rate on a bounded interval gives a uniform exponential limit or a Weibull density proportional to $t^(c-1)$.

For the stretched density let $y=(t/τ)^c$ and $s=1/c$. Since $dif t=τ y^(s-1) dif y /c$, the integral is
$ Z(t) = τ/c integral_((t/τ)^c)^((b/τ)^c) y^(s-1) exp(-y) dif y. $
The function #name("random_waits") inverts this truncated gamma distribution in double precision. Far out in the tail, at lower endpoint $A>s+1$, it proposes $y=A+x$ from a truncated exponential of rate $r=1-max(s-1,0)/A$. The acceptance factor $(1+x/A)^(s-1) exp(-(1-r)x)$ is at most one. For $s lt.eq.slant 1$ both factors are at most one. For $s>1$ take logarithms and use $log(1+x/A) lt.eq.slant x/A$. Multiplying by the proposal leaves exactly the required shape.

== What the fit maximises <fit>

With complete waits $t_i$ and right-censored durations $u_j$ the log likelihood is
$ ell = sum_i log f(t_i) + sum_j log S(u_j). $
The second sum uses the probability of lasting at least as long as the observation, since the end is unseen. An unfinished wait up to $a$ contributes zero on the log scale. When $b$ is finite only complete waits inside the cut are used. We do not know whether an unfinished interval would have qualified for that selection.

For an infinite upper endpoint the rate-dependent terms in the transformed family are $n log r-r D$, where $n$ counts completions and $D$ sums $v$ over both kinds of duration. The derivative $n/r-D$ vanishes at $r=n/D$ and the second derivative $-n/r^2$ is negative. Thus @fig-waits gives $τ=(3+4+4)/2$ seconds at $a=0$.

For finite $V$ subtract $n log abs(1-exp(-r V))$ from the corresponding expression with $log abs(r)$. Differentiation gives the mean equation
$ D/(n V) = 1/x - 1/(exp(x)-1), quad x=r V. $
At zero the right side is $1/2$. It decreases because differentiation of the mean under a density proportional to $exp(-x z)$ on $[0,1]$ gives $-E[z^2]+E[z]^2<0$. Reflection about $1/2$ changes the sign of $x$. Bisection on the positive side therefore suffices. If a negative rate would be needed for the exponential or Weibull family, the best admissible rate is zero.

The library profiles out this rate at each trial shape. For the stretched density it searches over $log(τ^c)$ using the gamma integral. It scans the log shape and refines the best neighbourhood by golden section search. The search for $c$ covers $0.05$ to $10$. The search for $w$ uses waits divided by their mean and starts at $10^(-6)$, ending at the inverse scaled lower cutoff or $10^8$ when that cutoff vanishes. These are numerical searches. Inspect fits at the bounds. A limiting law with a larger likelihood takes precedence.

For example, letting $w$ tend to $1/a$ in the last row gives a power with $γ=1/(q-1) gt.eq.slant 1$. Letting $q$ tend to one at fixed $β$ gives an exponential. For small $c$ write $(t/τ)^c=τ^(-c) exp(c log t)$ in fixed units. If $c τ^(-c)$ tends to $d>0$, then the log density relative to its value at $a>0$ tends to $-d log(t/a)$ for the stretched law. The Weibull prefactor adds $-log(t/a)$. This explains why the fitted power may stand in for a limiting shape and why an arbitrary rising power cannot do so.

== A gain and its uncertainty <comparison>

At a regular interior maximum, the local quadratic approximation to the log likelihood has curvature matrix $H=-nabla^2 ell$. Completing the square gives covariance estimate $H^(-1)$. The square roots of its diagonal entries are the reported standard errors. The library uses centred differences for the two-parameter fits. A boundary, dependence between waits or a poorly determined curvature can invalidate this approximation.

For an exponential or a power we can differentiate the mean equation directly. Each completed wait contributes rate information
$ V^2 (1/x^2 - 1/(2 cosh x-2)). $
At zero the apparent singularity cancels. Indeed $2 cosh x-2=x^2+x^4/12+…$, so the information tends to $V^2/12$, the variance of a uniform draw. For a power this occurs at $γ=1$. With waits of one, two and four seconds on $[1,4]$ the mean log wait is halfway across the log interval. The exponent is one with estimated error $2/log(4)$. For an infinite upper endpoint the information per completion is $1/r^2$. To convert a rate error to a time-scale error multiply by $abs(dif τ/dif r)=τ^2$.

For a regular nested comparison the standardised score in the extra direction is asymptotically a standard normal $Z$. The local log gain at displacement $u$ in information units is $u Z-u^2/2$. Maximising gives $Z^2/2$, so the tail at a positive gain $G$ is $op("erfc")(sqrt(G))$. If only $u gt.eq.slant 0$ is possible, half the draws give zero and the positive tail is halved. See @Self1987, p. 608, Case 5. This boundary calibration is an approximation for the limiting power and #emph[q] families. Irregular limits need a separate simulation.

For distinct competing densities let $d_i$ be the log ratio for one observation, using the survival ratio at a censoring time. The gain is $sum_i d_i$. Write $m$ for the number of contributions and $s_d^2$ for their mean squared deviation from their mean $macron(d)$. The two-sided normal comparison uses $sqrt(m) abs(macron(d))/s_d$. It requires independent observations, a nonzero limiting variance and regular fits. Under equal expected log likelihoods this is the normal limit in @Vuong1989, p. 318, Theorem 5.1. For overlapping families the distinction between coincident and distinct limits matters, as in Eqs. (6.3) and (6.4) on p. 320. Treat `nothing` as an unavailable probability.

== Could either law fit? <goodness>

Order the $n$ complete waits. The empirical distribution jumps at $t_i$ from $(i-1)/n$ to $i/n$. The fitted distribution $F$ is increasing between jumps, so the greatest absolute discrepancy occurs at a jump or its left limit. The distance is therefore
$ max_(1 lt.eq.slant i lt.eq.slant n) max(i/n-F(t_i), F(t_i)-(i-1)/n). $

Draw $n$ new waits from the fit, refit the same family and recompute the distance. Count the observed distance as one of the trials in the upper tail. Refitting is essential because estimating parameters from the same sample invalidates standard Kolmogorov–Smirnov critical values, as shown for exponential distributions with unknown mean by @Lilliefors1969, pp. 387–388, and for power laws by @Clauset2009, p. 677. Here the cutoffs stay fixed. The draws assume independent complete waits. The resulting probability approximates a parametric bootstrap and omits the stopping rule of a censored experiment. Reproduce that rule separately if censoring materially affects the fit.

#notation(key:"laws")
