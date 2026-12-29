// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= When do the high waves come? <waits>

Three high readings a second apart could belong to a single crest. The answer depends on what we count. Start with a synthetic trace sampled once per second. Count every reading above one metre, joining those separated by at most a second. Five readings become three groups.

#drawing("waits",width:98%,placement:none,caption:[The diamonds mark the first samples of the groups. The last three high readings belong together. The shaded wait begins at eight seconds and remains open at twelve. Lines joining samples guide the eye.]) <fig-waits>

#example("waits")

The field `at_risk` counts waits still under observation just before each return time. Only two complete waits, three and four seconds, enter the count of returns. The initial second has no known starting event. By contrast, we have watched for another four seconds since the last group began. Ignoring those seconds would give a mean of $3.5$ seconds in a fit to the exponential law. Including them gives $5.5$. This small example illustrates the arithmetic. Its two returns tell us little about which law to choose.

== The event comes first <events>

Put $x_i=x(i Δ t)$ for $i=0,…,N-1$ and call the level $u$. The choice `:sample` counts every index with $x_i>u$. The default `:crossing` uses $x_i lt.eq.slant u < x_(i+1)$. Solving the equation for the level on the straight line between the samples gives the time
$ t = (i + (u-x_i)/(x_(i+1)-x_i)) Δ t. $
An initial sample above the level counts in the first convention. It has no observed upward crossing. A plateau at the level gives one crossing on departure upwards. For a smooth stationary Gaussian signal the mean upward crossing rate is given by @Rice1945, pp. 53–55, Eqs. (3.3-5)–(3.3-11), and the high-threshold convergence of exceedances and upcrossings to a Poisson process is proved in @Leadbetter1983, pp. 102 and 152.

The crossing time is independent of the unit of height. Even if both readings are finite, the difference between a large positive and a large negative reading can overflow. In that case the library halves both readings and the threshold before taking differences. The ratio stays the same.

With `together` positive, walk from event to event. Begin a new group only when the gap from the previous event exceeds this threshold, performing runs declustering as analysed by @Ferro2003, pp. 545–546. This rule can join a chain longer than the threshold. For the group starts $t_1,…,t_m$ the complete waits are $w_j=t_(j+1)-t_j$. For at least one group, adding these differences cancels every intermediate start, so
$ t_1 + sum_(j=1)^(m-1) w_j + ((N-1) Δ t - t_m) = (N-1) Δ t. $ <duration-balance>

The first term is `before`. The event preceding the start of observation is unknown, so this interval need not have the law of a fresh wait. The last term is `after`. The last group's duration belongs to it. Without any events both fields are `nothing`. In a long record the library differences the integer sample indices and the fractions separately before multiplying by $Δ t$.

== Why the mean alone cannot reveal clustering <return>

For a stationary binary sequence let $p$ be the positive probability of a marked sample and let $R$ be the number of steps to the next mark, conditional on a mark at step zero. Suppose that the probability of seeing no mark in the next $k$ steps tends to zero. Then $E[R]=1/p$, even with strong correlations. This is the return formula of @Kac1947, p. 1004, Theorem 2.

#proof[
  Write $B_k$ for the probability that steps $1,…,k$ have no mark, with $B_0=1$. By stationarity the probability of no mark at steps $0,…,k$ is $B_(k+1)$. Subtraction gives $p Pr(R>k)=B_k-B_(k+1)$. Summing to $m$ gives $1-B_(m+1)$. The sum of the tail probabilities tends to the expectation because each integer $r$ contributes one for every $k=0,…,r-1$. Division by $p$ gives the result.
]

For independent samples the whole tail is $(1-p)^k$. A correlated sequence can have a different tail with the same mean, such as the stretched-exponential return-interval laws studied by @Bunde2005, pp. 1–2, and @Altmann2005, pp. 3–4, Eqs. (5) and (9)–(10). For group starts the appropriate probability is the probability of a start. Substituting the fraction of high samples instead can change the answer by orders of magnitude.

== A wait still open <survival>

Consider independent durations observed up to limits that carry no information about their future. At each distinct completed duration $u_j$ count $n_j$ waits still observed up to that time and $d_j$ completions there. Count completions before removing tied observation limits. The chance $h_j$ of ending there, given survival so far, contributes
$ h_j^(d_j) (1-h_j)^(n_j-d_j) $
to the likelihood. Differentiating its logarithm gives $d_j/h_j-(n_j-d_j)/(1-h_j)$. The maximum is $d_j/n_j$, including the endpoint when everyone finishes. Multiply the conditional chances of continuing. For the chance of exceeding $t$, #name("survival_curve") returns the right-continuous steps
$ hat(S)(t) = product_(u_j lt.eq.slant t) (1-d_j/n_j). $ <product-limit>

#block(breakable:false)[
The first-order variance of the log of one factor is $h_j (1-h_j)/(n_j (1-h_j)^2)$ by binomial variance and the derivative of the logarithm. Successive conditional count errors have zero conditional means and hence zero cross covariances. Adding the terms, substituting the fitted hazards and multiplying by $hat(S)^2$ gives the variance estimate
$ hat(S)(t)^2 sum_(u_j lt.eq.slant t) d_j/(n_j (n_j-d_j)). $
The standard error is its square root. It becomes undefined when the final factor vanishes. See @Kaplan1958, pp. 461–463 and 466, Eqs. (2a), (2b) and (2f). The trace above gives $2/3$ and $1/3$. After the final censoring time there is no further information about the tail.
]

== A density over decades <histogram>

The function #name("log_density") counts the positive waits in bins equally spaced in their logarithm. With $n$ observations, count $m$ in a bin of width $w$ in seconds gives density $m/(n w)$. Multiplication by each width and summation therefore gives one. The error $sqrt(m)/(n w)$ uses a Poisson approximation to the count scatter. Empty bins are omitted. The horizontal coordinate is the geometric mean of the two edges.

For sample waits give `step` equal to the sampling interval. Rounding the logarithmic cuts to sample indices, merging repeated cuts and shifting by half a sample assigns the correct width to each set of possible values. Interpolated crossing times require continuous bins. A density plot is useful for seeing the tail, but the fits in @laws use the individual observations.

#notation(key:"waits")
