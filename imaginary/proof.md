# A positive representation for the imaginary-coupling XY model

## Statement

Let $L\ge4$ be even and $V=L^3$. Use periodic boundary conditions, one angle per vertex, normalized product Haar measure $d\theta$, and one term per undirected nearest-neighbor bond. Write

$$
W(\theta)=\exp\left(i g\sum_{\langle x,y\rangle}\cos(\theta_x-\theta_y)\right),
\qquad 0<g\le 1/8,\qquad Z=\int W\,d\theta .
$$

We give a positive probability law $P$ on $(\mathbb C^\times)^V$ with

$$
\int O(z)\,dP = Z^{-1}\int O(e^{i\theta}) W(\theta)\,d\theta
$$

for every holomorphic $O$ on that space. The product phase-quenched law has mean phase exponentially small in $V$. The positive law is supported on $1/3\le|z_x|\le3$. Independent full samples take $O(V)$ expected elementary operations each in the random-real model. A fixed finite set of spins can instead be queried in bounded expected work, using on-demand grid coordinates. The variance of a fixed local observable is bounded uniformly in volume. For a spatial average of translates of that observable the variance is $O(1/V)$.

This is a restricted interacting example. All sites have the same coupling and six active neighbors, including across the periodic boundaries. The argument uses bipartiteness and a specific range of imaginary coupling. The lattice is a spin system, with no gauge constraints.

## 1. Marginalization and severity

Label even sites by $x$ and odd sites by $y$. Let $S_y=\sum_{x\sim y}e^{i\theta_x}=|S_y|e^{i\alpha_y}$, taking $\alpha_y=0$ when the sum vanishes. Put $t_y=g|S_y|$ and $a=9g^2\le9/64$. Integrating the odd sites conditionally gives

$$
Z=\int \prod_{y\ \mathrm{odd}} f_y\,d\theta_{\rm even},
\qquad f_y=J_0(t_y)\in[1-a,1].
$$

Indeed the single integral of $\exp(it\cos\phi)$ has series $\sum_{k\ge0}(-t^2/4)^k/(k!)^2$, by expanding the two exponentials in $e^{\pm i\phi}$. The alternating bound gives the claimed interval. Thus $Z>0$ and the even marginal proportional to $\prod_y f_y$ is positive. It remains interacting. For example its log contains a pair term between distinct neighbors of a star already at order $g^2$.

Since $|W|=1$, $Z$ is also the original mean phase. By product-space Hölder,

$$
Z\le\prod_y (\mathbb E_{\rm Haar} f_y^6)^{1/6}.
$$

To see this, integrate one coordinate at a time. Apply ordinary Hölder with six factors at each coordinate, replacing each involved factor by its sixth-power integral to the power $1/6$. Repetition over the remaining coordinates integrates those sixth powers over their full arguments. Each coordinate belongs to six stars. The mean of one star follows by integrating its six independent neighbors first, giving $\mathbb E f_y=J_0(g)^6$. For $q=1-a$,

$$
Z\le\left[1-\left(1-J_0(g)^6\right)\sum_{j=0}^5q^j\right]^{V/12},
$$

using $1-f^6=(1-f)\sum_{j=0}^5 f^j$. The base lies strictly between zero and one. At $g=1/8$, $J_0(g)\le1-1/256+1/(4\cdot256^2)$. Substituting into the bound and using $-\log(1-u)\ge u+u^2/2+u^3/3$ gives $-\log Z>0.0086 V$. In contrast, independent direct estimates of the mean phase have relative complex variance $Z^{-2}-1$ per sample.

## 2. Positive lift of the odd spins

First take a sample from the positive **joint even marginal**. Conditional on these spins the original normalized odd-site weight is $\exp(i t\cos(\theta-\alpha))/J_0(t)$. For $n>0$ its moments of both $e^{in(\theta-\alpha)}$ and $e^{-in(\theta-\alpha)}$ equal $m_n=i^n J_n(t)/J_0(t)$, with
$J_n(t)=\sum_{j\ge0}(-1)^j(t/2)^{2j+n}/(j!(j+n)!)$. This follows from the same expansion as in section 1.

Use $R=3$ and sample an angle $\phi$ with density relative to Haar

$$
h(\phi)=1+2\operatorname{Re}\sum_{n=1}^\infty
\frac{2m_n}{R^n+(-1)^nR^{-n}}e^{-in\phi}.
$$

Independently choose a uniform sign and set $z_y=R e^{i(\alpha+\phi)}$ or $z_y=-R^{-1}e^{i(\alpha+\phi)}$ with equal probability. Use independent draws for different odd sites and set $z_x=e^{i\theta_x}$ on even sites.

The density has mass one and satisfies

$$
|h-1| \le \frac{4(e^{t/(2R)}-1)}{(1-a)(1-R^{-2})} < 0.698,
$$

since $|J_n(t)|\le(t/2)^n/n!$. For positive $n$, averaging $z_y^n$ cancels the denominator in the Fourier coefficient. For negative powers use $\overline{m_n}=(-1)^n m_n$ and $R^{-n}+(-1)^n R^n=(-1)^n(R^n+(-1)^n R^{-n})$. This proves equality for all Laurent modes, including both signs of every integer. Conditional independence proves the joint statement for Laurent polynomials. Every holomorphic function on the complex torus has a Laurent expansion converging absolutely and uniformly on the closed product annulus used here, by Cauchy estimates on slightly larger and smaller circles in each coordinate. Integration is therefore legitimate on both sides. No conjugation of the sampled spin is substituted for its inverse.

Rejection from Haar with envelope 2 samples $h$. In the ideal model one can refine a series enclosure until the uniform threshold is decided. Truncating beyond $N$ gives a density tail bounded by the same prefactor times $\sum_{n>N}(1/8)^n/n!$. Finite Bessel series can likewise be enclosed by the next alternating terms. The probability of an undecided comparison is at most proportional to the enclosure width. Factorial tails beat the polynomial work of evaluating the first $N$ terms with $N$ terms per Bessel series. Thus the expected ideal work is bounded. The measured implementation uses double precision as specified in the README.

## 3. A sparse exact heat bath for the interacting even marginal

The even marginal could still cost exponential time by global rejection. We construct a local random update whose dependence on older spins is subcritical.

Define $Q(u)=J_0(2\sqrt u)$. As a formal series,

$$
-\frac{Q'}{Q}=\sum_{k\ge1}c_k u^{k-1},\qquad
c_1=1,\qquad
c_k=\frac1k\sum_{j=1}^{k-1}c_jc_{k-j}.
$$

This follows from $uQ''+Q'+Q=0$. We have $0<c_k\le1/2$ for $k\ge2$. For $k=2$ this is equality, and for $k\ge3$ the numerator is at most $1+(k-3)/4$. These bounds prove convergence for $|u|<1$. Exponentiating the integrated formal identity gives $Q(u)=\exp(-\sum_k c_k u^k/k)$ there. In particular,

$$
-\log f_y=\sum_{k\ge1}\frac{c_k a^k}{k}\,
\mathbb E_{\rm word}\cos\Phi,\qquad
\Phi=\sum_{j=1}^{k}\theta_{w_j}-\sum_{j=k+1}^{2k}\theta_{w_j}.
$$

Each word has $2k$ independent uniform letters in the six neighbors of $y$. This expands $u=a|S_y/6|^2$. Letters may repeat.

For an even site $x$, propose a fresh Haar angle $v$. Only the six stars incident to $x$ matter, and within each word only terms with nonzero net multiplicity of $x$ matter. Evaluate these terms using $v$ at $x$. Suppose an active word in a particular star has coefficient $b=c_k a^k/(k6^{2k})$. Generate Poisson events of rate $2b$ and let each veto $v$ with probability $(1+\cos\Phi)/2$. The probability of no veto is the product of $\exp[-b(1+\cos\Phi)]$. It is proportional to the required conditional density with a proportionality factor independent of $v$. Propose again after a veto. Independent proposals until success give the exact heat bath.

Here is an implementation with finite total candidate rate and no enumeration of words.

* For $k=1$, use rate $\lambda_1=(10/3)a$. Pick one of the six stars and one of its five neighbors other than $x$ uniformly. Use the cosine of the difference. There are ten active ordered pairs per star, and the two orders have equal cosine.
* For $k\ge2$, use rate $\lambda_k=2a^k$. Pick an incident star uniformly, force one uniformly chosen position to contain $x$, and fill the other positions independently and uniformly. Discard zero net multiplicity. If $x$ occurred $m$ times in total, retain with probability $2c_k/m$. The retained rate per active ordered word is
$$
2a^k\,\frac16\,\frac{m}{2k}\,6^{-(2k-1)}\,\frac{2c_k}{m}
=\frac{2c_k a^k}{k6^{2k}}.
$$

The sum over $k\ge2$ is geometric. One may stop testing at the first veto. The construction thins the *logarithm* of each star, so no random estimate of a normalized conditional is divided by another estimate.

## 4. Perfect sampling and cost

Sweep even sites in a fixed total order, using independent random maps at each site and sweep. At the end of sweep zero request each required even spin. If an event needs spin $w\ne x$, request the update of $w$ in the same sweep when $w<x$, and in the preceding sweep otherwise. Cache every result by site and sweep. This strict backward order rules out cycles. Crossings between dependency trees reuse the same random map.

For a bound expose in advance all proposal events at one update through the first proposal having **no** candidate events. This last proposal always succeeds. For this dominating exploration, draw the word and thinning coin of every candidate, **before** evaluating any cosines. Include every non-$x$ position of every retained word in the parent list, even if redundant. This list depends only on the random map, independently of earlier states and earlier maps.

For $k\ge2$, conditional on a forced position, $m=1+\mathrm{Binomial}(2k-1,1/6)$. There are at most $2k-m$ requests if retained. The thinning probability is at most $1/m$. Counting even zero-net words gives a bound per candidate of

$$
\mathbb E[(2k-m)/m]=6(1-(5/6)^{2k})-1.
$$

This follows by integrating the probability generating function of $m-1$ from 0 to 1. For $k=1$ there is one request. With $b=25a/36$, the total candidate rate and the mean parent count bound **per proposal** are therefore

$$
\lambda=\frac{10}3a+\frac{2a^2}{1-a},
\qquad D=\frac{10}3a+\frac{10a^2}{1-a}-\frac{12b^2}{1-b}.
$$

Proposal $j$ in the dominating exploration is reached with probability $(1-e^{-\lambda})^{j-1}$, independent of its own cost. Consequently the expected number of parent requests per update is at most $\rho=e^\lambda D$. Both factors increase with $a$ by their nonnegative series. At $a=9/64$, $\lambda=0.5147727\ldots$, $D=0.5720373\ldots$ and $\rho<0.958$. The last inequality can also be checked with rational arithmetic by bounding the exponential series after order 8 by the first omitted term divided by $1-\lambda/10$.

Explore *distinct* earlier update nodes, exposing a node's random map only on first visit. Given previous exposures a fresh map is independent. By induction the mean number of new nodes at depth $j$ is at most $\rho^j$ per root. Thus the dependency set is finite almost surely, with expected size at most $1/(1-\rho)$. Sharing nodes only saves requests. A loop-free evaluator can use an explicit stack. At each fresh node the expected work to expose instructions is bounded, since the number of proposals has a geometric tail and event orders have geometric tails, even allowing polynomial work in $k$ for the coefficients. Hash access is counted at expected constant cost. Alternatively index by site with an array of sweeps for each site on a full draw. The cost can also be bounded by summing depth-weighted node counts if all previous sweeps at a site are allocated up to its deepest query, since $\sum (1+j)\rho^j$ is finite. These are expected operation counts with random reals, not bit-complexity claims.

To see exactness, imagine starting at sweep $-T$ from the desired even marginal, independently of all later random maps. Every single-site heat bath preserves it. Whenever the finite dependency set stays strictly above that initial time, the requested values are independent of the initial data and equal the backwards construction. The probability of a dependency reaching the boundary tends to zero as $T$ grows. This proves equality in law. The same argument verifies the lazy recursive use of randomness in the code, since a previously unexamined instruction is independent of all instructions used to request it. No assumption about an empirical burn-in time enters the construction.

## 5. Variance

Use complex variance $\mathbb E|O-\mathbb E O|^2$. For a fixed holomorphic function on a fixed number of spins, the supremum $M$ on their closed product annulus is finite. The variance is at most $M^2$ independent of $V$. For the symmetric bond $(z_x/z_y+z_y/z_x)/2$ on opposite parities this gives $25/9$ and for a face diagonal joining even sites it gives 1. This is an absolute error guarantee. No uniform relative bound is asserted for observables whose means vanish.

There is also spatial averaging. Each sampled spin uses at most six initial even nodes at distance at most one and independent lift coins. Each parent is within two lattice steps of its child. Define a truncated variable by cutting the backwards queries at depth $j$ with fixed boundary spins and using the same random maps. It is bounded by the same $M$ and disagrees with the original with probability at most $6s\rho^j$ for a support of $s$ spins. Two translates whose supports are farther apart than $4j+2$ have independent truncated versions because their random instructions are disjoint. By subtracting these versions in the covariance, its magnitude is at most a constant times $s M^2\rho^j$. Taking the largest permissible $j$ gives a summable bound on the periodic cubic lattice since distance shells grow at most quadratically. Summing over pairs yields $O(1/V)$ variance for the volume average. Translation by one step may change the positive law's parity convention, but every translated holomorphic expectation still equals the corresponding original expectation.
