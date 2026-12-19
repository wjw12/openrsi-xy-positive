# A compact positive representation for the 3D XY model at nonzero chemical potential

## Statement

Take the periodic cubic lattice $G=(\mathbb Z/L\mathbb Z)^3$, $L\ge4$, $V=L^3$. Use normalized product Haar measure on $U(1)^V$, with $u_x=e^{i\theta_x}$. Give each nearest-neighbor edge $e=(x,y)$ its positive coordinate orientation. Set

$$
 S(\theta)=-\beta\sum_{e=(x,y)}\cos(\theta_x-\theta_y-i\mu_e),
 \qquad
 \beta=1/200,\qquad
 \mu_e=\begin{cases}\log 4&\text{temporal},\\0&\text{spatial}.\end{cases}
$$

This is the usual finite-chemical-potential XY action, with temporal orientation fixing the sign of $\mu$. Its nonlinear interaction is present on every bond. In particular, moving the spins to fixed shifted circles cannot cancel every imaginary bond offset. That would require a gradient with circulation $L\log4$ on the temporal cycle. Fourier modes of distinct bonds are distinct, so residual imaginary bond terms cannot cancel identically.

**Theorem.** For these same parameters at every size, $Z=\int e^{-S}du>0$ and the phase-quenched mean phase obeys

$$
 0<Z/\!\int|e^{-S}|du\ \le\ \exp(-0.00002178 V).
$$

There is one probability law $P$ supported on $\{z\in\mathbb C^\times: |z|\in\{1/3,3\}\}^V$ for which

$$
 \mathbb E_P O(z)=\frac{1}{Z}\int O(u)e^{-S(\theta)}du
$$

for every function holomorphic on $(\mathbb C^\times)^V$. It also suffices to be holomorphic on an open polyannulus containing the closed product of annuli $1/3\le |z_x|\le3$. Both integrals are finite. Independent samples of the full field take expected $O(V)$ operations in the real-arithmetic model below. Every fixed local holomorphic observable has variance bounded independently of $V$. Every Laurent monomial also has an unbiased conditional estimator taking values in $\{0,1\}$. The method does not require equilibration.

The construction uses conserved integer currents for normalization. It then adds randomly selected current components with sources, in order to evaluate all observables on a single positive spin law. The resulting field need not have a finite-range Gibbs density.

## 1. Current expansion

Write $b=\beta/2=1/400$ and, for nonnegative $n$, define

$$
 I_n(\beta)=\sum_{k\ge0}\frac{b^{2k+n}}{k!(k+n)!}.
$$

Multiplying the Taylor series of the two exponentials on each edge gives

$$
 \frac{\exp(\beta\cos(\theta_x-\theta_y-i\mu_e))}{I_0(\beta)}
 =\sum_{j\in\mathbb Z} q_e(j) (u_x/u_y)^j,\qquad
 q_e(j)=e^{j\mu_e} I_{|j|}(\beta)/I_0(\beta).
$$

For a nonzero current, orient the edge along its flow and put $n=|j|$. The step weight $a$ is $b e^{\mu_e}$ forward and $b e^{-\mu_e}$ backward. Thus $a=1/400$ in any spatial direction, $1/100$ forward in time and $1/1600$ backward. The edge weight $q_e(j)\le a^n/n!\le a^n$. All series converge absolutely on the integration torus.

For a configuration $j$, write $D(j)$ for its vector of divergences, taking outgoing minus incoming. Write $w(j)=\prod_e q_e(j_e)$. For an induced subgraph $H$ let $Y(H)$ be the sum of $w$ over currents on $H$ with $D=0$. Then

$$
 Z=I_0(\beta)^{3V}Y(G)>0,\qquad
 \langle u^k\rangle=Y(G)^{-1}\sum_{j:D(j)=-k}w(j).
$$

Here $u^k=\prod_x u_x^{k_x}$ with integer exponents of either sign. Each nonzero current decomposes uniquely into connected components of its nonzero edges, retaining all integer labels. Two components must have disjoint vertex sets. An edge between two such sets is permitted and has zero current. A component is **closed** if every divergence vanishes and **open** otherwise. These definitions refer to the entire connected component, which may contain cycles in either case.

## 2. Bounds on closed currents and phase

Each closed component $C$ containing $v$ has a directed Euler tour from $v$ using all edge multiplicities. Indeed one can follow unused arcs until returning to the start by balance, and splice in further tours until connectedness leaves no unused arcs. The tour length $m$ is at least four. There are no loops or triangles, and an edge cannot carry current in both directions at once. Choose one deterministic tour per component rooted at $v$. A tour specifies its current, so this choice is injective. Summing the bound by products of step weights over all walks, including invalid ones, gives

$$
 \sum_{C\ni v,\ \mathrm{closed}} w(C)\le A=\frac{s^4}{1-s},
 \qquad s=4b+4b+b/4=33/1600 .
$$

The bound holds after deleting any vertices. Write $H-C$ for deleting all vertices of $C$. The decomposition by the component at $v$ yields

$$
 Y(H)=Y(H-v)+\sum_{C\ni v,\ \mathrm{closed}} w(C)Y(H-C).
$$

Every $Y(H-C)\le Y(H-v)$ by zero extension. Hence $Y(H)/Y(H-v)\le 1+A$ and $Y(G)\le \exp(VA)$.

Taking the absolute value of the real-torus weight changes the temporal coupling to $\beta\cosh(\log4)=17\beta/8$ with no imaginary offset. Retaining just zero currents in this positive-coefficient expansion gives

$$
 Z_{\rm abs}\ge I_0(\beta)^{2V} I_0(17\beta/8)^V .
$$

Since $1+x^2\le I_0(2x)\le e^{x^2}$ and $\log(1+t)\ge t-t^2/2$ for $t\ge0$, we obtain

$$
 V^{-1}\log(Z_{\rm abs}/Z)\ \ge\
 (17b/8)^2-\tfrac12(17b/8)^4-b^2-A
 > 0.00002178 .
$$

The program [check.py](check.py) verifies the inequalities with rational arithmetic. The usual sample mean of independent phase factors has relative mean square error $((Z_{\rm abs}/Z)^2-1)/N$ after $N$ draws.

## 3. Sampling the closed currents exactly

The first stage draws one closed current ensemble with probability $w/Y(G)$. The open-current stage will need only its occupied vertices.

Define a subroutine **Choose** on $H,v$ returning either the empty choice or the closed component containing $v$. Its intended empty probability is $R(H,v)=Y(H-v)/Y(H)$. One trial proceeds as follows.

1. With probability $1/(1+A)$, return empty immediately. Otherwise draw $m\ge4$ with probability $(1-s)s^{m-4}$.
2. From $v$ take $m$ steps with probabilities $a/s$ for the six directions. Reject the trial if any vertex is outside $H$, the walk fails to return to $v$, an edge is used in both directions, or the walk is not the chosen canonical tour of its component. The code uses the same deterministic Euler procedure on the resulting multiplicities to check this.
3. For each distinct used edge of multiplicity $n$, independently accept it with probability $q_e(j_e)/a^n$. Reject the trial if any fails. The elementary coin below implements this without Bessel function evaluations.
4. Enumerate the other vertices $v_1,\ldots,v_r$ of this component in first-visit order. With $H_i=H-\{v,v_1,\ldots,v_{i-1}\}$ require an independent **Choose** on $H_i,v_i$ to return empty for each $i$. Reject the trial at the first failure. If all succeed, return the component.

A rejected trial restarts the subroutine on its original graph. Temporary vertex deletions for recursive tests are undone on return. To generate the full ensemble, repeatedly call **Choose** at any remaining vertex, permanently delete it if empty, and otherwise retain the selected component and delete its vertices.

**Correctness.** The probability in one trial of a given walk of length $m$ is $\prod a/(1+A)$ including steps 1 and 2 prior to validity tests. Retaining one tour per component and thinning in step 3 gives $w(C)/(1+A)$. By induction on the number of vertices, step 4 succeeds with probability

$$
 \prod_i R(H_i,v_i)=Y(H-C)/Y(H-v).
$$

The probability ratio for this component versus empty is therefore $w(C)Y(H-C)/Y(H-v)$. Repetition normalizes these probabilities by the recurrence in section 2, including the base case with no legal component. The remaining ensemble conditional on the choice is exactly the closed-current law on the remaining graph.

**Edge coin.** Draw $k\ge0$ geometrically with probability $(1-b^2)b^{2k}$ and repeat until accepted with probability $1/(k!)^2$. Thus the retained $k$ has probability $b^{2k}/((k!)^2 I_0(\beta))$. Independently given $k$, return success with probability $k!/(k+n)!$. Averaging gives exactly $q_e(j_e)/a^n$. This same coin will be used on open components.

**Cost.** In any trial, conditional on reaching the random-walk proposal, the length has geometric excess over four. A walk of length $m$ needs at most $m-1$ recursive calls. The expected number of trials per invocation is at most $1+A$, since step 1 can always terminate with empty. The expected number of immediate recursive calls per invocation is bounded by

$$
 \lambda=A(3+s/(1-s)) < 0.000001 .
$$

Indeed each fresh trial has probability $A/(1+A)$ of proposing a walk. All nonrecursive work in that trial is bounded in expectation by a constant, including polynomial work in $m$ for a canonical tour and the edge coins. The worst expected work on at most $h$ vertices satisfies $T_h\le c+\lambda T_{h-1}$, uniformly in $h$. At most $V$ top-level calls suffice. The implementation tests membership by flags and uses temporary deletions, avoiding graph copies.

## 4. Selecting open components without computing any multipoint functions

Delete all vertices occupied by the closed ensemble. At each remaining vertex independently propose a pattern of six signed outgoing labels, one per incident edge of the **original** lattice. At a given half-edge the weight of label zero is one. For a positive label $n$ the weight is $(\sqrt{a})^n$ with $a$ for the outward direction. For a negative label $-n$ use $(\sqrt{a_{\rm reverse}})^n$.

Assign each *nonempty* vertex pattern probability equal to the product of its six weights, with no normalization factor. Give the remaining probability to the all-zero pattern. This is possible since the sum of the products including the empty pattern at its original weight one is

$$
 H_*=\left(1+\frac2{19}\right)^4
 \left(1+\frac19+\frac1{39}\right)^2
 = (21/19)^4(133/117)^2 <2 .
$$

The all-zero probability is $2-H_*$. To sample, choose the first nonzero position $d$ with mass equal to the sum of its nonzero weights times the product of the later one-leg normalizers. Allocate leftover mass to empty. At $d$ draw from the nonzero weights and on the suffix from the full weights, always normalized locally. Nonzero magnitudes have geometric tails.

A nonzero edge is **matched** when the two endpoints give opposite nonzero labels. Take connected components of matched edges. Discard a component if any vertex of it has **any** unmatched nonzero proposal, or if all its divergences are zero. An outside unmatched proposal at a vertex whose paired label inside is zero does not veto the component. Deleted vertices have no proposals. Thin each surviving component by independent edge coins from section 3, retaining it only if all succeed. Denote the retained family by $\mathcal F$.

**Inclusion identity.** Given the closed ensemble, let $C_1,\ldots,C_\ell$ be any fixed vertex-disjoint open components avoiding the deleted vertices. Each $C_i$ requires a specified pattern at each of its vertices including all the unused incidences set to zero. This condition is necessary and sufficient prior to thinning. In particular no restriction is imposed at outside vertices. Each specified pattern is nonempty. Consequently

$$
 \Pr(C_1,\ldots,C_\ell\in\mathcal F\mid\text{closed ensemble})
 =\prod_i\prod_{e\in C_i}
     (\sqrt{a_e})^{2|j_e|}\frac{q_e(j_e)}{a_e^{|j_e|}}
 =\prod_i w(C_i),
$$

where $a_e$ follows the current direction. This is a joint inclusion probability, with other retained components allowed. For incompatible components the probability is zero. The absence of restrictions outside the specified components is essential. The labeling and traversal need expected linear work by bounded degree and the geometric tails.

## 5. Positive lift to complexified spins

The base measure $\nu$ at a vertex draws an independent fair sign $\sigma=\pm1$ and uniform angle $\phi$ on the circle, setting $z=3^\sigma e^{i\phi}$. Its integer moments equal those of Haar. For a nonzero integer $d$ put

$$
 B_d(\sigma,\phi)
 = e^{id\phi}\frac{2\,3^{-|d|}}{1-3^{-4|d|}}
 \begin{cases}
 1 & \sigma d<0,\\
 -3^{-2|d|} & \sigma d>0.
 \end{cases}
$$

For every integer $k$,

$$
 \int z^k B_d\,d\nu=\mathbf1_{k=-d},
 \qquad \int z^k \overline{B_d}\,d\nu=0 .
$$

The angle integral forces $k=-d$ in the first and $k=d$ in the second, after which the two radii give the indicated values.

For each $C\in\mathcal F$ let $d=D(C)$ be extended by zero off $C$. On its vertices take the following density relative to the independent base measure,

$$
 f_C=1+2\operatorname{Re}\prod_{x:d_x\ne0} B_{d_x}(\sigma_x,\phi_x).
$$

This density integrates to one. Every open component has at least two charged vertices by conservation of total divergence. Each factor has modulus at most $27/40$, hence $|f_C-1|\le 2(27/40)^2=0.91125$. Use independent rejection sampling on each component with envelope 2, averaging two trials each. At all other vertices use the base measure. Only the charged vertices need regeneration. This defines $P$ as the law of the resulting $z$, with all discrete random choices marginalized.

**Matching.** On the vertices of $C$, integrating $z^k$ against $f_C$ yields $\mathbf1_{k=0}+\mathbf1_{k=-d}$ with vectors restricted to the component. On remaining vertices it requires $k_x=0$. Thus conditional on the construction up to the last field draws, the moment is

$$
 \sum_{\mathcal B\subseteq\mathcal F}
 \mathbf1_{\{k=-\sum_{C\in\mathcal B}D(C)\}} .
$$

This is zero or one because the nonzero divergence supports are disjoint and each is nonempty. Averaging the sum over all open selections uses their **inclusion** probabilities from section 4. Averaging next over closed ensembles gives

$$
 \mathbb E_P z^k=
 \frac1{Y(G)}
 \sum_{\text{closed ensembles }J} w(J)
 \sum_{\substack{\text{disjoint open families }\mathcal B\\
                   V(\mathcal B)\cap V(J)=\varnothing}}
 \prod_{C\in\mathcal B}w(C)\,
 \mathbf1_{\{k=-\sum_{C\in\mathcal B}D(C)\}} .
$$

All summands are nonnegative. Every current occurs once by its unique decomposition into connected nonzero components, so this is precisely the moment in section 1. The zero-exponent case includes the empty family. Laurent polynomials now match by linearity. A holomorphic function on the indicated polyannulus has a Laurent series uniformly absolutely convergent on the compact product $1/3\le |z_x|\le3$, by Cauchy estimates on slightly larger and smaller radii. This gives the full statement including finiteness by compactness.

## 6. Costs and variances

The expected cost per independent full field is linear in $V$, including generation of all auxiliary variables, all fields, and any fixed list of local observables of constant evaluation cost. This counts random draws, arithmetic and elementary functions at unit cost, and allows random access to lattice vertices. No summation over assignments of the $V$ branch signs is required. For a fixed local observable, its maximum modulus $M$ on the corresponding compact product of annuli is independent of $V$. Complex variance here means $\mathbb E|X-\mathbb EX|^2$. It is at most $M^2$, so $N$ independent fields give root mean square error at most $M/\sqrt N$.

The conditional estimator of section 5 for any specified Laurent monomial can instead be evaluated with discrete random choices alone. Its variance is $p(1-p)$ where $p=\langle u^k\rangle$. For the parameters used here these choices involve only rational probabilities. Exact comparison by random bits is possible, for example by drawing a uniform integer in a power-of-two range and rejecting the excess above the denominator. The factorial coins can equivalently use successive reciprocal integer tests. Geometric tails keep their mean cost finite. Volume-independent variance does not imply uniform relative precision on observables with vanishing means.

**Optional local generation.** A fixed set of field vertices can be generated without first sampling the entire lattice. Starting at those vertices query closed occupancy by the same **Choose** routine and permanent deletions. Draw labels as needed. Follow matched edges to discover each intersecting component, checking all nonzero proposals at reached vertices. Record all revealed statuses and labels. This adaptive order is exact since unqueried closed currents always have the closed law on the remaining graph, and remaining label draws are independent. The chosen query order can depend on revealed data.

To bound the queried set, imagine generating all independent labels in advance and ignoring those at deleted vertices. A simple path of $m$ matched edges requires a nonempty pattern at each vertex. For fixed signed nonzero labels on its edges, summing over other incidences gives probability at most $H_*^{m+1}$ times the product of $a^{|j|}$ on the path. Summing over signs and magnitudes costs at most $2/99$ per edge since $a\le1/100$. There are at most $6^m$ such paths per starting vertex. The resulting series converges because $6 H_*(2/99)<1$. Thus the expected number of reached vertices per starting vertex is bounded uniformly, including an additional constant factor for neighbors. Per-query work for **Choose** is uniformly bounded, and a newly requested label has the original finite-mean generation cost. The thinning coin can be evaluated in bounded mean work per tested edge by stopping reciprocal tests at first failure. This yields bounded expected work per fixed local marginal with unit-cost arithmetic and constant-time flags, for example after a single $O(V)$ array initialization with touched-entry resets. The tests below use full-field generation.

## 7. Two diagnostic local observables

Use $O_+=z_{x+\hat t}/z_x$ and $O_-=z_x/z_{x+\hat t}$ at any fixed $x$. Their means $p_\pm$ are positive. A contributing current has just one open component with divergences $+1,-1$ in the corresponding order. This component has an Euler trail from source to sink, as seen by adding a temporary return arc. A direct edge contributes $q_e(\pm1)Y(G-\{x,x+\hat t\})/Y(G)$, and all other trails have length at least three. Using the deletion bound twice and bounding all longer walks as above gives

$$
 \frac{a_\pm(1-b^2)}{(1+A)^2}\le p_\pm\le
 a_\pm+\frac{s^3}{1-s},\qquad
 (a_+,a_-)=(1/100,1/1600).
$$

Here $I_1(\beta)/I_0(\beta)\ge b e^{-b^2}\ge b(1-b^2)$. Hence these are nonvanishing signals uniformly in volume. An elementary indication of interactions beyond a single bond is furnished by length-three detours around spatial-temporal plaquettes. More generally the charge correlation of any two distinct sites is strictly positive by a connecting path, while one-spin means vanish by symmetry.

The sign variables $\sigma$ remain independent and fair after angular integration. Therefore $\mathbb E |O_\pm|^2=((9+1/9)/2)^2=(41/9)^2$, giving direct variance $(41/9)^2-p_\pm^2$. The conditional estimator is the indicator that a selected component has the specified two divergences and no other charges. It has variance $p_\pm(1-p_\pm)$. The finite-size data and replay instructions are in [README.md](README.md).

## 8. Temporal winding and an alternative thermodynamic limit

The same proof works unchanged on any rectangular three-dimensional periodic lattice with all sides at least four. This permits a distinction between nonzero chemical potential and nonvanishing charge density. The numerical tests use cubic tori.

Define $n=V^{-1}\partial_\mu\log Z$ for a common temporal chemical potential $\mu$ evaluated at $\log4$. In a closed component $C$ the net signed temporal multiplicity $T(C)$ is divisible by the temporal extent $L_t$ by lifting an Euler tour to the covering lattice. Differentiating the absolutely convergent expansion, or summing the current under the closed law, gives

$$
 n=\frac1V\sum_{C\ \mathrm{closed}} T(C)w(C)\frac{Y(G-C)}{Y(G)}.
$$

Pairing $C$ with its reversal gives nonnegative contributions since $w(C)/w(-C)=\exp(2\mu T(C))$. A nonzero contribution has length $m\ge L_t$. The same walk bound as in section 2 gives $n\le\sum_{m\ge L_t}m s^m$, which tends to zero on growing cubes.

On the family $L\times L\times4$, retain just the simple temporal unit-current cycles and their reversals at each spatial position. There are $V/4$ such pairs, each with $|T|=4$. The four-vertex deletion bound gives

$$
 n\ \ge\ \frac{(I_1(\beta)/I_0(\beta))^4(4^4-4^{-4})}{(1+A)^4}>0
$$

uniformly in spatial volume. This bound is small. The theorem concerns weak coupling and exponential loss of the original mean phase, with no claim about access to a dense phase near a transition.
