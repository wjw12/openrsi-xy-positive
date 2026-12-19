# PC-3708 · Positive complexified spins for the 3D XY model

For the periodic XY model at $\beta=1/200$ and temporal chemical potential $\mu=\log4$, the original mean phase is at most $\exp(-0.00002178V)$. The [construction and proof](proof.md) give a probability measure on complexified spins with radii $1/3$ and $3$. It matches every holomorphic observable on $(\mathbb C^\times)^V$. Independent full fields take expected linear work and every fixed local holomorphic observable has bounded variance as the volume grows.

Conserved integer currents supply the normalization. At unused vertices, independent signed labels select open components with prescribed joint inclusion probabilities. Each selected component needs just one nonconstant Fourier mode and its compensating conjugate to yield a positive density. The radii are fixed independently of component size. Conditional integration over the field draws turns any Laurent monomial into a Bernoulli estimator.

The proof covers rectangular three-dimensional tori with sides at least four. The complexity statement assumes unit-cost random draws, arithmetic and elementary functions. The finite-precision code tests the method on growing cubes. This is a weak-coupling example. On growing cubes charge density tends to zero despite the severe phase problem. For temporal extent four and growing spatial volume, the density also has a strictly positive, small lower bound. See [section 8](proof.md#8-temporal-winding-and-an-alternative-thermodynamic-limit). The result gives no guarantee for larger couplings, non-Abelian fields or observables whose support grows with the lattice.

## Measured volume scaling

For each independent field, measure the two local temporal correlators $O_+=z_{x+\hat t}/z_x$ and $O_-=z_x/z_{x+\hat t}$ directly and by their conditional expectations. The reported local moments are pooled over all translates. Local variance is the pooled mean of $|O|^2$ minus the squared modulus of the pooled mean. For a binary estimator this equals $\hat p(1-\hat p)$. These plug-in variance estimates have finite-sample error. They concern single-link fluctuations, not fluctuations of the spatial average.

| $L$ | independent fields | CPU ns/site | direct variance $O_+$ | conditional variance $O_+$ | direct variance $O_-$ | conditional variance $O_-$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 15,625 | 84.56 | 20.7420 | 0.009920 | 20.7421 | 0.000629 |
| 16 | 1,954 | 83.54 | 20.7595 | 0.009859 | 20.7596 | 0.000629 |
| 32 | 245 | 90.22 | 20.7390 | 0.009920 | 20.7391 | 0.000610 |
| 64 | 64 | 100.61 | 20.7450 | 0.009906 | 20.7451 | 0.000623 |
| 96 | 64 | 101.83 | 20.7539 | 0.009915 | 20.7540 | 0.000626 |
| 128 | 64 | 103.75 | 20.7519 | 0.009912 | 20.7520 | 0.000621 |

Single-thread CPU times include all stages of field generation and both measurements, excluding one-time array allocation, periodic neighbor construction and file output. That initialization is $O(V)$. The [raw per-field data](data/) and [summary](results.txt) give the direct real and imaginary means, direct second moment and conditional means at every size. Standard errors in the summary are sample standard deviations of independent field averages divided by the square root of the number of fields. This allows correlations among translates. The two ratio estimators share fields and are correlated.

At $L=128$, the [bound](checks.txt) gives a mean phase below $1.44\times10^{-20}$. The conditional estimates were $0.01001196\pm0.00000973$ and $0.00062142\pm0.00000199$ (one estimated standard error). The direct real parts were $0.009957\pm0.000304$ and $0.000448\pm0.000304$. Direct estimates of the smaller signal are noisy. The independent analytical enclosures of [section 7](proof.md#7-two-diagnostic-local-observables) are approximately $[0.00999993,0.01000896]$ and $[0.00062499,0.00063396]$. These deterministic bounds concern exact means, so noisy point estimates may fall outside them.

### Separate check on the closed-current sampler

The primary runs saw 37 walk proposals and **zero accepted closed components**. This is a substantive limitation of testing this branch at small coupling. A separate [control](ladder.py) takes the actual closed-sampling routine, changing the walk weights and adjacency to a $2\times4$ ladder with open spatial boundaries, periodic time and $\beta=1/4$, $\mu=0$. The open-component routine is unused in this check.

For independent reference values take $q_j=I_{|j|}(\beta)/I_0(\beta)$. By current conservation the two temporal currents at slice $t$ are $j_t,K-j_t$ with constant $K$ and the rung current is $j_{t-1}-j_t$. Thus
$$
 T_K(i,j)=q_j q_{K-j}q_{i-j},\quad
 Y=\sum_K\operatorname{tr}T_K^4.
$$
The empty probability is $1/Y$. For an unused root both incident temporal currents on that leg vanish, and conservation forces the rung to vanish too. The unused-root probability is $\sum_K T_K(0,0)(T_K^3)_{00}/Y$. The [control results](ladder.txt) use a numerical transfer sum with edge cutoffs 5 and 8 and 20 terms in each Bessel series. Both cutoffs agreed to the displayed precision. This is a numerical reference. Out of 2 million independent trials the sampler found root occupation 0.0014995 against 0.00150491 from transfer sums, and vacancy of the entire ladder 0.997070 against 0.997050. The two deviations were respectively $-0.20$ and $+0.52$ estimated reference standard errors. Three recursive conflict rejections were observed. The finite-precision tests supplement the exact proof.

## Reproduction

Run from this directory with a C++17 compiler and Python 3. No third-party libraries are used. Measurements used g++ 15.2.0 and Python 3.14.4. Timings vary with hardware. The C++ simulation uses 53-bit uniform variates from the standard library's 64-bit Mersenne Twister and double precision. It does not certify rounding errors. The mathematical algorithm and exact rational discrete implementation options are detailed in the proof.

    python3 check.py
    sh run.sh replay
    python3 summary.py replay
    python3 ladder.py replay
    python3 summary.py data

[run.sh](run.sh) compiles [xy.cpp](xy.cpp), uses seed $18192000+L$ and draws $\max(64,\lceil8{,}000{,}000/L^3\rceil)$ fields. The final command aggregates the included CSV files. Each row records size, replica, CPU seconds, counts of proposed walks, accepted closed components, accepted open components and angular rejection trials, then four columns for each temporal orientation. These are the number of successful conditional indicators and the mean real part, imaginary part and squared modulus of the direct observable over all translates. Suffixes 0 and 1 denote $O_+$ and $O_-$ respectively. [ladder.py](ladder.py) compiles its control from the same source with seed 46112009. [check.py](check.py) verifies the inequalities by rational arithmetic and renders the numerical bounds. [log.md](log.md) records development and tests.

## Prior work and scope

- [Seiler and Wosiek, arXiv:1702.06012, sections 3 and 4](https://arxiv.org/pdf/1702.06012) formulate positive representation on products of circles and explain the difficulty of extending plaquette factorization beyond two dimensions. [Aarts and Sexty, arXiv:2604.24290, sections 5 and 7](https://arxiv.org/pdf/2604.24290) discuss the holomorphic matching condition and dual formulations.
- [Chandrasekharan, arXiv:0810.2419, Eq. 2.3](https://arxiv.org/pdf/0810.2419) gives the conserved-current expansion for this model. [Giordano et al., arXiv:2202.07561, section II](https://arxiv.org/pdf/2202.07561) study the same XY action up to temporal orientation and explore contour deformations. The model already has a positive worldline formulation. The construction here produces a common sampling law for holomorphic functions of the original complexified spins.
- [Salcedo, arXiv:1805.01698, section III B 2](https://arxiv.org/pdf/1805.01698) gives multiple branch constructions on compact groups. [Salcedo, arXiv:1510.09064, section III](https://arxiv.org/pdf/1510.09064) develops a local complex heat bath. In this example the branch law is sampled by direct rejection on selected open components, with a volume-independent radius and an explicit work bound.
- [Blanca, Cannon and Perkins, APPROX/RANDOM 2022](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2022.4) develop perfect sampling for weighted subgraphs and polymer systems. Section 3 of the proof gives a self-contained sampler specialized to conserved currents using Euler walks and recursive vacancy tests.

No priority or comparative speed claim is made.
