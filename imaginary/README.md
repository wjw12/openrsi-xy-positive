# Imaginary coupling on the cubic XY lattice

[PC-3708](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3708) asks for an interacting example in more than two dimensions. Take even periodic cubic lattices, one angle per spin and nearest-neighbor weight

$$
W=\exp\left(i g\sum_{\langle x,y\rangle}\cos(\theta_x-\theta_y)\right),
\qquad 0<g\le1/8.
$$

The [proof](proof.md) constructs a positive probability law on the complexification of the original spins and proves equality of expectations for all holomorphic observables there. The even spins follow an interacting real law of overlapping Bessel factors. Poisson expansion of their logarithms gives a heat bath with a subcritical backwards dependency graph. The odd spins are then drawn independently given the even ones on two circles. Independent samples of the entire field take linear expected work in the random-real model. Every fixed local holomorphic observable has uniformly bounded variance. In particular, the bond variance is at most 25/9.

The coupling is fixed as volume grows. The mean phase in the original uniform ensemble satisfies $0<Z<\exp(-0.0086 V)$ at $g=1/8$. This is an analytic bound. The simulations do not measure an exponentially small phase on large lattices. The construction uses a special imaginary-coupling, bipartite spin model and does not establish a positive representation for a general sign problem.

## Reproduce the test

Run `bash replay.sh` here with a C++17 compiler providing `std::cyl_bessel_j`, Python 3, NumPy and SciPy. Set `PYTHON` to select the interpreter. Outputs go to a temporary directory printed by the script. The included [table](run.csv) and [cross-checks](checks.txt) give one run. Seeds are in the source. Timings vary, and random sequences involving library distributions can differ between C++ implementations.

[xy.cpp](xy.cpp) samples all sites at $g=1/8$. Each measurement uses a fresh backward construction. A bond is $(z_0/z_1+z_1/z_0)/2$, the diagonal uses sites 0 and $1+L$ instead, and the average is over all $3V$ bonds. In particular, the reciprocal is algebraic, not complex conjugation. The CSV reports time including grid creation and measurements, distinct backward update nodes, Haar proposals, inspected candidate events and conditional lift proposals per lattice site, maximum sweep depth, and the means, unbiased complex sample variances and their square-root-over-count standard errors across independent draws.

| Side | Volume | Draws | µs/site | Update nodes/site | Local bond variance | Variance of bond average |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 64 | 16,000 | .791 | .758 | 2.274 | .01127 |
| 8 | 512 | 2,048 | .792 | .764 | 2.269 | .00141 |
| 16 | 4,096 | 300 | .795 | .767 | 2.266 | .000178 |
| 32 | 32,768 | 60 | .796 | .767 | 2.243 | .0000224 |
| 64 | 262,144 | 12 | .819 | .767 | 2.350 | .00000257 |

The large-volume variance estimates are noisy, especially for the local bond. The bounds in the proof do not use these estimates. [verify.py](verify.py) compares both signs of the first seven Fourier modes to direct oscillatory quadrature, checks the log-series identity against Bessel functions and compares a small lattice to 524,288 independent Haar draws of the original complex model. On $4^3$ the spatial bond mean and local diagonal differed from the direct estimates by 0.64 and 1.33 combined standard errors. This is a numerical diagnostic.

Exactness refers to the mathematical law. The simulation uses binary64, pseudorandom variates, a recursive stack and a hash table. The conditional density series stops after 12 terms with uniform omitted tail below $2\cdot10^{-20}$ before floating-point errors. No end-to-end numerical interval guarantee is asserted.

## Relation to prior work

* [Seiler and Wosiek, §3–4](https://arxiv.org/abs/1702.06012) describe the higher-dimensional locality difficulty. [Aarts and Sexty, eq. 45 and following discussion](https://arxiv.org/abs/2604.24290) distinguish existence from effective construction.
* [Markham and Kieu, eqs. 10–11](https://arxiv.org/abs/hep-lat/9710067) already sum one parity of an Ising system with complex couplings. [Salcedo, §III.A](https://arxiv.org/abs/1805.01698) gives the two-branch Fourier formula used here. We do not claim either device as new.
* [Wilson](https://arxiv.org/abs/math/9910050) discusses coupling from the past. Here the sampler constructs the relevant backward dependencies directly. The specific additional argument is the log-Bessel thinning rule, the bound on its dependency graph and the bounded lift of all the integrated spins. No convergence claim for complex Langevin or complex Gibbs dynamics is needed.

[Work log](log.md) · [Proof and algorithms](proof.md)
