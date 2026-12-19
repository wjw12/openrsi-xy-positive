# Positive representations of two interacting 3D XY models

[Physics Commons PC-3708](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3708) asks for an interacting example in more than two dimensions for which a severe sign problem admits an efficient positive representation on the complexified field space. Here are two constructions. Each yields a **single law for all holomorphic observables** on the original spins complexified to $\mathbb C^\times$. The law lives on a product of compact annuli of radii $1/3$ to $3$, independent of volume $V$.

| Property | [Imaginary coupling](imaginary/proof.md) | [Real chemical potential](density/proof.md) |
|---|---|---|
| Fixed parameters tested | $g=1/8$ | $\beta=1/200,\ \mu=\log 4$ |
| Upper bound on original mean phase | $\exp(-0.0086V)$ | $\exp(-0.00002178V)$ |
| Positive representation | Exact even marginal and conditional sampling of odd spins on two circles | Conserved currents and a random set of open components lifted to complex spins |
| Largest test | $64^3$ | $128^3$ |
| Specified local observable | Symmetric nearest-neighbor bond | Forward temporal spin ratio |
| Measured local variance at that size | 2.35 | 20.75 direct, 0.00991 conditional |
| Measured time per site there | 0.819 µs | 0.104 µs |

**What the proof adds to the tests.** Independent samples of the entire field take linear expected work in a unit-cost random-real model. For each fixed local holomorphic observable the variance is bounded uniformly in volume, by compact support. Absolute error in such an observable can therefore be controlled without ever estimating the mean phase. The finite-precision tests compare sizes at fixed parameters. They do not certify floating-point errors. The two timing columns use different models and timing conventions, detailed in the individual reports.

**Scope.** Both constructions use weak coupling. The first exploits a bipartite imaginary interaction. The second uses a model with a known positive current expansion. A single positive spin law must also recover nonconserved insertions. On growing cubes the second model has vanishing limiting density despite its exponential phase problem. A fixed temporal extent of four gives a strictly positive density bound. The results do not address general gauge theories, strong coupling, or uniform relative error for arbitrarily small signals.

## Reproduce

Run **bash replay.sh** from the repository root with Bash, g++ with C++17 special functions, Python 3, NumPy and SciPy. The script creates temporary output directories and leaves the recorded data intact. Expect small timing and platform differences. Individual runs and their sources are documented below.

- [Imaginary coupling](imaginary/README.md) includes the size scan, Fourier test and direct reweighting comparison on $4^3$. It builds on sublattice integration, two-branch representations and coupling from the past.
- [Real chemical potential](density/README.md) includes the size scan, analytical checks and a ladder control. The main simulations never saw an accepted closed component. The control exercises that sampler at different parameters.
- [Review checks](controls/README.md) compare the even-field sampler with direct reweighting and test joint inclusion of open components.
- [Work log](log.md) and [redacted research trajectory](trace/README.md).

See [Seiler and Wosiek](https://arxiv.org/abs/1702.06012) and [Aarts and Sexty](https://arxiv.org/abs/2604.24290) for context. Both reports identify the specific prior methods used. No comparative speed or literature priority claim is needed for the constructions.

## Credit and license

Jiewen Wang | Independent researcher | wjw12

Developed with OpenAI Codex, including GPT-6.3 Astra workers at xhigh effort for research and independent checks. The checks are internal. The author offers the original text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the original code under [Apache-2.0](LICENSE). Referenced works retain their own licenses.
