# Work log (UTC, 2026-12-19)

18:49–18:50. Read the live catalogue, contributor guide and issue template. Existing comparisons among sign-changing auxiliary-field measures do not supply a positive measure on the original complexified field space. Use an explicit three-dimensional interacting compact model instead.

18:50. Considered general small complex Fourier interactions, where normalizing a single local update does not solve global consistency. Chose a bipartite lattice with imaginary cosine coupling. Integrating one parity gives positive Bessel factors up to a first-zero threshold. Aim for a simultaneous lift of the other parity, explicit uniform local bounds, and a perfect sampler for the remaining interacting real marginal.

18:51–18:53. Read Seiler and Wosiek, Salcedo, Markham and Kieu, Aarts and Sexty. A naive perfect sampler revealing all other spins on a failed heat-bath proposal would shrink the explicit regime sharply. Replaced it with the positive log-Bessel series, dropping x-independent modes and using a single sampled Fourier term per Poisson event. Each event needs only the neighbors in its monomial. Plan an ancestor bound at coupling 1/8. Bound severity by a packing of odd stars or product-space Hölder.

18:54–18:56. Compiled g++ -std=c++17 -O3 -Wall -Wextra -pedantic xy.cpp. Ran the eight-size table. The 64-cubed run used 12 independent samples. Its local bond variance was 2.350. Independent Haar phase reweighting and the shifted-circle test passed in python3 verify.py run.csv.

18:58. Found an error in a preliminary branching estimate. Multiplying event cost by (exp(lambda)-1)/lambda counts only a fraction of pre-veto candidates. An input-independent dependency graph needs to charge every candidate through the first empty proposal. The crude count is too large. Accounting for the multiplicity m of the requested spin gives at most (2k-m)/m expected queries for a word of order k conditional on m. Corrected verify.py and proof. No change to the sampler.
