## Explanation

**Purpose.** This file integrates over mass the halo population selected into each observed cluster category (a richness bin and a redshift state): its abundance, the abundance's response to a background density, and the one-, two-, and three-profile moments that the cluster–matter spectra and the cluster covariance need. It chooses no model: The selected mass weights, biases, and profiles come from the caller (usually [[cosmolike/covariances/halo_cluster_cov.c]]); the results are unnormalized ingredients, not a covariance (`cosmolike/covariances/README.md`, lines 971–975, "Selected halo mass integrals").

**How it fits.**
- **Inputs:** `weight[na][nselection][nmass]` $= dn\,S_i$ in $L^{-3}$, `bias[na][nmass]`, and `profile[na][nk][nmass]` $= p(k|M) = (M/\bar\rho)\,u(k|M)$ in $L^3$, in one length unit $L$ ($c/H_0$ in the survey workflow).
- **Who calls it:** the production binding [[cosmolike/covariances/cluster_interface_cov.cpp#cosmolike_interface::covariance_cluster_moments|`covariance_cluster_moments`]] and the notebook wrapper [[cosmolike/covariances/cluster_wrapper_cov.cpp#cosmolike_interface::covariance_cluster_moments_cpp|`covariance_cluster_moments_cpp`]] (Python name `covariance_cluster_moments`).
- **What it calls:** only [[cosmolike/basics.c#malloc2d_int|`malloc2d_int`]] for the pair map.
- **Output:** `density`, `single`, and `pair` (layout in [[cosmolike/covariances/moments_cluster_cov.h]]).

**The moments.** With $dn = (dn/d\ln M)\,d\ln M$ and $S_i(M,a)$ the probability of entering category $i$,
$$n_i = \int dn\,S_i,\qquad \frac{dn_i}{d\delta_b} = \int dn\,S_i\,b,$$
$$J_{01}(K) = \int dn\,S_i\,p(K),\quad J_{11}(K) = \int dn\,S_i\,b\,p(K),\quad J_{02}(K,Q) = \int dn\,S_i\,p(K)p(Q),$$
$$J_{03}(K,K,Q) = \int dn\,S_i\,p(K)^2p(Q),\qquad J_{03}(K,Q,Q) = \int dn\,S_i\,p(K)\,p(Q)^2.$$
The comment names their uses: $J_{01}/n_i$ is the one-halo cluster–matter power of To et al. (2021, arXiv:2008.10757, Eqs. 20–21) and $J_{11}/n_i$ its abundance response (only that part: A changing profile, growth, and dilation need separate terms); $J_{02}(K,K) + 2P_\mathrm{lin}(K)\,I_1^1(K)\,J_{11}(K)$ is the non-SSC count–matter-power kernel of Schaan, Takada & Spergel (2014, arXiv:1406.3330, Eq. 35), with the all-halo $I_1^1$ of [[cosmolike/covariances/halo_cov.c]], not the selected $J_{11}$; $J_{02}$ and $J_{03}$ are the same-halo terms with two or one cluster legs in the connected cluster-lensing covariance. The derivative $dn_i/d\delta_b$ holds only for a selection $S_i$ fixed in the background overdensity.

**The selection rule.** An observed cluster belongs to one category, so its membership indicator obeys $I_i^2 = I_i$ and $I_iI_j = 0$ for $i\ne j$: A same-halo moment contains $S_i$ once, even with several cluster legs, and two exclusive categories share no halo even if their true-mass distributions overlap. Different-halo and SSC correlations between categories remain and are computed elsewhere. There is no low-mass completion: Unresolved matter is not additional detected clusters.

**Design.** Three stages (abundances; single-profile moments; pair moments, with an i-major map of the upper triangle of $(K,Q)$), each parallel over (state, selection, $k$ or pair) so a few categories do not limit the workers. Two outputs per SIMD register, each summing its mass nodes in increasing order, so the results are the same on any number of threads. Only a non-positive count of states, categories, wavenumbers, or masses is rejected here; the comment requires finite arrays and non-negative weights from the caller, and both bindings check them (finite weights, biases, and profiles; weights $\ge0$) before the call, so only a direct C caller is unchecked. The developers' working notes record closed polynomial integrals, a partition of the selection that recovers the unselected moment, bitwise results on 1 to 8 threads, and the DES pilot against the existing cluster tables ($2\times10^{-5}$ in abundance, $1.5\times10^{-5}$ in $P_\mathrm{cm}^\mathrm{1h}$ at 512 mass nodes).

## Questions for the experts

1. **The full cluster covariance.** The covariance README says that "Discrete cluster partners and shared-object catalog terms need further calculations" and that the "assembly of the complete cluster covariance" remains a separate calculation (`cosmolike/covariances/README.md`, lines 892–894 and 971–975). Which blocks of the joint cluster covariance use these moments today, and which are still missing?
