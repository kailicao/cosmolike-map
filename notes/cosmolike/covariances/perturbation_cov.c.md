## Explanation

**Purpose.** This file computes the three angular averages of tree-level perturbation theory that the halo-model trispectrum needs: the mean linear power at the internal momentum, and the tree bispectrum and trispectrum of the covariance configuration $`(\mathbf k,-\mathbf k,\mathbf q,-\mathbf q)`$, averaged over the angle between $`\mathbf k`$ and $`\mathbf q`$ in the plane transverse to the line of sight. They enter the two-, three-, and four-halo parts of the connected non-Gaussian covariance, $`T_\mathrm{m}^{4\mathrm h+3\mathrm h+2\mathrm h}`$ of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. A4). The function is stateless: The caller supplies the power samples, angles, and weights (the code's comments; `cosmolike/covariances/README.md`, [lines 643–647](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L643-L647), "Gravitational mode coupling").

**How it fits.**
- **Inputs:** pairs of wavenumbers $`(K,Q)`$ with their linear powers $`P_K`$, $`P_Q`$; at each angular node the quantity $`1+\cos\theta`$ and its weight; and $`P_s`$, the linear power at $`s=|\mathbf k+\mathbf q|`$ for every pair and node. All at one scale factor, in one length unit.
- **Who calls it:** [`tree_averages_logk_cov`](spectra_cov.c.md#tree_averages_logk_cov), which prepares the inputs on a log-$`k`$ grid from the core's linear power; the production interface [`covariance_tree_averages`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_tree_averages); and the notebook wrapper [`covariance_tree_averages_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_tree_averages_cpp). The averages are combined with the halo moments of [cosmolike/covariances/halo_cov.c](halo_cov.c.md) into trispectrum terms by [cosmolike/covariances/non_gaussian_cov.c](non_gaussian_cov.c.md).
- **What it calls:** only SIMDe intrinsics and `log_fatal`.
- **Output:** three caller-owned rows, in $`\mathrm{length}^3`$, $`\mathrm{length}^6`$, and $`\mathrm{length}^9`$.

**The method.** With $`\mu=\cos\theta`$, $`c=1+\mu`$, and $`\langle F\rangle=\int_0^\pi F\,d\theta/\pi`$ (the planar measure, not the three-dimensional $`d\mu/2`$; so $`\langle F_2(\mathbf k,\mathbf q)\rangle = 6/7`$, not $`17/21`$), the code computes

```math
\langle P\rangle=\langle P_s\rangle,\qquad \langle B\rangle=\tfrac{12}{7}P_KP_Q+2\langle P_sG\rangle,\qquad \langle T\rangle=12\,\bar F_3(K,Q)\,P_K^2P_Q+12\,\bar F_3(Q,K)\,P_Q^2P_K+8\langle P_sG^2\rangle,
```

where $`G=F_2(\mathbf k+\mathbf q,-\mathbf q)P_Q+F_2(\mathbf k+\mathbf q,-\mathbf k)P_K`$ is the combined $`F_2`$ bracket and $`\bar F_3(K,Q)=\langle F_3(\mathbf k,-\mathbf k,\mathbf q)\rangle`$. The comment derives the multiplicities: 24 cubic-leg contractions give the two 12s, and the two exchange channels with internal momenta $`\mathbf k\pm\mathbf q`$ give $`4P\,G^2`$ each, equal under the planar average. The channel with zero internal momentum, $`\mathbf k+(-\mathbf k)`$, is left out: It becomes the super-sample term ([cosmolike/covariances/ssc_cov.c](ssc_cov.c.md)).

*The stable bracket.* Each $`F_2`$ term alone diverges as $`s\to0`$ near $`\mathbf k=-\mathbf q`$, while their sum is finite. The code uses the combined form (the comment cites "study report 10, Section 2.4")

```math
G=-\frac{P_K+P_Q}{28}-\frac{\mu}{2}\left(\frac{KP_Q}{Q}+\frac{QP_K}{K}\right)+\frac{\frac27\left[(Q+K\mu)^2P_Q+(K+Q\mu)^2P_K\right]-\frac14(Q^2-K^2)(P_Q-P_K)}{s^2},
```

with $`s^2=(K-Q)^2+2KQc`$, $`Q+K\mu=(Q-K)+Kc`$, and $`K+Q\mu=Qc-(Q-K)`$, so no two nearly equal squares are subtracted; the caller supplies $`c`$ as $`2\sin^2\frac{\pi-\theta}{2}`$, accurate near $`\theta=\pi`$. On the diagonal ($`K=Q`$, $`P_K=P_Q`$), $`G\to13P_K/14`$ as $`c\to0`$, that is as $`\theta\to\pi`$ (the comment); elsewhere on the diagonal $`G=\frac{3}{14}P_K-\frac57\mu P_K`$.

*The $`F_3`$ average* ([`paired_f3_cov`](#paired_f3_cov)) is analytic, with $`r=Q/K`$:

```math
\bar F_3(K,Q)=\begin{cases}-r^2(9-r^2)/126, & r\le1,\\ -(21r^2-12+7/r^2)/252, & r>1,\end{cases}
```

both branches giving $`-4/63`$ at $`r=1`$ (from the Bernardeau et al. ([2002](https://ui.adsabs.harvard.edu/abs/2002PhR...367....1B)) recursion, symmetrized, as the comment says).

**Design.** The inputs are validated: positive finite $`K`$, $`Q`$; $`0\lt{}c\le2`$; positive weights summing to 1 within $`10^{-10}`$. $`P_K`$, $`P_Q`$, and $`P_s`$ are not checked (the comment leaves them to the caller). Each OpenMP iteration takes two pairs, one per SIMD lane, each summed over the nodes in increasing order, so the result does not depend on the thread count; an odd last pair is duplicated for the reads and written once. The integrator does not choose its angular resolution: The comment asks for a graded rule where $`P_s`$ peaks near $`\theta=\pi`$ (the developers' working notes measured $`3.68\times10^{-7}`$ with a uniform 128-node rule at $`K=1`$, $`Q=1.0001`$).

## Questions for the experts

1. **"Study report 10".** The comments derive $`G`$ and $`\bar F_3`$ in "study report 10, Sections 2.3–2.4", which is not in the repository. Where is it kept?

## Tests to run

1. **The angular rule in production** ([`tree_averages_logk_cov`](spectra_cov.c.md#tree_averages_logk_cov)). Recompute the Roman covariance with the angular rule refined (twice the nodes); its elements, and the $`\chi^2`$ of a fixed residual, should change by less than 1%. **Run (Dec 3, 2026), with pycosmolike's translation:** With the tree-level rule at 256 nodes in place of 96 (the smallest size the adapter accepts at twice the nodes; the 20 panels unchanged), DC1's real-space covariance changes by at most $`8\times10^{-7}`$ in its connected part (the Gaussian and super-sample parts are unchanged), and the $`\chi^2`$ of a draw by $`9\times10^{-9}`$: far within 1%.

### paired_f3_cov

$`\bar F_3`$ as above, for `paired` $`=K`$ (the mode that occurs twice) and `other` $`=Q`$; not symmetric in its arguments. Static to the file; no power included.

### tree_averages_cov

The three averages $`\langle P\rangle`$, $`\langle B\rangle`$, $`\langle T\rangle`$ for `npair` pairs over `nangle` nodes (equations above): the angle-independent pieces of $`G`$ once per pair, then one pass over the nodes accumulating $`w P_s`$, $`wP_sG`$, and $`wP_sG^2`$, then the analytic $`F_2`$ and $`F_3`$ terms. Rows may be padded; outputs must not overlap inputs or each other.
