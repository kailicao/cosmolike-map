## Explanation

**Purpose.** This file computes the ordered-pair area of each angular bin for a survey with edges: the area of all ordered pairs of positions inside a common binary footprint whose separation falls in the bin. Multiplied by two catalog densities it is the expected number of unclustered pairs, so it sets the pure shot- and shape-noise covariance of the real-space estimators, $`\propto N_AN_B/A_{\mathrm{pair},b}`$ ([cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md)). Edges remove partners, so $`A_\mathrm{pair}`$ is smaller than the edge-free value $`\Omega_\mathrm s\,2\pi(\cos\theta_\mathrm{lo}-\cos\theta_\mathrm{hi})`$ of [`annulus_pair_area_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L471-L495), and the noise larger (`cosmolike/covariances/README.md`, [lines 466–475](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L466-L475), "Pair area").

**How it fits.**
- **Inputs:** the raw mask power spectrum `mask_cl` ($`C_L^W`$, $`L = 0,\dots,n_\mathrm{mask}-1`$), the footprint area `area_sr`, the angular bin edges in radians, and the bin-averaged scalar ($`w`$) operator rows `scalar_kernel[bin][L]`, built by [cosmolike/covariances/operators_cov.c](operators_cov.c.md). The same raw spectrum feeds the super-sample variance of [cosmolike/covariances/ssc_cov.c](ssc_cov.c.md).
- **Who calls it:** the production binding [`covariance_mask_pair_area`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_mask_pair_area) and the notebook wrapper [`covariance_mask_pair_area_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_mask_pair_area_cpp) (Python name `covariance_mask_pair_area`).
- **What it calls:** nothing of the library; SIMDe and `log_fatal`.
- **Output:** `pair_area[nbin]` in $`\mathrm{sr}^2`$, which the Python survey assembly passes to the Gaussian matrix ([`covariance_gaussian_real_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L229-L242), argument `pair_area_sr2`).

**The method.** With $`W(\hat n)`$ = 1 inside the footprint and 0 outside,
```math
A_{\mathrm{pair},b} = \int d\Omega_1\,d\Omega_2\;W(\hat n_1)\,W(\hat n_2)\,\mathbf 1_b(\theta_{12}).
```
Expanding the bin's indicator in Legendre polynomials, $`\mathbf 1_b(\theta) = \sum_L\frac{2L+1}{2}P_L(\cos\theta)\int_b\sin\theta'\,d\theta'\,P_L(\cos\theta')`$, and separating the two positions with the addition theorem, gives, for the raw mask spectrum $`C_L^W = \sum_M|W_{LM}|^2/(2L+1)`$,
```math
A_{\mathrm{pair},b} = 2\pi\sum_L(2L+1)\,C_L^W\int_b\sin\theta\,d\theta\,P_L(\cos\theta) = 8\pi^2\,\Delta x_b\sum_L C_L^W\,K_{b,L},
```
with the operator $`K_{b,L} = \frac{2L+1}{4\pi\,\Delta x_b}\int_b\sin\theta\,d\theta\,P_L(\cos\theta)`$ and $`\Delta x_b = \cos\theta_\mathrm{lo}-\cos\theta_\mathrm{hi}`$, evaluated as $`2\sin\frac{\theta_\mathrm{hi}+\theta_\mathrm{lo}}{2}\sin\frac{\theta_\mathrm{hi}-\theta_\mathrm{lo}}{2}`$ for narrow bins (Friedrich et al. [2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.508.3125F), arXiv:2012.08568, Appendix C, Eqs. 104–108, as the comment cites). On the full sky ($`C_0^W = 4\pi`$, all other modes zero, $`K_{b,0} = 1/4\pi`$) it gives $`8\pi^2\Delta x_b`$. The monopole and dipole of the mask are kept even when an estimator removes those modes from the signal: They describe the footprint.

**Design.** The checks: sizes positive, $`0\lt{}\Omega_\mathrm s\le4\pi`$, every $`C_L^W`$ finite and non-negative, edges strictly increasing in $`[0,\pi]`$, and the raw-mask guard $`|C_0^W/(\Omega_\mathrm s^2/4\pi)-1|\le10^{-8}`$, which rejects a spectrum normalized by $`C_0`$, $`\Omega_\mathrm s`$, or $`f_\mathrm{sky}`$, or one of a different footprint. A non-positive or non-finite pair area stops the run; it is never clipped. Two bins per OpenMP iteration and per SIMD register, each lane summing one bin in increasing $`L`$, so the result is the same on any number of threads. Unlike the Gaussian blocks, the loop has no `if(!omp_in_parallel())` clause: It is meant to be called from serial code. The assumption throughout is one common binary footprint, independent catalogs, and uniform noise; different masks per catalog or object weights need their own pair counts. The developers' working notes, `references/covariance_mask.md`, record the checks: full-sky closed forms, a $`12{,}300\,\mathrm{deg}^2`$ cap against a direct spherical calculation, with the maximum pair-area error over twenty $`2.5\text{–}250\,\mathrm{arcmin}`$ bins falling from $`1.6\times10^{-4}`$ at mask $`L_\mathrm{max} = 1024`$ to $`10^{-8}`$ at 32768, and the remark that $`L_\mathrm{max}`$ is a resolution input to refine, not a universal setting.

## Questions for the experts

1. **One footprint for lenses and sources.** The pure-noise covariance assumes a common footprint and uniform noise. Do the Roman lens and source samples share one mask, as assumed?

## Tests to run

1. **Edges and operator rows.** In the Python caller, recompute each row's $`\Delta x`$ from `scalar_kernel` and compare it with the edges passed; they should agree for every bin.
2. **The mask resolution for Roman.** Compute the pair area of the smallest Roman angular bin with the mask at $`L_\mathrm{max} = 4096`$ and $`16384`$; the covariance should change by less than 0.1%.
