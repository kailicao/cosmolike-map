## Explanation

**Purpose.** This file projects, in the Limber approximation, every angular spectrum that has a cluster leg: each cluster category with each galaxy and source field, and every pair of cluster categories, including cross-redshift and cross-richness pairs absent from the measured data vector. The Gaussian covariance of a joint cluster and 3x2pt analysis needs them all. It works on supplied radial tables, reads no global state, and has a single function, [`limber_cluster_cov`](#limber_cluster_cov) (the code's comments; `cosmolike/covariances/README.md`, [lines 896–933](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L896-L933), "Cluster cross spectra").

**How it fits.**
- **Inputs:** multipoles $`\ell\ge2`$; common radial nodes with $`f_K`$ and quadrature weights $`\Delta\chi`$; the base windows (galaxy windows $`W_\mathrm g`$ with bias included, then source lensing windows $`W_\mathrm s`$); the normalized cluster windows $`q_c`$ ($`\int q_c\,d\chi=1`$) and selected biases $`b_c`$ per node; the nonlinear matter power $`P_\mathrm{NL}`$ at $`((\ell+\frac12)/f_K,z(\chi))`$; and the one-halo profile $`P^\mathrm{1h}_{cm}`$ per richness row (the comment identifies it as `J01/n` of [cosmolike/covariances/moments_cluster_cov.c](moments_cluster_cov.c.md)).
- **Who calls it:** [`covariance_cluster_spectra`](cluster_interface_cov.cpp.md#cosmolike_interfacecovariance_cluster_spectra) (production) and [`covariance_cluster_spectra_cpp`](cluster_wrapper_cov.cpp.md#cosmolike_interfacecovariance_cluster_spectra_cpp) (notebooks). The core's README names the DES cluster project's cluster forecast as their user (`README.md`, [lines 365–375](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L365-L375)); that project is not mapped here (see [cosmolike/generic_interface_cluster.hpp](../generic_interface_cluster.hpp.md)).
- **What it calls:** `malloc2d_int` and `malloc2d` of [cosmolike/basics.c](../basics.c.md); SIMDe intrinsics.
- **Output:** `spectra[npair][nell]`, dimensionless, with no catalog noise: first the $`n_\mathrm{cluster}\,n_\mathrm{base}`$ (cluster, base) rows, cluster-major, then the $`n_\mathrm{cluster}(n_\mathrm{cluster}+1)/2`$ cluster pairs in upper-triangle order.

**The method.** The mean three-dimensional spectra are $`P_{cc'}=b_cb_{c'}P_\mathrm{NL}`$, $`P_{c\mathrm g}=b_cb_\mathrm gP_\mathrm{NL}`$, and $`P_{cm}=b_cP_\mathrm{NL}+P^\mathrm{1h}_{cm}`$, where the one-halo term is the selected halos' own mass and carries no bias (the comment attributes this model to To et al. ([2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.502.4093T)), arXiv:2008.10757, §§4.1.2–4.1.3, Eqs. 20–21). In the Limber form of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 4), with $`k=(\ell+\frac12)/f_K`$,

```math
C_{cc'}(\ell)=\int\frac{d\chi}{f_K^2}\,q_cb_c\,q_{c'}b_{c'}\,P_\mathrm{NL},\qquad C_{c\mathrm g}(\ell)=\int\frac{d\chi}{f_K^2}\,q_cb_c\,W_\mathrm g\,P_\mathrm{NL},
```

```math
C_{c\mathrm s}(\ell)=F_\ell\int\frac{d\chi}{f_K^2}\,q_c\,W_\mathrm s\left(b_cP_\mathrm{NL}+P^\mathrm{1h}_{cm}\right),\qquad F_\ell=\frac{\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}}{(\ell+1/2)^2},
```

where $`F_\ell`$ is the core's harmonic shear factor (spin-2 over the Limber $`(\ell+\frac12)^2`$), applied to source partners only. $`q_c`$ plays the role of $`q_{\delta_{\lambda_\alpha}}`$ of Krause & Eifler (2017, Eq. 6), normalized to unit integral. The integrals are sums over the nodes with weight $`\Delta\chi/f_K^2`$. Intrinsic alignments, magnification, RSD, and non-Limber terms are excluded; the angular catalog noise, $`1/\bar n_c`$ per steradian for $`c=c'`$ only, is added by the caller.

**Design.** Two stages: $`q_cb_c`$ is formed once per category and node (two nodes per SIMD vector), and the pair map is built; then an OpenMP loop collapsed over (multipole, pair group) integrates two pairs at once, one per lane, each a complete radial sum in node order, so the result does not depend on the thread count. An odd last pair is duplicated in lane 1 and not written. The comment warns that the routine never repairs a negative mode: The caller must check the noise-inclusive field matrix and the final covariance. The developers' working notes record the DES pilot (22 fields, agreement with NumPy to $`2\times10^{-15}`$) and say no speedup has been measured.

## Questions for the experts

1. **The cluster model's scope.** The README says the cluster–galaxy one-halo term is omitted and that the model's "accuracy and joint consistency must be checked on the intended scales". For which scales of the DES cluster analysis has this been checked?

### limber_cluster_cov

All cluster-leg spectra (equations above). `pairs[0][p]` holds the left cluster of row $`p`$, `pairs[1][p]` its partner: a base field index below `nbase`, or `nbase` plus a cluster category. One scratch block `weighted` holds the rows $`q_cb_c`$ and, in its last row, $`\Delta\chi/f_K^2`$.
