## Explanation

**Purpose.** This file extends the non-Limber correction of [cosmolike/covariances/nonlimber_cov.c](nonlimber_cov.c.md) to the joint cluster forecast: the selected cluster catalogs (one per cluster redshift bin and richness bin) enter the separable linear projection as further density fields, beside the lens galaxies, so that every pair with a galaxy or cluster leg gets the correction exact minus matched Limber (the hybrid of Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F)), optionally with the linear Kaiser term on every density field.

**How it fits.**
- **Inputs:** the galaxy and source quadrature snapshot [`radial_cov`](spectra_cov.h.md#radial_cov) (built without IA), and the initialized cluster model: `cluster.zdist_nbin`, `cluster.richness_nbin`, `cluster.magnification` (must be 0), the selection $`\langle\phi_i|z\rangle`$ of [`phi_cluster`](../redshift_spline_cluster.c.md#phi_cluster), the abundance and bias of each richness bin, [`ncl_richness`](../halo_cluster.c.md#ncl_richness) and [`bcl_richness`](../halo_cluster.c.md#bcl_richness); the lens window [`W_gal`](../radial_weights.c.md#w_gal) and $`H/H_0`$ from [`hoverh0v2`](../cosmo3D.c.md#hoverh0v2) for the Kaiser term. It reads `cosmology.Omega_nu`, `cosmology.Omega_m`, and `cosmology.Omega_v` for the model check.
- **Who calls it:** the notebook and production wrapper [`covariance_cluster_nonlimber_cpp`](cluster_wrapper_cov.cpp.md#cosmolike_interfacecovariance_cluster_nonlimber_cpp) (Python name `covariance_cluster_nonlimber`, registered by [cosmolike/covariances/generic_interface_cluster_cov.cpp](generic_interface_cluster_cov.cpp.md) and [cosmolike/covariances/cluster_interface_cov.cpp](cluster_interface_cov.cpp.md)).
- **What it calls:** [`cluster_warmup`](../halo_cluster.c.md#cluster_warmup), [`radial_logchi_cov`](spectra_cov.c.md#radial_logchi_cov), [`free_radial_cov`](spectra_cov.c.md#free_radial_cov), and [`nonlimber_pairs_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L169-L470).
- **Output:** `correction[pair][l-2]` in the i-major triangular order of the joint fields; the caller adds it to its nonlinear Limber spectra of the same fields (`survey_cluster.all_pairs_spectra`, outside the site).

**The method.** A cluster category $`c = (i, A)`$, with `category = i*richness_nbin + A`, has the selected comoving abundance $`n_c(a) = \langle\phi_i|z\rangle\,n_A(a)`$ in $`(c/H_0)^{-3}`$ ([`selected_density`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cluster_cov.c#L22-L27)). Its normalized window and density transfer are

```math
q_c(\chi) = \frac{f_K^2\,n_c}{\bar n_c},\qquad \bar n_c = \sum_\mathrm{nodes} f_K^2\,n_c\,\Delta\chi,
```
```math
F_c(\ell,k) = \int d\chi\,q_c\,b_c\,D\,j_\ell(k\chi)\;\Big[-\int d\chi\,q_c\,f\,D\,j_\ell''(k\chi)\Big],
```

with $`b_c`$ the selected bias of richness bin $`A`$ and the bracket only with `include_rsd`. $`\bar n_c`$ (the number per steradian) is computed once on the quadrature snapshot and used for both snapshots, so that the exact and the matched terms see the same windows; the comment identifies it with the normalization of `survey_cluster.selected_windows`. With `include_rsd`, the lens galaxies get the same Kaiser term with their unbiased $`n(z)\,H/H_0`$ (`W_gal`). Clusters carry no magnification and no alignment window.

**Steps** of [`cluster_nonlimber_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cluster_cov.c#L119-L243): the model checks; warming the cluster tables on the calling thread; $`\bar n_c`$ for every category (an empty category stops the run); the joint quadrature and logarithmic snapshots, lenses then clusters then sources ([`insert_clusters`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cluster_cov.c#L41-L91)); the unbiased densities for the Kaiser term; then `nonlimber_pairs_cov` and the difference exact minus matched in every row whose first field is a lens or a cluster, zero in the source–source rows.

## Questions for the experts

1. **The one-halo spectrum.** The same notes say that the selected one-halo spectrum stays "part of the nonlinear Limber contribution" and must not be subtracted as linear power. Here the matched term uses only $`b_c`$ times linear power, as the code shows; is the one-halo cluster–galaxy term, which the Limber spectra include, never corrected at low $`\ell`$, by design? **Our partial reading (Nov 6, 2026, from the papers and code):** Yes, consistently with the paper's design: Fang et al. compute only the linear part beyond Limber and keep the nonlinear correction $`P_\delta - P_\mathrm{lin}`$ in Limber, accurate when $`k_\mathrm{cr} \gg 1/\Delta\chi`$ (Fang et al. 2020a, arXiv:1911.11947, Eqs. 2.10 and 4.2), and a one-halo term belongs to the nonlinear part. What remains: Whether the argument holds for wide cluster bins at low $`\ell`$ (Tests to run, 2).

## Tests to run

1. **Selection and RSD at the edges of a cluster bin.** Narrow the cluster redshift bins by half and raise `nonlimber_lmax`; the corrected spectra should converge to 0.1%.
2. **The one-halo term in Limber at low $`\ell`$** (the cluster–galaxy spectra). For the lowest cluster–galaxy multipoles, compute the one-halo term with an exact (non-Limber) projection of a toy profile and compare it with Limber; a difference below 1% of the full spectrum confirms the design.
