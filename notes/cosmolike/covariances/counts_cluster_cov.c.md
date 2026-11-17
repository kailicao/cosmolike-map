## Explanation

**Purpose.** This file converts the comoving abundance of selected clusters in each observed count bin (richness and redshift) into counts per unit radial distance, and their response to a background overdensity: the radial ingredients of the cluster-count mean, its super-sample covariance (SSC), and the count–two-point SSC. It is one stateless function; the integration over $`\chi`$, the Poisson term, and the assembly are done by the shared Python `counts_cluster.py` (`count_statistics`, in the core's `cosmolike_notebook_utils/covariance/`, which this site does not map), as the covariance README says (`cosmolike/covariances/README.md`, [lines 882–884](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L882-L884), "Cluster counts and their common background").

**How it fits.**
- **Inputs:** the selected abundance $`n_i(\chi_j)`$ and its response $`B_i(\chi_j) = \partial n_i/\partial\delta_b`$ on common radial nodes, the transverse distance $`f_K(\chi_j)`$, and the survey area $`\Omega_\mathrm{s}`$ in steradians, all supplied by Python (the abundances, for instance, from the selected halo moments of [cosmolike/covariances/moments_cluster_cov.c](moments_cluster_cov.c.md)).
- **Who calls it:** the production binding [`covariance_counts_shell`](cluster_interface_cov.cpp.md#cosmolike_interfacecovariance_counts_shell) and the notebook wrapper [`covariance_counts_shell_cpp`](cluster_wrapper_cov.cpp.md#cosmolike_interfacecovariance_counts_shell_cpp). No Python module in the checkouts binds them (see [cosmolike/generic_interface_cluster.hpp](../generic_interface_cluster.hpp.md)); the core's README says that the DES cluster notebook uses `forecast_cluster.py`, which calls them (`README.md`, [lines 365–375](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L365-L375)).
- **What it calls:** SIMDe SSE2 intrinsics, `log_fatal`.
- **Output:** two caller-owned `[ncount][nnode]` arrays, `shell` and `response`.

**The method.** A shell of thickness $`d\chi`$ over the solid angle $`\Omega_\mathrm{s}`$ has comoving volume $`dV = \Omega_\mathrm{s} f_K^2(\chi)\,d\chi`$, so for observed bin $`i`$

```math
S_i(\chi) = \frac{d\bar N_i}{d\chi} = \Omega_\mathrm{s}\,f_K^2(\chi)\,n_i(\chi),\qquad \Phi_i^N(\chi) = \Omega_\mathrm{s}\,f_K^2(\chi)\,B_i(\chi),
```

with `area_sr` $`=\Omega_\mathrm{s}`$, `distance[j]` $`= f_K(\chi_j)`$, `density` $`= n_i`$, `density_response` $`= B_i`$. No $`d\chi`$ weight and no observed-mean subtraction are applied: Counts are absolute numbers. The code's comment gives how the caller uses them (the long-mode Limber model, $`\langle\delta_b(\chi)\delta_b(\chi')\rangle = \delta_D(\chi-\chi')\,\sigma_b^2(\chi)`$, with $`\sigma_b^2`$ in units of length):

```math
\bar N_i = \int d\chi\,S_i,\qquad \mathrm{Cov}(N_i,N_j) = \delta_{ij}\bar N_i + \int d\chi\,\sigma_b^2\,\Phi_i^N\Phi_j^N,
```

and, for the count–two-point SSC, $`\Phi_i^N`$ times the two-point shell response, whose local term $`W_AW_B\,D/f_K^2`$ (with $`D = \partial P/\partial\delta_b`$) loses its $`f_K^{-2}`$ against the volume factor here, so the result does not depend on the length unit. The comment attributes the count covariance to Takada & Spergel ([2014](https://ui.adsabs.harvard.edu/abs/2014MNRAS.441.2456T), arXiv:1307.4399, Sec. 4.1) and Schaan, Takada & Spergel ([2014](https://ui.adsabs.harvard.edu/abs/2014PhRvD..90l3523S), arXiv:1406.3330, Eqs. 33 and 35), and says the Poisson term and the non-SSC count–spectrum term (the first line of their Eq. 35) are assembled elsewhere. It corresponds to Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eqs. A14–A15) in notation; the developers' working notes record that the old core's `project_cov_shear_N` lacked the $`f_K^{-2}`$ (they take this from an external study, and say an inferred inconsistency is not a published erratum).

**Design.** The function checks the sizes, $`0 \lt{} \Omega_\mathrm{s} \le 4\pi`$, and every $`f_K \gt{} 0`$, and stops (`log_fatal`, `exit(1)`) otherwise; the abundances' finiteness is the wrappers' job. The work is spread over (bin, pair of nodes) with `collapse(2)`; SIMD converts nodes $`j`$ and $`j+1`$ in two lanes, each product rounded as in the scalar code, and an odd last node is done in scalar. The developers' working notes record bitwise-identical results at one to eight threads and analytic tests of the integrals.

## Questions for the experts

1. **The count response.** $`B_i`$ is taken as given (`cosmolike/covariances/README.md`, [lines 853–857](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L853-L857)); the developers' working notes (`references/covariance_cluster_counts.md`, "DES selected-abundance pilot") build it as the selected density times the unmodified halo bias, assuming the selection does not respond to environment. Is that the production model, or is an environmental selection term planned?
