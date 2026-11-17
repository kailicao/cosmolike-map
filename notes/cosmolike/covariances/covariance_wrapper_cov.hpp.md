## Explanation

Declares, in the namespace `cosmolike_interface`, the Armadillo notebook wrappers of the galaxy and shear covariance: the components defined in [cosmolike/covariances/components_wrapper_cov.cpp](components_wrapper_cov.cpp.md) and the matrices defined in [cosmolike/covariances/covariance_wrapper_cov.cpp](covariance_wrapper_cov.cpp.md), each commented with its C routine, its axes, and its units; and [`bind_covariance_wrappers`](python_components_cov.cpp.md#cosmolike_interfacebind_covariance_wrappers), defined in [cosmolike/covariances/python_components_cov.cpp](python_components_cov.cpp.md), which registers the matrix wrappers on a notebook module. The notebook bindings ([cosmolike/covariances/python_components_cov.cpp](python_components_cov.cpp.md), [cosmolike/covariances/generic_interface_cov.cpp](generic_interface_cov.cpp.md)) copy each NumPy argument with [`notebook_input_cov`](notebook_bindings_cov.hpp.md#cosmolike_interfacenotebook_input_cov) and call these wrappers, which check shapes and domains, call the shared C routines, and return owning Armadillo objects that CARMA exports to NumPy.

**Conventions stated once.** Axes are listed in Armadillo index order, which is also the NumPy shape. Distances and $`f_K`$ are in $`c/H_0`$, wavenumbers in $`(c/H_0)^{-1}`$, matter power in $`(c/H_0)^3`$, angles in radians, solid angles in $`\mathrm{sr}`$. White-noise powers are in steradians, $`1/n`$ for galaxy counts and $`\sigma_e^2/n`$ for shear with $`n`$ per steradian and $`\sigma_e`$ per component, so they add directly to the dimensionless $`C_\ell`$ (the comment warns that $`n`$ per $`\mathrm{arcmin}^2`$ would be a unit error).

**The declarations, grouped:**

*Spectra and quadrature.*

| Wrapper | What it returns |
| --- | --- |
| [`covariance_limber_spectra_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_limber_spectra_cpp) | all lens and source spectra on one radial rule (dict: `spectra[nell,nfield,nfield]`, `b_spectra` or `None`, `geometry[4,nnode]`, `windows[3,nfield,nnode]`, `nlens`, `nsource`) |
| [`covariance_integration_rule_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_integration_rule_cpp) | GSL Gauss–Legendre rule on $`[-1,1]`$, `[2,nquad]` (nodes, weights summing to 2) |
| [`covariance_power_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_power_cpp) | matter power $`P(k,a)`$, linear or the configured `Pdelta`, with the shape of `k`, in $`(c/H_0)^3`$ |
| [`covariance_power_vector_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_power_vector_cpp) | the same for one `k` vector |
| [`covariance_power_logk_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_power_logk_cpp) | linear power at $`k = 10^{\mathrm{log10k}+\mathrm{shift}}`$ |

*Gaussian pieces and operators.*

| Wrapper | What it returns |
| --- | --- |
| [`covariance_gaussian_wick_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_gaussian_wick_cpp) | $`G_{AB,CD}(\ell)`$ of [`gaussian_wick_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L99-L168), `[nell]` |
| [`covariance_project_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_project_cpp) | $`\sum_\mathrm{node} L_{i\,\mathrm{node}}\,w_\mathrm{node}\,R_{j\,\mathrm{node}}`$ by [`gaussian_project_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431) |
| [`covariance_realspace_operator_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_realspace_operator_cpp) | bin-averaged full-sky kernels `[4,nbin,ell_max+1]` for $`\xi_+`$, $`\xi_-`$, $`\gamma_t`$, $`w`$, each $`(2\ell+1)/4\pi`$ times the bin-averaged $`d^\ell`$ kernel |
| [`covariance_bandpower_operator_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_bandpower_operator_cpp) | band weights `[nband,nell]`, $`(2\ell+1)/N_\mathrm{band}`$ inside each band |
| [`covariance_noise_pair_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_noise_pair_cpp) | one pure pair-noise entry ([`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622)) |
| [`covariance_mask_pair_area_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_mask_pair_area_cpp) | ordered-pair area of each angular bin for a binary footprint, in $`\mathrm{sr}^2`$ ([`mask_pair_area_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/mask_cov.c#L98-L253)) |

*Super-sample pieces.*

| Wrapper | What it returns |
| --- | --- |
| [`covariance_ssc_mask_variance_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_ssc_mask_variance_cpp) | $`\sigma_b^2(\chi) = \sum_L (2L+1)\,C_L^W\,P_\mathrm{lin}\big((L+\tfrac12)/f_K\big)/(A^2 f_K^2)`$, `[nnode]`, a length in $`c/H_0`$ |
| [`covariance_ssc_shell_response_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_ssc_shell_response_cpp) | $`\Phi = W_AW_B\,D\big((\ell+\tfrac12)/f_K\big)/f_K^2 - (U_A+U_B)\,C_{AB}`$, `[nrow,nnode]` |

*Halo model and trispectrum.*

| Wrapper | What it returns |
| --- | --- |
| [`covariance_halo_moments_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_halo_moments_cpp) | tuple: $`I_1^1`$ `[na,nk]` with the low-mass completion, and the five pair-moment roles `[5,na,nk(nk+1)/2]` or `None` ([cosmolike/covariances/halo_cov.c](halo_cov.c.md)) |
| [`covariance_tree_averages_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_tree_averages_cpp) | planar angular averages $`\langle P\rangle`$, $`\langle B_\mathrm{tree}\rangle`$, $`\langle T_\mathrm{tree}\rangle`$, `[3,npair]` |
| [`covariance_tree_averages_logk_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_tree_averages_logk_cpp) | the same with $`P(\|K+Q\|)`$ read from the log table |
| [`covariance_halo_trispectrum_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_halo_trispectrum_cpp) | the five trispectrum terms (1h, 2h(1+3), 2h(2+2), 3h, 4h), `[5,npoint]`, in $`(c/H_0)^9`$ ([cosmolike/covariances/non_gaussian_cov.c](non_gaussian_cov.c.md)) |
| [`covariance_halo_response_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_halo_response_cpp) | $`P_\mathrm{halo} = (I_1^1)^2P_\mathrm{lin} + I_2^0`$ and $`\partial P/\partial\delta_b`$, `[2,npoint]` |

*Matrices.*

| Wrapper | What it returns |
| --- | --- |
| [`covariance_gaussian_real_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L229-L242) | the complete real-space Gaussian matrix `[nobs*nbin,nobs*nbin]` ([`gaussian_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L57-L258)) |
| [`covariance_gaussian_fourier_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L244-L266) | the complete Fourier-band Gaussian matrix, all noise in the harmonic sum |
| [`covariance_project_connected_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L290-L358) | the connected matrix from transformed trispectra ([`connected_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L291-L455)) |
