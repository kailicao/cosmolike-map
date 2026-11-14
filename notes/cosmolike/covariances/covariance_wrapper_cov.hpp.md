## Explanation

Declares, in the namespace `cosmolike_interface`, the Armadillo notebook wrappers of the galaxy and shear covariance: the components defined in [[cosmolike/covariances/components_wrapper_cov.cpp]] and the matrices defined in [[cosmolike/covariances/covariance_wrapper_cov.cpp]], each commented with its C routine, its axes, and its units; and [[cosmolike/covariances/python_components_cov.cpp#cosmolike_interface::bind_covariance_wrappers|`bind_covariance_wrappers`]], defined in [[cosmolike/covariances/python_components_cov.cpp]], which registers the matrix wrappers on a notebook module. The notebook bindings ([[cosmolike/covariances/python_components_cov.cpp]], [[cosmolike/covariances/generic_interface_cov.cpp]]) copy each NumPy argument with [[cosmolike/covariances/notebook_bindings_cov.hpp#cosmolike_interface::notebook_input_cov|`notebook_input_cov`]] and call these wrappers, which check shapes and domains, call the shared C routines, and return owning Armadillo objects that CARMA exports to NumPy.

**Conventions stated once.** Axes are listed in Armadillo index order, which is also the NumPy shape. Distances and $f_K$ are in $c/H_0$, wavenumbers in $(c/H_0)^{-1}$, matter power in $(c/H_0)^3$, angles in radians, solid angles in $\mathrm{sr}$. White-noise powers are in steradians, $1/n$ for galaxy counts and $\sigma_e^2/n$ for shear with $n$ per steradian and $\sigma_e$ per component, so they add directly to the dimensionless $C_\ell$ (the comment warns that $n$ per $\mathrm{arcmin}^2$ would be a unit error).

**The declarations, grouped:**

*Spectra and quadrature.*

| Wrapper | What it returns |
| --- | --- |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_limber_spectra_cpp\|`covariance_limber_spectra_cpp`]] | all lens and source spectra on one radial rule (dict: `spectra[nell,nfield,nfield]`, `b_spectra` or `None`, `geometry[4,nnode]`, `windows[3,nfield,nnode]`, `nlens`, `nsource`) |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_integration_rule_cpp\|`covariance_integration_rule_cpp`]] | GSL Gauss–Legendre rule on $[-1,1]$, `[2,nquad]` (nodes, weights summing to 2) |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_power_cpp\|`covariance_power_cpp`]] | matter power $P(k,a)$, linear or the configured `Pdelta`, with the shape of `k`, in $(c/H_0)^3$ |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_power_vector_cpp\|`covariance_power_vector_cpp`]] | the same for one `k` vector |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_power_logk_cpp\|`covariance_power_logk_cpp`]] | linear power at $k = 10^{\mathrm{log10k}+\mathrm{shift}}$ |

*Gaussian pieces and operators.*

| Wrapper | What it returns |
| --- | --- |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_gaussian_wick_cpp\|`covariance_gaussian_wick_cpp`]] | $G_{AB,CD}(\ell)$ of [[cosmolike/covariances/gaussian_cov.c#gaussian_wick_cov\|`gaussian_wick_cov`]], `[nell]` |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_project_cpp\|`covariance_project_cpp`]] | $\sum_\mathrm{node} L_{i\,\mathrm{node}}\,w_\mathrm{node}\,R_{j\,\mathrm{node}}$ by [[cosmolike/covariances/gaussian_cov.c#gaussian_project_cov\|`gaussian_project_cov`]] |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_realspace_operator_cpp\|`covariance_realspace_operator_cpp`]] | bin-averaged full-sky kernels `[4,nbin,ell_max+1]` for $\xi_+$, $\xi_-$, $\gamma_t$, $w$, each $(2\ell+1)/4\pi$ times the bin-averaged $d^\ell$ kernel |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_bandpower_operator_cpp\|`covariance_bandpower_operator_cpp`]] | band weights `[nband,nell]`, $(2\ell+1)/N_\mathrm{band}$ inside each band |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_noise_pair_cpp\|`covariance_noise_pair_cpp`]] | one pure pair-noise entry ([[cosmolike/covariances/gaussian_cov.c#gaussian_noise_pair_cov\|`gaussian_noise_pair_cov`]]) |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_mask_pair_area_cpp\|`covariance_mask_pair_area_cpp`]] | ordered-pair area of each angular bin for a binary footprint, in $\mathrm{sr}^2$ ([[cosmolike/covariances/mask_cov.c#mask_pair_area_cov\|`mask_pair_area_cov`]]) |

*Super-sample pieces.*

| Wrapper | What it returns |
| --- | --- |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_ssc_mask_variance_cpp\|`covariance_ssc_mask_variance_cpp`]] | $\sigma_b^2(\chi) = \sum_L (2L+1)\,C_L^W\,P_\mathrm{lin}\big((L+\tfrac12)/f_K\big)/(A^2 f_K^2)$, `[nnode]`, a length in $c/H_0$ |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_ssc_shell_response_cpp\|`covariance_ssc_shell_response_cpp`]] | $\Phi = W_AW_B\,D\big((\ell+\tfrac12)/f_K\big)/f_K^2 - (U_A+U_B)\,C_{AB}$, `[nrow,nnode]` |

*Halo model and trispectrum.*

| Wrapper | What it returns |
| --- | --- |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_halo_moments_cpp\|`covariance_halo_moments_cpp`]] | tuple: $I_1^1$ `[na,nk]` with the low-mass completion, and the five pair-moment roles `[5,na,nk(nk+1)/2]` or `None` ([[cosmolike/covariances/halo_cov.c]]) |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_tree_averages_cpp\|`covariance_tree_averages_cpp`]] | planar angular averages $\langle P\rangle$, $\langle B_\mathrm{tree}\rangle$, $\langle T_\mathrm{tree}\rangle$, `[3,npair]` |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_tree_averages_logk_cpp\|`covariance_tree_averages_logk_cpp`]] | the same with $P(|K+Q|)$ read from the log table |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_halo_trispectrum_cpp\|`covariance_halo_trispectrum_cpp`]] | the five trispectrum terms (1h, 2h(1+3), 2h(2+2), 3h, 4h), `[5,npoint]`, in $(c/H_0)^9$ ([[cosmolike/covariances/non_gaussian_cov.c]]) |
| [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_halo_response_cpp\|`covariance_halo_response_cpp`]] | $P_\mathrm{halo} = (I_1^1)^2P_\mathrm{lin} + I_2^0$ and $\partial P/\partial\delta_b$, `[2,npoint]` |

*Matrices.*

| Wrapper | What it returns |
| --- | --- |
| [[cosmolike/covariances/covariance_wrapper_cov.cpp#cosmolike_interface::covariance_gaussian_real_cpp\|`covariance_gaussian_real_cpp`]] | the complete real-space Gaussian matrix `[nobs*nbin,nobs*nbin]` ([[cosmolike/covariances/assembly_cov.c#gaussian_matrix_cov\|`gaussian_matrix_cov`]]) |
| [[cosmolike/covariances/covariance_wrapper_cov.cpp#cosmolike_interface::covariance_gaussian_fourier_cpp\|`covariance_gaussian_fourier_cpp`]] | the complete Fourier-band Gaussian matrix, all noise in the harmonic sum |
| [[cosmolike/covariances/covariance_wrapper_cov.cpp#cosmolike_interface::covariance_project_connected_cpp\|`covariance_project_connected_cpp`]] | the connected matrix from transformed trispectra ([[cosmolike/covariances/assembly_cov.c#connected_matrix_cov\|`connected_matrix_cov`]]) |
