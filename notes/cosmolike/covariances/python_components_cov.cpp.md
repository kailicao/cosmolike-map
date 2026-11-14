## Explanation

**Purpose.** This file registers the notebook (Armadillo) bindings of the covariance components and matrix assemblers on a project's Python module itself, beside the production functions of the same names in its `covariance` submodule. Every binding is a lambda with three steps: [[cosmolike/covariances/notebook_bindings_cov.hpp#cosmolike_interface::notebook_input_cov|`notebook_input_cov`]] checks each array's rank and copies it into an owning `arma::Col`, `arma::Mat`, or `arma::Cube` (float64 for values, int32 for IDs), so C-order, Fortran-order, sliced, and read-only arrays are all accepted and never modified; the `*_cpp` wrapper checks shapes and domains and calls C; CARMA exports the result as a NumPy array that owns its memory through a capsule (the code's comment).

**How it fits.**
- **Who calls it:** [[cosmolike/covariances/generic_interface_cov.cpp#cosmolike_interface::bind_covariance|`bind_covariance`]], after [[cosmolike/covariances/production_interface_cov.cpp#cosmolike_interface::bind_covariance_production|`bind_covariance_production`]]. The notebook spectrum builder `covariance_limber_spectra` is registered in [[cosmolike/covariances/generic_interface_cov.cpp]], not here. From Python, the shared survey assembly and the covariance notebook use these names when no production backend is given (the README: `EXAMPLE_EVALUATE_COVARIANCE.ipynb`).
- **What it calls:** the wrappers of [[cosmolike/covariances/components_wrapper_cov.cpp]] and [[cosmolike/covariances/covariance_wrapper_cov.cpp]] (declared in [[cosmolike/covariances/covariance_wrapper_cov.hpp]]), which call the C routines.
- **Output:** NumPy arrays in Armadillo's column-major order with Armadillo's shape; a vector comes back 1D (the lambdas reshape CARMA's $[n,1]$ to $[n]$). The comment warns that the C-order production functions need `np.ascontiguousarray` of a 2D or 3D result.

**Components** ([[#cosmolike_interface::bind_covariance_components|`bind_covariance_components`]]):

| Python name | Wrapper called | Returns (shapes as the comments give them) |
| --- | --- | --- |
| `covariance_integration_rule` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_integration_rule_cpp\|`covariance_integration_rule_cpp`]] | Gauss–Legendre nodes and weights on $[-1,1]$, $[2,n_\mathrm{quad}]$ |
| `covariance_mask_pair_area` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_mask_pair_area_cpp\|`covariance_mask_pair_area_cpp`]] | ordered-pair area per angular bin, $\mathrm{sr}^2$, from a raw mask spectrum and the $w$ operator rows |
| `covariance_ssc_mask_variance` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_ssc_mask_variance_cpp\|`covariance_ssc_mask_variance_cpp`]] | $\sigma_b^2(\chi)$ per node, in $c/H_0$ ([[cosmolike/covariances/ssc_cov.c]]) |
| `covariance_ssc_shell_response` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_ssc_shell_response_cpp\|`covariance_ssc_shell_response_cpp`]] | the shell response $\Phi$, $[n_\mathrm{row},n_\mathrm{node}]$ |
| `covariance_halo_moments` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_halo_moments_cpp\|`covariance_halo_moments_cpp`]] | tuple ($I_{11}$ $[n_a,n_k]$, moments $[5,n_a,n_k(n_k+1)/2]$ or None); `pair_moments` = True |
| `covariance_power` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_power_vector_cpp\|`covariance_power_vector_cpp`]] (1D $k$); [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_power_cpp\|`covariance_power_cpp`]] (2D $k$) | $P(k,a)$ with the shape of $k$; `linear` = True |
| `covariance_power_logk` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_power_logk_cpp\|`covariance_power_logk_cpp`]] | linear $P$ at $10^{\log_{10}k+\mathrm{shift}}$ |
| `covariance_tree_averages_logk` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_tree_averages_logk_cpp\|`covariance_tree_averages_logk_cpp`]] | $\langle P\rangle$, $\langle B\rangle$, $\langle T\rangle$, $[3,n_\mathrm{pair}]$, from the log table ([[cosmolike/covariances/spectra_cov.c#tree_averages_logk_cov\|`tree_averages_logk_cov`]]) |
| `covariance_tree_averages` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_tree_averages_cpp\|`covariance_tree_averages_cpp`]] | the same from supplied $P_s$ ([[cosmolike/covariances/perturbation_cov.c]]) |
| `covariance_halo_trispectrum` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_halo_trispectrum_cpp\|`covariance_halo_trispectrum_cpp`]] | five halo terms (1h, 2h(13), 2h(22), 3h, 4h), $[5,n_\mathrm{point}]$ |
| `covariance_halo_response` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_halo_response_cpp\|`covariance_halo_response_cpp`]] | $P_\mathrm{halo}$ and $\partial P/\partial\delta_b$, $[2,n_\mathrm{point}]$; `fractional` = True |
| `covariance_project` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_project_cpp\|`covariance_project_cpp`]] | $\sum_p L_{ip}w_pR_{jp}$, $[n_\mathrm{left},n_\mathrm{right}]$ ([[cosmolike/covariances/gaussian_cov.c#gaussian_project_cov\|`gaussian_project_cov`]]) |
| `covariance_gaussian_wick` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_gaussian_wick_cpp\|`covariance_gaussian_wick_cpp`]] | $G_{AB,CD}(\ell)$ on consecutive $\ell$; `include_noise_noise` = False |
| `covariance_realspace_operator` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_realspace_operator_cpp\|`covariance_realspace_operator_cpp`]] | $[4,n_\mathrm{bin},\ell_\mathrm{max}+1]$ bin-averaged $\xi_+$, $\xi_-$, $\gamma_t$, $w$ kernels ([[cosmolike/covariances/operators_cov.c]]) |
| `covariance_bandpower_operator` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_bandpower_operator_cpp\|`covariance_bandpower_operator_cpp`]] | band weights $[n_\mathrm{band},n_\ell]$, inclusive bounds |
| `covariance_noise_pair` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_noise_pair_cpp\|`covariance_noise_pair_cpp`]] | one pure-noise entry for a pair area (a Python float) |

**Matrix assemblers** ([[#cosmolike_interface::bind_covariance_wrappers|`bind_covariance_wrappers`]]):

| Python name | Wrapper called | Returns |
| --- | --- | --- |
| `covariance_project_connected` | [[cosmolike/covariances/covariance_wrapper_cov.cpp#cosmolike_interface::covariance_project_connected_cpp\|`covariance_project_connected_cpp`]] | symmetric connected matrix $[n_\mathrm{obs}n_\mathrm{bin}]^2$ from $W_AW_B$, a projected matter trispectrum, and the measure $d\chi/(\Omega f_K^6)$ |
| `covariance_gaussian_real` | [[cosmolike/covariances/covariance_wrapper_cov.cpp#cosmolike_interface::covariance_gaussian_real_cpp\|`covariance_gaussian_real_cpp`]] | real-space Gaussian matrix, pure noise added analytically from pair areas; optional TATT `b_spectra` (None for E only) |
| `covariance_gaussian_fourier` | [[cosmolike/covariances/covariance_wrapper_cov.cpp#cosmolike_interface::covariance_gaussian_fourier_cpp\|`covariance_gaussian_fourier_cpp`]] | band-power Gaussian matrix, pure noise inside the Wick sum |

The docstrings of the three assemblers (shown by Python's `help()`) state their conventions: `spectra[ell,field,field]` in the observed-shear convention, `noise[field]` as $1/n$ or $\sigma_e^2/n$ per steradian, every crossed field pair required, an $f_\mathrm{sky}$ Gaussian without cut-sky mode coupling.

## Questions for the experts

1. **The noise symbol.** The comment above `covariance_gaussian_real` writes the shape noise as $\sigma_e^2/n$, while [[cosmolike/covariances/gaussian_cov.c]] requires the per-component $\sigma_\mathrm{comp}^2/n$ and warns that $\sigma_e^2=2\sigma_\mathrm{comp}^2$ in some papers. Which does the comment mean? If $\sigma_\mathrm{comp}$, the comment should say so. **Our reading (Nov 6, 2026, from the papers and code):** The per-component dispersion: [[cosmolike/covariances/gaussian_cov.c]] requires $\sigma_\mathrm{comp}^2/n$, so the comment should say $\sigma_\mathrm{comp}$ (as for [[cosmolike/covariances/covariance_wrapper_cov.cpp]], question 1).
2. **Observed-shear spectra.** The `covariance_gaussian_real` docstring asks for spectra "in the observed-shear convention", while `covariance_limber_spectra` returns the core's convention (see [[cosmolike/covariances/operators_cov.c]], question 1). Is the conversion done in the shared Python assembly between the two calls? **Our reading (Nov 6, 2026, from the papers and code):** Yes: The shared Python assembly applies the source factor between the two calls, `cosmolike_notebook_utils/covariance/survey.py`, lines 122 and 617 (see [[cosmolike/covariances/operators_cov.c]], question 1).

### cosmolike_interface::bind_covariance_components

Registers the sixteen component bindings of the first table. `covariance_power` dispatches on the rank of `k`, returning a 1D array for a vector and a matrix otherwise.

### cosmolike_interface::bind_covariance_wrappers

Registers the three matrix assemblers of the second table, each with a full docstring. `covariance_gaussian_real` passes an empty cube for `b_spectra = None`, which the wrapper reads as E modes only.
