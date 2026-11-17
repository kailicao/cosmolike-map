## Explanation

**Purpose.** This file registers the notebook (Armadillo) bindings of the covariance components and matrix assemblers on a project's Python module itself, beside the production functions of the same names in its `covariance` submodule. Every binding is a lambda with three steps: [`notebook_input_cov`](notebook_bindings_cov.hpp.md#cosmolike_interfacenotebook_input_cov) checks each array's rank and copies it into an owning `arma::Col`, `arma::Mat`, or `arma::Cube` (float64 for values, int32 for IDs), so C-order, Fortran-order, sliced, and read-only arrays are all accepted and never modified; the `*_cpp` wrapper checks shapes and domains and calls C; CARMA exports the result as a NumPy array that owns its memory through a capsule (the code's comment).

**How it fits.**
- **Who calls it:** [`bind_covariance`](generic_interface_cov.cpp.md#cosmolike_interfacebind_covariance), after [`bind_covariance_production`](production_interface_cov.cpp.md#cosmolike_interfacebind_covariance_production). The notebook spectrum builder `covariance_limber_spectra` is registered in [cosmolike/covariances/generic_interface_cov.cpp](generic_interface_cov.cpp.md), not here. From Python, the shared survey assembly and the covariance notebook use these names when no production backend is given (the README: `EXAMPLE_EVALUATE_COVARIANCE.ipynb`).
- **What it calls:** the wrappers of [cosmolike/covariances/components_wrapper_cov.cpp](components_wrapper_cov.cpp.md) and [cosmolike/covariances/covariance_wrapper_cov.cpp](covariance_wrapper_cov.cpp.md) (declared in [cosmolike/covariances/covariance_wrapper_cov.hpp](covariance_wrapper_cov.hpp.md)), which call the C routines.
- **Output:** NumPy arrays in Armadillo's column-major order with Armadillo's shape; a vector comes back 1D (the lambdas reshape CARMA's $`[n,1]`$ to $`[n]`$). The comment warns that the C-order production functions need `np.ascontiguousarray` of a 2D or 3D result.

**Components** ([`bind_covariance_components`](#cosmolike_interfacebind_covariance_components)):

| Python name | Wrapper called | Returns (shapes as the comments give them) |
| --- | --- | --- |
| `covariance_integration_rule` | [`covariance_integration_rule_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_integration_rule_cpp) | Gauss–Legendre nodes and weights on $`[-1,1]`$, $`[2,n_\mathrm{quad}]`$ |
| `covariance_mask_pair_area` | [`covariance_mask_pair_area_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_mask_pair_area_cpp) | ordered-pair area per angular bin, $`\mathrm{sr}^2`$, from a raw mask spectrum and the $`w`$ operator rows |
| `covariance_ssc_mask_variance` | [`covariance_ssc_mask_variance_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_ssc_mask_variance_cpp) | $`\sigma_b^2(\chi)`$ per node, in $`c/H_0`$ ([cosmolike/covariances/ssc_cov.c](ssc_cov.c.md)) |
| `covariance_ssc_shell_response` | [`covariance_ssc_shell_response_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_ssc_shell_response_cpp) | the shell response $`\Phi`$, $`[n_\mathrm{row},n_\mathrm{node}]`$ |
| `covariance_halo_moments` | [`covariance_halo_moments_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_halo_moments_cpp) | tuple ($`I_{11}`$ $`[n_a,n_k]`$, moments $`[5,n_a,n_k(n_k+1)/2]`$ or None); `pair_moments` = True |
| `covariance_power` | [`covariance_power_vector_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_power_vector_cpp) (1D $`k`$); [`covariance_power_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_power_cpp) (2D $`k`$) | $`P(k,a)`$ with the shape of $`k`$; `linear` = True |
| `covariance_power_logk` | [`covariance_power_logk_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_power_logk_cpp) | linear $`P`$ at $`10^{\log_{10}k+\mathrm{shift}}`$ |
| `covariance_tree_averages_logk` | [`covariance_tree_averages_logk_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_tree_averages_logk_cpp) | $`\langle P\rangle`$, $`\langle B\rangle`$, $`\langle T\rangle`$, $`[3,n_\mathrm{pair}]`$, from the log table ([`tree_averages_logk_cov`](spectra_cov.c.md#tree_averages_logk_cov)) |
| `covariance_tree_averages` | [`covariance_tree_averages_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_tree_averages_cpp) | the same from supplied $`P_s`$ ([cosmolike/covariances/perturbation_cov.c](perturbation_cov.c.md)) |
| `covariance_halo_trispectrum` | [`covariance_halo_trispectrum_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_halo_trispectrum_cpp) | five halo terms (1h, 2h(13), 2h(22), 3h, 4h), $`[5,n_\mathrm{point}]`$ |
| `covariance_halo_response` | [`covariance_halo_response_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_halo_response_cpp) | $`P_\mathrm{halo}`$ and $`\partial P/\partial\delta_b`$, $`[2,n_\mathrm{point}]`$; `fractional` = True |
| `covariance_project` | [`covariance_project_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_project_cpp) | $`\sum_p L_{ip}w_pR_{jp}`$, $`[n_\mathrm{left},n_\mathrm{right}]`$ ([`gaussian_project_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431)) |
| `covariance_gaussian_wick` | [`covariance_gaussian_wick_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_gaussian_wick_cpp) | $`G_{AB,CD}(\ell)`$ on consecutive $`\ell`$; `include_noise_noise` = False |
| `covariance_realspace_operator` | [`covariance_realspace_operator_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_realspace_operator_cpp) | $`[4,n_\mathrm{bin},\ell_\mathrm{max}+1]`$ bin-averaged $`\xi_+`$, $`\xi_-`$, $`\gamma_t`$, $`w`$ kernels ([cosmolike/covariances/operators_cov.c](operators_cov.c.md)) |
| `covariance_bandpower_operator` | [`covariance_bandpower_operator_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_bandpower_operator_cpp) | band weights $`[n_\mathrm{band},n_\ell]`$, inclusive bounds |
| `covariance_noise_pair` | [`covariance_noise_pair_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_noise_pair_cpp) | one pure-noise entry for a pair area (a Python float) |

**Matrix assemblers** ([`bind_covariance_wrappers`](#cosmolike_interfacebind_covariance_wrappers)):

| Python name | Wrapper called | Returns |
| --- | --- | --- |
| `covariance_project_connected` | [`covariance_project_connected_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L290-L358) | symmetric connected matrix $`[n_\mathrm{obs}n_\mathrm{bin}]^2`$ from $`W_AW_B`$, a projected matter trispectrum, and the measure $`d\chi/(\Omega f_K^6)`$ |
| `covariance_gaussian_real` | [`covariance_gaussian_real_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L229-L242) | real-space Gaussian matrix, pure noise added analytically from pair areas; optional TATT `b_spectra` (None for E only) |
| `covariance_gaussian_fourier` | [`covariance_gaussian_fourier_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L244-L266) | band-power Gaussian matrix, pure noise inside the Wick sum |

The docstrings of the three assemblers (shown by Python's `help()`) state their conventions: `spectra[ell,field,field]` in the observed-shear convention, `noise[field]` as $`1/n`$ or $`\sigma_e^2/n`$ per steradian, every crossed field pair required, an $`f_\mathrm{sky}`$ Gaussian without cut-sky mode coupling.

## Questions for the experts

1. **The noise symbol.** The comment above `covariance_gaussian_real` writes the shape noise as $`\sigma_e^2/n`$, while [cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md) requires the per-component $`\sigma_\mathrm{comp}^2/n`$ and warns that $`\sigma_e^2=2\sigma_\mathrm{comp}^2`$ in some papers. Which does the comment mean? If $`\sigma_\mathrm{comp}`$, the comment should say so. **Our reading (Nov 6, 2026, from the papers and code):** The per-component dispersion: [cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md) requires $`\sigma_\mathrm{comp}^2/n`$, so the comment should say $`\sigma_\mathrm{comp}`$ (as for [cosmolike/covariances/covariance_wrapper_cov.cpp](covariance_wrapper_cov.cpp.md), question 1).
2. **Observed-shear spectra.** The `covariance_gaussian_real` docstring asks for spectra "in the observed-shear convention", while `covariance_limber_spectra` returns the core's convention (see [cosmolike/covariances/operators_cov.c](operators_cov.c.md), question 1). Is the conversion done in the shared Python assembly between the two calls? **Our reading (Nov 6, 2026, from the papers and code):** Yes: The shared Python assembly applies the source factor between the two calls, `cosmolike_notebook_utils/covariance/survey.py`, lines [122](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/survey.py#L122) and [617](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/survey.py#L617) (see [cosmolike/covariances/operators_cov.c](operators_cov.c.md), question 1).

### cosmolike_interface::bind_covariance_components

Registers the sixteen component bindings of the first table. `covariance_power` dispatches on the rank of `k`, returning a 1D array for a vector and a matrix otherwise.

### cosmolike_interface::bind_covariance_wrappers

Registers the three matrix assemblers of the second table, each with a full docstring. `covariance_gaussian_real` passes an empty cube for `b_spectra = None`, which the wrapper reads as E modes only.
