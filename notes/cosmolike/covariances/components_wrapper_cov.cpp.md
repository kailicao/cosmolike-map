## Explanation

**Purpose.** The notebook (Armadillo) layer of the covariance components: one `*_cpp` wrapper for each production binding of [cosmolike/covariances/components_interface_cov.cpp](components_interface_cov.cpp.md), plus the notebook's spectrum builder, [`covariance_limber_spectra_cpp`](#cosmolike_interfacecovariance_limber_spectra_cpp), which computes every Limber cross-spectrum of the lens and source fields for the Gaussian covariance. Each wrapper checks its Armadillo inputs, copies them into padded C workspaces (`malloc2d`, `malloc3d`) with contiguous rows, calls the same C routine as the production layer, and copies the result back into an Armadillo object that CARMA exports to NumPy. The pipeline is drawn in the file's header comment; the covariance README describes it (`cosmolike/covariances/README.md`, [lines 116–127](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L116-L127), "Production interface and notebook wrappers").

**How it fits.**
- **Who calls it:** the notebook bindings of [cosmolike/covariances/python_components_cov.cpp](python_components_cov.cpp.md) (`bind_covariance_components`), which copy each NumPy argument with `notebook_input_cov` ([cosmolike/covariances/notebook_bindings_cov.hpp](notebook_bindings_cov.hpp.md)), and, for the spectra, `bind_covariance` in [cosmolike/covariances/generic_interface_cov.cpp](generic_interface_cov.cpp.md), which registers them as `covariance_limber_spectra` and its preferred alias `covariance_spectra`. They are registered on the project's module itself (not on its `covariance` submodule), under the same names as the production functions; in the Roman project, `cosmolike_roman_real_interface` ([roman_real/interface/interface.cpp](../../roman_real/interface/interface.cpp.md)). The covariance README names `EXAMPLE_EVALUATE_COVARIANCE.ipynb` as their user.
- **What it calls:** the C routines listed for each production twin on [cosmolike/covariances/components_interface_cov.cpp](components_interface_cov.cpp.md); for the spectra, [`radial_inputs_cov`](spectra_cov.c.md#radial_inputs_cov), [`limber_spectra_cov`](spectra_cov.c.md#limber_spectra_cov), [`free_radial_cov`](spectra_cov.c.md#free_radial_cov), [`tatt_spectra_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/ia_cov.c#L95-L392), and [`apply_nonlimber_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L490-L535).
- **Global state read:** `cosmology.chi`, `cosmology.G`, `cosmology.lnPL`, `cosmology.lnP`, `cosmology.Omega_nu`, `redshift.clustering_nbin`, `redshift.shear_nbin`, `nuisance.IA_MODEL`, and those of the production twins. Nothing is set; lazy core tables are filled.
- **Declared in:** [cosmolike/covariances/covariance_wrapper_cov.hpp](covariance_wrapper_cov.hpp.md).

| Python name | Wrapper | Production twin |
| --- | --- | --- |
| `covariance_limber_spectra`, `covariance_spectra` | [covariance_limber_spectra_cpp](#cosmolike_interfacecovariance_limber_spectra_cpp) | `covariance_limber_spectra` ([production_interface_cov.cpp](production_interface_cov.cpp.md#cosmolike_interfacecovariance_limber_spectra)) |
| `covariance_integration_rule` | [covariance_integration_rule_cpp](#cosmolike_interfacecovariance_integration_rule_cpp) | [covariance_integration_rule](components_interface_cov.cpp.md#cosmolike_interfacecovariance_integration_rule) |
| `covariance_project` | [covariance_project_cpp](#cosmolike_interfacecovariance_project_cpp) | [covariance_project](components_interface_cov.cpp.md#cosmolike_interfacecovariance_project) |
| `covariance_gaussian_wick` | [covariance_gaussian_wick_cpp](#cosmolike_interfacecovariance_gaussian_wick_cpp) | [covariance_gaussian_wick](components_interface_cov.cpp.md#cosmolike_interfacecovariance_gaussian_wick) |
| `covariance_realspace_operator` | [covariance_realspace_operator_cpp](#cosmolike_interfacecovariance_realspace_operator_cpp) | [covariance_realspace_operator](components_interface_cov.cpp.md#cosmolike_interfacecovariance_realspace_operator) |
| `covariance_bandpower_operator` | [covariance_bandpower_operator_cpp](#cosmolike_interfacecovariance_bandpower_operator_cpp) | [covariance_bandpower_operator](components_interface_cov.cpp.md#cosmolike_interfacecovariance_bandpower_operator) |
| `covariance_noise_pair` | [covariance_noise_pair_cpp](#cosmolike_interfacecovariance_noise_pair_cpp) | [covariance_noise_pair](components_interface_cov.cpp.md#cosmolike_interfacecovariance_noise_pair) |
| `covariance_mask_pair_area` | [covariance_mask_pair_area_cpp](#cosmolike_interfacecovariance_mask_pair_area_cpp) | [covariance_mask_pair_area](components_interface_cov.cpp.md#cosmolike_interfacecovariance_mask_pair_area) |
| `covariance_ssc_mask_variance` | [covariance_ssc_mask_variance_cpp](#cosmolike_interfacecovariance_ssc_mask_variance_cpp) | [covariance_ssc_mask_variance](components_interface_cov.cpp.md#cosmolike_interfacecovariance_ssc_mask_variance) |
| `covariance_ssc_shell_response` | [covariance_ssc_shell_response_cpp](#cosmolike_interfacecovariance_ssc_shell_response_cpp) | [covariance_ssc_shell_response](components_interface_cov.cpp.md#cosmolike_interfacecovariance_ssc_shell_response) |
| `covariance_halo_moments` | [covariance_halo_moments_cpp](#cosmolike_interfacecovariance_halo_moments_cpp) | [covariance_halo_moments](components_interface_cov.cpp.md#cosmolike_interfacecovariance_halo_moments) |
| `covariance_power` | [covariance_power_cpp](#cosmolike_interfacecovariance_power_cpp) (2D); [covariance_power_vector_cpp](#cosmolike_interfacecovariance_power_vector_cpp) (1D) | [covariance_power](components_interface_cov.cpp.md#cosmolike_interfacecovariance_power) |
| `covariance_power_logk` | [covariance_power_logk_cpp](#cosmolike_interfacecovariance_power_logk_cpp) | [covariance_power_logk](components_interface_cov.cpp.md#cosmolike_interfacecovariance_power_logk) |
| `covariance_tree_averages` | [covariance_tree_averages_cpp](#cosmolike_interfacecovariance_tree_averages_cpp) | [covariance_tree_averages](components_interface_cov.cpp.md#cosmolike_interfacecovariance_tree_averages) |
| `covariance_tree_averages_logk` | [covariance_tree_averages_logk_cpp](#cosmolike_interfacecovariance_tree_averages_logk_cpp) | [covariance_tree_averages_logk](components_interface_cov.cpp.md#cosmolike_interfacecovariance_tree_averages_logk) |
| `covariance_halo_trispectrum` | [covariance_halo_trispectrum_cpp](#cosmolike_interfacecovariance_halo_trispectrum_cpp) | [covariance_halo_trispectrum](components_interface_cov.cpp.md#cosmolike_interfacecovariance_halo_trispectrum) |
| `covariance_halo_response` | [covariance_halo_response_cpp](#cosmolike_interfacecovariance_halo_response_cpp) | [covariance_halo_response](components_interface_cov.cpp.md#cosmolike_interfacecovariance_halo_response) |

The quantities and their equations are listed on the production page; the checks are the same, with Armadillo shapes in place of NumPy's.

**The spectra.** For every pair of fields (the lens samples, then the source samples), on one Gauss–Legendre rule of `nquad` nodes per scale-factor panel `a_edges`,

```math
C_{AB}(\ell) = \int d\chi\,\frac{W_A(\chi)\,W_B(\chi)}{f_K^2(\chi)}\,P\!\left(\frac{\ell+1/2}{f_K(\chi)}, a(\chi)\right),
```

with $`P`$ the linear $`P_\mathrm{lin}`$ (`linear`) or the run-mode nonlinear $`P_\mathrm{NL}`$, in the core's $`C_\ell`$ convention, without noise: Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 4) with $`\chi \to f_K`$ and $`l/\chi \to (\ell+1/2)/f_K`$, for every catalog pair, also pairs not in the data vector (the Wick pairings need them). Options: `include_rsd` adds one RSD window to each lens; `include_ia` adds the signed NLA window, or for TATT its further E terms (in place) and the B spectra (`b_spectra`, nonzero only for source pairs); `nonlimber_lmax` $`\gt{}0`$ adds the exact-minus-matched linear non-Limber correction (Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F)) to every row with a lens field at integer $`\ell = 2..`$ `nonlimber_lmax`. The dict also returns the radial geometry `[4, nnode]` ($`a`$, $`\chi`$, $`f_K`$, the $`d\chi`$ weight) and windows `[3, nfield, nnode]` (density, lensing/magnification, signed NLA), so that Python can audit the integration inputs.

**Design.** Checks print through spdlog and end the process (`exit(1)`), before any allocation. The C routines run their own OpenMP loops; results are copied by physical index, so returned arrays keep their axes and are exactly symmetric where C computes one triangle. CARMA moves the storage of each local Armadillo result into the NumPy array without copying.

## Questions for the experts

1. **Non-Limber and RSD.** [`covariance_limber_spectra_cpp`](#cosmolike_interfacecovariance_limber_spectra_cpp) refuses `nonlimber_lmax > 0` with `include_rsd` ("The non-Limber transfers have no RSD term"). The restriction follows from the code: It corrects through [`apply_nonlimber_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L490-L535), whose `nonlimber_spectra_cov` passes no RSD rows to `nonlimber_pairs_cov`; the Kaiser term exists only on the cluster path ([`covariance_cluster_nonlimber_cpp`](cluster_wrapper_cov.cpp.md#cosmolike_interfacecovariance_cluster_nonlimber_cpp)). Is a galaxy correction with RSD planned, given that `include_rsd` is true by default?

## Tests to run

1. **The one-dimensional power path:** the test of [cosmolike/covariances/components_interface_cov.cpp](components_interface_cov.cpp.md).

## Bugs, by priority

1. **(d)** **Suspected.** **Other functions' names in error messages.** The shared helpers [`vector_cov`](#cosmolike_interfacevector_cov), [`matrix_cov`](#cosmolike_interfacematrix_cov), [`quadrature_cov`](#cosmolike_interfacequadrature_cov), and [`angles_cov`](#cosmolike_interfaceangles_cov) report every error as `covariance_limber_spectra_cpp`, whichever wrapper called them, and [`raw_mask_cov`](#cosmolike_interfaceraw_mask_cov) reports `covariance_noise_pair_cpp` for the mask pair area and the SSC variance. **A possible fix:** Pass the caller's name to the helpers.

The comment of `covariance_limber_spectra_cpp` that describes an exception is gathered, with the others in the covariance bindings, in one entry on [cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md) (suspected bug 1).

### cosmolike_interface::covariance_limber_spectra_cpp

The spectrum builder (above). Checks, before any allocation: at least one $`\ell`$ and two edges; `nwindow` $`\ge 2`$; the cosmology tables and both samples initialized; an IA model of NLA or TATT when `include_ia`; finite $`\ell \ge 1`$ (the shear spin factor $`\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}`$ is real only there); edges strictly increasing inside $`(0,1)`$; a tabulated `nquad`; `nonlimber_lmax` 0 or $`\ge 2`$, `nonlimber_nchi` $`=2^n+1\ge65`$ (tested by the bit trick $`m\,\&\,(m-1) = 0`$ for $`m`$ = `nonlimber_nchi` $`-1`$), `nonlimber_chi_min` $`\gt{}0`$; with the non-Limber correction, no RSD, massless neutrinos (`cosmology.Omega_nu = 0`, since the separable field $`D(a)\,\delta(k,1)`$ misses scale-dependent growth), and integer $`\ell`$ below the cutoff (C reads the entry `(int) ell - 2`); and no RSD with TATT. A curved cosmology is stopped by `radial_inputs_cov` itself. C returns one row per unordered field pair in $`i`$-major order; both triangles of the cube receive the same number.

### cosmolike_interface::vector_cov

A nonempty, finite column.

### cosmolike_interface::matrix_cov

A nonempty, finite matrix.

### cosmolike_interface::quadrature_cov

The tabulated Gauss–Legendre sizes (64, 96, 128, 256, …, 8192).

### cosmolike_interface::angles_cov

At least two angle edges inside $`[0,\pi]`$, strictly increasing.

### cosmolike_interface::covariance_integration_rule_cpp

Gauss–Legendre nodes and weights on $`[-1,1]`$, `[2, nquad]`.

### cosmolike_interface::covariance_project_cpp

$`\sum_n L_{in}w_nR_{jn}`$ through `gaussian_project_cov`.

### cosmolike_interface::covariance_gaussian_wick_cpp

$`G(\ell)`$ of one $`AB`$, $`CD`$ block through `gaussian_wick_cov`.

### cosmolike_interface::covariance_realspace_operator_cpp

The `[4, nbin, ell_max+1]` real-space operators through `realspace_operator_cov`.

### cosmolike_interface::covariance_bandpower_operator_cpp

The `[nband, nell]` band weights through `bandpower_operator_cov`.

### cosmolike_interface::covariance_noise_pair_cpp

One pure-noise entry through `gaussian_noise_pair_cov`.

### cosmolike_interface::raw_mask_cov

The raw-mask convention $`C^W_0 = \Omega_\mathrm{s}^2/4\pi`$, as in production.

### cosmolike_interface::covariance_mask_pair_area_cpp

Pair areas per angular bin through `mask_pair_area_cov`.

### cosmolike_interface::covariance_ssc_mask_variance_cpp

$`\sigma_b^2(\chi)`$ through `ssc_mask_variance_cov`.

### cosmolike_interface::covariance_ssc_shell_response_cpp

$`\Phi(\chi)`$ through `ssc_shell_response_cov`.

### cosmolike_interface::covariance_halo_moments_cpp

$`I_{11}`$ and the five pair moments through `halo_moments_cov`; returns a tuple with `None` when `pair_moments` is false.

### cosmolike_interface::covariance_power_cpp

$`P(k,a)`$ for a matrix of $`k`$ through `power_rows_cov`, rows in parallel.

### cosmolike_interface::covariance_power_vector_cpp

A $`k`$ vector as a one-row matrix through `covariance_power_cpp`; unlike the production path, it does not use the serial core readers.

### cosmolike_interface::covariance_power_logk_cpp

Linear power at $`k = 10^{\log_{10}k + s}`$ through `linear_power_logk_rows_cov`.

### cosmolike_interface::covariance_tree_averages_logk_cpp

The tree-level angular averages with the power read in the log domain, through `tree_averages_logk_cov`.

### cosmolike_interface::covariance_tree_averages_cpp

The tree-level angular averages $`\langle P\rangle`$, $`\langle B\rangle`$, $`\langle T\rangle`$ through `tree_averages_cov`.

### cosmolike_interface::covariance_halo_trispectrum_cpp

The five halo trispectrum terms through `halo_trispectrum_cov`.

### cosmolike_interface::covariance_halo_response_cpp

$`P_\mathrm{halo}`$ and its response $`D`$ through `halo_response_cov`, after checking $`P_\mathrm{halo} \gt{} 0`$ at every point.
