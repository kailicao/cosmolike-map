## Explanation

**Purpose.** The production bindings of the individual covariance components: sixteen Python functions, each a thin check-and-call around one C routine of the covariance module (or a core reader), registered on the submodule `module.covariance`. Inputs are borrowed: Every array argument is `noconvert()`, so pybind11 accepts only C-contiguous float64 (`cov_array`) or int32 (`cov_int_array`) arrays, and C reads their rows in place through small vectors of row pointers. Each output is a new NumPy array. The notebook twins, with Armadillo copies, are in [cosmolike/covariances/components_wrapper_cov.cpp](components_wrapper_cov.cpp.md); the covariance README describes the two layers (`cosmolike/covariances/README.md`, [lines 91–127](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L91-L127), "Production interface and notebook wrappers").

**How it fits.**
- **Who calls it:** [`bind_covariance_production`](production_interface_cov.cpp.md#cosmolike_interfacebind_covariance_production) calls [`bind_production_components_cov`](#cosmolike_interfacebind_production_components_cov) on the submodule `covariance`; `bind_covariance` ([cosmolike/covariances/generic_interface_cov.cpp](generic_interface_cov.cpp.md)) calls that from the project's module, which for Roman is `cosmolike_roman_real_interface` ([roman_real/interface/interface.cpp](../../roman_real/interface/interface.cpp.md)). From Python, the shared survey assembly (the core's `cosmolike_notebook_utils/covariance/`, which this site does not map) calls `ci.covariance.…` when [roman_real/covariance/compute_covariance.py](../../roman_real/covariance/compute_covariance.py.md) selects the production backend.
- **What it calls:** the C routines in the table; `malloc_gslint_glfixed` ([cosmolike/basics.c](../basics.c.md)) and GSL for the quadrature rule; `p_lin_at_a`, `Pdelta_at_a` ([cosmolike/cosmo3D.c](../cosmo3D.c.md)).
- **Global state read:** `cosmology.lnPL`, `cosmology.lnP`, `cosmology.G` (tables set by `set_cosmology`), `like.halo_model[3]`, `limits.a_min`, `limits.halo_sigma_min`, `limits.halo_m`. Nothing is set; [`halo_moments_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L226-L825) and the power readers fill lazy core tables serially before their OpenMP loops.
- **Units:** the core's: distances in $`c/H_0`$, wavenumbers in $`(c/H_0)^{-1}`$, power in $`(c/H_0)^3`$, angles in radians, areas in steradians.

| Python name (`module.covariance.…`) | Function here | Core function | Returns |
| --- | --- | --- | --- |
| `covariance_integration_rule` | [covariance_integration_rule](#cosmolike_interfacecovariance_integration_rule) | GSL `gsl_integration_glfixed_point` | `[2, nquad]`: Gauss–Legendre nodes and weights on $`[-1,1]`$ |
| `covariance_mask_pair_area` | [covariance_mask_pair_area](#cosmolike_interfacecovariance_mask_pair_area) | [mask_pair_area_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/mask_cov.c#L98-L253) | `[nbin]` pair areas in $`\mathrm{sr}^2`$ |
| `covariance_ssc_mask_variance` | [covariance_ssc_mask_variance](#cosmolike_interfacecovariance_ssc_mask_variance) | [ssc_mask_variance_cov](ssc_cov.c.md#ssc_mask_variance_cov) | `[nnode]` $`\sigma_b^2(\chi)`$ in $`c/H_0`$ |
| `covariance_ssc_shell_response` | [covariance_ssc_shell_response](#cosmolike_interfacecovariance_ssc_shell_response) | [ssc_shell_response_cov](ssc_cov.c.md#ssc_shell_response_cov) | `[nrow, nnode]` $`\Phi(\chi)`$ in $`(c/H_0)^{-1}`$ |
| `covariance_halo_moments` | [covariance_halo_moments](#cosmolike_interfacecovariance_halo_moments) | [halo_moments_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L226-L825) | tuple (`i11 [na, nk]`, `moments [5, na, npair]` or `None`) |
| `covariance_power` | [covariance_power](#cosmolike_interfacecovariance_power) | [power_rows_cov](spectra_cov.c.md#power_rows_cov) (2D); [p_lin_at_a](../cosmo3D.c.md#p_lin_at_a) or [Pdelta_at_a](../cosmo3D.c.md#pdelta_at_a) (1D) | $`P(k,a)`$, the shape of `k` |
| `covariance_power_logk` | [covariance_power_logk](#cosmolike_interfacecovariance_power_logk) | [linear_power_logk_rows_cov](spectra_cov.c.md#linear_power_logk_rows_cov) | $`P_\mathrm{lin}`$ at $`k = 10^{\log_{10}k + s}`$ |
| `covariance_tree_averages` | [covariance_tree_averages](#cosmolike_interfacecovariance_tree_averages) | [tree_averages_cov](perturbation_cov.c.md#tree_averages_cov) | `[3, npair]`: $`\langle P\rangle`$, $`\langle B_\mathrm{tree}\rangle`$, $`\langle T_\mathrm{tree}\rangle`$ |
| `covariance_tree_averages_logk` | [covariance_tree_averages_logk](#cosmolike_interfacecovariance_tree_averages_logk) | [tree_averages_logk_cov](spectra_cov.c.md#tree_averages_logk_cov) | the same, with the power read block by block |
| `covariance_halo_trispectrum` | [covariance_halo_trispectrum](#cosmolike_interfacecovariance_halo_trispectrum) | [halo_trispectrum_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/non_gaussian_cov.c#L317-L532) | `[5, npoint]`: 1h, 2h(1+3), 2h(2+2), 3h, 4h, in $`(c/H_0)^9`$ |
| `covariance_halo_response` | [covariance_halo_response](#cosmolike_interfacecovariance_halo_response) | [halo_response_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/non_gaussian_cov.c#L92-L258) | `[2, npoint]`: $`P_\mathrm{halo}`$, $`\partial P/\partial\delta_b`$ |
| `covariance_project` | [covariance_project](#cosmolike_interfacecovariance_project) | [gaussian_project_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431) | `[nleft, nright]` |
| `covariance_gaussian_wick` | [covariance_gaussian_wick](#cosmolike_interfacecovariance_gaussian_wick) | [gaussian_wick_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L99-L168) | `[nell]` $`G(\ell)`$ |
| `covariance_realspace_operator` | [covariance_realspace_operator](#cosmolike_interfacecovariance_realspace_operator) | [realspace_operator_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/operators_cov.c#L163-L564) | `[4, nbin, ell_max+1]` |
| `covariance_bandpower_operator` | [covariance_bandpower_operator](#cosmolike_interfacecovariance_bandpower_operator) | [bandpower_operator_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/operators_cov.c#L598-L692) | `[nband, nell]` |
| `covariance_noise_pair` | [covariance_noise_pair](#cosmolike_interfacecovariance_noise_pair) | [gaussian_noise_pair_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622) | one number |

**The quantities,** as the comments state them (the method of each is on its C file's page):

- *Projection:* $`\mathrm{out}_{ij} = \sum_n L_{in}\,w_n\,R_{jn}`$, over multipoles for the Gaussian term or radial shells for SSC.
- *Wick pairing:* $`G(\ell) = [(C_{AC}+N_{AC})(C_{BD}+N_{BD}) + (C_{AD}+N_{AD})(C_{BC}+N_{BC})]/[(2\ell+1)f_\mathrm{sky}]`$, Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. A2) with $`\Delta l = 1`$, the noise–noise product optional; noise $`1/n`$ or $`\sigma_\mathrm{comp}^2/n`$, $`n`$ per steradian.
- *Real-space operators:* $`X_\mathrm{bin} = \sum_\ell K_{p,\mathrm{bin}}(\ell)\,C_\ell`$, each row holding $`(2\ell+1)/4\pi`$ and the bin average, for $`\xi_+`$, $`\xi_-`$, $`\gamma_t`$, $`w`$ ($`p = 0..3`$); spin rows are zero below $`\ell = 2`$, and act on unit-normalized observed-shear spectra.
- *Band operators:* weight $`(2\ell+1)/N_\mathrm{band}`$ inside the band, $`N_\mathrm{band} = \sum_\mathrm{band}(2\ell+1)`$.
- *Pair area:* $`A_\mathrm{pair} = 8\pi^2\,\Delta x \sum_L C^W_L\,K_{\mathrm{bin},L}`$ with $`\Delta x = \cos\theta_\mathrm{lo} - \cos\theta_\mathrm{hi}`$, $`C^W_L`$ the raw mask power, and $`K`$ the $`w`$ operator.
- *Background variance:* $`\sigma_b^2(\chi) = \sum_L (2L+1)\,C^W_L\,P_\mathrm{lin}\!\left((L+\tfrac12)/f_K, a\right)/(\Omega_\mathrm{s}^2 f_K^2)`$, in units of length: the mask-weighted, long-mode Limber counterpart of Krause & Eifler (2017, Eq. A8), with the $`d\chi`$ weight applied later.
- *Shell response:* $`\Phi(\chi) = W_AW_B\,D\!\left((\ell+\tfrac12)/f_K,\chi\right)/f_K^2 - (U_A+U_B)\,C_{AB}(\ell)`$, with $`D = \partial P/\partial\delta_b`$ and $`U`$ the catalog-mean response (the second term is Krause & Eifler 2017, Eq. A12, in this form); SSC is $`\sum_n \Delta\chi\,\sigma_b^2\,\Phi_i\Phi_j`$.
- *Halo moments:* $`I^\beta_\mu = \int d\ln M\,\frac{dn}{d\ln M}\,b_\beta\,(M/\rho_{cb})^\mu \prod_i u(k_i\vert M)`$, $`b_0 = 1`$, $`b_1`$ the linear halo bias, named with $`\beta`$ first (`I11`, `I02`, `I12`, `I13`, `I04`); $`I_{11}`$ is completed below the lowest mass edge so that $`I_{11}(k\to0) = 1`$.
- *Halo response:* $`P_\mathrm{halo} = I_{11}^2P_\mathrm{lin} + I_{02}`$, $`D_\mathrm{halo} = (g - d\cdot\mathrm{slope})\,I_{11}^2P_\mathrm{lin} + I_{12}`$, and $`D = (D_\mathrm{halo}/P_\mathrm{halo})\,P_\mathrm{target}`$ when `fractional`; the coefficients $`g`$, $`d`$, and the slope come from Python (compare Krause & Eifler 2017, Eq. A11, with $`68/21`$ and $`1/2`$ on $`d\ln k^3P_\mathrm{lin}/d\ln k`$; see [cosmolike/covariances/non_gaussian_cov.c](non_gaussian_cov.c.md), question 1).

**Design.** Every check prints through spdlog and ends the process (`exit(1)`): "No C++ exceptions". The helpers [`finite_cov`](#cosmolike_interfacefinite_cov), [`vector_cov`](#cosmolike_interfacevector_cov), [`matrix_cov`](#cosmolike_interfacematrix_cov), [`quadrature_cov`](#cosmolike_interfacequadrature_cov), [`angles_cov`](#cosmolike_interfaceangles_cov), and [`raw_mask_cov`](#cosmolike_interfaceraw_mask_cov) hold the shared checks; [`input_rows_cov`](#cosmolike_interfaceinput_rows_cov) and [`output_rows_cov`](#cosmolike_interfaceoutput_rows_cov) build the row pointers. The bindings open no OpenMP region and call no BLAS; each C routine spreads its own loop.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **The one-dimensional power path.** Call `covariance_power` and `covariance_power_vector_cpp` with the same 1D `k`; they should agree bit for bit. **Run (Dec 3, 2026), with the C:** At DC1's cosmology, on 400 wavenumbers from $`10^{-4}`$ to $`50\,h/\mathrm{Mpc}`$ at $`a = 0.3`$, 0.6, and 0.95, linear and nonlinear, `covariance_power` and `covariance_power_vector_cpp` give the same bytes, and so does the 2D path on the same $`k`$ as one row. The translation gave the same on Nov 20, 2026, at the same three scale factors.
2. **The raw-mask tolerance** ($`10^{-8}`$). Compute `area_sr` and $`C^W_0`$ from the Roman mask at two HEALPix resolutions; the check should pass at both.

## Bugs, by priority

1. **(d)** **Suspected.** **Another function's name in error messages.** [`raw_mask_cov`](#cosmolike_interfaceraw_mask_cov), used by the mask pair area and the SSC mask variance, reports its errors as `covariance_noise_pair`; the shared helpers report their own names rather than the binding that called them. **A possible fix:** Pass the caller's name to `raw_mask_cov` (and to the other helpers) and print it.

The comment of `covariance_halo_response` that describes an exception is gathered, with the others in the covariance bindings, in one entry on [cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md) (suspected bug 1).

### cosmolike_interface::finite_cov

Stops if any element is NaN or infinite.

### cosmolike_interface::vector_cov

A nonempty, finite 1D array.

### cosmolike_interface::matrix_cov

A finite 2D array with at least one row and one column.

### cosmolike_interface::input_rows_cov

The address of each row of a C-contiguous 2D array, for C routines taking `const double* const*`; no values are copied.

### cosmolike_interface::output_rows_cov

The same for an output array.

### cosmolike_interface::quadrature_cov

Accepts only the Gauss–Legendre sizes that GSL tabulates (64, 96, 128, 256, …, 8192).

### cosmolike_interface::angles_cov

At least two finite angle edges inside $`[0,\pi]`$, strictly increasing.

### cosmolike_interface::covariance_integration_rule

The `nquad`-point Gauss–Legendre nodes (row 0) and weights (row 1) on $`[-1,1]`$, the same rule the C kernels use, for Python to map onto its panels.

### cosmolike_interface::covariance_project

Checks shapes and calls `gaussian_project_cov` with a scratch array allocated here.

### cosmolike_interface::covariance_gaussian_wick

Checks four pairings, `ell_min` $`\ge 0`$, and $`0 \lt{} f_\mathrm{sky} \le 1`$, and returns $`G(\ell)`$ at `nell` consecutive multipoles.

### cosmolike_interface::covariance_realspace_operator

Checks edges, `nquad`, and `ell_max` $`\ge 2`$; C fills `[4*nbin, ell_max+1]` rows, reshaped on return to `[4, nbin, ell_max+1]`. The operator reads no cosmology, so it can be kept across cosmologies.

### cosmolike_interface::covariance_bandpower_operator

Checks that every band (inclusive `first`, `last`) is nonempty and lies on the grid `ell_min..ell_min+nell-1`.

### cosmolike_interface::covariance_noise_pair

Checks probe IDs in 0..3, four nonnegative catalog IDs, two nonnegative noise powers, and a positive pair area, then returns the pure-noise covariance of [`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622).

### cosmolike_interface::raw_mask_cov

Checks that a mask power spectrum is "raw": finite, nonnegative, with $`C^W_0 = \Omega_\mathrm{s}^2/4\pi`$ to $`10^{-8}`$, and $`0 \lt{} \Omega_\mathrm{s} \le 4\pi`$; this keeps a normalized mask from being read as raw.

### cosmolike_interface::covariance_mask_pair_area

Checks edges, the raw mask, and the `[nbin, nmask]` operator of $`w`$, and returns $`A_\mathrm{pair}`$ per bin; C stops if an area is not positive.

### cosmolike_interface::covariance_ssc_mask_variance

Checks the raw mask, positive distances, and `power [nnode, nmask]` $`= P_\mathrm{lin}((L+\frac12)/f_K, a)`$, and returns $`\sigma_b^2`$ per node.

### cosmolike_interface::covariance_ssc_shell_response

Checks shapes and positive distances, and returns $`\Phi`$ for each row (one observable at one multipole) and node, without the $`d\chi`$ weight.

### cosmolike_interface::covariance_halo_moments

Checks the inputs, that the power and growth tables exist, and that profiles are NFW (`like.halo_model[3]`), $`a`$ in $`[`$`limits.a_min`$`,1)`$, $`k\ge0`$, and mass edges increasing inside $`[\ln`$ `limits.halo_sigma_min`$`, \ln`$ `limits.halo_m[RANGE_MAX]`$`]`$. Returns $`I_{11}`$ and, if `pair_moments`, the five pair roles $`I_{02}(K,Q)`$, $`I_{12}(K,Q)`$, $`I_{13}(K,Q,Q)`$, $`I_{13}(K,K,Q)`$, $`I_{04}(K,K,Q,Q)`$ in $`(c/H_0)^{3,3,6,6,9}`$, over upper-triangle pairs of $`k`$. The comment says the default eleven four-decade panels from $`10^{-40}`$ to $`10^4\,M_\odot/h`$ switch on the C routine's Wynn extrapolation of $`I_{11}`$ ([`halo_wynn_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L71-L116)); other layouts are finite sums.

### cosmolike_interface::covariance_power

$`P(k,a)`$ at one scale factor: linear (`p_lin`) or the run-mode nonlinear `Pdelta`. A 2D `k` goes through `power_rows_cov` in parallel rows; a 1D `k` through the serial core reader (Tests to run, 1).

### cosmolike_interface::covariance_power_logk

Linear power at $`k = 10^{\log_{10}k + s}`$, with the shell's shift $`s = -\log_{10}f_K`$; not bitwise the physical-$`k`$ reader (the comment, citing [cosmolike/covariances/spectra_cov.h](spectra_cov.h.md)).

### cosmolike_interface::covariance_tree_averages

Planar angular averages, with measure $`d\theta/\pi`$, of the tree-level $`P`$, $`B`$, and $`T`$ over the angle between $`\mathbf k`$ and $`\mathbf q`$. Checks matching shapes, $`K, Q \gt{} 0`$, `corner` $`= 1+\cos\theta`$ in $`(0,2]`$ (excluding $`\theta = \pi`$, where $`\vert\mathbf k+\mathbf q\vert`$ can vanish) and positive weights summing to one within $`10^{-10}`$.

### cosmolike_interface::covariance_tree_averages_logk

The same averages with the power $`P(\vert\mathbf k+\mathbf q\vert)`$ read in the log domain block by block, so the full `[npair, nangle]` table never exists; the comment says it gives "bit-for-bit the same numbers as `covariance_power_logk` followed by `covariance_tree_averages`".

### cosmolike_interface::covariance_halo_trispectrum

Checks the row counts (2, 2, 5, 3) and a common point count, and returns the five halo-model trispectrum terms separately, signs kept. The `I02` row of `moments` is not used.

### cosmolike_interface::covariance_halo_response

Checks six input rows, finite coefficients, and $`P_\mathrm{halo} \gt{} 0`$ at every point, then returns $`P_\mathrm{halo}`$ and $`D`$ (equations above).

### cosmolike_interface::bind_production_components_cov

Registers the sixteen functions with their docstrings and `noconvert()` array arguments.
