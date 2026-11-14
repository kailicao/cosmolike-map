## Explanation

**Purpose.** The notebook (Armadillo) layer of the matrix assemblers: three C++ entry points that check Armadillo inputs, copy them into the row layout of [[cosmolike/covariances/assembly_cov.c]], call it, and copy the result back. They hold no mathematics of their own; the covariance README describes the boundary (`cosmolike/covariances/README.md`, lines 116–127), and the production layer, which borrows NumPy arrays instead of copying them, is [[cosmolike/covariances/matrix_interface_cov.cpp]].

**How it fits.**
- **Who calls it:** the notebook bindings of [[cosmolike/covariances/python_components_cov.cpp]] (`bind_covariance_wrappers`), which convert any NumPy array into an owning Armadillo copy (`notebook_input_cov`, [[cosmolike/covariances/notebook_bindings_cov.hpp]]) and register these functions on the project module under the names below. In the Roman project that module is `cosmolike_roman_real_interface`, through `bind_covariance` ([[cosmolike/covariances/generic_interface_cov.cpp]], called from [[roman_real/interface/interface.cpp]]); the notebook `EXAMPLE_EVALUATE_COVARIANCE.ipynb` uses them, per the covariance README.
- **What it calls:** [[cosmolike/covariances/assembly_cov.c#gaussian_matrix_cov|`gaussian_matrix_cov`]], [[cosmolike/covariances/assembly_cov.c#connected_matrix_cov|`connected_matrix_cov`]], `malloc2d` ([[cosmolike/basics.c]]), spdlog's `critical`.
- **Declared in:** [[cosmolike/covariances/covariance_wrapper_cov.hpp]].

| Python name | Wrapper | C function | Returns |
| --- | --- | --- | --- |
| `covariance_gaussian_real` | [[#cosmolike_interface::covariance_gaussian_real_cpp\|covariance_gaussian_real_cpp]] | [[cosmolike/covariances/assembly_cov.c#gaussian_matrix_cov\|gaussian_matrix_cov]] (`realspace = 1`) | the real-space Gaussian matrix, with pair-count pure noise and optional B modes |
| `covariance_gaussian_fourier` | [[#cosmolike_interface::covariance_gaussian_fourier_cpp\|covariance_gaussian_fourier_cpp]] | [[cosmolike/covariances/assembly_cov.c#gaussian_matrix_cov\|gaussian_matrix_cov]] (`realspace = 0`) | the Fourier-band Gaussian matrix, all noise in the harmonic sum |
| `covariance_project_connected` | [[#cosmolike_interface::covariance_project_connected_cpp\|covariance_project_connected_cpp]] | [[cosmolike/covariances/assembly_cov.c#connected_matrix_cov\|connected_matrix_cov]] | the connected matrix, dimensionless |

The method and its equations are on the page of [[cosmolike/covariances/assembly_cov.c]]. Two conventions are stated only here and in the header: Real-space spectra must already carry, on each source leg, the spin factor $\sqrt{(\ell-1)(\ell+2)/[\ell(\ell+1)]}$ that the Python `observed_spectra` applies (white noise never takes it), while Fourier bands average the core's $C_\ell$ directly; and noise is given in steradians, $1/n$ for density and $\sigma_e^2/n$ for shear with $n$ per steradian (the binding's comment; per component, as [[cosmolike/covariances/gaussian_cov.c]] requires).

**Design.** Every check prints through spdlog and ends the process (`exit(1)`): no C++ exceptions, "like the data-vector layer". Spectra arrive as `(ell, field, field)` cubes and operators as `(probe, bin, ell)`; the copies put $\ell$ (or the radial node) last and contiguous, as C sums it. The output is an Armadillo matrix (column-major), which CARMA exports to NumPy.

## Questions for the experts

1. **The noise symbol.** The binding's comment writes the shear noise as $\sigma_e^2/n$, while [[cosmolike/covariances/gaussian_cov.c]] requires the per-component dispersion $\sigma_\mathrm{comp}$, and the developers' working notes divide Roman's 0.035 by $\sqrt2$ for that convention (`references/covariance_interface_rollout.md`, "Survey adapters and physical scope"). Is $\sigma_e$ here always the per-component value, and could the comment say so? **Our reading (Nov 6, 2026, from the papers and code):** Yes: [[cosmolike/covariances/gaussian_cov.c]] takes the noise as $\sigma_\mathrm{component}^2/n$ (lines 56 and 506), so $\sigma_e$ here must be the per-component value; the comment should say so.
