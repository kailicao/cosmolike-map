## Explanation

**Purpose.** This file is the production layer's binding of the two matrix assemblers of the covariance: the complete Gaussian matrix, in real space or in Fourier bands, and the connected (cNG) matrix from an angularly projected trispectrum. Its functions check the NumPy arrays, borrow their memory, and call the shared C assemblers of [cosmolike/covariances/assembly_cov.c](assembly_cov.c.md); the matrices come back as new NumPy arrays owned by Python. The notebook layer's counterpart, with Armadillo copies, is [cosmolike/covariances/covariance_wrapper_cov.cpp](covariance_wrapper_cov.cpp.md).

**How it fits.**
- **Who calls it:** [`bind_production_matrices_cov`](#cosmolike_interfacebind_production_matrices_cov) is called by [`bind_covariance_production`](production_interface_cov.cpp.md#cosmolike_interfacebind_covariance_production), which registers it on the submodule `covariance` of the project module (in the Roman project, `cosmolike_roman_real_interface.covariance`, through [cosmolike/covariances/generic_interface_cov.cpp](generic_interface_cov.cpp.md)). The Python survey assembly (`cosmolike_notebook_utils/covariance/survey.py`, outside the site) calls the three functions when [roman_real/covariance/compute_covariance.py](../../roman_real/covariance/compute_covariance.py.md) runs.
- **What it calls:** [`gaussian_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L57-L258) and [`connected_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L291-L455); the probe constants `XI_PLUS_COV` to `W_THETA_COV` of [`probe_cov`](gaussian_cov.h.md#probe_cov).
- **State:** none; no cosmology or likelihood state is read or changed, and no lazy core table is read.

**The bindings.** Every array argument is `noconvert()`: Only C-contiguous float64 (`matrix_array_cov`) or int32 (`index_array_cov`) arrays are accepted, and C reads the caller's memory directly.

| Python name | Core function | What it returns |
| --- | --- | --- |
| `covariance_gaussian_real` | [`gaussian_matrix_cpp`](#cosmolike_interfacegaussian_matrix_cpp) (`realspace` true) → `gaussian_matrix_cov` | the real-space Gaussian matrix `[nobs*nbin, nobs*nbin]`, bin inside observable, from `spectra[ell,field,field]`, `noise[field]`, `rows[obs,3]` = (probe, A, B), `operators[4,bin,ell]`, `ell_min` $`\ge2`$, `area_sr`, `pair_area_sr2[bin]`, and optional `b_spectra` (TATT BB, empty by default) |
| `covariance_gaussian_fourier` | [`gaussian_matrix_cpp`](#cosmolike_interfacegaussian_matrix_cpp) (`realspace` false) → `gaussian_matrix_cov` | the Fourier-band Gaussian matrix `[nobs*nband, nobs*nband]` from `spectra`, `noise`, `pairs[obs,2]`, `operators[band,ell]`, `ell_min` $`\ge0`$, `area_sr` |
| `covariance_project_connected` | [`connected_matrix_cpp`](#cosmolike_interfaceconnected_matrix_cpp) → `connected_matrix_cov` | the connected matrix `[nobs*nbin, nobs*nbin]` from `probes[obs]`, `pair_window[obs,node]` ($`W_AW_B`$), `projected[4*nbin,4*nbin,node]` (the transformed trispectrum), and `measure[node]` |

**The noise conventions** (stated in the comments and docstrings, computed in C). In real space the harmonic sum holds signal and mixed signal–noise terms only, and the pure noise is added from the pair counts, $`\propto N_AN_B/A_\mathrm{pair}`$ ([`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622)), because white noise has an infinite multipole tail; Fourier bands keep all noise in the harmonic sum. Noise is $`1/n`$ for galaxies and $`\sigma_\mathrm{comp}^2/n`$ for shear, $`n`$ per steradian. Both are $`f_\mathrm{sky}`$ Gaussian calculations, not cut-sky mode coupling (see [cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md), question 2).

**The connected matrix.** For observables $`r`$, $`s`$ with pair windows $`W_r = W_AW_B`$ and probes $`p_r`$, $`p_s`$,
```math
C_{(r,i),(s,j)} = \sum_\alpha W_r(\chi_\alpha)\,W_s(\chi_\alpha)\;T\big[t(r,i),\,t(s,j),\,\alpha\big]\;\mathrm{measure}_\alpha,\qquad t(r,i) = p_r\,n_\mathrm{bin}+i,\quad \mathrm{measure}_\alpha = \frac{\Delta\chi_\alpha}{\Omega_\mathrm s f_K^6},
```
the Limber radial integral of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. A3), with $`T`$ already transformed to angular bins or bands on both axes. C reads only the entries with $`t\le u`$ and mirrors each computed entry.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **Symmetry of the inputs.** Check $`C_{AB} = C_{BA}`$ and the symmetry of `projected` on the arrays the Python assembly supplies; they should hold to rounding. **Run (Dec 3, 2026), with pycosmolike's translation, in DC1's covariance at full accuracy:** The spectra handed to the Gaussian blocks have $`C_{AB}`$ and $`C_{BA}`$ as the same doubles at every entry. The projected trispectrum is symmetric to rounding: The largest difference between $`T_{AB}`$ and $`T_{BA}`$ is $`1.7\times10^{-15}`$ of its largest element.

## Bugs, by priority

The comment of `gaussian_matrix_cpp` that describes an exception is gathered, with the others in the covariance bindings, in one entry on [cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md) (suspected bug 1).

### cosmolike_interface::gaussian_matrix_cpp

Shared by both Gaussian bindings. Checks ranks and shapes, finite values, $`\ell_\mathrm{min}\ge0`$ ($`\ge2`$ in real space), $`0\lt{}\Omega_\mathrm s\le4\pi`$, non-negative noise, probe IDs 0 to 3, field IDs below `nfield`, positive pair areas, and the shape of `b_spectra`; then transposes the spectra once into contiguous rows $`C_{AB}(\ell)`$ (and $`C^{BB}_{AB}(\ell)`$), collects row pointers to the operators and the output, writes the flat (probe, A, B) layout (probe 0 for Fourier bands), and calls `gaussian_matrix_cov`. A different function of the same name, for the notebook layer, is in [cosmolike/covariances/covariance_wrapper_cov.cpp](covariance_wrapper_cov.cpp.md).

### cosmolike_interface::connected_matrix_cpp

Checks the shapes (`projected` square with a multiple of four rows, sharing its radial nodes with `measure` and `pair_window`), the probe IDs, and finite values, borrows the radial rows, and calls `connected_matrix_cov`.

### cosmolike_interface::bind_production_matrices_cov

Registers the three functions of the table on the production submodule: `covariance_project_connected` directly, and the two Gaussian ones as lambdas that select `realspace` and pass empty arrays for what they do not use (pair areas and B modes in Fourier space; `b_spectra` defaults to empty in real space, meaning E modes only).
