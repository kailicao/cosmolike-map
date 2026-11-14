## Explanation

**Purpose.** This file registers every galaxy and shear covariance binding on a project's pybind11 module, in two layers that share their Python names and call the same C routines: the production layer, in the submodule `covariance`, and the notebook layer, on the module itself. Its one function, [[#cosmolike_interface::bind_covariance|`bind_covariance`]], is declared in [[cosmolike/covariances/generic_interface_cov.hpp]].

**How it fits.**
- **Who calls it:** the project's module; in the Roman project, `PYBIND11_MODULE(cosmolike_roman_real_interface, m)` in [[roman_real/interface/interface.cpp]], unless the build defines `COSMOLIKE_NO_COVARIANCE` (the module then sets `has_covariance` to `False`).
- **What it calls:** [[cosmolike/covariances/production_interface_cov.cpp#cosmolike_interface::bind_covariance_production|`bind_covariance_production`]] (the production layer: It creates `module.covariance`, borrows C-contiguous NumPy inputs, and returns owned NumPy outputs), [[cosmolike/covariances/python_components_cov.cpp#cosmolike_interface::bind_covariance_components|`bind_covariance_components`]] and [[cosmolike/covariances/python_components_cov.cpp#cosmolike_interface::bind_covariance_wrappers|`bind_covariance_wrappers`]] (the notebook layer), and, for the one notebook binding defined here, [[cosmolike/covariances/notebook_bindings_cov.hpp#cosmolike_interface::notebook_input_cov|`notebook_input_cov`]] and [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_limber_spectra_cpp|`covariance_limber_spectra_cpp`]].
- **Python callers:** the shared survey assembly of the core, `cosmolike_notebook_utils/covariance/survey.py`, `gaussian.py`, and `survey_cluster.py` (outside the site), which the Roman project's [[roman_real/covariance/compute_covariance.py]] and the covariance notebook use.

**The notebook spectrum builder.** The binding defined here:

| Python name | Core function | What it returns |
| --- | --- | --- |
| `covariance_limber_spectra`, also `covariance_spectra` | [[cosmolike/covariances/components_wrapper_cov.cpp#cosmolike_interface::covariance_limber_spectra_cpp\|`covariance_limber_spectra_cpp`]] | a dict: `spectra[nell,nfield,nfield]` (E-mode $C_\ell$ of every lens and source pair, lenses first, without noise), `b_spectra` (TATT B modes, or `None`), `geometry[4,nnode]` ($a$, $\chi$, $f_K$, the $d\chi$ weights), `windows[3,nfield,nnode]` (density, lensing, and NLA contributions), `nlens`, `nsource` |

Its arguments are the multipoles `ell`, the scale-factor panel edges `a_edges`, the Gauss–Legendre nodes per panel `nquad`, and `nwindow` (4097), `include_ia` (true), `include_rsd` (true), `linear` (false), `nonlimber_lmax` (0, Limber only; from 2, gg and gs pairs are corrected up to that multipole), `nonlimber_nchi` (4097), and `nonlimber_chi_min` ($10^{-6}$ in $c/H_0$). The docstring repeats that of the production function: distances in $c/H_0$, linear bias, and a non-Limber correction that adds the exact separable linear spectrum minus its matched Limber approximation, both with $D(a)^2P(k,1)$ (Fang et al. 2020a), while the nonlinear residual stays Limber. `covariance_spectra` is the preferred name, `covariance_limber_spectra` kept for existing callers; the two Python names are one function object.

### cosmolike_interface::bind_covariance

Calls the production registration, then the two notebook registrations, then defines the notebook `covariance_limber_spectra` (a lambda that copies `ell` and `a_edges` into `arma::Col<double>` and forwards every scalar) and makes `covariance_spectra` an alias of it. The comment states the layers' contract: Core tables read lazily are warmed on the calling thread before each C routine opens its own OpenMP loops, notebook inputs are copies, and no output aliases an input.
