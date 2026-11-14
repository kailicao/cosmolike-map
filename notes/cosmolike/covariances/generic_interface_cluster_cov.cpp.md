## Explanation

**Purpose.** This file registers the cluster covariance bindings on a cluster project's pybind11 module: the production layer, added to the submodule `covariance`, and five notebook bindings on the module itself, with the same Python names. Its one function, [[#cosmolike_interface::bind_covariance_cluster|`bind_covariance_cluster`]], is declared in [[cosmolike/covariances/generic_interface_cluster_cov.hpp]].

**How it fits.**
- **Who calls it:** no module in the two checkouts (see [[cosmolike/generic_interface_cluster.hpp]], Not called on the paths documented here). It must run after [[cosmolike/covariances/generic_interface_cov.cpp#cosmolike_interface::bind_covariance|`bind_covariance`]], which creates `module.covariance`.
- **What it calls:** [[cosmolike/covariances/cluster_interface_cov.cpp#cosmolike_interface::bind_production_cluster_cov|`bind_production_cluster_cov`]] (the production layer, including production versions of the catalog readers `phi_cluster`, `ncl_richness`, `bcl_richness`, and `pcm_1h_richness`), then, for each notebook binding, [[cosmolike/covariances/notebook_bindings_cov.hpp#cosmolike_interface::notebook_input_cov|`notebook_input_cov`]] on every array argument (float64, or int32 for `richness`) and the matching wrapper of [[cosmolike/covariances/cluster_wrapper_cov.cpp]], which repeats the production checks, calls the same C routine, and returns owned NumPy arrays through CARMA.
- **Python callers:** the core's `cosmolike_notebook_utils/covariance/survey_cluster.py` (outside the site) uses these names.

**The notebook bindings.** Each docstring gives the axes and units in one length unit $L$ ($c/H_0$ in the survey workflow); the units are those of the wrappers' page, [[cosmolike/covariances/cluster_wrapper_cov.hpp]].

| Python name | Core function | What it returns |
| --- | --- | --- |
| `covariance_cluster_halo_samples` | [[cosmolike/covariances/cluster_wrapper_cov.cpp#cosmolike_interface::covariance_cluster_halo_samples_cpp\|`covariance_cluster_halo_samples_cpp`]] | the initialized halo and richness model on supplied nodes ($a$, $k$, $\ln M$, $d\ln M$): `weight[state,richness,mass]` (selected $dn$), `bias[state,mass]`, `profile[state,k,mass]` ($(M/\bar\rho_\mathrm{m})\,\tilde u_\mathrm{NFW}$) |
| `covariance_cluster_moments` | [[cosmolike/covariances/cluster_wrapper_cov.cpp#cosmolike_interface::covariance_cluster_moments_cpp\|`covariance_cluster_moments_cpp`]] | the selected densities $n_i$, $\int dn\,S_i\,b$, and the mass moments `J01`, `J11`, `J02`, `J03_KKQ`, `J03_KQQ`, $J_{\beta\mu} = \int dn\,S_i\,b_\beta\prod u$ with $b_0 = 1$, $b_1 = b$ ([[cosmolike/covariances/moments_cluster_cov.c]]) |
| `covariance_cluster_spectra` | [[cosmolike/covariances/cluster_wrapper_cov.cpp#cosmolike_interface::covariance_cluster_spectra_cpp\|`covariance_cluster_spectra_cpp`]] | `cluster_base[nell,ncluster,nbase]` and `cluster_cluster[nell,ncluster,ncluster]`, the Limber cluster–galaxy, cluster–shear, and cluster–cluster spectra |
| `covariance_cluster_nonlimber` | [[cosmolike/covariances/cluster_wrapper_cov.cpp#cosmolike_interface::covariance_cluster_nonlimber_cpp\|`covariance_cluster_nonlimber_cpp`]] | the non-Limber correction of every pair with a galaxy or cluster leg ([[cosmolike/covariances/nonlimber_cluster_cov.c]]); its docstring is the macro `CLUSTER_NONLIMBER_DOC` |
| `covariance_counts_shell` | [[cosmolike/covariances/cluster_wrapper_cov.cpp#cosmolike_interface::covariance_counts_shell_cpp\|`covariance_counts_shell_cpp`]] | `shell_density` and `shell_response[ncount,nnode]`, in $L^{-1}$, from selected abundances and their responses to $\delta_b$ ([[cosmolike/covariances/counts_cluster_cov.c]]) |

## Questions for the experts

1. **"The four notebook bindings below".** The comment above `bind_covariance_cluster` speaks of four notebook bindings; the function registers five (`covariance_cluster_nonlimber` is the one added). Should the comment say five? **Our reading (Nov 6, 2026, from the papers and code):** Yes: `bind_covariance_cluster` registers five (`covariance_cluster_halo_samples`, `covariance_cluster_moments`, `covariance_cluster_spectra`, `covariance_cluster_nonlimber`, `covariance_counts_shell`, lines 37–204).
