## Explanation

Declares the C++ side of the cluster likelihood, the joint analysis of cluster counts, cluster lensing, and cluster clustering with the 3x2pt probes ("4x2pt+N" and "6x2pt+N"), defined in [[cosmolike/generic_interface_cluster.cpp]]. It sits beside the core interface ([[cosmolike/generic_interface.hpp]], whose `RandomNumber`, `read_table`, and data-vector sizes it uses) without editing it, and includes the five cluster headers ([[cosmolike/structs_cluster.h]], [[cosmolike/redshift_spline_cluster.h]], [[cosmolike/radial_weights_cluster.h]], [[cosmolike/halo_cluster.h]], [[cosmolike/cosmo2D_cluster.h]]). Its long opening comment gives the joint data vector's layout, the same table as on the source file's page.

**Declared**, grouped:
- the setters of the global `cluster` ([[cosmolike/structs_cluster.h]]): [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::reset_cluster|`reset_cluster`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_probes_cluster|`init_probes_cluster`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_cluster_probes|`init_cluster_probes`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_cluster_model|`init_cluster_model`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_cluster_hmf_alpha_mode|`init_cluster_hmf_alpha_mode`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_cluster_adopt_limber|`init_cluster_adopt_limber`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_cluster_richness_bins|`init_cluster_richness_bins`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::set_cluster_zdist|`set_cluster_zdist`]] (its `zmid_convention` defaults to `CLUSTER_ZDIST_ZMID`), [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::set_cluster_area|`set_cluster_area`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_cluster_pairs|`init_cluster_pairs`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::set_nuisance_cluster_mor|`set_nuisance_cluster_mor`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::set_nuisance_cluster_selection|`set_nuisance_cluster_selection`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_data_cluster|`init_data_cluster`]];
- the joint data vector: [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::compute_data_vector_cluster_sizes|`compute_data_vector_cluster_sizes`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::compute_data_vector_cluster_starts|`compute_data_vector_cluster_starts`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::compute_cluster_ytransform_matrix|`compute_cluster_ytransform_matrix`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::compute_cluster_selection_factor|`compute_cluster_selection_factor`]], [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::compute_data_vector_cluster_masked|`compute_data_vector_cluster_masked`]];
- the class [[#cosmolike_interface::IPCluster|`IPCluster`]], with its accessors inline.

**Constants.** The block indices of the joint vector, in [[#cosmolike_interface::cluster_block|`cluster_block`]], and the lengths of the two nuisance vectors: `cluster_nmor_lognormal = 4` ($\ln\lambda_0$, $A_\lambda$, $\sigma_\mathrm{int}$, $B_\lambda$), and `cluster_nselection = 4`.

## Not called on the paths documented here

- Everything declared here, with [[cosmolike/generic_interface_cluster.cpp]] and [[#cosmolike_interface::IPCluster|`IPCluster`]]: No pybind11 module in the two checkouts binds these functions (only `cocoa_nz_testing.py` calls `compute_data_vector_cluster_masked`, on a module it receives), so they are never reached from Python here; the README names the `des_cluster` project, which is not checked out. The cluster code serves a DES project that the Python version does not cover.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### cosmolike_interface::cluster_block

The seven block indices of the joint vector, in its order: `ss` 0 ($\xi_\pm$), `gs` 1 ($\gamma_t$), `gg` 2 ($w$), `cg` 3 ($w_\mathrm{cg}$), `N` 4 (counts), `cc` 5 ($w_\mathrm{cc}$), `cs` 6 (cluster lensing), and `count` 7.

### cosmolike_interface::IPCluster

The measurement side of the joint vector, a singleton like the core's [[cosmolike/generic_interface.hpp#cosmolike_interface::IP|`IP`]], with the same member names. It holds the mask, the data vector, and the covariance in two layouts: the full one (length `ndata_`, the sum of the seven block sizes, masked entries kept as zeros) and the squeezed one (`_sqzd`, the unmasked entries only). The header's comment says why the core `IP` cannot serve: Its mask setter is wired to the 3x2pt block sizes, and it inverts the full covariance, which is singular here, because with the Y transform the last angular bin of every cluster-lensing row is identically zero. `IPCluster` therefore inverts the squeezed matrix. The methods `reset`, `set_mask`, `set_data`, `set_inv_cov`, `get_chi2`, and the two layout converters are defined in the source file.

### cosmolike_interface::IPCluster::get_instance

Returns the one instance (a function-local static).

### cosmolike_interface::IPCluster::get_mask

Entry `ci` of the mask (0 or 1); stops the program when `ci` is outside the vector.

### cosmolike_interface::IPCluster::get_index_sqzd

The squeezed index of full entry `ci`, $-1$ where masked; range-checked as `get_mask`.

### cosmolike_interface::IPCluster::get_mask (2)

The whole mask as a vector, without a check.
