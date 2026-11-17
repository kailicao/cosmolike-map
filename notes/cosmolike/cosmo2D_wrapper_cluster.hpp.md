## Explanation

Declares, in the namespace `cosmolike_interface`, the notebook functions of [cosmolike/cosmo2D_wrapper_cluster.cpp](cosmo2D_wrapper_cluster.cpp.md), the cluster counterpart of [cosmolike/cosmo2D_wrapper.hpp](cosmo2D_wrapper.hpp.md): the pair lists (`cs_bins`, `cg_bins`, `cc_richness_bins`), the real-space arrays and counts (`w_gammat_cluster_tomo_cpp`, `w_sigma_cluster_tomo_cpp`, `w_cc_tomo_cpp`, `w_cg_tomo_cpp`, `N_cluster_tomo_cpp`), and the two overloads (scalar; array of multipoles) of `C_cs_tomo_limber_cpp`, `C_cc_tomo_limber_cpp`, `C_cg_tomo_limber_cpp`; their table is on the source file's page.

Its leading comment fixes the conventions: Each function is the C engine's name plus `_cpp`, and its Python name is the C name itself, given by a project's `interface.cpp` through `m.def` (no module on this site binds them; the DES cluster project's is outside the map: [cosmolike/generic_interface_cluster.hpp](generic_interface_cluster.hpp.md), Not called on the paths documented here); the arrays are indexed by the bins in the C argument order (cs, cg: $`\theta`$ or $`\ell`$, richness, cluster bin, source or lens bin; cc: $`\theta`$ or $`\ell`$, richness, richness, cluster bin; N: richness, cluster bin), returned as Fortran-ordered numpy arrays by [`to_np4d`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_wrapper.hpp#L36-L70).

### cosmolike_interface

The namespace block holding the declarations above.
