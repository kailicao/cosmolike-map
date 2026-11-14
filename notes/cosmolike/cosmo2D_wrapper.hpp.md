## Explanation

**Purpose.** The header of [[cosmolike/cosmo2D_wrapper.cpp]]: It declares that file's functions in the namespace `cosmolike_interface`, grouped as the file is, and holds one inline helper, `to_np4d`.

**What it declares.**
- *Binning and real space:* [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::get_binning_real_space|`get_binning_real_space`]], [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::get_binning_fourier_space|`get_binning_fourier_space`]], [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::xi_pm_tomo_cpp|`xi_pm_tomo_cpp`]], [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::w_gammat_tomo_cpp|`w_gammat_tomo_cpp`]], [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::w_gg_tomo_cpp|`w_gg_tomo_cpp`]], [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::w_ks_tomo_cpp|`w_ks_tomo_cpp`]].
- *Fourier space, each with a scalar and a vector overload:* `C_ss_tomo_limber_cpp`, `C_gs_tomo_limber_cpp` (with [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::gs_bins|`gs_bins`]]), `C_gg_tomo_limber_cpp` (and the vector-only [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::C_gg_tomo_cpp|`C_gg_tomo_cpp`]]), `C_gk_tomo_limber_cpp`, `C_ks_tomo_limber_cpp`, `C_kk_limber_cpp`. The header lists the scalar overload first everywhere; the source file does not, so the page's `(2)` is the scalar overload for $C_{ss}$, $C_{gs}$, $C_{gg}$ and the vector one for $C_{gk}$, $C_{ks}$, $C_{kk}$ (see the table on [[cosmolike/cosmo2D_wrapper.cpp]]).

The static helper `C_ss_tomo_limber_cubes` is not declared. The header is included by [[cosmolike/cosmo2D_scuts_wrapper.cpp]], [[cosmolike/cosmo2D_wrapper_cluster.cpp]] (for `to_np4d`), and [[cosmolike/cosmo2D_wrapper_cluster.hpp]], and by the bindings, [[roman_real/interface/interface.cpp]]; [[cosmolike/cosmo2D_wrapper.cpp]] itself does not include it, so the compiler never checks its definitions against these declarations (a mismatch would surface only at link time).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).
