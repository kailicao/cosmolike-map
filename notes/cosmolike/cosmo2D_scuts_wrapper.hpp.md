## Explanation

**Purpose.** The header of [[cosmolike/cosmo2D_scuts_wrapper.cpp]]: It declares that file's scale-cut diagnostics in the namespace `cosmolike_interface`, each with a scalar overload (a point diagnostic that pays the full batch cost) and an array overload (the batch tool). Its comment restates the two quantities, $d\ln X/d\ln k$ and the response function $\mathrm{RF}(k_\mathrm{max})$, attributing them to arXiv:2011.06469, Eq. 17; the equations are on [[cosmolike/cosmo2D_scuts.c]].

**What it declares,** per observable $X$:

| $X$ | $d\ln X/d\ln k$ | $\mathrm{RF}$ |
| --- | --- | --- |
| $\xi_\pm(\theta)$ | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnxi_dlnk_pm_tomo_limber_cpp\|dlnxi_dlnk_pm_tomo_limber_cpp]] | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_xi_tomo_limber_cpp\|RF_xi_tomo_limber_cpp]] |
| $w_{\kappa s}(\theta)$ | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnw_ks_dlnk_tomo_cpp\|dlnw_ks_dlnk_tomo_cpp]] | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_w_ks_tomo_cpp\|RF_w_ks_tomo_cpp]] |
| $C^{EE,BB}_\ell$ | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnC_ss_dlnk_tomo_limber_cpp\|dlnC_ss_dlnk_tomo_limber_cpp]] | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_C_ss_tomo_limber_cpp\|RF_C_ss_tomo_limber_cpp]] |
| $C^{\kappa s}_\ell$ | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnC_ks_dlnk_tomo_limber_cpp\|dlnC_ks_dlnk_tomo_limber_cpp]] | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_C_ks_tomo_limber_cpp\|RF_C_ks_tomo_limber_cpp]] |

The header's order (the real-space RF before the Fourier-space derivatives) differs from the source file's. Its comment writes RF as "int_{-inf}^{ln kmax} |dlnX/dlnk| dlnk over the full integral", that is, normalized by the full integral, which the source takes over the table's $k$ range, the responses being zero outside it ([[cosmolike/cosmo2D_scuts.c]], Tests to run, 1).

**Includers:** the bindings, [[roman_real/interface/interface.cpp]]. [[cosmolike/cosmo2D_scuts_wrapper.cpp]] does not include its own header (it includes [[cosmolike/cosmo2D_wrapper.hpp]] for `to_np4d`), so its definitions are not checked against these declarations at compile time. Like [[cosmolike/cosmo2D_wrapper.hpp]], it uses `py::` without defining the alias.
