## Explanation

**Purpose.** The header of [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md): It declares that file's scale-cut diagnostics in the namespace `cosmolike_interface`, each with a scalar overload (a point diagnostic that pays the full batch cost) and an array overload (the batch tool). Its comment restates the two quantities, $`d\ln X/d\ln k`$ and the response function $`\mathrm{RF}(k_\mathrm{max})`$, attributing them to arXiv:2011.06469, Eq. 17; the equations are on [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md).

**What it declares,** per observable $`X`$:

| $`X`$ | $`d\ln X/d\ln k`$ | $`\mathrm{RF}`$ |
| --- | --- | --- |
| $`\xi_\pm(\theta)`$ | [dlnxi_dlnk_pm_tomo_limber_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacedlnxi_dlnk_pm_tomo_limber_cpp) | [RF_xi_tomo_limber_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacerf_xi_tomo_limber_cpp) |
| $`w_{\kappa s}(\theta)`$ | [dlnw_ks_dlnk_tomo_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacedlnw_ks_dlnk_tomo_cpp) | [RF_w_ks_tomo_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacerf_w_ks_tomo_cpp) |
| $`C^{EE,BB}_\ell`$ | [dlnC_ss_dlnk_tomo_limber_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacedlnc_ss_dlnk_tomo_limber_cpp) | [RF_C_ss_tomo_limber_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacerf_c_ss_tomo_limber_cpp) |
| $`C^{\kappa s}_\ell`$ | [dlnC_ks_dlnk_tomo_limber_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacedlnc_ks_dlnk_tomo_limber_cpp) | [RF_C_ks_tomo_limber_cpp](cosmo2D_scuts_wrapper.cpp.md#cosmolike_interfacerf_c_ks_tomo_limber_cpp) |

The header's order (the real-space RF before the Fourier-space derivatives) differs from the source file's. Its comment writes RF as "int_{-inf}^{ln kmax} |dlnX/dlnk| dlnk over the full integral", that is, normalized by the full integral, which the source takes over the table's $`k`$ range, the responses being zero outside it ([cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md), Tests to run, 1).

**Includers:** the bindings, [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md). [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md) does not include its own header (it includes [cosmolike/cosmo2D_wrapper.hpp](cosmo2D_wrapper.hpp.md) for `to_np4d`), so its definitions are not checked against these declarations at compile time. Like [cosmolike/cosmo2D_wrapper.hpp](cosmo2D_wrapper.hpp.md), it uses `py::` without defining the alias.
