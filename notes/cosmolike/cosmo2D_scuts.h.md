## Explanation

Declares, with C linkage, the public functions of the scale-cut machinery defined in [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md), each parameter commented with its units (wavenumbers in $`h/\mathrm{Mpc}`$) and array shapes. A comment repeats the code's naming of tracers (`s` cosmic shear, `k` CMB lensing, `g` galaxies, `c` clusters). Grouped as in the file:

- **Real-space log responses:** [`dlnxi_dlnk_pm_tomo_nointerp`](cosmo2D_scuts.c.md#dlnxi_dlnk_pm_tomo_nointerp) and its cached version [`dlnxi_dlnk_pm_tomo`](cosmo2D_scuts.c.md#dlnxi_dlnk_pm_tomo) ($`d\ln\xi_\pm/d\ln k`$); [`dlnw_ks_dlnk_tomo_nointerp`](cosmo2D_scuts.c.md#dlnw_ks_dlnk_tomo_nointerp) and [`dlnw_ks_dlnk_tomo`](cosmo2D_scuts.c.md#dlnw_ks_dlnk_tomo) (CMB lensing $`\times`$ shear in real space).
- **Fourier-space responses:** [`dC_ss_dlnk_tomo_limber`](cosmo2D_scuts.c.md#dc_ss_dlnk_tomo_limber), [`dlnC_ss_dlnk_tomo_limber`](cosmo2D_scuts.c.md#dlnc_ss_dlnk_tomo_limber), [`dC_ks_dlnk_tomo_limber`](cosmo2D_scuts.c.md#dc_ks_dlnk_tomo_limber), [`dlnC_ks_dlnk_tomo_limber`](cosmo2D_scuts.c.md#dlnc_ks_dlnk_tomo_limber).
- **Response functions:** [`RF_xi_tomo_limber_work`](cosmo2D_scuts.c.md#rf_xi_tomo_limber_work), [`RF_w_ks_tomo_limber_work`](cosmo2D_scuts.c.md#rf_w_ks_tomo_limber_work), [`RF_C_ss_tomo_limber_work`](cosmo2D_scuts.c.md#rf_c_ss_tomo_limber_work), [`RF_C_ks_tomo_limber_work`](cosmo2D_scuts.c.md#rf_c_ks_tomo_limber_work).

The fills that compute $`dC/d\ln k`$ themselves, `dC_ss_dlnk_tomo_limber_work` and `dC_ks_dlnk_tomo_limber_work`, are declared in [cosmolike/cosmo2D.h](cosmo2D.h.md) and defined in [cosmolike/cosmo2D.c](cosmo2D.c.md). The file's static helpers are not declared. The comments attribute the method to arXiv:2011.06469, Eq. 17.
