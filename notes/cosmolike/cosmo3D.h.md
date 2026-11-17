## Explanation

Declares, with C linkage, the background, growth, and power-spectrum readers defined in [cosmolike/cosmo3D.c](cosmo3D.c.md):
- **Background:** [`chi`](cosmo3D.c.md#chi), [`chi_all`](cosmo3D.c.md#chi_all), [`dchi_da`](cosmo3D.c.md#dchi_da), [`dchi_dz`](cosmo3D.c.md#dchi_dz), [`hoverh0`](cosmo3D.c.md#hoverh0), [`hoverh0v2`](cosmo3D.c.md#hoverh0v2), [`a_chi`](cosmo3D.c.md#a_chi), [`set_chi_bucket_index`](cosmo3D.c.md#set_chi_bucket_index), [`f_K`](cosmo3D.c.md#f_k).
- **Growth:** [`growfac`](cosmo3D.c.md#growfac), [`norm_growfac`](cosmo3D.c.md#norm_growfac), [`f_growth`](cosmo3D.c.md#f_growth), [`growfac_all`](cosmo3D.c.md#growfac_all) (but not `norm_growfac_all`, which only `growfac_all` calls).
- **Power spectra:** [`p_lin`](cosmo3D.c.md#p_lin), [`p_lin_cb`](cosmo3D.c.md#p_lin_cb), [`p_nonlin`](cosmo3D.c.md#p_nonlin), [`Pdelta`](cosmo3D.c.md#pdelta), the batch versions [`p_lin_at_a`](cosmo3D.c.md#p_lin_at_a), [`p_nonlin_at_a`](cosmo3D.c.md#p_nonlin_at_a), [`Pdelta_at_a`](cosmo3D.c.md#pdelta_at_a), and [`PkRatio_baryons`](cosmo3D.c.md#pkratio_baryons) (declared twice; a comment explains that the first declaration's "k in h/Mpc" is the table's unit, while the argument is in $`(c/H_0)^{-1}`$).
- **Halo variance:** [`sigma2`](cosmo3D.c.md#sigma2), [`sigma2_field`](cosmo3D.c.md#sigma2_field), [`dlnsigma_dlnm_field`](cosmo3D.c.md#dlnsigma_dlnm_field), [`omega_halo_field`](cosmo3D.c.md#omega_halo_field); the field constants `HALO_FIELD_MATTER` and `HALO_FIELD_CB` are in [cosmolike/halo.h](halo.h.md).
- **Others:** [`MG_Sigma`](cosmo3D.c.md#mg_sigma), and `set_run_mode`, which is declared but defined nowhere ([`cosmo3D.c`](cosmo3D.c.md), Not called on the paths documented here).

The two definitions here are the return structs of the fused lookups.

### chis

`chi` and `dchida`: $`\chi(a)`$ in $`c/H_0`$ units and $`|d\chi/da|`$, returned together by [`chi_all`](cosmo3D.c.md#chi_all).

### growths

`D` and `f`: the growth factor $`D(a)`$ and the growth rate $`f = d\ln D/d\ln a`$, returned together by [`growfac_all`](cosmo3D.c.md#growfac_all).
