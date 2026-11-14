## Explanation

Declares, with C linkage, the background, growth, and power-spectrum readers defined in [[cosmolike/cosmo3D.c]]:
- **Background:** [[cosmolike/cosmo3D.c#chi|`chi`]], [[cosmolike/cosmo3D.c#chi_all|`chi_all`]], [[cosmolike/cosmo3D.c#dchi_da|`dchi_da`]], [[cosmolike/cosmo3D.c#dchi_dz|`dchi_dz`]], [[cosmolike/cosmo3D.c#hoverh0|`hoverh0`]], [[cosmolike/cosmo3D.c#hoverh0v2|`hoverh0v2`]], [[cosmolike/cosmo3D.c#a_chi|`a_chi`]], [[cosmolike/cosmo3D.c#set_chi_bucket_index|`set_chi_bucket_index`]], [[cosmolike/cosmo3D.c#f_K|`f_K`]].
- **Growth:** [[cosmolike/cosmo3D.c#growfac|`growfac`]], [[cosmolike/cosmo3D.c#norm_growfac|`norm_growfac`]], [[cosmolike/cosmo3D.c#f_growth|`f_growth`]], [[cosmolike/cosmo3D.c#growfac_all|`growfac_all`]] (but not `norm_growfac_all`, which only `growfac_all` calls).
- **Power spectra:** [[cosmolike/cosmo3D.c#p_lin|`p_lin`]], [[cosmolike/cosmo3D.c#p_lin_cb|`p_lin_cb`]], [[cosmolike/cosmo3D.c#p_nonlin|`p_nonlin`]], [[cosmolike/cosmo3D.c#Pdelta|`Pdelta`]], the batch versions [[cosmolike/cosmo3D.c#p_lin_at_a|`p_lin_at_a`]], [[cosmolike/cosmo3D.c#p_nonlin_at_a|`p_nonlin_at_a`]], [[cosmolike/cosmo3D.c#Pdelta_at_a|`Pdelta_at_a`]], and [[cosmolike/cosmo3D.c#PkRatio_baryons|`PkRatio_baryons`]] (declared twice; a comment explains that the first declaration's "k in h/Mpc" is the table's unit, while the argument is in $(c/H_0)^{-1}$).
- **Halo variance:** [[cosmolike/cosmo3D.c#sigma2|`sigma2`]], [[cosmolike/cosmo3D.c#sigma2_field|`sigma2_field`]], [[cosmolike/cosmo3D.c#dlnsigma_dlnm_field|`dlnsigma_dlnm_field`]], [[cosmolike/cosmo3D.c#omega_halo_field|`omega_halo_field`]]; the field constants `HALO_FIELD_MATTER` and `HALO_FIELD_CB` are in [[cosmolike/halo.h]].
- **Others:** [[cosmolike/cosmo3D.c#MG_Sigma|`MG_Sigma`]], and `set_run_mode`, which is declared but defined nowhere ([[cosmolike/cosmo3D.c|`cosmo3D.c`]], Not called on the paths documented here).

The two definitions here are the return structs of the fused lookups.

### chis

`chi` and `dchida`: $\chi(a)$ in $c/H_0$ units and $|d\chi/da|$, returned together by [[cosmolike/cosmo3D.c#chi_all|`chi_all`]].

### growths

`D` and `f`: the growth factor $D(a)$ and the growth rate $f = d\ln D/d\ln a$, returned together by [[cosmolike/cosmo3D.c#growfac_all|`growfac_all`]].
