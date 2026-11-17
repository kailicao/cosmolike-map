## Explanation

Declares the public functions of the halo model, defined in [cosmolike/halo.c](halo.c.md), with C linkage, and the integer codes of its model options.

**Model options** (macros). They are the values of the selectors `like.halo_model[0..3]`, all 0 by default (`structs.c`); the developers' working notes, `references/halo_model_options.md`, "The menu", give the fits and their papers.

| Selector | 0 (default) | 1 | Read by |
| --- | --- | --- | --- |
| `like.halo_model[0]`, mass function | `HMF_TINKER_2010` | `HMF_TINKER_2008` | [fnu_params_at](halo.c.md#fnu_params_at) (for [fnu](halo.c.md#fnu)) and [tinker_alpha](halo.c.md#tinker_alpha)'s cache key; [cosmolike/halo_cluster.c](halo_cluster.c.md) accepts only 0 |
| `like.halo_model[1]`, halo bias | `HALO_BIAS_TINKER_2010` | `HALO_BIAS_SHETH_MO_TORMEN_2001` | [hb1nu_params_at](halo.c.md#hb1nu_params_at) (for [hb1nu](halo.c.md#hb1nu)) and `tinker_alpha`'s cache key |
| `like.halo_model[2]`, concentration | `CONCENTRATION_BHATTACHARYA_2013` | `CONCENTRATION_DUFFY_2008` | [conc](halo.c.md#conc) |
| `like.halo_model[3]`, profile | `HALO_PROFILE_NFW` | none | only [cosmolike/halo_cluster.c](halo_cluster.c.md), which stops on any other value |

**Variance fields.** `HALO_FIELD_MATTER` (0) and `HALO_FIELD_CB` (1) select the field of [`sigma2_field`](cosmo3D.c.md#sigma2_field) (defined in `cosmo3D.c`, not here): The header's comment says halo statistics always use the cold dark matter plus baryons field, $`P_\mathrm{cb}`$ with $`\rho_\mathrm{crit}(\Omega_m-\Omega_\nu)`$, and keep the total-matter variance for diagnostics.

**Functions declared**, grouped:
- mass function and bias: [`fnu`](halo.c.md#fnu) $`f(\nu)`$, [`hb1nu`](halo.c.md#hb1nu) $`b_\mathrm{h}(\nu)`$, [`bias_norm`](halo.c.md#bias_norm), [`dlognudlogm`](halo.c.md#dlognudlogm);
- profiles: [`conc`](halo.c.md#conc) $`c(M)`$, [`u_nfw_c`](halo.c.md#u_nfw_c) $`\tilde u_\mathrm{m}(k,M)`$ (Krause & Eifler [2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 12);
- HOD (Krause & Eifler 2017, Eqs. 22–24): [`ngal`](halo.c.md#ngal), [`bgal`](halo.c.md#bgal), [`p_gm`](halo.c.md#p_gm), [`p_gg`](halo.c.md#p_gg), [`set_HOD`](halo.c.md#set_hod);
- the halo-model intrinsic alignments (the header's comment cites Fortuna et al. [2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.501.2983F); one IA population over the source redshift range, $`k`$ in $`(c/H_0)^{-1}`$): [`ia_f_red_central`](halo.c.md#ia_f_red_central), [`ia_p1h_dI`](halo.c.md#ia_p1h_di), [`ia_p1h_II`](halo.c.md#ia_p1h_ii), [`ia_window_2h`](halo.c.md#ia_window_2h).

The header holds no inline code.
