## Explanation

Declares the public functions of the halo model, defined in [[cosmolike/halo.c]], with C linkage, and the integer codes of its model options.

**Model options** (macros). They are the values of the selectors `like.halo_model[0..3]`, all 0 by default (`structs.c`); the developers' working notes, `references/halo_model_options.md`, "The menu", give the fits and their papers.

| Selector | 0 (default) | 1 | Read by |
| --- | --- | --- | --- |
| `like.halo_model[0]`, mass function | `HMF_TINKER_2010` | `HMF_TINKER_2008` | [[cosmolike/halo.c#fnu_params_at\|fnu_params_at]] (for [[cosmolike/halo.c#fnu\|fnu]]) and [[cosmolike/halo.c#tinker_alpha\|tinker_alpha]]'s cache key; [[cosmolike/halo_cluster.c]] accepts only 0 |
| `like.halo_model[1]`, halo bias | `HALO_BIAS_TINKER_2010` | `HALO_BIAS_SHETH_MO_TORMEN_2001` | [[cosmolike/halo.c#hb1nu_params_at\|hb1nu_params_at]] (for [[cosmolike/halo.c#hb1nu\|hb1nu]]) and `tinker_alpha`'s cache key |
| `like.halo_model[2]`, concentration | `CONCENTRATION_BHATTACHARYA_2013` | `CONCENTRATION_DUFFY_2008` | [[cosmolike/halo.c#conc\|conc]] |
| `like.halo_model[3]`, profile | `HALO_PROFILE_NFW` | none | only [[cosmolike/halo_cluster.c]], which stops on any other value |

**Variance fields.** `HALO_FIELD_MATTER` (0) and `HALO_FIELD_CB` (1) select the field of [[cosmolike/cosmo3D.c#sigma2_field|`sigma2_field`]] (defined in `cosmo3D.c`, not here): The header's comment says halo statistics always use the cold dark matter plus baryons field, $P_\mathrm{cb}$ with $\rho_\mathrm{crit}(\Omega_m-\Omega_\nu)$, and keep the total-matter variance for diagnostics.

**Functions declared**, grouped:
- mass function and bias: [[cosmolike/halo.c#fnu|`fnu`]] $f(\nu)$, [[cosmolike/halo.c#hb1nu|`hb1nu`]] $b_\mathrm{h}(\nu)$, [[cosmolike/halo.c#bias_norm|`bias_norm`]], [[cosmolike/halo.c#dlognudlogm|`dlognudlogm`]];
- profiles: [[cosmolike/halo.c#conc|`conc`]] $c(M)$, [[cosmolike/halo.c#u_nfw_c|`u_nfw_c`]] $\tilde u_\mathrm{m}(k,M)$ (Krause & Eifler 2017, Eq. 12);
- HOD (Krause & Eifler 2017, Eqs. 22–24): [[cosmolike/halo.c#ngal|`ngal`]], [[cosmolike/halo.c#bgal|`bgal`]], [[cosmolike/halo.c#p_gm|`p_gm`]], [[cosmolike/halo.c#p_gg|`p_gg`]], [[cosmolike/halo.c#set_HOD|`set_HOD`]];
- the halo-model intrinsic alignments (the header's comment cites Fortuna et al. 2021; one IA population over the source redshift range, $k$ in $(c/H_0)^{-1}$): [[cosmolike/halo.c#ia_f_red_central|`ia_f_red_central`]], [[cosmolike/halo.c#ia_p1h_dI|`ia_p1h_dI`]], [[cosmolike/halo.c#ia_p1h_II|`ia_p1h_II`]], [[cosmolike/halo.c#ia_window_2h|`ia_window_2h`]].

The header holds no inline code.
