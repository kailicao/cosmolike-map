## Explanation

Declares the public functions of [[cosmolike/cosmo2D_cluster.c]], with C linkage, in three groups:

- **Limber batches at given multipoles:** [[cosmolike/cosmo2D_cluster.c#C_cs_tomo_limber_nointerp_ells|`C_cs_tomo_limber_nointerp_ells`]], [[cosmolike/cosmo2D_cluster.c#C_cc_tomo_limber_nointerp_ells|`C_cc_tomo_limber_nointerp_ells`]], [[cosmolike/cosmo2D_cluster.c#C_cg_tomo_limber_nointerp_ells|`C_cg_tomo_limber_nointerp_ells`]], with their output layouts (`out[cs pair][nl][ell]`, `out[ni][richness pair][ell]`, `out[cg pair][nl][ell]`; the caller allocates with `malloc3d`).
- **Cached tables read at one multipole:** [[cosmolike/cosmo2D_cluster.c#C_cs_tomo_limber|`C_cs_tomo_limber`]], [[cosmolike/cosmo2D_cluster.c#C_cc_tomo_limber|`C_cc_tomo_limber`]], [[cosmolike/cosmo2D_cluster.c#C_cg_tomo_limber|`C_cg_tomo_limber`]].
- **Real space and counts:** [[cosmolike/cosmo2D_cluster.c#w_gammat_cluster_tomo|`w_gammat_cluster_tomo`]], [[cosmolike/cosmo2D_cluster.c#w_cc_tomo|`w_cc_tomo`]], [[cosmolike/cosmo2D_cluster.c#w_cg_tomo|`w_cg_tomo`]] (with the `limber` flag), and [[cosmolike/cosmo2D_cluster.c#N_cluster_tomo|`N_cluster_tomo`]].

Its leading comment is the contract: the naming (c = clusters, s = shear sources, g = lens galaxies) and index names (`nt`, `nl`, `ni`, `ns`, `ng`), the units, and the three Limber integrands, written without the curved-sky prefactors that the source file adds (the equations are on its page).

## Questions for the experts

1. **The counts' area.** The comment over `N_cluster_tomo` gives $\Omega_s$ = `survey.area` in steradians, a constant; the code integrates the area table `cluster.area_table` in $z$ when one is set (`cluster.area_nz` > 0). Should the comment name both cases? **Our reading (Nov 6, 2026, from the papers and code):** Yes: `N_cluster_tomo` uses `survey.area` only when `cluster.area_nz` is 0 and otherwise integrates `cluster.area_table`, as the comment in [[cosmolike/cosmo2D_cluster.c]] already says (lines 3386–3412 and 3481–3495); the header's comment is the one that differs.
