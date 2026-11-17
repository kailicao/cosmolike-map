## Explanation

Declares the cluster sector's global state: the one variable `cluster`, of type [`clusterparams`](#clusterparams), which holds every setting, table, and nuisance parameter of the cluster analysis (counts, cluster lensing, cluster–cluster, and cluster–galaxy clustering), so that the core structures of [cosmolike/structs.h](structs.h.md) carry no cluster field. The variable and its reset, [`reset_cluster_struct`](structs_cluster.c.md#reset_cluster_struct), are defined in [cosmolike/structs_cluster.c](structs_cluster.c.md). The header's comment names its model: the DES Y6 methods paper (arXiv 2503.13631, whose equation numbers the comments quote), with switches that recover the DES Y1 choices (arXiv 2008.10757).

It also defines the constants that select the model, each stored in a field of `cluster`:

| Constants | Field | Choices |
| --- | --- | --- |
| `CLUSTER_MOR_LOGNORMAL` (0) | `cluster.mor_model` | the lognormal mass–richness relation, eqs. 18–19 of 2503.13631 (the only one) |
| `CLUSTER_KERNEL_VOLUME` (0), `CLUSTER_KERNEL_ABUNDANCE` (1) | `cluster.kernel_mode` | the clusters' radial kernel: $`dV/dz\,\langle\phi_i\mid z\rangle`$ (Y1 eq. 15), or the same times the abundance $`n_\alpha(z)`$ of the richness bin |
| `CLUSTER_SELECTION_NONE`, `_Y1`, `_Y6` (0, 1, 2) | `cluster.selection_model` | selection bias: none; $`b_{s0}(M/M_\mathrm{piv})^{b_{s1}}((1+z)/1.45)^{b_{s2}}`$ inside the bias integral (Y1); $`[b_{s1}+b_{s2}\exp(-\theta f_K(\chi(\bar z))/r_0)]\,((1+\bar z)/1.45)^{s_3}`$ on the data vector (Y6 eq. 23 and the lighthouse redshift factor; [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md)) |
| `CLUSTER_HMF_ALPHA_FIXED` (0), `_NORMALIZED` (1) | `cluster.hmf_alpha_mode` | the amplitude $`\alpha`$ of the Tinker et al. ([2010](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T)) multiplicity: 0.368 at every $`z`$ (the DES convention), or normalized by $`\int b(\nu)f(\nu)\,d\nu=1`$ (the comment gives counts 3–9% lower) |
| `CLUSTER_ZDIST_ZLOW` (0), `CLUSTER_ZDIST_ZMID` (1) | none (an argument of `set_cluster_zdist`) | the $`z`$ column of the selection-kernel table lists left cell edges, or the sample points |
| `CLUSTER_PROBE_N`, `_CS`, `_CC`, `_CG` (0–3), `NCLUSTER_PROBES` | `cluster.probe[]` | the slots of counts, cluster lensing, $`w_{cc}`$, $`w_{cg}`$ |

The index names used by every cluster function are listed in its comment: `ni`, `nj` a cluster redshift ($`z_\lambda`$) bin, `nl` an observed-richness bin, `ns` a source bin, `ng` a lens bin. Units are the library's: $`\chi`$ in $`c/H_0`$, $`k`$ in $`(c/H_0)^{-1}`$, $`M`$ in $`M_\odot/h`$ ($`M_\mathrm{200m}`$), number densities in $`(c/H_0)^{-3}`$, `survey.area` in $`\mathrm{deg}^2`$.

In the notation of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K)), the richness bins are their $`\lambda_\alpha`$, and `mor` holds the parameters of their mass–richness relation (Eq. 2), here written for $`\ln\lambda`$ given $`M`$ rather than for $`\bar M(\lambda)`$.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **Fields with no setter** (`cluster.m`, the pivots). Widen `cluster.m` to $`10^{11}`$–$`10^{17}\thinspace M_\odot/h`$ and check that the counts change by less than 0.1%; move the pivots and refit the mass–richness parameters, and the likelihood's maximum should be unchanged (the pivots only reparametrize the model).

### clusterparams

The type of `cluster`, by group:

| Group | Fields | Set by |
| --- | --- | --- |
| Cache keys | `random_model`, `random_zdist`, `random_mor`, `random_selection`, `random_pairs`, `random_area` | the setters of [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md), from `RandomNumber`, only when a value changes; all redrawn by [`reset_cluster`](generic_interface_cluster.cpp.md#cosmolike_interfacereset_cluster) except `random_area` |
| Model choices | `mor_model`, `kernel_mode`, `selection_model`, `ytransform` (cluster lensing as $`\Sigma = Y\gamma_t`$, or $`\gamma_t`$), `include_ia`, `magnification` ($`C_c`$, eq. 28: $`-2`$) | [`init_cluster_model`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_cluster_model); `hmf_alpha_mode` by [`init_cluster_hmf_alpha_mode`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_cluster_hmf_alpha_mode) |
| Pivots | `mor_pivot_mass`, `mor_pivot_1pz` | reset only (Tests to run, 1) |
| Probes | `probe[NCLUSTER_PROBES]` | [`init_probes_cluster`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_probes_cluster), [`init_cluster_probes`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_cluster_probes) |
| Richness bins | `richness_nbin`, `richness[2][]` (the $`\lambda_\mathrm{obs}`$ edges) | [`init_cluster_richness_bins`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_cluster_richness_bins) |
| Redshift bins | `zdist_nbin`, `zdist_nz`, `zdist_table` (`[zdist_nbin+1][zdist_nz]`: the kernels $`\langle\phi_i\mid z\rangle`$, then the $`z`$ row), `zdist_zall`, `zdist_z[2][]` (each kernel's support), `zbin[2][]` (the nominal $`z_\lambda`$ edges) | [`set_cluster_zdist`](generic_interface_cluster.cpp.md#cosmolike_interfaceset_cluster_zdist) |
| Area | `area_nz`, `area_table[2][area_nz]` ($`z`$, $`\mathrm{deg}^2`$); `area_nz = 0` keeps `survey.area` | [`set_cluster_area`](generic_interface_cluster.cpp.md#cosmolike_interfaceset_cluster_area); read only by the counts |
| Pairs | `cs_npowerspectra`, `cg_npowerspectra`, `cc_npowerspectra`; `cg_lens_bin[]` (lens bin of each cluster bin in $`w_{cg}`$, $`-1`$ for none) | the counts by the pair maps of [`cluster_pair_maps`](redshift_spline_cluster.c.md#cluster_pair_maps); `cg_lens_bin` by [`init_cluster_pairs`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_cluster_pairs) |
| Nuisance | `mor[]` = $`\{\ln\lambda_0, A_\lambda, \sigma_\mathrm{int}, B_\lambda\}`$ ("lighthouse order"); `selection[]` (Y6: $`b_{s1}`$, $`b_{s2}`$, $`r_0`$ in comoving $`\mathrm{Mpc}/h`$, a power of $`(1+\bar z)/1.45`$; Y1: $`b_{s0}`$, $`b_{s1}`$, $`b_{s2}`$) | [`set_nuisance_cluster_mor`](generic_interface_cluster.cpp.md#cosmolike_interfaceset_nuisance_cluster_mor), [`set_nuisance_cluster_selection`](generic_interface_cluster.cpp.md#cosmolike_interfaceset_nuisance_cluster_selection) |
| Mass range | `m[2]`, $`M_\odot/h`$ | reset only (Tests to run, 1) |

The comment on `zdist_table` says the two readings of its $`z`$ column (`CLUSTER_ZDIST_ZLOW`, `_ZMID`) differ by half a cell, about 1–2% of the lowest bin's counts for the Cardinal table ($`dz = 0.01`$); the comment on `area_table` says the Cardinal effective area falls from 4143 $`\mathrm{deg}^2`$ below $`z = 0.42`$ to 69% of that at $`z = 0.65`$ and 8% at $`z = 0.75`$.
