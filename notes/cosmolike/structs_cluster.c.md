## Explanation

Defines the global `cluster` ([[cosmolike/structs_cluster.h#clusterparams|`clusterparams`]]), with its two table pointers `zdist_table` and `area_table` initialized to `NULL`, and its reset, [[#reset_cluster_struct|`reset_cluster_struct`]]. The only caller of the reset is [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::reset_cluster|`reset_cluster`]], which then draws fresh cache keys, so that no table built under an earlier model in the same process matches them.

### reset_cluster_struct

Sets every field to the defaults the comment attributes to the DES Y6 methods paper (arXiv 2503.13631): the lognormal mass–richness relation with $M_\mathrm{piv} = 5\times10^{14}\,M_\odot/h$ and $1+z_\mathrm{piv} = 1.45$ (the comment: $M_\mathrm{piv}$ "is not printed in the paper", it is the value of the lighthouse code the DES analyses ran), the volume kernel, the Y6 selection bias, $\alpha = 0.368$ fixed, the Y transform on, intrinsic alignments in the two-halo lensing term, $C_c = -2$, and the mass range $[10^{12}, 10^{16}]\,M_\odot/h$, which "brackets every halo that can reach $\lambda_\mathrm{obs} \ge 20$". All probes are off, all bin counts 0, `cg_lens_bin` $-1$, the nuisance arrays 0, and the cache keys 0. It frees the two tables with a single `free` each, which releases a whole [[cosmolike/basics.c#malloc2d|`malloc2d`]] block.
