## Explanation

Declares the two cluster radial weights defined in [[cosmolike/radial_weights_cluster.c]], with C linkage: [[cosmolike/radial_weights_cluster.c#W_cluster|`W_cluster`]], `nz_cluster` times $H/H_0$, which the richness-weighted bias multiplies in the two-halo terms, and [[cosmolike/radial_weights_cluster.c#W_mag_cluster|`W_mag_cluster`]], $\tfrac32\Omega_m f_K/a$ times `g_cluster`, which enters with `cluster.magnification` ($C_c = -2$).
