## Explanation

**Purpose.** The two radial weights of the cluster sample in the Limber integrals of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md), written with the conventions of [cosmolike/radial_weights.c](radial_weights.c.md): [`W_cluster`](#w_cluster), the analog of `W_gal` (a density per unit comoving distance), and [`W_mag_cluster`](#w_mag_cluster), the analog of `W_mag`. Neither applies a bias or an amplitude: The callers multiply `W_cluster` by the richness-weighted bias $`b_\alpha(a)`$ ([`bcl_richness`](halo_cluster.c.md#bcl_richness); eq. 21 of arXiv 2503.13631, as the file's comment says) and `W_mag_cluster` by `cluster.magnification` ($`C_c`$, eq. 28).

**How it fits.**
- **Inputs:** the scale factor $`a`$, a cluster bin `ni`, a richness bin `nl`, and from the caller $`H(a)/H_0`$ or $`f_K(\chi(a))`$, computed once per quadrature node ([`cosmo_nodes`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L404-L408)); the globals `cluster.zdist_nbin` and `cosmology.Omega_m`.
- **Who calls it:** the Limber integrands of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md), and the notebook wrappers [`W_cluster_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L752-L760) and [`W_mag_cluster_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L829-L837).
- **What it calls:** [`nz_cluster`](redshift_spline_cluster.c.md#nz_cluster) and [`g_cluster`](redshift_spline_cluster.c.md#g_cluster), which hold the caches; this file has none.

**The weights.** With $`\chi`$ in units of $`c/H_0`$, $`dz/d\chi = H/H_0`$ and the lensing prefactor $`3H_0^2\Omega_m/(2c^2)`$ is $`\tfrac32\Omega_m`$:

```math
W_\mathrm{cl}^{i}(a) = n^{i}_{\mathrm{cl}}(z)\,\frac{H(z)}{H_0},\qquad W_\mathrm{mag,cl}^{i}(a) = \frac32\,\Omega_m\,\frac{f_K(\chi(a))}{a}\,g_\mathrm{cl}^{i}(a),\qquad z = 1/a - 1,
```

with $`n^i_\mathrm{cl}`$ (`nz_cluster`) the normalized redshift distribution of cluster bin $`i`$ and $`g^i_\mathrm{cl}`$ (`g_cluster`) its lensing efficiency. Since $`n^i_\mathrm{cl}`$ integrates to 1 over $`z`$, $`W^i_\mathrm{cl}`$ integrates to 1 over $`\chi`$; it is the cluster density weight $`q^i_{\delta_{\lambda_\alpha}}(\chi)`$ of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 6) normalized to unit integral, with the top-hat in $`z`$ replaced by the selection kernel $`\langle\phi_i\mid z\rangle`$. The richness bin `nl` matters only under the abundance kernel (`CLUSTER_KERNEL_ABUNDANCE`).

**Design.** Both functions stop the program (`log_fatal`, `exit(1)`) unless $`0\lt{}a\lt{}1`$ and `ni` is a valid bin, as in `radial_weights.c`. `W_mag_cluster` is nonzero over the whole foreground of the bin (the comment), so the magnification terms integrate beyond the bin's support.

### W_cluster

$`n^i_\mathrm{cl}(z)\,H/H_0`$: the density of the clusters of bin `ni` per unit comoving distance; 0 outside the support of the bin's selection kernel.

### W_mag_cluster

$`\tfrac32\Omega_m\,(f_K/a)\,g^i_\mathrm{cl}(a)`$, without $`C_c`$; it falls to 0 toward $`a = 1`$ only through $`f_K \to 0`$.
