## Explanation

**Purpose.** The two radial weights of the cluster sample in the Limber integrals of [[cosmolike/cosmo2D_cluster.c]], written with the conventions of [[cosmolike/radial_weights.c]]: [[#W_cluster|`W_cluster`]], the analog of `W_gal` (a density per unit comoving distance), and [[#W_mag_cluster|`W_mag_cluster`]], the analog of `W_mag`. Neither applies a bias or an amplitude: The callers multiply `W_cluster` by the richness-weighted bias $b_\alpha(a)$ ([[cosmolike/halo_cluster.c#bcl_richness|`bcl_richness`]]; eq. 21 of arXiv 2503.13631, as the file's comment says) and `W_mag_cluster` by `cluster.magnification` ($C_c$, eq. 28).

**How it fits.**
- **Inputs:** the scale factor $a$, a cluster bin `ni`, a richness bin `nl`, and from the caller $H(a)/H_0$ or $f_K(\chi(a))$, computed once per quadrature node ([[cosmolike/cosmo2D_cluster.c#cosmo_nodes|`cosmo_nodes`]]); the globals `cluster.zdist_nbin` and `cosmology.Omega_m`.
- **Who calls it:** the Limber integrands of [[cosmolike/cosmo2D_cluster.c]], and the notebook wrappers [[cosmolike/halo_wrapper_cluster.cpp#cosmolike_interface::W_cluster_cpp|`W_cluster_cpp`]] and [[cosmolike/halo_wrapper_cluster.cpp#cosmolike_interface::W_mag_cluster_cpp|`W_mag_cluster_cpp`]].
- **What it calls:** [[cosmolike/redshift_spline_cluster.c#nz_cluster|`nz_cluster`]] and [[cosmolike/redshift_spline_cluster.c#g_cluster|`g_cluster`]], which hold the caches; this file has none.

**The weights.** With $\chi$ in units of $c/H_0$, $dz/d\chi = H/H_0$ and the lensing prefactor $3H_0^2\Omega_m/(2c^2)$ is $\tfrac32\Omega_m$:

$$W_\mathrm{cl}^{i}(a) = n^{i}_{\mathrm{cl}}(z)\,\frac{H(z)}{H_0},\qquad W_\mathrm{mag,cl}^{i}(a) = \frac32\,\Omega_m\,\frac{f_K(\chi(a))}{a}\,g_\mathrm{cl}^{i}(a),\qquad z = 1/a - 1,$$

with $n^i_\mathrm{cl}$ (`nz_cluster`) the normalized redshift distribution of cluster bin $i$ and $g^i_\mathrm{cl}$ (`g_cluster`) its lensing efficiency. Since $n^i_\mathrm{cl}$ integrates to 1 over $z$, $W^i_\mathrm{cl}$ integrates to 1 over $\chi$; it is the cluster density weight $q^i_{\delta_{\lambda_\alpha}}(\chi)$ of Krause & Eifler (2017, Eq. 6) normalized to unit integral, with the top-hat in $z$ replaced by the selection kernel $\langle\phi_i\mid z\rangle$. The richness bin `nl` matters only under the abundance kernel (`CLUSTER_KERNEL_ABUNDANCE`).

**Design.** Both functions stop the program (`log_fatal`, `exit(1)`) unless $0<a<1$ and `ni` is a valid bin, as in `radial_weights.c`. `W_mag_cluster` is nonzero over the whole foreground of the bin (the comment), so the magnification terms integrate beyond the bin's support.

### W_cluster

$n^i_\mathrm{cl}(z)\,H/H_0$: the density of the clusters of bin `ni` per unit comoving distance; 0 outside the support of the bin's selection kernel.

### W_mag_cluster

$\tfrac32\Omega_m\,(f_K/a)\,g^i_\mathrm{cl}(a)$, without $C_c$; it falls to 0 toward $a = 1$ only through $f_K \to 0$.
