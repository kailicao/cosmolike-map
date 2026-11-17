## Explanation

Declares the halo-model quantities of the cluster sample defined in [cosmolike/halo_cluster.c](halo_cluster.c.md), with C linkage, and documents them: built on the Tinker et al. ([2010](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T)) multiplicity, the halo bias, $`\sigma^2(M)`$, the concentration, and the NFW profile of [cosmolike/halo.c](halo.c.md) and [cosmolike/cosmo3D.c](cosmo3D.c.md), with $`M`$ in $`M_\odot/h`$ ($`M_\mathrm{200m}`$), $`k`$ in $`(c/H_0)^{-1}`$, number densities in $`(c/H_0)^{-3}`$, and $`P(k)`$ in $`(c/H_0)^3`$. The equation numbers are those of arXiv 2503.13631, as the comments give them.

- [`prob_richness_bin_given_m`](halo_cluster.c.md#prob_richness_bin_given_m): the probability that a halo of mass $`M`$ at $`z`$ has its observed richness in bin $`\alpha`$, a closed form (no table):
```math
\langle\ln\lambda\mid M,z\rangle = \mathtt{mor[0]} + \mathtt{mor[1]}\ln\frac{M}{M_\mathrm{piv}} + \mathtt{mor[3]}\ln\frac{1+z}{1+z_\mathrm{piv}},\qquad \sigma^2 = \mathtt{mor[2]}^2 + \frac{e^{\langle\ln\lambda\rangle}-1}{e^{2\langle\ln\lambda\rangle}},
```
```math
P(\alpha\mid M,z) = \tfrac12\left[\mathop{\mathrm{erf}}x_\mathrm{max} - \mathop{\mathrm{erf}}x_\mathrm{min}\right],\qquad x = \frac{\ln\lambda_\mathrm{edge} - \langle\ln\lambda\rangle}{\sqrt2\,\sigma},
```
the Poisson term only when $`\langle\ln\lambda\rangle \gt{} 0`$, and evaluated with `erfc` of the tails.
- [`ncl_richness`](halo_cluster.c.md#ncl_richness): $`n_\alpha(a) = \int d\ln M\,\frac{dn}{d\ln M}\,P(\alpha\mid M,z)`$ (eq. 16, inner integrals).
- [`bcl_richness`](halo_cluster.c.md#bcl_richness): $`b_\alpha(a) = \int d\ln M\,\frac{dn}{d\ln M}\,P(\alpha\mid M,z)\,b_\mathrm{h}(M,a)\,S(M,a)/n_\alpha(a)`$ (eq. 21), with $`S = 1`$, or the Y1 selection bias $`b_{s0}(M/M_\mathrm{piv})^{b_{s1}}((1+z)/(1+z_\mathrm{piv}))^{b_{s2}}`$ under `CLUSTER_SELECTION_Y1`.
- [`pcm_1h_richness`](halo_cluster.c.md#pcm_1h_richness): the one-halo cluster–matter spectrum $`P^{1h}_\alpha(k,a) = \int d\ln M\,\frac{dn}{d\ln M}\,P(\alpha\mid M,z)\,\frac{M}{\bar\rho_m}\,u_\mathrm{NFW}(k\mid M,a)/n_\alpha(a)`$ (eq. 22), and [`pcm_1h_richness_fill`](halo_cluster.c.md#pcm_1h_richness_fill), the same at $`n`$ points for every richness bin in one call (the read of the cluster-lensing Limber integrand; the comment says each value is bitwise the scalar call's).
- [`cluster_warmup`](halo_cluster.c.md#cluster_warmup): builds the lazily filled tables serially, those of `halo_cluster.c` (the one-halo table only when cluster lensing is in the data vector) and then those of [cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md); the interface calls it before any threaded loop.

The tables are filled over (richness bin, $`a`$ node) with Gauss–Legendre nodes in $`\ln M`$ on $`[\ln M_\mathrm{min}, \ln M_\mathrm{max}]`$ (`cluster.m`); their $`a`$ range covers every cluster bin's support and they return 0 outside it. Cache keys: `Ntable.random`, `cosmology.random`, `cluster.random_model`, `cluster.random_zdist`, `cluster.random_mor`, and `cluster.random_selection` under `CLUSTER_SELECTION_Y1`. The amplitude $`\alpha`$ of the multiplicity follows `cluster.hmf_alpha_mode` ([cosmolike/structs_cluster.h](structs_cluster.h.md)).
