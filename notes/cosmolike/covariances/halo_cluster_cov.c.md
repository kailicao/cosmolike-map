## Explanation

**Purpose.** This file samples the core's halo model and richness selection on a mass and wavenumber grid that the covariance chooses, independently of the data vector's tables, and returns them with their mass axis kept, so that [[cosmolike/covariances/moments_cluster_cov.c]] can integrate the selected moments, or Python can inspect them (`cosmolike/covariances/README.md`, lines 977–989, "Selected halo mass integrals").

**How it fits.**
- **Inputs:** scale factors, wavenumbers, $\ln M$ nodes, and their weights from the caller; the core's readers $\sigma^2_\mathrm{cb}$ ([[cosmolike/cosmo3D.c#sigma2|`sigma2`]]), [[cosmolike/halo.c#dlognudlogm|`dlognudlogm`]], [[cosmolike/halo.c#fnu|`fnu`]], [[cosmolike/halo.c#hb1nu|`hb1nu`]], [[cosmolike/halo.c#conc|`conc`]], [[cosmolike/halo.c#u_nfw_c|`u_nfw_c`]], and the richness selection [[cosmolike/halo_cluster.c#prob_richness_bin_given_m|`prob_richness_bin_given_m`]]; `cosmology.rho_crit`, `cosmology.Omega_m`, `cluster.richness_nbin`, and `cluster.hmf_alpha_mode`.
- **Who calls it:** the production binding [[cosmolike/covariances/cluster_interface_cov.cpp#cosmolike_interface::covariance_cluster_halo_samples|`covariance_cluster_halo_samples`]] and the notebook wrapper [[cosmolike/covariances/cluster_wrapper_cov.cpp#cosmolike_interface::covariance_cluster_halo_samples_cpp|`covariance_cluster_halo_samples_cpp`]] (Python name `covariance_cluster_halo_samples`), which check the massless, NFW, lognormal, `selection_model = 0`, and `HMF_TINKER_2010` requirements first.
- **Output:** `weight[na][richness][mass]` in $(c/H_0)^{-3}$, `bias[na][mass]`, `profile[na][k][mass]` in $(c/H_0)^3$; passed to `covariance_cluster_moments`.

**The method.** At each scale factor and mass node,
$$\nu = \frac{1.686}{\sigma_\mathrm{cb}(M,a)},\qquad dn_\mathrm{sel} = d\ln M\;\frac{\bar\rho_\mathrm m}{M}\,f(\nu)\,A(a)\,\nu\,\frac{d\ln\nu}{d\ln M}\;S_\lambda(M,z),\qquad p(k|M) = \frac{M}{\bar\rho_\mathrm m}\,u_\mathrm{NFW}(k|M),$$
with $\bar\rho_\mathrm m$ = `cosmology.rho_crit*cosmology.Omega_m` (equal to $\bar\rho_\mathrm{cb}$ for the required massless neutrinos), $S_\lambda = P(\mathrm{bin}|M,z)$ entered once (a halo's membership indicator obeys $I^2 = I$), and $u = 1$ at $k = 0$, where `u_nfw_c` would give NaN. The Tinker et al. (2010) multiplicity $f(\nu) = \alpha\,[1+(\beta\nu)^{-2\phi}]\,\nu^{2\eta}e^{-\gamma\nu^2/2}$ has its amplitude set by `cluster.hmf_alpha_mode`: Normalized mode (`CLUSTER_HMF_ALPHA_NORMALIZED`) uses the core's $\alpha(a)$ from $\int b\,f\,d\nu = 1$, so $A = 1$; fixed mode (`CLUSTER_HMF_ALPHA_FIXED`, the DES convention) uses $\alpha = 0.368$ at every redshift, by the factor
$$A(a) = \frac{0.368\,[1+\beta^{-2\phi}]\,e^{-\gamma/2}}{f(1,a)},\qquad \beta = 0.589\,a^{-0.2},\ \gamma = 0.864\,a^{0.01},\ \phi = -0.729\,a^{0.08},$$
evaluated at $\nu = 1$ with $a$ held at 0.25 beyond $z = 3$. Since both modes share $\beta$, $\gamma$, $\phi$, and $\eta$, the two $f(\nu)$ differ only by this constant per scale factor.

**Design.** The core readers that build lazy tables are each called once on the calling thread before the parallel loops (an unsupported model also stops there); the loops then only read. Abundance, bias, and concentration are computed once per $(a, M)$ and shared by every richness bin and every $k$; two adjacent mass nodes per SIMD register; no sum across workers. The developers' working notes record agreement with scalar references (weights to $5\times10^{-14}$, profiles to $3\times10^{-15}$, bias bitwise), bitwise results on 1 to 8 threads, and a finite-difference check of the SSC shell response.

## Questions for the experts

1. **$\bar\rho_\mathrm m$ against $\bar\rho_\mathrm{cb}$.** The abundance uses `rho_crit*Omega_m`, while [[cosmolike/covariances/halo_cov.c]] uses $\bar\rho_\mathrm{cb}$ from `omega_halo_field`. They agree only for massless neutrinos, which the binding requires; is a massive-neutrino cluster covariance planned, and which density should the profile then use?

## Tests to run

1. **Tinker coefficients written twice.** Evaluate the fixed-mode factor against the ratio taken from [[cosmolike/halo.c]]'s `fnu` over $\nu$ and $z$; they should agree to rounding.
2. **The selection response to $\delta_b$** (the super-sample terms). Add a selection response proportional to $b_{s1}-1$ to the cluster terms of the super-sample covariance, with $b_{s1}$ at the values of the priors of To et al. (2025, arXiv:2503.13631, Eq. 23), and compare the cluster parameter errors with and without it; a change below 5% of the errors means holding the selection fixed is acceptable. To et al. model the environment only as an extra bias, not as a response to $\delta_b$ (Section II.4).
