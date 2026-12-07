## Explanation

**Purpose.** This file integrates the halo model over mass for the non-Gaussian covariance: the one-profile biased moment $`I_1^1(k)`$, needed by the two-halo terms and the super-sample response, and five pair moments with two to four profiles of one halo, needed by the halo trispectrum. They are moments of the cb field (cold dark matter plus baryons), normalized by $`M/\bar\rho_\mathrm{cb}`$, following the definition of Takada & Hu ([2013](https://ui.adsabs.harvard.edu/abs/2013PhRvD..87l3504T), arXiv:1302.6994, Eq. 25), as the comment cites. The file computes on its own mass panels and node counts and reuses the core's halo readers without changing any core setting (the comment, [line 186](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L186): "The core Ntable settings are never modified"; `cosmolike/covariances/README.md`, [lines 514–536](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L514-L536), "Halo mass integrals").

**How it fits.**
- **Inputs:** the caller's scale factors, wavenumbers, mass-panel edges, and rule size; the core's halo model: $`\sigma^2_\mathrm{cb}(M,a)`$ from [`sigma2`](../cosmo3D.c.md#sigma2), the multiplicity [`fnu`](../halo.c.md#fnu), [`dlognudlogm`](../halo.c.md#dlognudlogm), the bias [`hb1nu`](../halo.c.md#hb1nu), the concentration [`conc`](../halo.c.md#conc), the NFW transform [`u_nfw_c`](../halo.c.md#u_nfw_c), and the cb fraction [`omega_halo_field`](../cosmo3D.c.md#omega_halo_field) times `cosmology.rho_crit`. It reads `like.halo_model[3]` (must be `HALO_PROFILE_NFW`), `limits.a_min`, `limits.halo_sigma_min`, and `limits.halo_m`.
- **Who calls it:** the production binding [`covariance_halo_moments`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_halo_moments) and the notebook wrapper [`covariance_halo_moments_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_halo_moments_cpp) (Python name `covariance_halo_moments`; with `pair_moments=False` it returns `(i11, None)`). The Python survey assembly passes the results to the trispectrum and response of [cosmolike/covariances/non_gaussian_cov.c](non_gaussian_cov.c.md).
- **What it calls:** the readers above, the Gauss–Legendre tables of [`malloc_gslint_glfixed`](../basics.c.md#malloc_gslint_glfixed), and [`halo_wynn_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L71-L116).
- **Output:** caller-owned `i11[na][nk]` and, unless `NULL`, `moments[5][na][npair]` (roles in [cosmolike/covariances/halo_cov.h](halo_cov.h.md)).

**The method.**
1. *Mass rule.* One Gauss–Legendre rule of `nquad` nodes (64, 96, 128, …, 8192) per panel, shared by every $`a`$ and $`k`$. When the first twelve edges are $`\ln(10^{-40+4e})`$, $`e = 0,\dots,11`$ (within $`10^{-12}`$ in $`\ln M`$), the eleven tail panels below $`10^4\,M_\odot/h`$ get a smaller rule (32 nodes for `nquad` $`\le96`$, `nquad`/2 above).
2. *Halo statistics,* once per $`(a, M)`$: the peak height $`\nu = 1.686/\sigma_\mathrm{cb}(M,a)`$, the abundance, and the five weights
```math
dn = \frac{\bar\rho_\mathrm{cb}}{M}\,f(\nu)\,\nu\,\frac{d\ln\nu}{d\ln M}\,d\ln M,\qquad dn\,bV,\ dn\,V^2,\ dn\,bV^2,\ dn\,bV^3,\ dn\,V^4,\quad V = M/\bar\rho_\mathrm{cb}.
```
The core normalizes $`f`$ by $`\int b\,f\,d\nu = 1`$, so $`I_1^1(0)`$ should be 1.
3. *Completion of $`I_1^1`$.* A finite lower mass $`M_\mathrm{min}`$ misses part of $`\int dn\,bV`$; the missing weight $`A = 1 - E(0)`$ is given to halos of mass $`M_\mathrm{min}`$ (Mead et al. [2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...641A.130M), arXiv:2005.00009, Appendix A, as the comment cites):
```math
I_1^1(k) = E(k) + \big[1-E(0)\big]\,u(k|M_\mathrm{min}),
```
so that $`I_1^1(0) = 1`$ at every $`a`$. With the default tail, $`E(k)`$ is the Wynn limit of the eleven partial integrals down to $`1, 10^{-4},\dots,10^{-40}\,M_\odot/h`$ (for each $`k`$, and at $`k = 0`$ for the completion); otherwise $`E`$ is the finite integral. The higher moments get neither extrapolation nor completion: Their extra powers of $`M`$ suppress small halos (the README's table gives changes below $`3\times10^{-7}`$ from a $`10^4`$ to a $`10^{-20}`$ cutoff).
4. *Profiles* $`u(k|M)`$, once per $`(a, k, M)`$ plus the $`M_\mathrm{min}`$ slot; $`u = 1`$ at $`k = 0`$.
5. *Sums.* $`I_1^1`$ two wavenumbers per SIMD register, adding the nodes above $`10^4`$ first and then the tail panels downward (the order of the zero-$`k`$ sums, so the two agree exactly at $`k = 0`$); the five pair moments two pairs per register, in increasing mass:
```math
I_2^0 = \sum dn\,V^2u_Ku_Q,\ \ I_2^1 = \sum dn\,bV^2u_Ku_Q,\ \ I_3^1(K,Q,Q) = \sum dn\,bV^3u_Ku_Q^2,\ \ I_3^1(K,K,Q) = \sum dn\,bV^3u_K^2u_Q,\ \ I_4^0 = \sum dn\,V^4u_K^2u_Q^2.
```

**Design.** The function is entered by one thread; each lazy core table is built by one serial call to its reader before the parallel loops, which then only read. Every output is summed by one worker in a fixed order, so the results are the same on any number of threads. Small requests split each profile row into mass chunks so that all workers have work. The comment and the README stress the scope: These are cb moments with the core's $`M_{200\mathrm m}`$ NFW profile (radius from $`200\bar\rho_\mathrm m`$), not a complete total-matter trispectrum with massive neutrinos; and the tail down to $`10^{-40}\,M_\odot/h`$ is a numerical continuation of the fitted model, not a calibrated population. The developers' working notes record the mass-rule convergence (the maximum relative change of the pair moments falls from $`3.2\times10^{-2}`$ for 64 → 128 nodes per panel to $`9.5\times10^{-8}`$ for 512 → 1024) and bitwise agreement on 1, 4, and 8 threads.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **$`a = 1`$ excluded.** Find the largest $`a`$ the radial rules of the Roman shells request; if it stays below 1, the check never acts. **Run (Dec 3, 2026), with pycosmolike's translation:** In DC1's covariance at full accuracy, `halo_moments_cov` receives 1,344 scale factors in 168 calls, from 0.20002 to 0.99996, so the check on $`a \ge 1`$ never acts.
2. **The total mass integral.** Compute $`\int f\thinspace d\nu`$ on the default tail; if it exceeds 1, compare $`I_2^0`$ and $`I_4^0`$ with the tail cut so that it equals 1, a change above 0.1% showing that it matters. **Run (Dec 3, 2026), with the translation:** From the mass weights of every call in DC1's full covariance (672 values of $`a`$ from 0.2 to 0.99996), the mass fraction in halos never exceeds 1 on the default tail: at most 0.9963 down to $`10^{-40}\,M_\odot/h`$. So the second half of the test has nothing to cut.
3. **$`\delta_c = 1.686`$ hard-coded.** Replace it by its cosmology-dependent value and compare the halo moments; a change above 0.1% shows that it matters. **Run (Dec 3, 2026), with the translation:** With the cosmology-dependent $`\delta_c(a)`$ of Nakamura & Suto (1997) in the halo bias's peak height (the mass function left as a function of $`\sigma`$), DC1's super-sample covariance changes by 1.3% at the median, the connected part by up to 1.5%, and the $`\chi^2`$ of a draw by 0.23: The value matters for the covariance. The halo moments themselves were not compared.
4. **The NFW radius with massive neutrinos** (the halo terms). At $`\sum m_\nu = 0.06`$ and $`0.3`$ $`\mathrm{eV}`$, compute the halo terms of the covariance with $`r_{200}`$ from $`\bar\rho_\mathrm{cb}`$ and from $`\bar\rho_\mathrm m`$, and compare the diagonal over the scales kept; a change below 1% means the choice does not matter. Castorina et al. define the mass with $`\bar\rho_\mathrm{cdm}`$ but no spherical-overdensity radius (Castorina et al. [2014](https://ui.adsabs.harvard.edu/abs/2014JCAP...02..049C), arXiv:1311.1212, Eq. 2.16).
