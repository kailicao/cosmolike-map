## Explanation

Declares [`halo_moments_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L226-L825), defined in [cosmolike/covariances/halo_cov.c](halo_cov.c.md), with C linkage: the halo mass moments of the cold-dark-matter-plus-baryon (cb) field shared by the super-sample and connected covariance,
```math
I_\mu^\beta(k_1,\dots,k_\mu) = \int d\ln M\,\frac{dn}{d\ln M}\,b_\beta\left(\frac{M}{\bar\rho_\mathrm{cb}}\right)^\mu\prod_{r=1}^{\mu}u(k_r|M),\qquad b_0 = 1,\ b_1 = b_\mathrm h(M),
```
named with $`\beta`$ first ($`I_1^1`$ is `I11`). The comments give the contract: $`k`$ in $`(c/H_0)^{-1}`$, $`a`$ from `limits.a_min` (included) to 1 (excluded), increasing $`\ln(M/[M_\odot/h])`$ panel edges inside the core's $`\sigma`$-table range; `moments` may be `NULL` to get `I11` alone. The output roles of `moments[5][na][nk(nk+1)/2]`, in the i-major upper-triangle order of $`(K,Q)`$ pairs: 0 $`I_2^0(K,Q)`$, 1 $`I_2^1(K,Q)`$, 2 $`I_3^1(K,Q,Q)`$, 3 $`I_3^1(K,K,Q)`$, 4 $`I_4^0(K,K,Q,Q)`$, in $`L^3`$, $`L^3`$, $`L^6`$, $`L^6`$, $`L^9`$ with $`L = c/H_0`$; `I11` is dimensionless and alone receives the low-mass completion. Eleven four-decade panels from $`10^{-40}`$ to $`10^4\,M_\odot/h`$ at the start of the edges switch on the Wynn extrapolation of `I11` (see the source file).
