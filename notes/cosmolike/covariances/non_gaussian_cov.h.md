## Explanation

Declares the two halo-model assemblers of the non-Gaussian covariance, defined in [cosmolike/covariances/non_gaussian_cov.c](non_gaussian_cov.c.md), with C linkage:

- [`halo_response_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/non_gaussian_cov.c#L92-L258): the halo power $`P_\mathrm{halo} = (I_1^1)^2P_\mathrm{lin} + I_2^0`$ and its response to a background density, $`D_\mathrm{halo} = (g - d\cdot n_X)\,(I_1^1)^2P_\mathrm{lin} + I_2^1`$, from six input rows ($`P_\mathrm{lin}`$, $`P_\mathrm{target}`$, $`I_1^1`$, $`I_2^0(k,k)`$, $`I_2^1(k,k)`$, the slope $`n_X`$), with the coefficients $`g`$, $`d`$, and the slope's spectrum chosen by the caller; `fractional` = 1 returns $`(D_\mathrm{halo}/P_\mathrm{halo})\,P_\mathrm{target}`$.
- [`halo_trispectrum_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/non_gaussian_cov.c#L317-L532): the five halo terms of the angle-averaged connected trispectrum (1h, 2h(1+3), 2h(2+2), 3h, 4h), each in $`L^9`$, from the moments of [cosmolike/covariances/halo_cov.h](halo_cov.h.md) and the tree averages of [cosmolike/covariances/perturbation_cov.h](perturbation_cov.h.md).

The comments give the formulas of both (see the source file's page) and state that no survey factor is added.
