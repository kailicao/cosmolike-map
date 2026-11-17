## Explanation

Declares the four Gaussian-covariance building blocks defined in [cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md) ([`gaussian_wick_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L99-L168), [`gaussian_project_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431), [`annulus_pair_area_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L471-L495), [`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622)) with C linkage, each parameter commented with its units and array shape. The header states the contract shared by all four: They are stateless, the caller owns every array, and two-dimensional arrays are row pointers, compatible with the padded rows of `malloc2d` ([cosmolike/basics.h](../basics.h.md)).

The one definition here is the enum [`probe_cov`](#probe_cov).

### probe_cov

The four real-space estimators of the 3x2pt covariance, in this order: `XI_PLUS_COV` (0, $`\xi_+`$), `XI_MINUS_COV` (1, $`\xi_-`$), `GAMMA_T_COV` (2, $`\gamma_t`$, the lens field first), and `W_THETA_COV` (3, $`w`$). Source ellipticity dispersions are per component. The values are part of the interface: They also select the operator row block `probe*nbin+bin` built by [cosmolike/covariances/operators_cov.c](operators_cov.c.md), and the Python wrappers pass them as integers.
