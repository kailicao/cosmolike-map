## Explanation

Declares the four Gaussian-covariance building blocks defined in [[cosmolike/covariances/gaussian_cov.c]] ([[cosmolike/covariances/gaussian_cov.c#gaussian_wick_cov|`gaussian_wick_cov`]], [[cosmolike/covariances/gaussian_cov.c#gaussian_project_cov|`gaussian_project_cov`]], [[cosmolike/covariances/gaussian_cov.c#annulus_pair_area_cov|`annulus_pair_area_cov`]], [[cosmolike/covariances/gaussian_cov.c#gaussian_noise_pair_cov|`gaussian_noise_pair_cov`]]) with C linkage, each parameter commented with its units and array shape. The header states the contract shared by all four: They are stateless, the caller owns every array, and two-dimensional arrays are row pointers, compatible with the padded rows of `malloc2d` ([[cosmolike/basics.h]]).

The one definition here is the enum [[#probe_cov|`probe_cov`]].

### probe_cov

The four real-space estimators of the 3x2pt covariance, in this order: `XI_PLUS_COV` (0, $\xi_+$), `XI_MINUS_COV` (1, $\xi_-$), `GAMMA_T_COV` (2, $\gamma_t$, the lens field first), and `W_THETA_COV` (3, $w$). Source ellipticity dispersions are per component. The values are part of the interface: They also select the operator row block `probe*nbin+bin` built by [[cosmolike/covariances/operators_cov.c]], and the Python wrappers pass them as integers.
