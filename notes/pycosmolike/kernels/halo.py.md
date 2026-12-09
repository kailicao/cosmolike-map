## Explanation

**Purpose.** The halo model in compiled form: the mass function's multiplicity, the halo bias, the concentration, and the NFW profile as twins of the translation's `_translated/cosmolike/halo.py` (the C's [cosmolike/halo.c](../../cosmolike/halo.c.md)), the one-halo sums of the HOD galaxy spectra, and the halo-model terms of the covariance (the halo moments, the response to a long-wavelength mode, and the trispectrum; the C's [cosmolike/covariances/halo_cov.c](../../cosmolike/covariances/halo_cov.c.md) and [cosmolike/covariances/non_gaussian_cov.c](../../cosmolike/covariances/non_gaussian_cov.c.md)). No class calls them directly: The translation's `halo`, `covariances/halo_cov`, and `covariances/non_gaussian_cov` call them, and through those, the HOD spectra of the data vector (handed to the translation's engines, [pycosmolike/twopoint/two_point.py](../twopoint/two_point.py.md)) and the non-Gaussian parts of [Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890) (through the bindings it calls, `covariance_halo_moments`, `covariance_halo_response`, and `covariance_halo_trispectrum`).

**The halo model's twins** (compiled into the kernels below):

| Twin | What it returns | The C |
| --- | --- | --- |
| `_fnu_core_nb` | the multiplicity function $`f(\nu)`$ of the mass function, its parameters packed in an array | [fnu_core](../../cosmolike/halo.c.md#fnu_core) |
| `_hb1nu_core_nb` | the linear halo bias $`b_1(\nu)`$ | [hb1nu_core](../../cosmolike/halo.c.md#hb1nu_core) |
| `_conc_nb` | the concentration $`c(M, a)`$, the variance read from the $`\sigma^2`$ tables ([pycosmolike/kernels/background.py](background.py.md)) | [conc](../../cosmolike/halo.c.md#conc) |
| `_nfw_pos_nb`, `_nfw_um_nb` | the NFW profile's Fourier transform $`u(k \mid M)`$ from its table, or its asymptotic series beyond $`t = 50`$ (`NFW_TASY`) | [nfw_pos](../../cosmolike/halo.c.md#nfw_pos), [nfw_um](../../cosmolike/halo.c.md#nfw_um) |
| `_nfw_pos4_lane_nb`, `_nfw_G_asym4_lane_nb`, `_nfw_um4_lane_nb` | one lane of the C's four-wide versions | [nfw_um4](../../cosmolike/halo.c.md#nfw_um4) |
| [_halo_wynn_cov_nb](#_halo_wynn_cov_nb) | Wynn's $`\epsilon`$ extrapolation of the low-mass tail | [halo_wynn_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L71-L116) |

**The kernels.**

| Kernel | What it computes | The C |
| --- | --- | --- |
| `_halo_1h_coarse_nb` | the coarse row in $`\ln k`$ of the one-halo sum of $`P_\mathrm{gm}`$ or $`P_\mathrm{gg}`$, four mass nodes per step as the C's `nfw_um4` steps | [p_gm](../../cosmolike/halo.c.md#p_gm), [p_gg](../../cosmolike/halo.c.md#p_gg) |
| `_halo_moments_cov_weights_nb` | stage 2 of the moments: the five mass weights and the concentration at each $`(a, M)`$, and each row's completion weight below the lowest mass | [halo_moments_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L226-L825) |
| `_halo_moments_cov_profile_nb` (parallel) | stage 3: $`u(k \mid M)`$ at every $`(a, k, M)`$ and at the completion halo | the same |
| `_halo_moments_cov_i11_nb` | stage 4a: $`I_1^1(k)`$, the nodes above the tail, then the tail panels downward with Wynn's extrapolation, plus the completion term | the same |
| `_halo_moments_cov_pairs_nb` (parallel) | stage 4b: the five pair moments of each $`(K, Q)`$ of the upper triangle | the same |
| `_halo_response_cov_nb` | $`P_\mathrm{halo}`$ and its response (below) | [halo_response_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/non_gaussian_cov.c#L92-L258) |
| `_halo_trispectrum_cov_nb` | the trispectrum's 1h, 2h (1+3), 2h (2+2), 3h, and 4h terms | [halo_trispectrum_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/non_gaussian_cov.c#L317-L532) |

**The response and the trispectrum** are those of the C's page ([cosmolike/covariances/non_gaussian_cov.c](../../cosmolike/covariances/non_gaussian_cov.c.md)): with $`P_\mathrm{2h} = (I_1^1)^2P_\mathrm{lin}`$,

```math
P_\mathrm{halo} = P_\mathrm{2h} + I_2^0,\qquad \frac{\partial P_\mathrm{halo}}{\partial\delta_b} = (g - d\,n)\,P_\mathrm{2h} + I_2^1,
```

with the coefficients $`g`$ and $`d`$ and the slope $`n`$ passed in (`Covariance` passes $`47/21`$, $`1/3`$, and the slope of $`\ln P_\mathrm{2h}`$), the fractional response optionally moved onto a target power; the trispectrum terms are $`I_4^0(K,K,Q,Q)`$, $`2\big[P_K\,I_1^1(K)\,I_3^1(K,Q,Q) + P_Q\,I_1^1(Q)\,I_3^1(K,K,Q)\big]`$, $`2\,I_2^1(K,Q)^2\langle P\rangle`$, $`4\,I_2^1(K,Q)\,I_1^1(K)\,I_1^1(Q)\langle B_\mathrm{tree}\rangle`$, and $`\big[I_1^1(K)\,I_1^1(Q)\big]^2\langle T_\mathrm{tree}\rangle`$, the angular averages from the tree-level kernels of [pycosmolike/kernels/covariance.py](covariance.py.md).

**Bits.** The C computes these on SIMD registers with fused multiply-adds; each kernel computes one lane's arithmetic per point, with [fma](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_accel.py#L54-L63) where the C fuses (for example $`g - d\,n`$ as one fused negated multiply-add), so that each value is formed by the C's operations and is the translation's bit for bit. The two parallel kernels spread independent rows over the threads, so their results do not depend on the number of threads.

### _halo_wynn_cov_nb

From the eleven partial integrals of the tail panels, the $`\epsilon`$ table column by column; it stops and returns the last estimate when a difference vanishes, an entry is not finite, or the change between successive odd-column estimates grows.
