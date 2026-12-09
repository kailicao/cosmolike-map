## Explanation

**Purpose.** This file gives the galaxy-bias coefficients of lens bin `ni` at redshift $`z`$: the linear bias $`b_1`$ ([`gb1`](#gb1)), the quadratic $`b_2`$ ([`gb2`](#gb2)), the tidal $`b_{s^2}`$ ([`gbs2`](#gbs2)), the third-order $`b_3`$ ([`gb3`](#gb3)), the magnification bias $`b_\mathrm{mag}`$ ([`gbmag`](#gbmag)), and the higher-derivative coefficient $`b_K`$ ([`gbK`](#gbk)). Each one dispatches on a model code and evaluates a short formula of the per-bin amplitudes; there is no cache.

**How it fits.**
- **Inputs:** the amplitudes `nuisance.gb[i][ni]`, one row per coefficient in the order $`b_1, b_2, b_{s^2}, b_3, b_\mathrm{mag}, b_K`$ (set by the interface's `set_nuisance_*_bias` functions), and the model codes `like.galaxy_bias_model[i]`, in the same slot order, set by `init_bias` in [cosmolike/generic_interface.cpp](generic_interface.cpp.md) from the Python side. The codes are the macros of [cosmolike/bias.h](bias.h.md). Two models also read the bin's redshift range `redshift.clustering_zdist_z[RANGE_MIN][ni]`, `[RANGE_MAX][ni]` and its mean (through [`zmean`](redshift_spline.c.md#zmean)), and the growth factor [`growfac`](cosmo3D.c.md#growfac).
- **Who calls it:** the galaxy kernels of the Limber and non-Limber spectra in [cosmolike/cosmo2D.c](cosmo2D.c.md) ($`W_\mathrm{gal}\,b_1`$, $`W_\mathrm{mag}\,b_\mathrm{mag}`$, and the one-loop bias terms with $`b_2`$, $`b_{s^2}`$, $`b_3`$, $`b_K`$), [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md), [cosmolike/redshift_spline.c](redshift_spline.c.md), and the covariance's radial windows in [cosmolike/covariances/spectra_cov.c](covariances/spectra_cov.c.md). Several callers make a throw-away call (`(void) gb1(0.1, 0)`) before a parallel region, so that a bad model code stops the program outside it.
- **Output:** a number per call.

**The models of $`b_1`$** (`like.galaxy_bias_model[0]`), with $`b_i`$ = `nuisance.gb[0][i]` and $`D`$ the growth factor:

| Code | $`b_1(z)`$ for bin $`i`$ |
| --- | --- |
| `B1_PER_BIN` (0) | $`b_i`$, constant in $`z`$ (Krause & Eifler [2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 9: $`b_\mathrm{g}^i`$) |
| `B1_PER_BIN_EVOLV` (1) | $`b_i\,(1+z)/(1+\bar z^i)`$, with $`\bar z^i`$ the bin's mean redshift (`zmean`) |
| `B1_PER_BIN_PASS_EVOLV` (2) | $`1 + (b_i-1)\,D(z_\mathrm{mid}^i)/D(z)`$, with $`z_\mathrm{mid}^i`$ the midpoint of the bin's range: the bias of a passively evolving population, $`b_i`$ at the bin's center |
| `B1_GROWTH_SCALING` (3) | $`b_0/D(z)`$: one amplitude, `nuisance.gb[0][0]`, for every bin |
| `B1_POWER_LAW` (4) | $`b_0\,(1+z)^{\alpha}`$, with $`b_0`$ = `nuisance.gb[0][0]` and $`\alpha`$ = `nuisance.gb[0][1]` for every bin |

In the last two models the row `nuisance.gb[0]` no longer holds one value per bin: Its first one or two slots are global parameters.

**The higher-order coefficients**, each per bin (`*_PER_BIN`, 0) or derived from $`b_1`$ (`*_FROM_B1`, 1):

```math
b_2 = 0.412 - 2.143\,b_1 + 0.929\,b_1^2 + 0.008\,b_1^3,\qquad b_{s^2} = -\frac{4}{7}\,(b_1-1),\qquad b_3 = b_1-1.
```

The code's comments attribute the first to Lazeyras et al. ([2016](https://ui.adsabs.harvard.edu/abs/2016JCAP...02..018L), Eq. 5.2; arXiv:1511.01096) and the second to arXiv:1405.1447 (the coevolution, or local Lagrangian, relation); $`b_3`$ has no reference. $`b_\mathrm{mag}`$ and $`b_K`$ have only the per-bin model.

**Design.** Six functions of the same shape: a check of `ni`, a `switch` on the model code, `log_fatal` and `exit(1)` on an unknown code. The argument `z` is unused by `gbmag`, `gbK`, and the per-bin models.

## Questions for the experts

1. **$`b_3 = b_1 - 1`$.** `B3_FROM_B1` sets $`b_3 = b_1 - 1`$. The coevolution value usually quoted for the third-order nonlocal bias is $`b_\mathrm{3nl} = \frac{32}{315}(b_1-1)`$ (arXiv:1405.1447). Which definition of $`b_3`$ does the one-loop term in `cosmo2D.c` (the `d1p3` correlator) expect, and is the factor $`32/315`$ missing? **Our partial reading (Nov 6, 2026, from the papers and code):** In Saito et al. the third-order term is $`b_\mathrm{3nl}\thinspace\sigma_3^2(k)P(k)`$, with the coevolution value $`b_\mathrm{3nl} = \frac{32}{315}(b_1-1)`$ (Saito et al. [2014](https://ui.adsabs.harvard.edu/abs/2014PhRvD..90l3522S), arXiv:1405.1447, Eqs. 12 and 42), so the code's $`\frac12 b_3\thinspace P_\mathrm{d1p3}`$ with $`b_3 = b_1-1`$ agrees with the paper only if `tab_d1d3` already holds $`\frac{64}{315}\sigma_3^2(k)P_\mathrm{lin}(k)`$. What remains: The table's normalization, which has no stated source (Tests to run, 3).
2. **The pivot redshifts.** `B1_PER_BIN_EVOLV` pivots at the bin's mean redshift, `B1_PER_BIN_PASS_EVOLV` at the midpoint of its range. Do the two models call for different pivots?

## Tests to run

1. **The bin check admits $`-1`$** (suspected bug 1). Search the callers for `ni = -1` and add an assertion `ni >= 0` to every function; a Roman run should never fire it. **Searched (Nov 20, 2026):** No call of the six functions in the core passes $`-1`$ or another negative constant; each passes a bin index (a loop index or the caller's own bin argument) or the literal 0 (the warm-up calls, such as `gb1(0.1, 0)`). **Run (Dec 3, 2026), with the translation:** In one real-space data vector of DC1 (the plain loops), every call of `gb1` and `gbmag` has a bin index from 0 to 7 (about 442,000 calls from six callers); `gb2`, `gbs2`, `gb3`, and `gbK` are not called in DC1's model.
2. **The fixed exponent 1.0** (`B1_PER_BIN_EVOLV`). Free the exponent in a simulated analysis; if the cosmological constraints shift by less than $`0.1\thinspace\sigma`$, the fixed value suffices.
3. **The normalization of `tab_d1d3`** (`B3_FROM_B1`). Compute $`\sigma_3^2(k)P_\mathrm{lin}(k)`$ with FAST-PT's `sig3nl` for the cosmology the table was made with, and take the ratio of `tab_d1d3` to it at $`k \lt{} 0.3\,h/\mathrm{Mpc}`$; a constant ratio of $`64/315 \approx 0.203`$ means $`b_3 = b_1 - 1`$ is right, while a ratio of 2 means the factor $`32/315`$ is missing. **Run (Dec 3, 2026), with DC1's linear spectrum standing in for the table's unknown cosmology:** The ratio of `tab_d1d3` to FAST-PT's `sig3nl` (version 4.1.1) is not constant: 0.64 at $`k = 10^{-3}\,h/\mathrm{Mpc}`$, 0.93 at 0.03, 1.23 at 0.1, and 1.39 at 0.3. It is near neither $`64/315`$ nor 2, so the test cannot decide between them; the table and `sig3nl` differ in shape by a factor of 2.2 over these scales, which points to a different convention or $`k`$ axis rather than to the cosmology (an inference). Where the table comes from is asked on [cosmolike/pt_cfastpt.h](pt_cfastpt.h.md), question 1.

## Bugs, by priority

1. **(d)** **Suspected.** **An out-of-bounds read at `ni = -1`.** The range check of all six functions lets `ni = -1` through, and the function then reads `nuisance.gb[k][-1]` (memory before the row; for $`k=0`$, before the array) and, in `B1_PER_BIN_EVOLV`, calls `zmean(-1)`, which stops the program. No caller in the code passes $`-1`$ today; one that did would read unrelated memory without an error. **A possible fix:** Test `ni < 0 || ni > redshift.clustering_nbin - 1`.

### gb1

The linear galaxy bias $`b_1(z)`$ of lens bin `ni`, under the model `like.galaxy_bias_model[0]` (table above). `B1_PER_BIN_PASS_EVOLV` evaluates `growfac` twice per call, at $`z`$ and at the bin's midpoint.

### gb2

The quadratic bias $`b_2`$: per bin, or the cubic fit in $`b_1`$ above (Lazeyras et al. 2016, after the code's comment).

### gbs2

The tidal bias $`b_{s^2}`$: per bin, or $`-\frac{4}{7}(b_1-1)`$.

### gb3

The third-order bias: per bin, or $`b_1-1`$ (question 1).

### gbmag

The magnification bias $`b_\mathrm{mag}^i`$ = `nuisance.gb[4][ni]` (Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 2.6), which the callers multiply into the magnification kernel [`W_mag`](radial_weights.c.md#w_mag). Only the per-bin model exists.

### gbK

The higher-derivative bias coefficient $`b_K`$ = `nuisance.gb[5][ni]`, the coefficient of the $`k^2 P`$ term in `cosmo2D.c` (the comment of `init_bias` in `generic_interface.cpp` calls it the "nonlocal bias"). Only the per-bin model exists.
