## Explanation

**Purpose.** FFTLog (Fang et al. 2020a, Eqs. 3.1–3.12), the transforms of the non-Limber engines: each radial kernel $`f(\chi)`$ of [pycosmolike/kernels/nonlimber.py](nonlimber.py.md), sampled on a logarithmic grid, is turned into its spherical Bessel transforms $`F_\ell(k)`$ for a block of multipoles. [forward](#forward) is phase 1 and [inverse](#inverse) phase 2, the translation's `cfftlog_ells_p1` and `cfftlog_ells_p2` ([cfftlog_ells_p1](../../cosmolike/cosmo2D.c.md#cfftlog_ells_p1), [cfftlog_ells_p2](../../cosmolike/cosmo2D.c.md#cfftlog_ells_p2)) without state. [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) calls both through its FFTLog settings ([FFTLogWork](../twopoint/two_point.py.md#fftlogwork): per component the power-law bias $`\nu`$, the derivative order, the window width, and the padding), and the translation's `cosmo2D` calls them for its own engines.

**Phase 1** ([forward](#forward)): Each active row is biased by $`x^{-\nu}`$, zero-padded, transformed by a real FFT, and the top of its spectrum tapered by the $`c`$-window,

```math
W(k) = \frac{k}{k_\mathrm{max}} - \frac{1}{2\pi}\sin\frac{2\pi k}{k_\mathrm{max}},\qquad k_\mathrm{max} = \left\lfloor \frac{N}{2}\,w \right\rfloor,
```

the coefficient $`N/2 - k`$ multiplied by $`W(k)`$ ($`w`$ the window width, between 0 and 1); the frequencies are $`\eta_m = 2\pi m/(N\,\Delta\ln x)`$.

**Phase 2** ([inverse](#inverse)): For each multipole $`\ell`$ of the block, the wavenumbers $`k_q = (\ell+1)/x_{N_x-1-q}`$, then each row's coefficients times a phase and the Gamma-function kernel, inverse-transformed and normalized by $`\sqrt\pi\,x^\nu/(4N(\ell+1)^\nu)`$. With $`z = \nu + i\eta_m`$, the kernel of derivative order 0 is

```math
g_\ell(z) = 2^{z}\,\frac{\Gamma\!\left(\frac{\ell+z}{2}\right)}{\Gamma\!\left(\frac{3+\ell-z}{2}\right)},
```

the $`g_\ell`$ of Fang et al. (2020a), Eqs. 3.1–3.6, and the orders 1 and 2 (their $`\tilde g_\ell(n, z)`$, Eqs. 3.7–3.12) are $`-(z-1)\,g_\ell(z-1)`$ and $`(z-1)(z-2)\,g_\ell(z-2)`$. $`\ln\Gamma`$ is Lanczos's approximation ($`g = 7`$, nine terms, `PFAC`) with the reflection formula below $`\mathrm{Re}\,a = \frac12`$, in complex arithmetic that follows CPython's (`clog`, `cexp`, `csin` of [pycosmolike/kernels/_complex.py](_complex.py.md)); the kernel is computed at the block's first two multipoles and carried to the others by its recurrence in $`\ell`$.

**The transforms** are NumPy's real FFTs, called as the translation's `fftw.py` calls them, one batched call per component over its active rows; the compiled parts are the bias and padding (`_bias_nb`), the rows' list (`_rows_nb`), $`x^\nu`$ (`_x_pow_nu_nb`), the wavenumbers (`_y_nb`), the Gamma-function kernel (`_gl_nb`), the phases (`_phase_nb`, the phasor by recurrence, refreshed exactly every 1024 steps), and the normalization (`_scale_nb`).

**The one cache.** The Gamma-function kernel depends only on the block and the configuration (the sizes, the derivative orders, $`\nu`$, and the frequencies), so it is computed once per key and kept in a module dictionary (`_GL_KEPT`), cleared when it reaches 256 entries. Nothing else is kept between calls: The window and the work arrays are built at each call.

### forward

A component with a window width outside $`(0, 1)`$, or one that leaves no tapered coefficient, raises `ValueError`. An inactive slot (a pair the caller does not need) gets zero coefficients.

### inverse

It returns False, with the wavenumbers written and the transforms untouched, when an argument of the Gamma function is not finite or a derivative order is outside 0 to 2; the caller then runs the translation's phase 2, whose plain loop gives `cmath`'s special values. A row already converged is left as it is.
