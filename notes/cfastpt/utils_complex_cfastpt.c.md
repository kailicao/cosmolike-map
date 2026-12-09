## Explanation

**Purpose.** The complex-valued helpers of the C FAST-PT: the ratios of $`\Gamma`$ functions that serve as kernels of the FFTLog integrals of [cfastpt/cfastpt.c](cfastpt.c.md), and a real FFT convolution used by the two direct-convolution terms of the TATT spectra.

**How it fits.**
- **Who calls it:** [`J_abJ1J2Jk`](cfastpt.c.md#j_abj1j2jk) and [`get_cached_gm_abl`](cfastpt.c.md#get_cached_gm_abl) call [`g_m_vals`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L120-L128); [`J_abl`](cfastpt.c.md#j_abl) calls [`f_z`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L187-L208); [`get_FPT_IA`](../cosmolike/pt_cfastpt.c.md#get_fpt_ia) calls [`fftconvolve_real`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L235-L318) twice. [`gamma_ratios`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L152-L161) has no caller.
- **What it calls:** the C complex library and FFTW.
- **Output:** the caller's arrays; only `fftconvolve_real` keeps state (static buffers and plans).

**The kernels.** The log-$`\Gamma`$ function is the Lanczos approximation with $`g = 7`$ and nine coefficients (`LANCZOS_P`):
```math
\ln\Gamma(z+1) = \tfrac12\ln 2\pi + \left(z + \tfrac12\right)\ln\left(z + 7.5\right) - \left(z + 7.5\right) + \ln\left(p_0 + \sum_{n=1}^{8}\frac{p_n}{z + n}\right).
```
[`lngamma_ratio`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L85-L97) evaluates $`\ln\Gamma(a) - \ln\Gamma(b)`$ in one pass, and the kernels exponentiate it, which avoids the overflow of the $`\Gamma`$ functions themselves at large imaginary arguments:
```math
g(\mu, q; \eta) = \frac{\Gamma\left(\frac{\mu + 1 + q + i\eta}{2}\right)}{\Gamma\left(\frac{\mu + 1 - q - i\eta}{2}\right)},\qquad f_z(z; \tau) = \frac{\sqrt\pi}{2}\,2^{z + i\tau}\,g\left(\tfrac12, z - \tfrac12; \tau\right),
```

the first from `g_m_vals`, the second from `f_z`.

**The convolution.** `fftconvolve_real` gives the linear convolution $`\mathrm{out}_k = \sum_j \mathrm{in1}_j\,\mathrm{in2}_{k-j}`$, of length $`N_1 + N_2 - 1`$, through zero-padded real FFTs of that length, normalized by $`1/(N_1 + N_2 - 1)`$.

## Not called on the paths documented here

- [lngamma_lanczos](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L50-L59): no caller but itself.
- [gamma_ratios](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L152-L161): no caller.
- `c_window`: declared in the header, defined nowhere.

## Questions for the experts

1. **`f_z`'s comment** names its first argument "the biasing exponent nu"; `J_abl` passes $`p + 1 = -4 - 2\nu - \alpha - \beta`$. A comment to correct? **Our reading (Nov 6, 2026, from the papers and code):** Yes: `J_abl` passes $`p + 1`$, not $`\nu`$ (`cfastpt.c`, [line 1382](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/cfastpt.c#L1382)).

## Tests to run

1. **The Lanczos ratio's domain** (`lngamma_ratio`, at the edge $`\mathrm{Re}\thinspace a = 0.5`$ for the present terms). Compare it with `lngamma_lanczos` on every argument the present terms pass; they should agree to $`10^{-12}`$ relative. **Run (Dec 3, 2026), with the translation:** On DC1's cosmology, the 122,760 calls of `lngamma_ratio` from `get_FPT_IA` and `get_FPT_bias` have $`\mathrm{Re}\thinspace a`$ from 0.5 to 2.5 and $`\mathrm{Re}\thinspace b`$ from 1 to 3, $`|\mathrm{Im}|`$ up to 206. The exponentiated ratio agrees with `lngamma_lanczos` to $`7\times10^{-13}`$ on all of them, and with mpmath at 50 digits to $`9\times10^{-13}`$ on a sample of 3,002, so the ratio holds to $`10^{-12}`$ on its present domain, the edge $`\mathrm{Re}\thinspace a = 0.5`$ included.
2. **FFTW alignment in `fftconvolve_real`.** Allocate the output of `get_FPT_IA` with `fftw_malloc` instead of `malloc` and compare the IA tables; they should agree bit for bit. **Run (Nov 20, 2026), with the C (the system's FFTW 3.3.8, DC1's cosmology):** With the two output buffers of `get_FPT_IA` allocated by `fftw_malloc`, `FPTIA.tab` agrees bit for bit with the default build's. **Run (Dec 4, 2026), with the C:** With `get_FPT_IA`'s two buffers allocated by `fftw_malloc`, a DC1 vector with TATT and one-loop bias is the same bytes as with `malloc`.
