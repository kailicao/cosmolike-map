## Explanation

**Purpose.** The complex-valued helpers of the C FAST-PT: the ratios of Gamma functions that serve as kernels of the FFTLog integrals of [[cfastpt/cfastpt.c]], and a real FFT convolution used by the two direct-convolution terms of the TATT spectra.

**How it fits.**
- **Who calls it:** [[cfastpt/cfastpt.c#J_abJ1J2Jk|`J_abJ1J2Jk`]] and [[cfastpt/cfastpt.c#get_cached_gm_abl|`get_cached_gm_abl`]] call [[#g_m_vals|`g_m_vals`]]; [[cfastpt/cfastpt.c#J_abl|`J_abl`]] calls [[#f_z|`f_z`]]; [[cosmolike/pt_cfastpt.c#get_FPT_IA|`get_FPT_IA`]] calls [[#fftconvolve_real|`fftconvolve_real`]] twice. [[#gamma_ratios|`gamma_ratios`]] has no caller.
- **What it calls:** the C complex library and FFTW.
- **Output:** the caller's arrays; only `fftconvolve_real` keeps state (static buffers and plans).

**The kernels.** The log-Gamma function is the Lanczos approximation with $g = 7$ and nine coefficients (`LANCZOS_P`):
$$\ln\Gamma(z+1) = \tfrac12\ln 2\pi + \left(z + \tfrac12\right)\ln\left(z + 7.5\right) - \left(z + 7.5\right) + \ln\left(p_0 + \sum_{n=1}^{8}\frac{p_n}{z + n}\right).$$
[[#lngamma_ratio|`lngamma_ratio`]] evaluates $\ln\Gamma(a) - \ln\Gamma(b)$ in one pass, and the kernels exponentiate it, which avoids the overflow of the Gamma functions themselves at large imaginary arguments:
$$g(\mu, q; \eta) = \frac{\Gamma\left(\frac{\mu + 1 + q + i\eta}{2}\right)}{\Gamma\left(\frac{\mu + 1 - q - i\eta}{2}\right)},\qquad f_z(z; \tau) = \frac{\sqrt\pi}{2}\,2^{z + i\tau}\,g\left(\tfrac12, z - \tfrac12; \tau\right),$$

the first from `g_m_vals`, the second from `f_z`.

**The convolution.** `fftconvolve_real` gives the linear convolution $\mathrm{out}_k = \sum_j \mathrm{in1}_j\,\mathrm{in2}_{k-j}$, of length $N_1 + N_2 - 1$, through zero-padded real FFTs of that length, normalized by $1/(N_1 + N_2 - 1)$.

## Not called on the paths documented here

- [[#lngamma_lanczos|lngamma_lanczos]]: no caller but itself.
- [[#gamma_ratios|gamma_ratios]]: no caller.
- `c_window`: declared in the header, defined nowhere.

## Questions for the experts

1. **`f_z`'s comment** names its first argument "the biasing exponent nu"; `J_abl` passes $p + 1 = -4 - 2\nu - \alpha - \beta$. A comment to correct? **Our reading (Nov 6, 2026, from the papers and code):** Yes: `J_abl` passes $p + 1$, not $\nu$ (`cfastpt.c`, line 1382).

## Tests to run

1. **The Lanczos ratio's domain** (`lngamma_ratio`, at the edge $\mathrm{Re}\thinspace a = 0.5$ for the present terms). Compare it with `lngamma_lanczos` on every argument the present terms pass; they should agree to $10^{-12}$ relative.
2. **FFTW alignment in `fftconvolve_real`.** Allocate the output of `get_FPT_IA` with `fftw_malloc` instead of `malloc` and compare the IA tables; they should agree bit for bit.
