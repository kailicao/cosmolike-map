## Explanation

Declares the complex-valued helpers of [[cfastpt/utils_complex_cfastpt.c]]: the Gamma-function kernels [[cfastpt/utils_complex_cfastpt.c#g_m_vals|`g_m_vals`]], [[cfastpt/utils_complex_cfastpt.c#f_z|`f_z`]], and [[cfastpt/utils_complex_cfastpt.c#gamma_ratios|`gamma_ratios`]], and the convolution [[cfastpt/utils_complex_cfastpt.c#fftconvolve_real|`fftconvolve_real`]]. It also declares `c_window`, which is defined nowhere: [[cfastpt/cfastpt.c]] applies the window inline. It includes `<complex.h>` and `<fftw3.h>` before its guard.
