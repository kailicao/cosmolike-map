## Explanation

The package's numerics: array-in, array-out functions compiled by Numba, with no state of their own, which the classes and the translation's code in `_translated/` call. A kernel takes every table and setting it reads as an argument (the state it reads is gathered by argument helpers: the translation's `<function>_args()` for its module state, such as `cosmo3D.chi_args()`, and the classes' methods of the same names, such as `Cosmology.chi_args`), so the same kernel serves a class's state or the translation's globals. Each kernel keeps the operations and their order of the translation's plain loop it stands for, which is its reference (pycosmolike's `docs/conventions.md`, Speed); the comment above most of them names the module of `_translated/` that loop is in.

| Module | What it holds | Called by |
| --- | --- | --- |
| [pycosmolike/kernels/splines.py](splines.py.md) | linear interpolation, uniform cubic-spline coefficients, the lane-ordered sum | other kernels; the translation's `basics` |
| [pycosmolike/kernels/background.py](background.py.md) | the cosmology's interpolators ($`\chi`$, $`a(\chi)`$, $`D`$ and $`f`$, $`P(k, a)`$), the growth rate, the Limber nodes, the $`\sigma^2`$ fields | [cosmology.py](../cosmology/cosmology.py.md); other kernels; the translation's `cosmo3D` and `generic_interface` |
| [pycosmolike/kernels/tracers.py](tracers.py.md) | the tracers' windows, $`n(z)`$, lensing efficiencies, alignment amplitudes, and bias | the tracers; other kernels; the translation's `redshift_spline` |
| [pycosmolike/kernels/limber.py](limber.py.md) | the Limber integrals at the quadrature nodes, the RSD kernel, the tables' fills | [two_point.py](../twopoint/two_point.py.md) and `cosmology.py`; the translation's `cosmo2D` |
| [pycosmolike/kernels/nonlimber.py](nonlimber.py.md) | the non-Limber engines' radial kernels and sums | `two_point.py`; the translation's `cosmo2D` |
| [pycosmolike/kernels/fftlog.py](fftlog.py.md) | FFTLog's two phases | `two_point.py`; the translation's `cosmo2D` |
| [pycosmolike/kernels/legendre.py](legendre.py.md) | the real-space operators and the Legendre sums | `two_point.py`; the translation's `cosmo2D` and `gsl` |
| [pycosmolike/kernels/linalg.py](linalg.py.md) | the inverse covariance's fill and masks | [likelihood.py](../likelihood.py.md); the translation's `generic_interface` |
| [pycosmolike/kernels/tables.py](tables.py.md) | the fields of a text table | [npyio.py](../support/npyio.py.md) |
| [pycosmolike/kernels/halo.py](halo.py.md) | the halo model and the halo-model covariance's terms | the translation's `halo` and covariance modules |
| [pycosmolike/kernels/covariance.py](covariance.py.md) | the covariance's spectra, windows, Gaussian terms, operators, non-Limber and FFTLog steps, and assembly | the translation's covariance modules |

The decorators and the fused multiply-add are in [pycosmolike/kernels/_accel.py](_accel.py.md), the complex functions that follow CPython's and NumPy's code in [pycosmolike/kernels/_complex.py](_complex.py.md), and the number of threads of the parallel kernels is set in [pycosmolike/support/accel.py](../support/accel.py.md). The allocators are the translation's. `from pycosmolike import kernels` gives the eleven modules of the table.
