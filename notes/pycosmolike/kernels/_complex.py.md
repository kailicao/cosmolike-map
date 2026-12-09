## Explanation

The complex logarithm, exponential, and sine inside the kernels, as CPython's `cmath` computes them for finite arguments ([clog](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_complex.py#L36-L55), [cexp](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_complex.py#L59-L65), [csin](#csin)), and complex division as NumPy computes it ([cdiv_np](#cdiv_np)). A kernel that stands for a plain loop calling `cmath`, or dividing NumPy complex scalars, must round as that loop does to give its bits; Numba's own complex functions round differently in places (the code's comment). Among the kernels, FFTLog's ([pycosmolike/kernels/fftlog.py](fftlog.py.md)) use them, for the Gamma-function factors (`_lngamma_part_nb` and `_gl_nb`), reached through [pycosmolike/kernels/_accel.py](_accel.py.md); the translation's `_translated/cosmolike/basics.py` reads two of the module's constants, and its own complex exponential follows `cexp`'s formula.

The code follows CPython's `cmathmodule.c` (the Python Software Foundation's license) and NumPy's complex division (NumPy's BSD license), translated from C to Python for Numba; pycosmolike's LICENSE names the two licenses for this file, which is why it is apart from `_accel.py`. Only finite arguments are covered: The special values of infinities and NaNs, and the error reports, are left out, and a caller checks that its argument is finite. `clog` goes through `math.hypot`, with `log1p` for $`0.71 \le |z| \le 1.73`$; `cexp` and `csin` through the real functions of the parts, scaled near overflow.

### csin

$`\sin z = -i\sinh(iz)`$, as `cmath` computes it. Where $`\sinh`$ or $`\cosh`$ overflows ($`|\mathrm{Im}\,z|`$ above about 711.5), it returns infinite parts as the C library's `csin` does, except that a part whose sine or cosine factor is zero comes out as NaN where glibc gives zero (the docstring); the caller, FFTLog's Gamma function, treats such a value as not finite and hands the case back to the translation.

### cdiv_np

NumPy's algorithm (a reciprocal scale by the larger part of the divisor), not CPython's; a real dividend enters as `complex(a, 0)`.
