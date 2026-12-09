## Explanation

**Purpose.** The kernels' compiler: Numba's decorators with the options every kernel uses, an exactly rounded fused multiply-add, and a vectorizable exponential. Every module of [kernels/](__init__.py.md) imports it as `_accel`. Numba is used because a kernel it compiles keeps the C's operations in their order and IEEE rounding (no fastmath) and gives a correctly rounded fused multiply-add, so that a kernel agrees with the translation's plain loop to the last bit at compiled speed (the module's docstring; pycosmolike's `docs/conventions.md`, Speed).

**The decorators.**

| Decorator | Options | Used for |
| --- | --- | --- |
| [njit](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_accel.py#L27-L29) | `cache=True`, `fastmath=False`, `error_model="numpy"` | every kernel |
| [njit_inline](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_accel.py#L32-L34) | the same, `inline="always"` | the twins and small functions, compiled into each caller |
| [njit_parallel](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_accel.py#L43-L47) | the same, with Numba's parallel transformations all off except `prange` | a kernel with a loop over independent items |

Under `njit_parallel`, array expressions and NumPy reductions stay serial, so only the loops written with `prange` run in parallel; each item is computed serially by one thread and written only to its own entries, so the result is the serial one on any number of threads. The number of threads is set in [pycosmolike/support/accel.py](../support/accel.py.md).

**The fused multiply-add** ([fma](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_accel.py#L54-L63)) is $`ab + c`$ rounded once, as LLVM's `llvm.fma.f64` (a hardware instruction on x86-64 with FMA) and Python's `math.fma` compute it; a kernel uses it exactly where the C's intrinsics fuse.

**The exponential** ([exp_row](#exp_row)) of a row, in place, written so that LLVM vectorizes it, where the C library's `exp` is called one element at a time:

```math
x = k\ln2 + r,\qquad k = \left\lfloor \frac{x}{\ln 2} + \frac12 \right\rfloor,\qquad |r| \le \frac{\ln 2}{2},\qquad e^x = 2^k \sum_{n=0}^{13}\frac{r^n}{n!},
```

with $`r`$ from Cody and Waite's two-part $`\ln 2`$ (fdlibm's constants, so that $`k\ln2_\mathrm{hi}`$ is exact), the series in Horner's form (truncation below $`4\times10^{-18}`$ of the result), and $`2^k`$ built from its bits. It is within one unit in the last place of `math.exp`, and equal to it for about 90% of arguments, over $`-700 \lt{} x \lt{} 700`$; outside $`-708 \lt{} x \lt{} 709`$ the result is wrong, since $`k`$ is clipped to the normal exponents (the code's comment; DC1's covariance reads $`\ln P`$ between $`-15`$ and 8). It is the one place where the kernels depart from the translation's operations: It serves the covariance's power rows ([_linear_power_logk_rows_cov_nb](covariance.py.md#_linear_power_logk_rows_cov_nb)), the Limber spectra's $`P`$ at the nodes ([_limber_p_nodes_nb](limber.py.md#_limber_p_nodes_nb)), and the non-Limber clustering sums ([_C_cl_tomo_core_rows_nb](nonlimber.py.md#_c_cl_tomo_core_rows_nb)), whose results stay within the tolerance of pycosmolike's `tests/test_references.py` (a data vector's $`\Delta\chi^2`$ at most $`10^{-18}`$ against the translation's) on DC1's vectors; one case outside DC1's settings, $`b_2`$ and $`b_K`$ nonzero together, is beyond it by this exponential's rounding (pycosmolike's `docs/checks/real-space.md`, Dec 7, 2026). It made the covariance at full accuracy 14% faster on one thread (`docs/status.md`, Speed).

The complex functions `clog`, `cexp`, `csin`, and `cdiv_np` are imported from [pycosmolike/kernels/_complex.py](_complex.py.md) and re-exported here, so that the kernels reach them with the decorators; they are kept in a file of their own because they follow CPython's and NumPy's code, whose licenses pycosmolike's LICENSE names for that file.

### exp_row

Compiled with `njit` and not inlined, so that a caller's fast-math flags, if it had any, would not reach it and undo the two-part $`\ln 2`$ (the code's comment). The work row `bits` holds the exponents' bit patterns, read back as doubles for the last pass.
