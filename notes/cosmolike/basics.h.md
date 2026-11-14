## Explanation

**Purpose.** The header of CosmoLike's utility library, [[cosmolike/basics.c]]: allocators of aligned multi-dimensional arrays, interpolation and spline helpers, SIMD sums, the bin-averaged Legendre data of real-space projections, $n(z)$ histogram helpers, and the FFTLog kernels. Almost every C file of the core includes it, and it includes [[cosmolike/structs.h]], so including `basics.h` also brings in the global structures. Each declaration carries a comment block that describes its contract; the definitions, and their notes, are in [[cosmolike/basics.c]].

**What it declares** (defined in [[cosmolike/basics.c]]):
- **Allocators**, one aligned block each: [[cosmolike/basics.c#malloc1d|`malloc1d`]], [[cosmolike/basics.c#malloc2d|`malloc2d`]], [[cosmolike/basics.c#malloc3d|`malloc3d`]], [[cosmolike/basics.c#malloc4d|`malloc4d`]], their `int`, complex, FFTW-plan, and pointer variants, and [[cosmolike/basics.c#calloc1d|`calloc1d`]]; the zeroing functions [[cosmolike/basics.c#zero2d|`zero2d`]], `zero3d`, `zero4d`.
- **GSL wrappers:** [[cosmolike/basics.c#malloc_gsl_interp|`malloc_gsl_interp`]] and [[cosmolike/basics.c#malloc_gsl_spline|`malloc_gsl_spline`]] (the interpolation type from `Ntable.photoz_interpolation_type`), [[cosmolike/basics.c#malloc_gslint_glfixed|`malloc_gslint_glfixed`]].
- **Interpolation:** [[cosmolike/basics.c#interpol1d|`interpol1d`]], [[cosmolike/basics.c#interpol2d|`interpol2d`]], [[cosmolike/basics.c#detect_uniform_segments|`detect_uniform_segments`]] (direct indexing into piecewise-uniform grids), [[cosmolike/basics.c#spline_coeffs_uniform|`spline_coeffs_uniform`]] (the natural cubic spline on a uniform grid, "the house machinery" of the comment at line 645), [[cosmolike/basics.c#spline2d_upsample_uniform|`spline2d_upsample_uniform`]], [[cosmolike/basics.c#akima_upsample_uniform|`akima_upsample_uniform`]].
- **$n(z)$ histograms:** [[cosmolike/basics.c#histogram_bin_edge|`histogram_bin_edge`]], [[cosmolike/basics.c#histogram_upsample_uniform|`histogram_upsample_uniform`]].
- **Real-space projections:** [[cosmolike/basics.c#set_bin_average|`set_bin_average`]], which returns a [[#bin_avg|`bin_avg`]].
- **FFTLog:** [[cosmolike/basics.c#hankel_kernel_FT|`hankel_kernel_FT`]], [[cosmolike/basics.c#hankel_kernel_FT_3D|`hankel_kernel_FT_3D`]], [[cosmolike/basics.c#cdgamma|`cdgamma`]].
- **Others:** [[cosmolike/basics.c#simd_array_sum|`simd_array_sum`]], [[cosmolike/basics.c#simd_horizontal_sum|`simd_horizontal_sum`]], [[cosmolike/basics.c#line_count|`line_count`]], `fmin`, `fmax`.

**The array layout.** The comment block at lines 182–207 is the contract every caller of the allocators relies on: Each allocator makes one `posix_memalign` call and returns a single block, pointer tables first, then the data, so one `free` releases it all (rows are never freed separately). Rows of the last index start on 64-byte boundaries and are padded to multiples of 8 doubles, so a row of $n_y$ doubles occupies $8\lceil n_y/8\rceil$; the padding is never initialized and must not be read, and a flat `memset` or `memcpy` over a 2D or higher block is wrong (the example of lines 488–503: A flat `memset` of a `malloc3d(11, 100, 100)` block leaves its last 4,400 doubles uninitialized). This is why the zeroing functions go row by row, and why the developers' working notes list flat zeroing among the codebase's past bugs (`references/pitfalls.md`).

**Inline code.**
- `LERP(arr, b, dr)`: linear interpolation $a_b + \delta r\,(a_{b+1}-a_b)$ between two adjacent elements.
- `cosmo_sincos`: `sincos` on Linux, `__sincos` on macOS.
- `RESTRICT`: `restrict` in C, `__restrict__` in C++.
- [[#fdiff|`fdiff`]] and [[#fdiff2|`fdiff2`]]: the comparisons behind every cache key (below).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **`interpol2d` outside the table** (unit slope in $y$, 0 outside $x$). Log the calls that land outside the table during a Roman data vector; if any, replace the unit slope by the table's own edge slope and compare, a change above 0.1% showing that the extrapolation matters.
2. **The `fdiff` tolerance** ($10^{-13}$ relative). Differentiate the data vector numerically with steps from $10^{-3}$ down to $10^{-14}$ in one parameter; the derivative should be stable down to the steps actually used, and a step below the tolerance should be seen to give 0.
