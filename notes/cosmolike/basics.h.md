## Explanation

**Purpose.** The header of CosmoLike's utility library, [cosmolike/basics.c](basics.c.md): allocators of aligned multi-dimensional arrays, interpolation and spline helpers, SIMD sums, the bin-averaged Legendre data of real-space projections, $`n(z)`$ histogram helpers, and the FFTLog kernels. Almost every C file of the core includes it, and it includes [cosmolike/structs.h](structs.h.md), so including `basics.h` also brings in the global structures. Each declaration carries a comment block that describes its contract; the definitions, and their notes, are in [cosmolike/basics.c](basics.c.md).

**What it declares** (defined in [cosmolike/basics.c](basics.c.md)):
- **Allocators**, one aligned block each: [`malloc1d`](basics.c.md#malloc1d), [`malloc2d`](basics.c.md#malloc2d), [`malloc3d`](basics.c.md#malloc3d), [`malloc4d`](basics.c.md#malloc4d), their `int`, complex, FFTW-plan, and pointer variants, and [`calloc1d`](basics.c.md#calloc1d); the zeroing functions [`zero2d`](basics.c.md#zero2d), `zero3d`, `zero4d`.
- **GSL wrappers:** [`malloc_gsl_interp`](basics.c.md#malloc_gsl_interp) and [`malloc_gsl_spline`](basics.c.md#malloc_gsl_spline) (the interpolation type from `Ntable.photoz_interpolation_type`), [`malloc_gslint_glfixed`](basics.c.md#malloc_gslint_glfixed).
- **Interpolation:** [`interpol1d`](basics.c.md#interpol1d), [`interpol2d`](basics.c.md#interpol2d), [`detect_uniform_segments`](basics.c.md#detect_uniform_segments) (direct indexing into piecewise-uniform grids), [`spline_coeffs_uniform`](basics.c.md#spline_coeffs_uniform) (the natural cubic spline on a uniform grid, "the house machinery" of the comment at [line 645](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.c#L645)), [`spline2d_upsample_uniform`](basics.c.md#spline2d_upsample_uniform), [`akima_upsample_uniform`](basics.c.md#akima_upsample_uniform).
- **$`n(z)`$ histograms:** [`histogram_bin_edge`](basics.c.md#histogram_bin_edge), [`histogram_upsample_uniform`](basics.c.md#histogram_upsample_uniform).
- **Real-space projections:** [`set_bin_average`](basics.c.md#set_bin_average), which returns a [`bin_avg`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L92-L102).
- **FFTLog:** [`hankel_kernel_FT`](basics.c.md#hankel_kernel_ft), [`hankel_kernel_FT_3D`](basics.c.md#hankel_kernel_ft_3d), [`cdgamma`](basics.c.md#cdgamma).
- **Others:** [`simd_array_sum`](basics.c.md#simd_array_sum), [`simd_horizontal_sum`](basics.c.md#simd_horizontal_sum), [`line_count`](basics.c.md#line_count), `fmin`, `fmax`.

**The array layout.** The comment block at [lines 182–207](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L182-L207) is the contract every caller of the allocators relies on: Each allocator makes one `posix_memalign` call and returns a single block, pointer tables first, then the data, so one `free` releases it all (rows are never freed separately). Rows of the last index start on 64-byte boundaries and are padded to multiples of 8 doubles, so a row of $`n_y`$ doubles occupies $`8\lceil n_y/8\rceil`$; the padding is never initialized and must not be read, and a flat `memset` or `memcpy` over a 2D or higher block is wrong (the example of [lines 488–503](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L488-L503): A flat `memset` of a `malloc3d(11, 100, 100)` block leaves its last 4,400 doubles uninitialized). This is why the zeroing functions go row by row, and why the developers' working notes list flat zeroing among the codebase's past bugs (`references/pitfalls.md`).

**Inline code.**
- `LERP(arr, b, dr)`: linear interpolation $`a_b + \delta r\,(a_{b+1}-a_b)`$ between two adjacent elements.
- `cosmo_sincos`: `sincos` on Linux, `__sincos` on macOS.
- `RESTRICT`: `restrict` in C, `__restrict__` in C++.
- [`fdiff`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L393-L396) and [`fdiff2`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L388-L391): the comparisons behind every cache key (below).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **`interpol2d` outside the table** (unit slope in $`y`$, 0 outside $`x`$). Log the calls that land outside the table during a Roman data vector; if any, replace the unit slope by the table's own edge slope and compare, a change above 0.1% showing that the extrapolation matters.
2. **The `fdiff` tolerance** ($`10^{-13}`$ relative). Differentiate the data vector numerically with steps from $`10^{-3}`$ down to $`10^{-14}`$ in one parameter; the derivative should be stable down to the steps actually used, and a step below the tolerance should be seen to give 0.
