## Explanation

**Purpose.** CosmoLike's utility library: the aligned allocators of multi-dimensional arrays and their zeroing functions, GSL allocation wrappers, interpolation on uniform grids, the natural cubic and Akima splines used to upsample cached tables, the resampling of $`n(z)`$ histograms, the bin-averaged Legendre data of the real-space projections, SIMD sums, and the FFTLog kernels of Hamilton ([2000](https://ui.adsabs.harvard.edu/abs/2000MNRAS.312..257H)). Its declarations, and the layout contract of the allocators, are on the page of [cosmolike/basics.h](basics.h.md); the core's README describes the file as "Numerical integration, interpolation, splines, padded array allocation and other shared helpers" (`cosmolike/README.md`, [line 275](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L275)).

**How it fits.**
- **Inputs:** arguments only, except [`malloc_gsl_interp`](#malloc_gsl_interp) and [`malloc_gsl_spline`](#malloc_gsl_spline) (which read `Ntable.photoz_interpolation_type`) and [`set_bin_average`](#set_bin_average) (which reads `Ntable.Ntheta`, `Ntable.LMAX`, `Ntable.vt`, and the cache key `Ntable.random`, all set by the binning functions of [cosmolike/generic_interface.cpp](generic_interface.cpp.md), which redraw `Ntable.random` whenever they change).
- **Who calls it:** Almost every C file of the core uses the allocators. The other functions have few callers:

| Function | Called from |
| --- | --- |
| [interpol1d](#interpol1d) | `redshift_spline.c`, `IA.c`, `halo.c`, `cosmo2D.c`, `cosmo2D_cluster.c`, `cosmo2D_scuts.c`, `pt_cfastpt.c` |
| [interpol2d](#interpol2d) | `halo.c`, `cosmo2D_scuts.c` |
| [spline_coeffs_uniform](#spline_coeffs_uniform) | `redshift_spline.c`, `halo.c`, `halo_cluster.c`, `cosmo2D.c`, `cosmo2D_cluster.c`, `cosmo2D_scuts.c`, `pt_cfastpt.c` |
| [spline2d_upsample_uniform](#spline2d_upsample_uniform) | `cosmo2D_scuts.c` |
| [akima_upsample_uniform](#akima_upsample_uniform), [histogram_bin_edge](#histogram_bin_edge), [histogram_upsample_uniform](#histogram_upsample_uniform), [malloc_gsl_interp](#malloc_gsl_interp) | `redshift_spline.c` (the $`n(z)`$ tables) |
| [set_bin_average](#set_bin_average) | `cosmo2D.c`, `cosmo2D_cluster.c`, `cosmo2D_scuts.c` |
| [detect_uniform_segments](#detect_uniform_segments) | `generic_interface.cpp` |
| [simd_array_sum](#simd_array_sum), [malloc3d_complex](#malloc3d_complex) | `cosmo2D.c` |

  No `.c` or `.cpp` file outside `basics.c` names `malloc_gsl_spline`, `malloc2d_fftwp`, `line_count`, `hankel_kernel_FT`, `hankel_kernel_FT_3D`, or `cdgamma` (a `grep` of the core, `future_port_unfinished/` excluded; not called on the paths documented here).
- **Output:** return values and caller-owned arrays; the only state kept is the Legendre cache of `set_bin_average`.

**The allocators.** Each makes one `posix_memalign` call (64-byte alignment): the pointer tables, each padded to 64 bytes, then the data, with every row of the last index starting on a 64-byte boundary and padded to a multiple of 64 bytes (8 doubles). One `free` releases the block; the padding is never initialized, so the zeroing functions [`zero2d`](#zero2d), [`zero3d`](#zero3d), [`zero4d`](#zero4d) clear row by row, and a flat `memset` over a block is wrong (the comment above `zero2d` works through the example). The exceptions to the padding: [`malloc2d_fftwp`](#malloc2d_fftwp) and [`malloc2d_ptr`](#malloc2d_ptr) pad only the row-pointer table, and [`calloc1d`](#calloc1d) does not round its size up but zeroes it.

**Interpolation on uniform grids.** [`interpol1d`](#interpol1d) is linear, $`f(x) = f_i + (r-i)(f_{i+1}-f_i)`$ with $`r = (x-a)/\Delta x`$, $`i = \lfloor r\rfloor`$, held constant beyond both ends. [`interpol2d`](#interpol2d) is bilinear inside the grid, returns 0 outside the $`x`$ range, and outside the $`y`$ range returns the edge value plus $`(y - y_\mathrm{edge})`$, a line of unit slope ([cosmolike/basics.h](basics.h.md), Tests to run, 1).

**The natural cubic spline on a uniform grid** ([`spline_coeffs_uniform`](#spline_coeffs_uniform)), with $`S_i(x_i+\delta) = y_i + b_i\delta + c_i\delta^2 + d_i\delta^3`$ and $`c_i = S''(x_i)/2`$, solves the tridiagonal system

```math
c_{i-1} + 4c_i + c_{i+1} = \frac{3}{\Delta x^2}\left(y_{i-1} - 2y_i + y_{i+1}\right),\qquad c_0 = c_{n-1} = 0,
```

by the Thomas algorithm; the callers then take $`b_i = (y_{i+1}-y_i)/\Delta x - \Delta x\,(c_{i+1}+2c_i)/3`$ and $`d_i = (c_{i+1}-c_i)/(3\Delta x)`$ (the formulas in [`spline2d_upsample_uniform`](#spline2d_upsample_uniform)) and evaluate in Horner form, finding the interval by one multiplication and a cast. [`spline2d_upsample_uniform`](#spline2d_upsample_uniform) applies it along $`y`$, then along $`x`$, to fill a fine table from a coarse one with the same endpoints; [`akima_upsample_uniform`](#akima_upsample_uniform) instead keeps GSL's Akima curve and writes the same cubic onto a finer grid.

**The $`n(z)`$ histograms.** [`histogram_upsample_uniform`](#histogram_upsample_uniform) turns piecewise-constant densities $`h_k`$ on arbitrary edges into densities on $`N`$ uniform cells $`J`$ spanning the same range, conserving the area:

```math
y_J = \frac{\sum_k h_k\,\lvert J\cap\mathrm{bin}_k\rvert}{\lvert J\rvert\,\sum_k h_k\,\lvert\mathrm{bin}_k\rvert},
```

so that $`\sum_J y_J\lvert J\rvert = 1`$: Each output is a normalized $`n(z)`$, $`n^i(z)/\bar n^i`$ in the notation of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eqs. 5, 7). [`histogram_bin_edge`](#histogram_bin_edge) supplies the edges when the input gives one coordinate per cell (left edges or centers).

**The bin-averaged Legendre data.** [`set_bin_average`](#set_bin_average) caches, for $`N_\theta`$ (`Ntable.Ntheta`) angular bins log-spaced between `Ntable.vt[RANGE_MIN]` and `Ntable.vt[RANGE_MAX]` (radians, probably), the cosines of the edges $`x = \cos\theta`$ and $`P_\ell(x)`$, $`dP_\ell/dx`$ for $`\ell = 0,\dots,`$ `Ntable.LMAX` (GSL's `gsl_sf_legendre_Pl_deriv_array`): the ingredients of the bin-averaged kernels $`\overline{P_\ell}`$, $`\overline{P_\ell^2}`$, $`\overline{G^+_{\ell,2}\pm G^-_{\ell,2}}`$ of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eqs. 5.6–5.8), assembled by its callers. The table is rebuilt when `Ntable.Ntheta` or `Ntable.random` changes.

**FFTLog kernels.** [`hankel_kernel_FT`](#hankel_kernel_ft) evaluates the kernel of Hamilton (2000, App. B) named in its comment,

```math
U_\mu(q+\mathrm{i}x) = 2^{q+\mathrm{i}x}\,\frac{\Gamma\!\left(\frac{1+\mu+q+\mathrm{i}x}{2}\right)}{\Gamma\!\left(\frac{1+\mu-q-\mathrm{i}x}{2}\right)},
```

with the complex gamma function of [`cdgamma`](#cdgamma); $`q`$ = `arg[0]` is the bias and $`\mu`$ = `arg[1]` the Bessel order.

**Design.** The SIMD code uses SIMDe, which maps the AVX2 intrinsics onto NEON on arm64; the file warns at compile time when AVX2, FMA, or NEON is emulated. The comments of `spline2d_upsample_uniform` record where the vector and scalar paths can differ in the last bit on arm64. The file redefines the C library's `fmin` and `fmax`.

## Not called on the paths documented here

- [malloc_gsl_spline](#malloc_gsl_spline), [malloc2d_fftwp](#malloc2d_fftwp), [line_count](#line_count): no caller.
- [hankel_kernel_FT](#hankel_kernel_ft), [hankel_kernel_FT_3D](#hankel_kernel_ft_3d): no caller; [cdgamma](#cdgamma) is called only by these two.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **`interpol2d` at the upper $`x`$ edge** (suspected bug 1). Log every call from `halo.c` and `cosmo2D_scuts.c` during a Roman data vector and its scale cuts; if none has $`x = b_x`$ together with $`y`$ outside its range, the suspected bug is never reached. **Run (Nov 20, 2026), with the translation:** In a DC1 real-space vector with HOD galaxies (Limber $`\gamma_t`$ and $`w`$), the 1.2 million calls of `interpol2d` from `p_gm` and `p_gg` include 2,102 with $`\ln k`$ outside the table, but none with $`x = b_x`$ and $`y`$ outside. The scale cuts were not logged; by the code, their callers return 0 before the call whenever $`\ln k`$ or $`\ln \ell`$ is outside the table, so $`y`$ is never outside there. **Run (Dec 3, 2026), with the translation:** In DC1's own real-space vector (the plain loops, multipoles up to 3,000), `interpol2d` is not called, so suspected bug 1 is not reached there.
2. **`set_bin_average` and threads.** Run the real-space data vector with 1 and with 8 threads right after a change of binning, without the warm-up calls; the results should agree bit for bit, or two threads rebuild the cache at once. **Run (Nov 20, 2026), with a modified C build (DC1's real-space vector right after a change of binning):** The serial warm-up loops are required, as their comment says. With them (the code as it is), the vector agrees bit for bit on 1 and 4 threads (5 runs each). With the seven loops marked "Cocoa: dont thread" threaded instead (an eighth, [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md), [line 2295](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L2295), on the cluster paths, was left serial), every 4-thread run crashed in the first vector (8 of 8); the one run under gdb stopped inside `set_bin_average`'s cache rebuild, all four threads filling the Legendre tables at once. 1-thread runs were unaffected. **Run (Dec 3, 2026), with the C:** DC1's data vector on 8 threads in a fresh process, with no call before it beyond the setup, equals the 1-thread vector byte for byte in each of three runs. Three runs do not exclude a race that shows only rarely.
3. **Bin indices below zero** (`set_bin_average`). Add an assertion that `i_theta` and `j_L` are non-negative and run the Roman data vector; it should never fire. **Run (Nov 20, 2026), with the translation in pure Python (every call counted):** In DC1's real-space vector with multipoles up to 100,000, none of the 4,500,090 calls of `set_bin_average` has a negative index. **Run (Dec 3, 2026), with the translation:** In DC1's vector with multipoles up to 3,000 (test 1's run), none of the 135,090 calls has a negative index (the angular bin from 0 to 14, the multipole from 0 to 3,000).
4. **`histogram_bin_edge` with one cell.** Read an $`n(z)`$ file of a single row; the reader should stop, not read `z[-1]` or `z[1]`. **Run (Dec 3, 2026), with the translation:** An $`n(z)`$ table of one row is accepted by the reader (`read_nz_sample` checks only that $`z`$ is sorted), and `set_lens_sample` sets the range's upper end to a NaN (0/0). On the default midpoint path the run then stops at the normalization ("zero/negative n(z) normalization"); on the histogram-plus-Akima path, the rebuild stops first ("n(z) needs at least two histogram cells"), before `histogram_bin_edge` is called. So the read of `z[1]` or `z[-1]` is not reached from a file. Called directly with one cell, the function reads `z[1]` under one convention of the $`z`$ column (in the translation, an `IndexError`) and `z[-1]` under the other; in the C, these are reads past and before the array (read from the code).
5. **Integer products in the allocators** (`malloc3d`). Compute the largest table the Roman configuration allocates (the covariance blocks included); if $`n_x n_y`$ stays far below $`2^{31}`$, the `int` extents are safe. **Run (Nov 20, 2026), with the translation (its allocators mirror the C's):** The largest `int` product `malloc3d` forms is 2,400 in DC1's data vector (extents 16 × 150 × 512, 7.2 million elements) and 8,192 in the covariance at the coarse setting (512 × 16 × 672). **Run (Dec 3, 2026), with the translation:** In DC1's covariance at full accuracy (the translation's allocators, which mirror the C's), the largest requests are `malloc3d(999, 16, 672)`, 10.7 million elements, and `malloc2d(11994, 141)`, 1.7 million; the largest product of two extents is 1.7 million, far below $`2^{31}`$. Not counted in either run: the arrays the translation makes with NumPy directly.
6. **Fractional orders in `hankel_kernel_FT`.** It converts $`\mu`$ with `(int)(mu + 0.1)`, so $`\mu = 1.5`$ becomes 1, while `hankel_kernel_FT_3D` keeps $`\mu`$ real. It has no caller today (not called on the paths documented here); before a Python version uses it, check whether any FFTLog caller would pass a half-integer order, and if one does, keep $`\mu`$ real. **Settled by a search (Dec 3, 2026):** Neither `hankel_kernel_FT` nor `hankel_kernel_FT_3D` has a caller in the core, the Roman real-space project, or the Roman Fourier project, so no FFTLog caller passes a half-integer order today. The core's FFTLog transforms with half-integer orders are FAST-PT's own: `J_abJ1J2Jk`'s kernels take $`J + \tfrac12`$ (`g_m_vals(j + 0.5, -0.5, …)`, [cfastpt/cfastpt.c](../cfastpt/cfastpt.c.md), lines [405–406](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/cfastpt.c#L405-L406)), and `J_abl`'s take $`\ell + \tfrac12`$ ([line 1236](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/cfastpt.c#L1236)); routed through `hankel_kernel_FT`, those orders would be truncated, so a version that shares the kernel keeps $`\mu`$ real. **Run (Dec 8, 2026), with the translation:** As the kernel of an FFTLog Hankel transform of $`f(r) = r^{\mu+1}e^{-r^2/2}`$, whose transform of order $`\mu`$ is $`k^\mu e^{-k^2/2}`$ (1,024 samples from $`r = 10^{-4}`$ to 100), `hankel_kernel_FT_3D` gives the exact transform to $`2\times10^{-9}`$ of its peak at $`\mu = 1.5`$ and to $`2\times10^{-13}`$ at $`\mu = 2.5`$, while `hankel_kernel_FT` gives the transforms of orders 1 and 2 instead, off by 43% and 31% of the peak. Both kernels agree with $`U_\mu`$ from an exact Gamma function to $`2\times10^{-13}`$ where the order is kept. Neither function has a caller in the translation, and pycosmolike's package does not include them.

## Bugs, by priority

1. **(c)** **Suspected.** **`interpol2d` reads past the table at the upper $`x`$ edge.** When $`x \ge a_x + (n_x-1)\Delta x`$ but $`x \le b_x`$, the index is $`i = n_x - 1`$; the in-range branch handles it, but the branches for $`y \lt{} a_y`$ and $`y \gt{} b_y`$ read `f[i+1][…]`, outside the array (the comment notes that they "need x < bx"). **A possible fix:** Clamp $`i`$ to $`n_x-2`$ with $`\delta t = 1`$ at the edge, or test `i + 1 == nx` in those branches as the in-range branch does.

### detect_uniform_segments

Splits a strictly increasing grid into maximal runs of constant spacing (within a relative tolerance `rtol`), and returns for each its start, length, first value, and inverse spacing, so that a query is located by `start + (int)((q - xmin)*inv_dx)` with no search. Neighboring segments share their boundary point. Stops the program if the grid is not increasing or has more than `max_seg` segments.

### simd_horizontal_sum

The sum of the four lanes of a 256-bit register, in lane order.

### simd_array_sum

$`\sum_i a_i`$ with two four-lane accumulators and a scalar tail; the order of additions differs from a plain loop, so the result can differ in the last bits.

### malloc_gsl_interp

A `gsl_interp` of the type set by `Ntable.photoz_interpolation_type`: 0 cubic spline, 1 linear, anything else Steffen's monotone interpolation. Used for the $`n(z)`$ tables.

### malloc_gsl_spline

The same choice for a `gsl_spline`. No caller.

### malloc_gslint_glfixed

A GSL Gauss–Legendre table of `n` nodes; the program stops if the allocation fails.

### malloc4d

A 4D `double` array `[nx][ny][nz][nw]` in one aligned block, rows of `nw` padded; the pointer tables are filled in an OpenMP loop.

### malloc3d

The 3D version, `[nx][ny][nz]`, with `int` extents (Tests to run, 5).

### malloc2d_int

A 2D `int` array, rows padded to 64 bytes (16 ints).

### malloc2d

A 2D `double` array, rows padded to multiples of 8 doubles: the layout that the comments of other files call "`malloc2d` layout".

### malloc1d_int

An aligned `int` vector, its size rounded up to 64 bytes.

### malloc1d

An aligned `double` vector, its size rounded up to 64 bytes; not zeroed.

### calloc1d

An aligned, zeroed `double` vector of exactly `nx` elements.

### malloc2d_fftwc

A 2D `fftw_complex` array, rows padded, aligned for FFTW.

### malloc2d_fftwp

A 2D array of `fftw_plan` handles, rows not padded. No caller.

### malloc2d_ptr

A 2D array of `double*` whose entries the caller points at buffers it owns; freeing the block does not free them.

### malloc3d_complex

A 3D `double complex` array with padded rows; used by `cosmo2D.c`.

### fmin

$`\min(a,b)`$; it shadows the C library function of the same name. Unlike the library's, it returns NaN when `b` is NaN (the library's returns the other argument).

### fmax

$`\max(a,b)`$, likewise (NaN when `b` is NaN).

### set_bin_average

Returns, for angular bin `i_theta` and multipole index `j_L`, a `bin_avg` ([`bin_avg`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L92-L102)) with the edge cosines and $`P_\ell`$, $`dP_\ell/dx`$ at both edges. The bins are log-spaced, $`\theta_i = \theta_\mathrm{min}\,e^{i\Delta}`$, $`\Delta = \ln(\theta_\mathrm{max}/\theta_\mathrm{min})/N_\theta`$; `xmin` is $`\cos\theta_i`$ and `xmax` $`\cos\theta_{i+1}`$. The whole table, $`4 \times N_\theta \times (\ell_\mathrm{max}+1)`$, is rebuilt in parallel over bins when `Ntable.Ntheta` or `Ntable.random` changes; the range `Ntable.vt` is not a key of its own, since the binning setter redraws `Ntable.random` (its comment).

### interpol1d

Linear interpolation on a uniform grid starting at `a` with spacing `dx`, constant beyond both ends; `b` is unused.

### histogram_bin_edge

Edge `k` (0 to `nbins`) of a histogram given by left edges (`convention` 0, the last edge one spacing beyond the last left edge) or by centers (1, edges halfway between centers, and half a spacing beyond the outer ones).

### histogram_upsample_uniform

The area-conserving resampling above, for `nhist` histograms at once (one per tomographic bin, in parallel); writes the fine edges into the last row of `table`. Stops the program if the edges are not increasing or a histogram's area is not positive. As its comment says, a fine cell that straddles an original edge mixes the two densities, so only the total is conserved exactly.

### spline_coeffs_uniform

The coefficients $`c_i = S''(x_i)/2`$ of the natural cubic spline on a uniform grid (the system above). Allocates a scratch array per call; called once per cache rebuild.

### akima_upsample_uniform

Takes the Akima spline through coarse knots $`0,1,\dots,n-1`$ (GSL's slopes $`S'_k`$) and writes, for each of `refine` subintervals of each coarse interval, the value and the three Horner coefficients of the same cubic, rescaled to the fine spacing: $`S(u) = y_k + B u + C u^2 + D u^3`$ with $`B = S'_k`$, $`C = 3(y_{k+1}-y_k) - 2S'_k - S'_{k+1}`$, $`D = S'_k + S'_{k+1} - 2(y_{k+1}-y_k)`$. Exact, not a second fit, so it keeps Akima's resistance to ringing.

### spline2d_upsample_uniform

The tensor-product natural bicubic spline of a coarse table `zc[nxc][nyc]`, evaluated on a fine grid `zf[nxf][nyf]` with the same endpoints: first a 1D spline along $`y`$ for each coarse row, then along $`x`$ for each fine column, the $`x`$ pass vectorized over columns with SIMDe. The fine spacing follows from the shared endpoints, $`\Delta x_f = \Delta x_c\,(n_{x,c}-1)/(n_{x,f}-1)`$, and the interval index is clamped against a one-ulp overshoot at the top. The coarse grid needs at least 4 nodes per axis (its comment); nothing checks it.

### line_count

The number of lines of a text file (newlines, plus one for a last line without a newline, unless the file has no newline at all). No caller.

### interpol2d

Bilinear interpolation on a uniform grid, with the out-of-range rules above (suspected bug 1).

### zero2d

Zeroes a `malloc2d` array row by row, leaving the padding alone.

### zero3d

Zeroes a `malloc3d` array row by row.

### zero4d

Zeroes a `malloc4d` array row by row.

### hankel_kernel_FT

The FFTLog kernel $`U_\mu(q+\mathrm{i}x)`$ above, for an integer Bessel order (Tests to run, 6). The factor $`(k_0 r_0)^{-\mathrm{i}x}`$ of Hamilton's $`u_m`$ is left to the caller. No caller in the core.

### cdgamma

The complex gamma function $`\Gamma(z)`$ by a Lanczos-type rational approximation, with the reflection formula $`\Gamma(z) = \pi/(\sin(\pi z)\,\Gamma(1-z))`$ for $`\mathrm{Re}\,z \lt{} 0`$. Used only by the two kernels.

### hankel_kernel_FT_3D

The same kernel with a real Bessel order $`\mu`$, for spherical Bessel transforms with half-integer orders.
