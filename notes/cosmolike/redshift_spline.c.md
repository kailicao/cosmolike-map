## Explanation

**Purpose.** This file turns the survey's tabulated redshift distributions into what the projections need: the normalized $`n^i(z)`$ of each source and lens bin with its photo-z nuisance applied, their means, the lensing efficiencies built from them, the limits in scale factor of every line-of-sight integral, and the maps between a flat pair index of the data vector and a pair of tomographic bins. The file's opening comment draws the chain: survey $`n(z)`$ file, then the histograms `redshift.shear_zdist_table` and `clustering_zdist_table`, then normalized splines per bin, uniform fine grids, the kernels `g_tomo`, `g2_tomo`, `g_lens`, `g_cmb`, and the Limber projections of [cosmolike/cosmo2D.c](cosmo2D.c.md).

**How it fits, across files.**
- **Inputs** (globals of [cosmolike/structs.h](structs.h.md)): the histograms `redshift.shear_zdist_table`, `clustering_zdist_table` (rows: one per bin, then the $`z`$ column), their ranges `redshift.*_zdist_zall` (whole sample) and `redshift.*_zdist_z[RANGE_MIN|RANGE_MAX][i]` (per bin), the lens bins' fiducial means `redshift.clustering_zdist_z[ZDIST_MEAN][i]`, all set by [`set_source_sample`](generic_interface.cpp.md#cosmolike_interfaceset_source_sample) and [`set_lens_sample`](generic_interface.cpp.md#cosmolike_interfaceset_lens_sample); the photo-z nuisance `nuisance.photoz[sample][param][bin]` (sample 0 source, 1 lens; param 0 shift $`\Delta z`$, 1 stretch $`\sigma`$), set by [`set_nuisance_shear_photoz`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_shear_photoz), [`set_nuisance_clustering_photoz`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_clustering_photoz) and [`set_nuisance_clustering_photoz_stretch`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_clustering_photoz_stretch); the reconstruction settings `Ntable.photoz_histogram_akima`, `photoz_histogram_akima_factor`, `photoz_interpolation_type`, `photoz_zmid_convention`, `nz_fine_sampling_factor` (set by [`init_photoz_histogram_akima`](generic_interface.cpp.md#cosmolike_interfaceinit_photoz_histogram_akima), [`init_photoz_conventions`](generic_interface.cpp.md#cosmolike_interfaceinit_photoz_conventions), [`init_accuracy_boost`](generic_interface.cpp.md#cosmolike_interfaceinit_accuracy_boost)), the grid sizes `Ntable.N_a`, `Ntable.high_def_integration`, and the pair settings `tomo.ggl_exclude`, `tomo.N_ggl_exclude`, `tomo.*_Npowerspectra`.
- **Who calls it:** the kernels of [cosmolike/radial_weights.c](radial_weights.c.md) (`nz_*_photoz`, `g_tomo`, `g2_tomo`, `g_lens`, `g_cmb`); [cosmolike/cosmo2D.c](cosmo2D.c.md) (the integration limits `amin_*`, `amax_*`, the pair maps, `nz_lens_photoz`, `zmean`); [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md), [cosmolike/halo.c](halo.c.md), and [cosmolike/bias.c](bias.c.md) (`zmean`, the lens limits); the covariance's [cosmolike/covariances/spectra_cov.c](covariances/spectra_cov.c.md); the scale-cut code ([cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md)); and [cosmolike/generic_interface.cpp](generic_interface.cpp.md) (`zmean_all` in `set_lens_sample`, `zmean_source` for a debug print, the pair maps, `test_zoverlap` in [`init_ntomo_powerspectra`](generic_interface.cpp.md#cosmolike_interfaceinit_ntomo_powerspectra)) and the Python wrappers ([cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md), [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md)).
- **What it calls:** [`chi`](cosmo3D.c.md#chi) and [`f_K`](cosmo3D.c.md#f_k); [`gbmag`](bias.c.md#gbmag) (in `amax_lens`); from [cosmolike/basics.c](basics.c.md), the interpolation and quadrature helpers [`spline_coeffs_uniform`](basics.c.md#spline_coeffs_uniform), [`malloc_gsl_interp`](basics.c.md#malloc_gsl_interp), [`histogram_bin_edge`](basics.c.md#histogram_bin_edge), [`histogram_upsample_uniform`](basics.c.md#histogram_upsample_uniform), [`akima_upsample_uniform`](basics.c.md#akima_upsample_uniform), [`interpol1d`](basics.c.md#interpol1d), [`malloc_gslint_glfixed`](basics.c.md#malloc_gslint_glfixed).
- **Outputs:** numbers per call, from static tables. One side effect: the Akima reconstruction ([`nz_histogram_akima`](#nz_histogram_akima)) writes the ranges `redshift.*_zdist_zall` and `redshift.*_zdist_z[RANGE_MIN|RANGE_MAX]` that the loaders set.

**Redshift distributions.** The stored curve $`\hat n^i(z)`$ of bin $`i`$ is the histogram normalized to unit sum, $`\hat n^i(z_k) = h^i_k\big/\sum_m h^i_m\,\Delta z`$, smoothed by one of two reconstructions chosen by `Ntable.photoz_histogram_akima`:
- **0, the midpoint path (default)**, in [`nz_source_photoz`](#nz_source_photoz) and [`nz_lens_photoz`](#nz_lens_photoz): Each density is placed at its cell's center (`photoz_zmid_convention` 0, `Z_LOW`: the file's $`z`$ column holds left edges) or at the file's $`z`$ (`Z_MID`); a GSL interpolant (`photoz_interpolation_type`: cubic spline, linear, or Steffen) is fitted through them, sampled on a uniform grid of `nz_fine_sampling_factor`$`\times N_z+1`$ nodes, and a natural cubic spline is fitted again to those samples. A query costs one multiplication to find its interval and a cubic in Horner form.
- **1, histogram plus Akima**, in [`nz_histogram_akima`](#nz_histogram_akima): The histogram is first remapped onto $`m N_z`$ equal cells ($`m`$ = `photoz_histogram_akima_factor`, 3, 5, or 7), conserving each cell's probability; an Akima spline goes through the new cells' centers, with one repeated value half a cell outside each edge so that the curve covers the whole histogram; its polynomials are then stored, unchanged, on a finer uniform grid. The core's README states that $`m`$ is a reconstruction choice, not an accuracy setting, and that no normalization or clipping follows (`cosmolike/README.md`, lines [143](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L143) and [151–155](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L151-L155)); the developers' working notes, `references/nz_histogram_akima_option.md`, give the redistribution: For uniform input cells, the smoothed curve moves probability between neighboring cells by $`q_i = p_i + \frac{3}{32m}(p_{i-1}-2p_i+p_{i+1})`$ while keeping the total.

At a query the photo-z model of the notation's table (g) is applied: The source bins are shifted, the lens bins shifted and stretched about their fiducial mean $`\bar z^i`$,

```math
n^i_\mathrm{source}(z) = \hat n^i\!\left(z-\Delta z^i_\mathrm{s}\right),\qquad n^i_\mathrm{lens}(z) = \frac{1}{\sigma^i}\,\hat n^i\!\left(\frac{z-\Delta z^i_\mathrm{l}-\bar z^i}{\sigma^i}+\bar z^i\right),
```

with $`\Delta z^i_\mathrm{s}`$ = `nuisance.photoz[0][0][i]`, $`\Delta z^i_\mathrm{l}`$ = `nuisance.photoz[1][0][i]`, $`\sigma^i`$ = `nuisance.photoz[1][1][i]`; the factor $`1/\sigma^i`$ keeps $`\int n\,dz`$. The shift is the model of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), §5.1.3), not the Gaussian kernel of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 17); the lens stretch $`\sigma^i`$ is the code's own addition, in neither paper's table. Since $`\hat n^i`$ is normalized, $`n^i`$ is the paper's $`n^i_x(z)/\bar n^i_x`$ of Krause & Eifler (2017, Eqs. 5, 7).

**Lensing efficiencies.** With $`\chi`$ in units of $`c/H_0`$ and $`dz = da'/a'^2`$, [`g_tomo`](#g_tomo) computes for source bin $`i`$

```math
g^i(a) = \int_{a_\mathrm{min}}^{a}\frac{da'}{a'^2}\,n^i_\mathrm{source}\big(z(a')\big)\left[1-\frac{\chi(a)}{\chi(a')}\right] = P^i(a) - \chi(a)\,Q^i(a),
```

```math
P^i(a) = \int_{a_\mathrm{min}}^{a}\frac{n^i(z')}{a'^2}\,da',\qquad Q^i(a) = \int_{a_\mathrm{min}}^{a}\frac{n^i(z')}{\chi(a')\,a'^2}\,da',
```

the integral of Krause & Eifler (2017, Eq. 7), which [`W_kappa`](radial_weights.c.md#w_kappa) multiplies by $`\frac32\Omega_m f_K/a`$, and the $`W^\mathrm{L}`$ of Fang et al. (2020a, Eq. 4.7) times $`\chi`$. The two running integrals are trapezoid sums on a fine grid of $`x(N_a-1)+1`$ points, $`x = 60\,(1+|\mathtt{high\_def\_integration}|)`$, between $`a_\mathrm{min} = 1/(1+z_\mathrm{max})`$ and $`a_\mathrm{max} = 0.999999`$, kept at every $`x`$-th point (the $`N_a`$ coarse nodes) and interpolated linearly there. [`g_lens`](#g_lens) is the same integral over the lens $`n(z)`$, for magnification ($`W^\mathrm{M}`$ of Fang et al. 2020a, Eq. 2.6, without $`b_\mathrm{mag}/2`$); [`g2_tomo`](#g2_tomo) the integral of the squared factor, $`P - 2\chi Q + \chi^2R`$ with $`R^i = \int n^i/(\chi^2a'^2)\,da'`$; [`g_cmb`](#g_cmb) the efficiency of a single source plane at $`z = 1090`$, $`f_K(\chi_*-\chi)/f_K(\chi_*)`$. The three integrals over $`n(z)`$ use $`\chi`$, the flat-space form, where `g_cmb` uses $`f_K`$ (question 1).

**Integration limits.** A positive shift moves $`n(z)`$ above the table's top, so the far end of every integral over a sample follows the nuisance:

```math
z^\mathrm{s}_\mathrm{max} = z_\mathrm{max,all} + \max\!\left(0,\max_j\Delta z^j_\mathrm{s}\right),\qquad z^\mathrm{l}_\mathrm{max} = \max\!\left(z_\mathrm{max,all},\ \max_i\left[\bar z^i+\sigma^i(z_\mathrm{max,all}-\bar z^i)+\Delta z^i_\mathrm{l}\right]\right)
```

([`zmax_source_photoz`](#zmax_source_photoz), [`zmax_lens_photoz`](#zmax_lens_photoz)). The per-bin lens limits ([`amin_lens`](#amin_lens), [`amax_lens`](#amax_lens)) stretch the bin's own edges about $`\bar z^i`$ and pad them by $`2|\Delta z^i_\mathrm{l}|`$; the near ends never go below $`z = 0.001`$.

**Pairs of bins.** Every two-point data vector runs over a flat index $`n`$. Cosmic shear and clustering take the unordered pairs $`i \le j`$ in row-major order, so that $`n(i,j) = iN - i(i-1)/2 + (j-i)`$ for $`N`$ bins ([`Z1`](#z1), [`Z2`](#z2), [`N_shear`](#n_shear); [`ZCL1`](#zcl1), [`ZCL2`](#zcl2), [`N_CL`](#n_cl)); galaxy–galaxy lensing takes the (lens, source) pairs that [`test_zoverlap`](#test_zoverlap) admits, in the same order ([`ZL`](#zl), [`ZS`](#zs), [`N_ggl`](#n_ggl), which returns $`-1`$ for an excluded pair).

**Caches.** The file's opening comment sets the idiom: Every table stores the `random_*` stamps of the globals it was built from and is rebuilt when [`fdiff2`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L388-L391) sees one change. The stamps per table:

| Table | Rebuilt when these change |
| --- | --- |
| `nz_source_photoz`, `nz_lens_photoz` (midpoint) | `redshift.random_shear` / `random_clustering`, `Ntable.photoz_interpolation_type`, `photoz_zmid_convention`, `nz_fine_sampling_factor` |
| `nz_histogram_akima` (one per sample) | the same histogram stamp, the edge convention, the lookup factor, $`m`$ |
| `g_tomo`, `g2_tomo` | `Ntable.random`, `cosmology.random`, `nuisance.random_photoz_shear`, `redshift.random_shear` |
| `g_lens` | `Ntable.random`, `cosmology.random`, `nuisance.random_photoz_clustering`, `redshift.random_clustering` |
| `g_cmb` | `cosmology.random` |
| `zmean_source` | `Ntable.random`, `redshift.random_shear` (not the shifts) |
| `test_zoverlap`, `ZL`, `ZS`, `N_ggl` | `tomo.random_ggl` |
| `Z1` … `N_CL`, `test_kmax` | never: built on the first call |

Cosmology and the photo-z nuisance never refit $`n(z)`$; they change only where it is evaluated. Rebuilds are not thread-safe: The first call after a change must come outside OpenMP regions, so builders warm the caches single-threaded ("`(void) nz_source_photoz(0., 0)`"); the developers' working notes, `references/pitfalls.md`, "2b", record the race this once caused in `ZL` and `ZS`.

## Not called on the paths documented here

- `table[0]` of the midpoint readers: The combined $`n(z)`$ of the whole sample is built and splined, but a query reads only row `nj+1`.
- [`zmean_source`](#zmean_source): read only by a debug print in `set_source_sample` and by the cache test `cocoa_nz_cache_testing.py`.
- [`test_kmax`](#test_kmax), [`amax_source_IA`](#amax_source_ia): no caller; [`g2_tomo`](#g2_tomo): called only by the unused [`W2_kappa`](radial_weights.c.md#w2_kappa).

## Questions for the experts

1. **Flat-space efficiencies.** `g_tomo`, `g2_tomo`, and `g_lens` use $`1-\chi(a)/\chi(a')`$, the form for a flat universe (their comments say so), while `g_cmb` uses $`f_K`$ and [`W_kappa`](radial_weights.c.md#w_kappa) multiplies by $`f_K(\chi)`$. Does CoCoA ever run with $`\Omega_k \ne 0`$, and if so, should these use $`f_K(\chi'-\chi)/f_K(\chi')`$?

## Tests to run

1. **The outer half cells in the midpoint path** (`Z_LOW`). For a bin whose $`n(z)`$ is nonzero at the table's edges, integrate `nz_source_photoz` over $`z`$; compare with 1 and with the Akima path. A shortfall above 0.1% would matter. **Run (Nov 20, 2026), with the translation:** On the midpoint path, bin 8 (the last, counted from 1), whose histogram at the last cell is 7.5% of its peak, integrates to 0.99964, a shortfall of 0.036%, below 0.1%; bin 1 integrates to 1.000004, and the others to 1. On the Akima path, every bin integrates to 1 within $`5\times10^{-8}`$ (the trapezoid rule on steps of $`10^{-5}`$ in $`z`$). The lens bins give the same figures. **Run (Dec 3, 2026), with the translation:** The same on the midpoint path; on the Akima path, bin 8 is $`2\times10^{-6}`$ from 1 with steps of about $`10^{-4}`$, so the Akima path's remainder is that of the check's own quadrature.
2. **`Z_MID` rounding** (`zdistr_histo_n`, `pf_histo_n`). At every node of the Roman $`n(z)`$ files, compare the cell `floor` returns with $`k`$; any mismatch would mean reading at the cell's center is needed. **Run (Nov 20, 2026), with the translation's arithmetic:** Under `Z_MID`, `floor` returns cell $`k`$ at every point the midpoint path reads in both Roman files (DC1's and the project's example), and DC1's vector with the cell found as `floor` of the index plus $`10^{-9}`$ is identical bit for bit to the unpatched one, under `Z_LOW` too. The same file with its $`z`$ column starting at 0.005, 0.01, 0.025, or 0.1 would be read in the neighboring cell at 19, 19, 390, and 378 of its 400 nodes. **Run (Dec 3, 2026), with the translation:** DC1's files have 400 cells, $`z`$ from 0 to 3.99. At the points the midpoint path reads ($`z = z_\mathrm{min} + k\,\Delta z`$, with the setter's floor $`z_\mathrm{min} = 10^{-5}`$), `floor` returns cell $`k`$ at all 400 points; at the files' own nodes, it returns $`k - 1`$ at 16 of them. So DC1 is safe because of the $`10^{-5}`$ floor; a file whose first $`z`$ is above $`10^{-5}`$ would be read at its own nodes (the counts of the Nov 20 run).
3. **The near end of the efficiencies** (`g_tomo`, `g2_tomo`, `g_lens`). Let the efficiencies run to $`a_\mathrm{max} = 0.999999`$ instead of stopping one coarse cell short, and make `g_lens` test $`a \le a_\mathrm{min}`$; the shear spectra should change by less than 0.1%. **Run (Nov 20, 2026), with the translation:** With `g_tomo`, `g2_tomo`, and `g_lens` read from their tables up to $`a_\mathrm{max}`$, $`\xi_+`$ changes by at most 0.063% and $`\xi_-`$ by 0.024% among the entries the scale cuts keep, $`\gamma_t`$ by $`5\times10^{-8}`$, and $`w(\theta)`$ not at all ($`\Delta\chi^2 = 1.1\times10^{-5}`$); with `g_lens` testing $`a \le a_\mathrm{min}`$, the vector is identical bit for bit, since DC1's vector has no magnification term. **Run (Dec 3, 2026), with the translation:** With `g_tomo` and `g_lens` read from their tables up to $`a = 0.999999`$ and `g_lens` 0 at $`a = a_\mathrm{min}`$, $`\xi_+`$ changes by at most 0.015% and $`\xi_-`$ by 0.004%, among the points above 1% of their block's largest value, $`\gamma_t`$ by $`10^{-8}`$, and $`w(\theta)`$ not at all; $`\Delta\chi^2`$ is $`10^{-5}`$. `g2_tomo` was not changed. The two runs differ in the entries counted (all kept entries, against those above 1% of the block's largest) and in `g2_tomo`, which no part of the vector reads, not in $`\Delta\chi^2`$.
4. **Global ranges written by a reader** (`nz_histogram_akima`). Switch the reconstruction selector, then call `zmax_source_photoz` and the `amin_*` functions before and after the first $`n(z)`$ query; if they differ, some path does not refresh the ranges through a setter. **Run (Dec 3, 2026), with the translation:** After the switch to the histogram with Akima (`init_photoz_histogram_akima`), `zmax_source_photoz`, `zmax_lens_photoz`, and the `amin_*` and `amax_*` functions return the same before and after each sample's first $`n(z)`$ query, so, on this path, the ranges are in place before a reader runs. The switch itself moves the per-bin ranges by up to one cell (0.01 in $`z`$), and `amin_lens` and `amax_lens` by up to $`2.5\times10^{-3}`$.

## Bugs, by priority

1. **(b)** **Suspected.** [`g_tomo`](#g_tomo), [`g2_tomo`](#g2_tomo), [`g_lens`](#g_lens), lines [2279](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L2279), [2429](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L2429), and [2594](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L2594): The table and integrand arrays, with one row per bin, are reallocated only when `Ntable.random` changes, but [`set_source_sample_size`](generic_interface.cpp.md#cosmolike_interfaceset_source_sample_size) and [`set_lens_sample_size`](generic_interface.cpp.md#cosmolike_interfaceset_lens_sample_size) change `redshift.shear_nbin` / `clustering_nbin` without redrawing it (the same pattern as suspected bug 1 on [cosmolike/cosmo2D.c](cosmo2D.c.md)). A second sample with more bins in one process then writes past the arrays. **Not reached (Dec 3, 2026):** In the run of [cosmolike/cosmo2D.c](cosmo2D.c.md), suspected bug 1, `xi_pm_tomo` writes past its table before it asks for a lensing efficiency. **A possible fix:** Keep the allocated bin count in a static and reallocate when it differs (or redraw `Ntable.random` in the size setters).
2. **(d)** **Suspected.** [`g2_tomo`](#g2_tomo), [line 2460](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L2460): `double chia[Na]` is a variable-length array on the stack, $`Na = 60(1+|h|)(N_a-1)+1`$ doubles, about 1 MB at $`N_a = 256`$ and $`|h| = 7`$; on an OpenMP worker thread, whose stack is often smaller, this can overflow. `g2_tomo` is not called on the paths documented here. **A possible fix:** a static buffer allocated with the other arrays.
3. **(a)** **Suspected.** [`g_tomo`](#g_tomo), [lines 2274–2333](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L2274-L2333) (and [`g2_tomo`](#g2_tomo), whose table is built the same way): The data vectors are not smooth in the source photo-z shifts. The lensing efficiency is integrated by the trapezoid rule on a fine grid that starts at $`a_\mathrm{min} = 1/(1+z_\mathrm{max})`$, where [`zmax_source_photoz`](#zmax_source_photoz) gives $`z_\mathrm{max}`$ as the table's top plus the largest positive shift $`\max_j \Delta z_j`$, so every bin's grid moves with whichever shift is largest. The integrand $`n(z(a))/a^2`$ steps to 0 where a bin's shifted $`n(z)`$ ends ([`nz_source_photoz`](#nz_source_photoz) returns 0 outside its table). The trapezoid rule's error on that step changes linearly as the nodes move, and resets when a node crosses it. **Run (Nov 20, 2026), with the translation** (DC1's real-space vector at the maximum a posteriori point of the Fisher forecasts of Cao et al. [2026](https://ui.adsabs.harvard.edu/abs/2026ApJ..1010...21C), one shift scanned at a time, the default settings): While $`\Delta z_2`$ is below $`\Delta z_5`$, which then sets the grid, the pairs with bin 8 but not bin 2 do not change at all; once $`\Delta z_2`$ is the largest shift, they follow a sawtooth, a ramp with jumps back of about $`2.2\times10^{-4}`$ of $`\xi_+`$ (8, 8) every 0.0013 in $`\Delta z_2`$, which is one step of the fine grid at $`z \approx 4`$ (0.00131 predicted). Each jump costs $`\Delta\chi^2 = 2.5\times10^{-3}`$ under the challenge's covariance, against $`4\times10^{-7}`$ for an ordinary step of $`10^{-6}`$; the jump nearest that point is $`6\times10^{-5}`$ above its $`\Delta z_2`$. With the grid's start held fixed in `g_tomo` alone, the sawtooth disappears; with it held fixed, bin 8's own shift $`\Delta z_8`$ still gives jumps of $`2.4\times10^{-4}`$, since bin 8's $`n(z)`$ is nonzero at the table's top. The default path takes it: The C's `g_tomo` has the same grid and loops. A sampler is unlikely to notice jumps of this size, but a derivative in the shifts depends on its step: In five-point derivatives with the Fisher forecasts' step, made with the translation's setting that reproduces the 2025 code, the grid's motion made up about 20% of the norm of $`\partial\xi_\pm/\partial\Delta z_2`$. **A possible fix:** Integrate the step exactly, ending each bin's fine integral at its own shifted table edge and adding the partial cell up to it (or integrating the tabulated $`n(z)`$ cell by cell), so that the result moves continuously with every $`\Delta z_j`$. Anchor the grid at a value independent of the shifts (the table's top plus a margin covering the prior's range of $`\Delta z`$), so that one bin's shift no longer moves the others' integrals.
4. **(d)** **Suspected.** [`nz_lens_photoz`](#nz_lens_photoz), [line 1902](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L1902): The message for a zero or negative normalization reads "zero/negative n(z) normalization for source bin %d," as in [`nz_source_photoz`](#nz_source_photoz) ([line 1428](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L1428)), where it is right; a bad lens bin is then reported as a source bin. **How to fix it:** "lens bin" in the message at line 1902.

## Known limitations, documented by the developers

1. **Stamps written before the maps are filled.** [`test_zoverlap`](#test_zoverlap), [`ZL`](#zl), [`ZS`](#zs), [`N_ggl`](#n_ggl), lines [377](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L377), [444](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L444), [489](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L489), [538](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline.c#L538): The stamp `cache` is written before the map is filled, and the midpoint readers `free` their table before rebuilding it, so a thread reading during a rebuild would see a current stamp and a half-built map. What protects them is the warm-up rule of the core's README: Shared readers "must be prepared before parallel work that relies on them" (`cosmolike/README.md`, [lines 474–487](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L474-L487)); the race itself is recorded in the developers' working notes (`references/pitfalls.md`, "2b"). **A possible change:** Write the stamp after the fill, and build the maps once in `init_ntomo_powerspectra` (or under `omp critical` with a re-check).

### zmax_source_photoz

The far edge of the shifted source support, $`z^\mathrm{s}_\mathrm{max}`$ above. The comment quantifies why: For the DES Y6 source $`n(z)`$, a shift of $`+0.034`$ starting at the table's edge would drop 0.17% of bin 0 and lower $`g(a)`$ by 16% at $`z = 2`$.

### zmax_lens_photoz

The far edge of the shifted and stretched lens support, $`z^\mathrm{l}_\mathrm{max}`$ above; bins with $`\Delta z \le 0`$ and $`\sigma \le 1`$ are skipped so that the default gives `zmax_all` exactly, bit for bit. Used by `g_lens`.

### amin_source

$`1/(1+z^\mathrm{s}_\mathrm{max})`$, common to all source bins (the bin is only checked); the comments in `cosmo2D.c` that speak of per-bin source limits do not match it (see [cosmolike/cosmo2D.c](cosmo2D.c.md), Tests to run, 3).

### amax_source

$`1/(1+\max(z_\mathrm{min,all}, 0.001))`$, common to all source bins; the argument is unused.

### amax_source_IA

The same value as `amax_source`, with a check of the bin. Not called.

### amin_lens

$`1/\left(1+z_\mathrm{max}^{i\prime}+2|\Delta z^i_\mathrm{l}|\right)`$, with the bin's upper edge stretched about $`\bar z^i`$, $`z_\mathrm{max}^{i\prime} = \bar z^i + \sigma^i(z^i_\mathrm{max}-\bar z^i)`$. One $`|\Delta z|`$ covers the shift, the second is margin (the comment).

### amax_lens

The mirror of `amin_lens`, $`1/(1+\max(z_\mathrm{min}^{i\prime}-2|\Delta z^i_\mathrm{l}|, 0.001))`$, except when magnification is on for the bin, `gbmag(0, ni) != 0`: Then the kernel reaches in front of the lenses and the limit is the source sample's `amax_source`. The developers' working notes (`SKILL.md`, "The b_mag = 0 a-range trap") warn that crossing $`b_\mathrm{mag} = 0`$ thus changes the quadrature discretely.

### test_kmax

1 when $`(\ell+1/2)/\chi_\mathrm{ref}^i \lt{} 2\pi/R_\mathrm{min}`$ (`like.Rmin_bias`, in $`\mathrm{Mpc}/h`$, times `cosmology.coverH0` for code units), $`\chi_\mathrm{ref}^i`$ being the distance to the middle of the bin's range, computed once. Not called (not called on the paths documented here).

### test_zoverlap

1 unless (lens `ni`, source `nj`) is listed in `tomo.ggl_exclude` (pairs as consecutive entries); no redshift test, despite the name. The table is rebuilt on `tomo.random_ggl`.

### ZL

The lens bin of galaxy–galaxy lensing pair `ni`, over the admitted pairs in row-major order.

### ZS

The source bin of galaxy–galaxy lensing pair `nj`.

### N_ggl

The inverse of `ZL`, `ZS`: the pair's index, or $`-1`$ when excluded.

### Z1

The first bin $`i`$ of shear pair `ni`, over $`i \le j`$ in row-major order. Built once; the map depends only on `redshift.shear_nbin`, so a change of the bin count in one process leaves it stale (the same holds for `Z2`, `N_shear`, and the clustering maps).

### Z2

The second bin $`j`$ of shear pair `nj`.

### N_shear

The shear pair index of $`(i, j)`$, symmetric in its arguments.

### ZCL1

The first bin of clustering pair `ni`, laid out as `Z1`.

### ZCL2

The second bin of clustering pair `nj`.

### N_CL

The clustering pair index of $`(i, j)`$, symmetric.

### zdistr_histo_n

The raw source histogram value of the cell containing $`z`$, 0 outside $`[z_\mathrm{min,all}, z_\mathrm{max,all})`$; used only to build the midpoint table.

### nz_histogram_akima

The histogram-plus-Akima reconstruction for one sample (`sample` 0 source, 1 lens), with its own cache per sample. On a rebuild: the input edges from the chosen convention ([`histogram_bin_edge`](basics.c.md#histogram_bin_edge)); the remap onto $`m N_z`$ uniform cells ([`histogram_upsample_uniform`](basics.c.md#histogram_upsample_uniform)); for each bin, in parallel, its range trimmed of tails below $`10^{-8}`$ of its peak (the integration limits only; the stored curve keeps the tails), the end values repeated half a cell outside, and the Akima fit stored on a grid `refine` times finer, `refine` = $`\lceil\max(4, \mathtt{nz\_fine\_sampling\_factor})/m\rceil`$ ([`akima_upsample_uniform`](basics.c.md#akima_upsample_uniform)). A query applies the shift (and for lenses the stretch and $`1/\sigma`$), returns 0 outside the histogram's edges, and evaluates the stored cubic. Akima curves can dip below zero, and nothing clips them (the comment).

### nz_source_photoz

The source $`n^i(z-\Delta z^i_\mathrm{s})`$; delegates to `nz_histogram_akima` when `Ntable.photoz_histogram_akima` is 1, otherwise the midpoint path above. A rebuild stops the program if any bin's histogram sums to zero or less.

### int_for_zmean_source

The integrand $`z\,n^i_\mathrm{source}(z)`$ for `zmean_source`.

### zmean_source

$`\int z\,n^i_\mathrm{source}(z)\,dz`$ over the bin's tabulated range, with Gauss–Legendre rules of 256 to 8192 points chosen by `Ntable.high_def_integration`; not divided by the area, and cached (not called on the paths documented here).

### pf_histo_n

The lens twin of `zdistr_histo_n`.

### nz_lens_photoz

The lens $`n^i(z)`$ with shift, stretch, and the $`1/\sigma^i`$ Jacobian; delegates to `nz_histogram_akima` as the source reader does. The stretch is about the fiducial $`\bar z^i`$, which stays fixed while the nuisance moves.

### int_for_zmean

The integrand $`z\,n^i_\mathrm{lens}(z)`$ for `zmean_all`.

### norm_for_zmean

The integrand $`n^i_\mathrm{lens}(z)`$ for `zmean_all`'s denominator.

### zmean_all

The lens means at the current nuisance, $`\int z\,n^i\,dz\big/\int n^i\,dz`$ over each bin's tabulated range, uncached. `set_lens_sample` calls it with the nuisance at the identity, and stores the result as the fiducial $`\bar z^i`$ in `redshift.clustering_zdist_z[ZDIST_MEAN]`.

### zmean

Returns the stored fiducial $`\bar z^i`$, and stops the program if it is not positive (no lens $`n(z)`$ loaded). Its comment lists its users: the pivot of the non-Limber $`w`$ in `cosmo2D.c`, of the evolving bias in `bias.c`, the point-mass lens redshift in `generic_interface.cpp`, the HOD's redshift in `halo.c`, and the stretch center; keeping it fixed makes each a function of the parameters alone, not of the order of earlier calls.

### g_tomo

The source efficiency $`g^i(a) = P - \chi Q`$ above. Each rebuild samples $`n(z)`$ and $`\chi`$ at every fine node (parallel over bins and nodes), sums the trapezoids per bin, and keeps every $`x`$-th value.

### g2_tomo

$`\int n^i\,[1-\chi(a)/\chi(a')]^2\,da'/a'^2 = P - 2\chi Q + \chi^2R`$: the mean squared efficiency of one source galaxy, not the square of `g_tomo`. Used only by the unused `W2_kappa`.

### g_lens

The efficiency $`g^i(a)`$ of the lens sample, for the magnification kernel [`W_mag`](radial_weights.c.md#w_mag); the far end follows `zmax_lens_photoz`.

### g_cmb

$`f_K(\chi_*-\chi(a))/f_K(\chi_*)`$ with $`\chi_* = \chi(a = 1/1091)`$, the distance to $`z = 1090`$ (hard-coded), recomputed on `cosmology.random`.
