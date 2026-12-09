## Explanation

**Purpose.** This file tabulates the information needed for physical scale cuts: for each data point (a multipole of $`C_\ell^{\kappa\kappa}`$ or of CMB lensing $`\times`$ shear, an angular bin of $`\xi_\pm`$ or of $`w_{\kappa s}`$), how much of its response to the matter power spectrum comes from wavenumbers below a cut $`k_\mathrm{max}`$. The method is the code's comment's, which attributes it to arXiv:2011.06469, Eq. 17: with $`X`$ the observable,

```math
\mathrm{RF}(k_\mathrm{max}) = \frac{\int_{-\infty}^{\ln k_\mathrm{max}} d\ln k\,\left|\frac{d\ln X}{d\ln k}\right|}{\int_{-\infty}^{+\infty} d\ln k\,\left|\frac{d\ln X}{d\ln k}\right|},
```

the "response function", rising from 0 to 1. A point is kept when $`\mathrm{RF}(k_\mathrm{max}) \ge \alpha`$ for a chosen threshold ($`\alpha = 0.95`$ in that paper, the comment says). This file only tabulates $`\mathrm{RF}`$ on a grid of $`k_\mathrm{max}`$; the root-finding happens downstream of the bindings of [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md) (the comment).

**How it fits.**
- **Inputs:** the $`dC/d\ln k`$ tables filled by [`dC_ss_dlnk_tomo_limber_work`](cosmo2D.c.md#dc_ss_dlnk_tomo_limber_work) and [`dC_ks_dlnk_tomo_limber_work`](cosmo2D.c.md#dc_ks_dlnk_tomo_limber_work), the cached real-space functions [`xi_pm_tomo`](cosmo2D.c.md#xi_pm_tomo) and [`w_ks_tomo`](cosmo2D.c.md#w_ks_tomo) (the denominators of $`d\ln\xi/d\ln k`$), the CMB filters [`beam_cmb`](cosmo2D.c.md#beam_cmb) and [`w_pixel`](cosmo2D.c.md#w_pixel), and the bin averages of the Legendre polynomials from [`set_bin_average`](basics.c.md#set_bin_average). The grids come from `Ntable`: `Ntable.dCX_dlnk_k` (the $`k`$ range, $`10^{-5}`$ to $`10^{2}\,h/\mathrm{Mpc}`$ by default in [cosmolike/structs.c](structs.c.md)), `Ntable.dCX_dlnk_nlnk` (256 dense and 128 coarse $`\ln k`$ nodes by default), `Ntable.N_ell`, `Ntable.LMAX`, `Ntable.Ntheta`.
- **Who calls it:** The bindings of [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md) call the four `RF_*_work` functions and the two real-space `*_nointerp` functions; through them, [roman_real/interface/cosmolike_roman_real_notebook_wrappers.py](../roman_real/interface/cosmolike_roman_real_notebook_wrappers.py.md) plots the responses. Nothing else in the core calls this file.
- **What it calls:** besides the functions above, [`limber_fill_interp`](cosmo2D.c.md#limber_fill_interp) and [`legendre_sums_xipm`](cosmo2D.c.md#legendre_sums_xipm), the splines and interpolators of [cosmolike/basics.c](basics.c.md) ([`spline2d_upsample_uniform`](basics.c.md#spline2d_upsample_uniform), [`spline_coeffs_uniform`](basics.c.md#spline_coeffs_uniform), `interpol1d`, `interpol2d`), and the bin maps of [cosmolike/redshift_spline.c](redshift_spline.c.md) ([`N_shear`](redshift_spline.c.md#n_shear), `Z1`, `Z2`).
- **Output:** the caller's arrays of $`\mathrm{RF}`$, and the static caches below.

**The response at one node.** In the Limber approximation each $`(k, \ell)`$ selects one point on the line of sight, $`\chi = (\ell + 1/2)/k`$. Changing the variable of the Limber integral from $`\chi`$ to $`\ln k`$ turns the $`C_\ell`$ integrand at that point into the derivative; the comments write it as

```math
\frac{dC^{ij}_{ss}}{d\ln k}(k,\ell) = \frac{\mathrm{core}}{f_K}\,\frac{(\ell-1)\ell(\ell+1)(\ell+2)}{(\ell+1/2)^4},\qquad \frac{dC^{i}_{ks}}{d\ln k}(k,\ell) = \frac{\mathrm{core}}{f_K}\,\frac{\ell(\ell+1)}{(\ell+1/2)^2}\,\frac{\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}}{(\ell+1/2)^2},
```

where "core" is the product of the radial weights and $`P_\delta`$ at that point (intrinsic alignments included), $`f_K`$ the node's comoving distance, and the multipole factors the curved-sky spin-2 prefactors, $`\sqrt{(\ell+2)!/(\ell-2)!}/(\ell+1/2)^2`$ per shear field (cf. $`\tilde\Delta^\gamma`$, Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eqs. 4.12–4.13; for the spin-0 $`\times`$ spin-2 cross the comment cites arXiv:1812.05995, Eqs. 74–79). An entry is 0 when the node lies outside the source support. These are computed in `cosmo2D.c`; this file caches them on a grid uniform in $`(\ln k, \ln\ell)`$, with $`1 \le \ell \le`$ `Ntable.LMAX` $`+1`$.

**Fourier space.** $`d\ln C/d\ln k = (dC/d\ln k)/C_\ell`$, where $`C_\ell`$ is computed by the same `_work` function in its normalized mode (`normalize = 1`) with its own quadrature ([`dlnC_ss_dlnk_tomo_limber`](#dlnc_ss_dlnk_tomo_limber), [`dlnC_ks_dlnk_tomo_limber`](#dlnc_ks_dlnk_tomo_limber)).

**Real space.** The derivative goes through the same Legendre sums as the correlation functions,

```math
\frac{d\xi_\pm(\theta)}{d\ln k} = \sum_{\ell\ge1}\overline{G_\ell^\pm}(\theta)\left[\frac{dC_{EE}}{d\ln k} \pm \frac{dC_{BB}}{d\ln k}\right],\qquad \frac{d\ln\xi_\pm}{d\ln k} = \frac{d\xi_\pm/d\ln k}{\xi_\pm(\theta)},
```

with $`\overline{G_\ell^\pm}`$ the bin-averaged kernels of `xi_pm_tomo` (Fang et al. 2020a, Eqs. 5.5 and 5.8, $`\overline{P_\ell^{\xi_\pm}}`$ of their Eq. 5.14), and likewise for $`w_{\kappa s}`$ with the spin-0 $`\times`$ spin-2 kernel of `w_ks_tomo` ($`\overline{P_\ell^{\gamma_t}}`$ form) times the CMB filter $`B_\ell`$ (and the HEALPix pixel window when loaded) ([`dlnxi_dlnk_pm_tomo_nointerp`](#dlnxi_dlnk_pm_tomo_nointerp), [`dlnw_ks_dlnk_tomo_nointerp`](#dlnw_ks_dlnk_tomo_nointerp)). The denominators are the Limber $`\xi_\pm`$ and $`w_{\kappa s}`$.

**The integral of RF.** Every response the RF workers read is linear in $`\ln k`$ between the nodes of the uniform $`\ln k`$ grid and zero outside it. So the integrals of $`|v|`$ are done exactly, interval by interval: the trapezoid $`\tfrac12(|v_a|+|v_b|)\,\Delta`$ when $`v`$ keeps its sign, and two triangles when it crosses zero at $`t_* = |v_a|\Delta/(|v_a|+|v_b|)`$ ([`scuts_abs_lin_full`](#scuts_abs_lin_full), [`scuts_abs_lin_part`](#scuts_abs_lin_part)). A cumulative sum along the grid then gives the numerator for every $`k_\mathrm{max}`$ by one division and a cast. The "$`-\infty`$ to $`+\infty`$" of the formula is in practice the table's range, `Ntable.dCX_dlnk_k`.

**Caches and coarse grids.** Each cached table (`dC_*`, `dlnC_*`, `dlnxi_*`, `dlnw_*`) is refilled when `cosmology.random`, `nuisance.random_photoz_shear`, `nuisance.random_ia`, `redshift.random_shear`, or `Ntable.random` changes (`dlnw_ks_dlnk_tomo` also on `cmb.random`); its arrays are reallocated on `Ntable.random` alone (suspected bug 1). When `Ntable.dCX_dlnk_nlnk[NODES_COARSE]` or `Ntable.N_ell[NODES_COARSE]` is set (more than 3 nodes and fewer than the dense count), the exact evaluations run on a coarse grid and a natural cubic spline (bicubic for the 2D tables) fills the dense table; the comments say that [cosmolike/structs.c](structs.c.md) records the measured RF error of the default. Two file-scope structs, `dCss_` and `dCks_`, pass the $`dC`$ tables and their grids from the cached readers to the `*_nointerp` fills, which blend two $`k`$ rows directly instead of calling the reader per entry.

**Design.** Every worker first calls the cache it reads once, serially, then reads it in an OpenMP region; the comments rely on this order for thread safety. The `*_nointerp` loops over $`k`$ stay serial because each call is parallel inside. [`limber_krow_blend`](#limber_krow_blend) uses explicit SIMDe vector instructions because, its comment says, clang does not vectorize the loop under the default strict floating-point flags.

## Questions for the experts

1. **$`f_K = \chi`$.** The comments of `dC_ss_dlnk_tomo_limber` and `dC_ks_dlnk_tomo_limber` say the amplitude divides by the node's comoving distance, which "equals the comoving angular diameter distance only in a flat cosmology". In a curved cosmology, should the $`k`$ of a node be $`(\ell+1/2)/f_K(\chi)`$? (Today `cosmology.Omega_v` is set to $`1-\Omega_m`$, so the question is moot until curvature is supported: [`cosmo3D.c`](cosmo3D.c.md), question 1.)
2. **The absolute value.** RF integrates $`|d\ln X/d\ln k|`$, so where the response changes sign (the comment names $`\xi_+`$) positive and negative parts both count as response, although they partly cancel in $`X`$. The code's comment attributes the absolute value to arXiv:2011.06469, Eq. 17, and says the denominator only makes explicit the paper's "fraction of the total". For a row whose negative part is large, does a cut at $`\mathrm{RF} = \alpha`$ still bound the change of $`X`$ by $`1-\alpha`$, as the method intends? **Our partial reading (Nov 6, 2026, from the papers and code):** The absolute value is an empirical choice: Doux et al. integrate $`\lvert d\ln X/d\ln k\rvert`$ because $`\xi_+`$ receives negative contributions, and kept it because it gave cuts of closer signal-to-noise in harmonic and real space (Doux et al. [2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.503.3796D), arXiv:2011.06469, Eq. 17 and footnote 2). With it, the share of $`X`$ beyond the cut is bounded by $`(1-\alpha)T`$, where $`T = \int\lvert d\ln X/d\ln k\rvert\thinspace d\ln k \ge 1`$, so the bound $`1-\alpha`$ holds only for rows whose integrand keeps one sign. What remains: How loose the cut is for the other rows (Tests to run, 5).

## Tests to run

1. **Normalization over the table only** ($`10^{-5}`$ to $`10^{2}\,h/\mathrm{Mpc}`$). Widen `Ntable.dCX_dlnk_k` by a decade at each end and recompute RF for $`\xi_+`$ at the largest angles and $`\xi_-`$ at the smallest; the scale cuts should not move. **Run (Nov 20, 2026), with the translation** (DC1's shear setup; each cut where RF first reaches $`\alpha = 0.95`$, interpolated in $`\ln k`$ between 81 values of $`k_\mathrm{max}`$ from 0.01 to $`100\,h/\mathrm{Mpc}`$, for all 15 angular bins and 36 source pairs): With the table widened to $`10^{-6}`$ to $`10^{3}\,h/\mathrm{Mpc}`$ at the same spacing, the $`\xi_+`$ cuts move by at most 0.08% (0.04% at the largest angles), and the $`\xi_-`$ cuts by up to 1.9% in the smallest angular bin, where the cut lies near $`34\,h/\mathrm{Mpc}`$, a third of the default table's upper end, by 0.84% in the second, and by at most 0.4% from the third on.
2. **Zero end nodes and the cubic spline** ([`dlnxi_dlnk_pm_tomo`](#dlnxi_dlnk_pm_tomo), [`dlnw_ks_dlnk_tomo`](#dlnw_ks_dlnk_tomo)). Compare RF from the coarse $`\ln k`$ grid with RF from the full grid; the scale cuts should not move. **Run (Nov 20, 2026), with the translation** (the cuts as in test 1): With every node of the dense grid computed exactly (`nlnk_internal` = 0), against the default coarse grid of 128 nodes splined onto 256, the $`\xi_+`$ cuts move by at most 0.83% and the $`\xi_-`$ cuts by at most 0.18% (RF by at most $`2\times10^{-3}`$). `dlnw_ks_dlnk_tomo` is not on the Roman path and was not run.
3. **The denominators** (Limber $`\xi_\pm`$ and $`w_{\kappa s}`$; ratios set to 0 below $`|\xi| = 10^{-50}`$). Recompute the scale cuts with the non-Limber values in the denominators, and look for sign changes of $`\xi_\pm`$ inside the Roman angular bins; the cuts should not move, and no bin should hold a sign change. **Run (Nov 20, 2026), with the translation:** On 600 logarithmic bins over 2.5 to 250 arcmin, neither $`\xi_+`$ nor $`\xi_-`$ changes sign in any of the 36 source pairs. The first part does not apply to $`\xi_\pm`$, which have only a Limber path in the core (`xi_pm_tomo` accepts only `limber` = 1); $`w_{\kappa s}`$ is not on the Roman path.
4. **Cache keys of the $`dC`$ tables.** Load a new baryon scenario or change the run mode between two scale-cut computations, without bumping a key; the second should equal a fresh run (the same test as on [cosmolike/baryons.c](baryons.c.md)). **Run (Nov 20, 2026), with the translation** (DC1's shear setup, the baryon case only): After TNG100 is loaded without a key bump, RF and $`d\ln\xi_+/d\ln k`$ are identical bit for bit to those before, while a fresh run with TNG100 differs from them by up to 0.011 in RF and 16% in $`d\ln\xi_+/d\ln k`$: The tables keep the scenario they were built with, as the data vector does ([cosmolike/baryons.c](baryons.c.md), suspected bug 3). For the run mode, see [cosmolike/cosmo3D.c](cosmo3D.c.md), test 1.
5. **The absolute value in RF** (the $`k`$ cuts). For each $`\xi_+`$ row, compute $`T = \int\lvert d\ln X/d\ln k\rvert\thinspace d\ln k`$ and the actual fractional change of $`X`$ when the power beyond $`k_\mathrm{max}`$ is removed; rows with $`T`$ well above 1 and a change above $`1-\alpha`$ are those where the cut is looser than intended. **Run (Nov 20, 2026), with the translation** (DC1's shear setup, $`\alpha = 0.95`$, 540 rows of 15 angular bins and 36 source pairs): In 72 of the $`\xi_+`$ rows (angular bins 12 to 15), $`T`$ exceeds 1.5 (up to 5.0), and the power beyond the cut changes $`\xi_+`$ by 5.1% to 22%, against $`1-\alpha`$ = 5%; the largest is the pair (8, 8) in the largest angular bin ($`T = 5.0`$, $`k_\mathrm{max} = 0.048\,h/\mathrm{Mpc}`$), where $`d\ln\xi_+/d\ln k`$ changes sign. The $`\xi_-`$ rows have $`T \le 1.44`$ and changes of at most 7%.

## Bugs, by priority

1. **(b)** **Suspected.** [`dC_ss_dlnk_tomo_limber`](#dc_ss_dlnk_tomo_limber) ([line 428](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L428)), [`dlnC_ss_dlnk_tomo_limber`](#dlnc_ss_dlnk_tomo_limber) ([line 643](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L643)), [`dC_ks_dlnk_tomo_limber`](#dc_ks_dlnk_tomo_limber), [`dlnC_ks_dlnk_tomo_limber`](#dlnc_ks_dlnk_tomo_limber), [`dlnxi_dlnk_pm_tomo`](#dlnxi_dlnk_pm_tomo) ([line 1755](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L1755)), and [`dlnw_ks_dlnk_tomo`](#dlnw_ks_dlnk_tomo) ([line 2187](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L2187)): The tables are sized by `tomo.shear_Npowerspectra` or `redshift.shear_nbin` but reallocated only when `Ntable.random` changes. If the number of source bins grows in a process while `Ntable.random` stays the same, the refill writes beyond the arrays. That can happen: `set_source_sample_size` and `init_ntomo_powerspectra` ([cosmolike/generic_interface.cpp](generic_interface.cpp.md)) change `redshift.shear_nbin` and `tomo.shear_Npowerspectra` without redrawing `Ntable.random`; only `initial_setup` (which resets `Ntable.random` to 0) or an `init_ntable_*` setter redraws it. The same pattern is suspected bug 1 of [cosmolike/cosmo2D.c](cosmo2D.c.md). The `*_nointerp` functions do check the size (`NSIZE_alloc`); the cached tables do not. **A possible fix:** Keep the allocated size in a static and reallocate when it differs, as the `*_nointerp` functions do.
2. **(d)** **Suspected.** [`RF_xi_tomo_limber_work`](#rf_xi_tomo_limber_work), [line 2429](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L2429), and [`RF_w_ks_tomo_limber_work`](#rf_w_ks_tomo_limber_work), [line 2546](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L2546): Unlike the Fourier-space workers, these divide by the full integral without a guard, on the comment's argument that the response is never identically zero. But the `*_nointerp` functions set the response to 0 wherever $`\xi`$ or $`w`$ is below $`10^{-50}`$ or the derivative is, so a row of zeros (a bin pair with no signal, a bad grid) gives $`0/0`$, NaN, in the table. **A possible fix:** Use the same guard as `RF_C_ss_tomo_limber_work` (`fabs(dden) > 1e-300 ? num/dden : 0.0`), or stop with an error naming the row.

## Known limitations, documented by the developers

1. **The filter after a change of the bin count.** [`dlnw_ks_dlnk_tomo_nointerp`](#dlnw_ks_dlnk_tomo_nointerp), [lines 2013–2049](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L2013-L2049): When only `redshift.shear_nbin` changes, the geometry block frees and reallocates `cmbf` but the filter is refilled only on a change of `cmb.random` or `Ntable.random`, so `cmbf` is left unfilled, as the comment at [line 2033](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L2033) states. **A possible change:** Refill `cmbf` whenever it is reallocated (reset `cache[5]` in the geometry block).

### legendre_sums_filtered

$`w[n,i] = \sum_{\ell=\ell_\mathrm{min}}^{\ell_\mathrm{max}-1}(P_\ell^i\,F_\ell)\,C_\ell^n`$ for every spectrum $`n`$ and angular bin $`i`$, with $`F_\ell`$ the CMB filter: the filtered version of [`legendre_sums`](cosmo2D.c.md#legendre_sums), four spectra by four bins per pass over $`\ell`$, bitwise equal to the plain loop (its comment).

### limber_krow_blend

$`o_i = a_i + t\,(b_i - a_i)`$ along two rows with one weight $`t`$: the linear interpolation in $`\ln k`$ between the two $`k`$ rows of a table that bracket $`k`$, at all its $`\ell`$ nodes, four entries per SIMDe instruction. On arm64 the vector and scalar entries may differ in the last bit (the comment).

### dC_ss_dlnk_tomo_limber

The cached $`dC^{ij}_{ss}/d\ln k`$ (EE or BB) at $`(k,\ell)`$: a table $`[2][\text{pairs}][n_k][n_\ell]`$ filled by `dC_ss_dlnk_tomo_limber_work` in raw mode, read bilinearly in $`(\ln k, \ln\ell)`$; 0 outside the grid. It also publishes the table in `dCss_`. It stops on a bad bin index.

### dlnC_ss_dlnk_tomo_limber

The cached $`d\ln C^{ij}_{ss}/d\ln k`$, the same grid, filled in normalized mode: Where the derivative is effectively 0 it passes through unnormalized, and where $`C_\ell`$ is effectively 0 the entry is 0 (the comment). Read by `RF_C_ss_tomo_limber_work`.

### dC_ks_dlnk_tomo_limber

The cached $`dC^{i}_{ks}/d\ln k`$, one table per source bin; published in `dCks_`. `cmb.random` is not a key, since the beam enters only the real-space projection (the comment).

### dlnC_ks_dlnk_tomo_limber

The cached $`d\ln C^i_{ks}/d\ln k`$, as its $`ss`$ counterpart. Read by `RF_C_ks_tomo_limber_work`.

### scuts_abs_lin_full

$`\int_0^\Delta |v|`$ for $`v`$ linear from $`v_a`$ to $`v_b`$: the trapezoid, or two triangles when the sign changes.

### scuts_abs_lin_part

$`\int_0^{t}|v|`$ over the first part of an interval, $`0 \le t \le \Delta`$, the last piece of a partial integral; the crossing point is that of the whole line.

### RF_C_ss_tomo_limber_work

$`\mathrm{RF}(k_\mathrm{max},\ell)`$ for every EE and BB pair and multipole: samples `dlnC_ss_dlnk_tomo_limber` at the grid's $`\ln k`$ nodes, accumulates the exact integrals of $`|v|`$, and divides. A zero denominator gives 0 (the BB response vanishes under NLA, the comment says). Output $`[2][\text{pairs}][n_{k_\mathrm{max}}][n_\ell]`$.

### RF_C_ks_tomo_limber_work

The same for CMB lensing $`\times`$ shear, per source bin; output $`[\text{bins}][n_{k_\mathrm{max}}][n_\ell]`$.

### dlnxi_dlnk_pm_tomo_nointerp

$`d\ln\xi_\pm/d\ln k`$ at one $`k`$ for every pair and angular bin (equation above), in four steps: blend the two $`k`$ rows of the $`dC`$ table, interpolate onto every integer $`\ell`$ with `limber_fill_interp`, sum against the bin-averaged kernels with `legendre_sums_xipm`, divide by `xi_pm_tomo`. The kernels $`\overline{G_\ell^\pm}`$ are built here, from $`P_\ell`$ and $`dP_\ell`$ at the bin edges, and kept until `Ntable.random` or the number of pairs changes; the comment says they are identical to those of `xi_pm_tomo`. Returns zeros for $`k`$ outside the open table range. The caller frees the result.

### dlnxi_dlnk_pm_tomo

The cached $`d\ln\xi_\pm/d\ln k`$ on the $`\ln k`$ grid: one `*_nointerp` call per coarse (or dense) node, then the cubic spline onto the dense grid, read linearly in $`\ln k`$. `pm` is 1 for $`\xi_+`$, 0 for $`\xi_-`$, while its table's rows are 0 for $`\xi_+`$, 1 for $`\xi_-`$.

### dlnw_ks_dlnk_tomo_nointerp

$`d\ln w_{\kappa s}/d\ln k`$ at one $`k`$ for every source and angular bin: as `dlnxi_dlnk_pm_tomo_nointerp`, with the spin-0 $`\times`$ spin-2 kernel of `w_ks_tomo` and the filter $`F_\ell`$ (beam times pixel window) in `legendre_sums_filtered`; divided by `w_ks_tomo` (Known limitations, 1).

### dlnw_ks_dlnk_tomo

The cached $`d\ln w_{\kappa s}/d\ln k`$, as `dlnxi_dlnk_pm_tomo`, with `cmb.random` among its keys.

### RF_xi_tomo_limber_work

$`\mathrm{RF}(k_\mathrm{max},\theta)`$ for $`\xi_+`$ and $`\xi_-`$, every pair and angular bin, from `dlnxi_dlnk_pm_tomo`; output $`[2][\text{pairs}][n_{k_\mathrm{max}}][N_\theta]`$, row 0 $`\xi_+`$ (suspected bug 2).

### RF_w_ks_tomo_limber_work

$`\mathrm{RF}(k_\mathrm{max},\theta)`$ for $`w_{\kappa s}`$, every source and angular bin, from `dlnw_ks_dlnk_tomo` (suspected bug 2).
