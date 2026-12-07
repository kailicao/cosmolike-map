## Explanation

**Purpose.** This file builds CosmoLike's two tables of one-loop perturbation-theory spectra with the C version of FAST-PT: `FPTbias.tab`, the nonlinear galaxy-bias spectra, and `FPTIA.tab`, the TATT intrinsic-alignment spectra. Both are computed from the linear matter power spectrum at $`a = 1`$ and stored at $`a = 1`$; the Limber integrands scale them by $`D(a)^4`$, since each is quadratic in $`P_\mathrm{lin}`$ (the developers' working notes, `references/fable_review_growth_factor.md`, "TATT / one-loop $`D^4`$": "pt_cfastpt.c contains no growfac").

**How it fits.**
- **Inputs:** [`p_lin`](cosmo3D.c.md#p_lin)`(k, 1.0)` on the table's grid; the sizes `Ntable.FPTboost` and `Ntable.FPT_internal_accuracy_boost` ([cosmolike/structs.h](structs.h.md); defaults 0 and 0.5 in [cosmolike/structs.c](structs.c.md), both scaled by [`init_accuracy_boost`](generic_interface.cpp.md#cosmolike_interfaceinit_accuracy_boost) and set by [`init_fpt_internal_boost`](generic_interface.cpp.md#cosmolike_interfaceinit_fpt_internal_boost); the comment of `init_accuracy_boost` lists both); the cache stamps `cosmology.random` and `Ntable.random`; and the fixed table `tab_d1d3` of [cosmolike/pt_cfastpt.h](pt_cfastpt.h.md).
- **Who calls it:** the warm-up blocks of the Limber builders of [cosmolike/cosmo2D.c](cosmo2D.c.md), only when `nuisance.IA_code` is 0 (C FAST-PT): [`C_ss_tomo_limber_work`](cosmo2D.c.md#c_ss_tomo_limber_work), [`dC_ss_dlnk_tomo_limber_work`](cosmo2D.c.md#dc_ss_dlnk_tomo_limber_work), and [`C_gs_tomo_limber_work`](cosmo2D.c.md#c_gs_tomo_limber_work) call `get_FPT_IA` under TATT; `C_gs_tomo_limber_work`, [`C_gg_tomo_limber_work`](cosmo2D.c.md#c_gg_tomo_limber_work), and [`C_gk_tomo_limber_work`](cosmo2D.c.md#c_gk_tomo_limber_work) call `get_FPT_bias` under nonlinear bias. [`tatt_spectra_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/ia_cov.c#L95-L392) calls `get_FPT_IA` whatever `IA_code` says. All call it outside their parallel regions, as the static caches and FFTW planning require.
- **What it calls:** [`J_abl`](../cfastpt/cfastpt.c.md#j_abl) (13 bias terms), [`J_abJ1J2Jk`](../cfastpt/cfastpt.c.md#j_abj1j2jk) (about 184 IA terms), [`J_table`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_cfastpt.c#L226-L300), [`fftconvolve_real`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_complex_cfastpt.c#L235-L318), from [cosmolike/basics.c](basics.c.md) `malloc2d`, `interpol1d`, and `spline_coeffs_uniform`, and `fdiff2` of [cosmolike/basics.h](basics.h.md), which compares the cache stamps.
- **Outputs:** the globals `FPTbias` and `FPTIA` (type `FPT`, [cosmolike/structs.h](structs.h.md)): `N`, `N_int`, `krange`, `k_cutoff`, `sigma4`, `tab`, and `tab_int`. They are read by `cosmo2D.c` and `covariances/ia_cov.c`, by linear interpolation in $`\ln k`$ over `krange`.

**Two producers.** With `nuisance.IA_code` = 1, [`set_bias_PS`](generic_interface.cpp.md#cosmolike_interfaceset_bias_ps) and [`set_IA_PS`](generic_interface.cpp.md#cosmolike_interfaceset_ia_ps) install tables computed by the Python FAST-PT, with their own grids. Each function here remembers the table it allocated (`owned_tab`); when it finds another one, it frees it and rebuilds its own. So the covariance's `get_FPT_IA` replaces a Python table by the C one.

**The grids.** Both tables span $`k`$ = 0.05 to $`10^6`$ in units of $`H_0/c`$ (about $`1.7\times10^{-5}`$ to $`330\,h/\mathrm{Mpc}`$), uniform in $`\ln k`$: $`k_i = k_\mathrm{min}\,e^{i\Delta}`$, $`\Delta = \ln(k_\mathrm{max}/k_\mathrm{min})/N`$, so the last point is one step below $`k_\mathrm{max}`$. The output grid has $`N = 1100 + 200\,`$`FPTboost` points. The convolutions run on an internal grid of $`N_\mathrm{int}`$ = $`N\,\times`$ `FPT_internal_accuracy_boost`, rounded up to even (550 points by default), and [`fpt_regrid`](#fpt_regrid) moves the results onto the output grid with a cubic spline; when $`N_\mathrm{int} = N`$, `tab_int` is `tab` and no regridding is done (the code's "exact legacy path"). The FFTLog padding is 1500 zeros and 500 points of extrapolation at each end per 1100 points, scaled by $`N_\mathrm{int}/N`$ so that its length in $`\ln k`$ stays the same; the window width is 0.65.

**`FPTbias.tab`** (8 rows): the five one-loop bias spectra, $`P_{d1p3}`$, $`k`$, and $`P_\mathrm{lin}(k, a = 1)`$, with $`k`$ in units of $`H_0/c`$ and the spectra in $`(c/H_0)^3`$. One `J_abl` call ($`\nu = -2`$) gives 13 terms $`F_{\alpha\beta\ell}(k)`$, combined as

| Row | Spectrum | Terms $`(\alpha, \beta, \ell)`$ with coefficients |
| --- | --- | --- |
| 0 | $`P_{d1d2}`$ | $`2\left[\frac{17}{21}F_{000} + \frac{4}{21}F_{002} + F_{1,-1,1}\right]`$ |
| 1 | $`P_{d2d2}`$ | $`2F_{000}`$ |
| 2 | $`P_{d1s2}`$ | $`2\left[\frac{8}{315}F_{000} + \frac{254}{441}F_{002} + \frac{16}{245}F_{004} + \frac{4}{15}F_{1,-1,1} + \frac{2}{5}F_{1,-1,3}\right]`$ |
| 3 | $`P_{d2s2}`$ | $`2\cdot\frac{2}{3}F_{002}`$ |
| 4 | $`P_{s2s2}`$ | $`2\left[\frac{4}{45}F_{000} + \frac{8}{63}F_{002} + \frac{8}{35}F_{004}\right]`$ |
| 5 | $`P_{d1p3}`$ | interpolated from `tab_d1d3`, the same for every cosmology |

($`d`$ the density, $`d2`$ its square, $`s2`$ the squared tidal field, $`p3`$ the third-order operator, in the code's comment.) It also sets `FPTbias.sigma4` $`= P_{d2d2}(k_\mathrm{min})/2`$, the large-scale limit that `cosmo2D.c` subtracts from $`P_{d2d2}`$, $`P_{d2s2}`$, and $`P_{s2s2}`$ ($`2\sigma_4`$, $`\frac43\sigma_4`$, $`\frac89\sigma_4`$).

**`FPTIA.tab`** (12 rows): the ten one-loop TATT spectra, $`k`$, and $`P_\mathrm{lin}`$. The code's comment attributes the terms and their names to Blazek et al. ([2019](https://ui.adsabs.harvard.edu/abs/2019PhRvD.100j3506B)): rows 0–1, $`tt_E`$ and $`tt_B`$, the E and B auto spectra of the squared tidal field; 2–3, $`ta_{dE1}`$ and $`ta_{dE2}`$ ($`A_{0|0E}`$, $`C_{0|0E}`$), the density with the density-weighted tidal field; 4–5, $`ta_{0E0E}`$ and $`ta_{0B0B}`$; 6–7, $`mix_A`$ and $`mix_B`$ ($`A_{0|E2}`$, $`B_{0|E2}`$; "B" names the term, an E mode); 8–9, $`mix_{DEE}`$ and $`mix_{DBB}`$. Eight of them are groups of tensor terms $`\{\alpha, \beta, \ell_1, \ell_2, \ell\}`$ with coefficients $`A`$, hard-coded here, which [`J_table`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_cfastpt.c#L226-L300) expands into terms $`\{\alpha, \beta, J_1, J_2, J_k\}`$ with coefficients $`AB`$; all of them go through one `J_abJ1J2Jk` call, and each row is $`\sum_i A_iB_i\,F_i(k)`$ over its group. The two others, rows 3 and 7, are direct convolutions on the grid (in [`get_FPT_IA`](#get_fpt_ia)).

**Caching.** A table is rebuilt (allocated, gridded) when `Ntable.random` changes or the table is not the one this file allocated, and recomputed also when `cosmology.random` changes; the FFTLog configuration and the term outputs (`Fy`) persist until `Ntable.random` changes. The developers' working notes record the single FFTLog call per table (`references/patterns.md`, "7. FAST-PT") and the regridding (`references/covariance_optimization_review.md`, "Patterns taken from the existing engines").

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **`k_cutoff`** (both functions). Set `k_cutoff` to $`10^3`$ and $`10^5`$ (units of $`H_0/c`$) instead of $`10^4`$, and compare the bias and IA spectra and the Roman data vector; if nothing changes, the value is unused by the C consumers. **Settled by a search (Dec 3, 2026):** In the core and the Roman project, `k_cutoff` is only written (`pt_cfastpt.c`, lines 178 and 421; `generic_interface.cpp`, lines 2358 and 2490) and compared with an incoming value, where the two setters decide whether to rebuild a table installed from Python (`generic_interface.cpp`, lines 2332 and 2463); nothing reads it to compute. So changing it cannot change the spectra or the data vector on the internal path.
2. **The grid's choices** (`get_FPT_bias`, `get_FPT_IA`). Double the 1,100 points, the 1,500 points of padding, and the 500 of extrapolation, widen the range 0.05–$`10^6`$, and raise `FPT_internal_accuracy_boost` from 0.5 to 1; the one-loop spectra should change by less than 0.1% over the scales used, and $`\chi^2`$ by less than 0.1. **Run (Dec 3, 2026), with pycosmolike's translation:** On DC1's cosmology, with one-loop bias ($`b_2 = 0.1`$ in lens bin 8, the last, counted from 1) and TATT on, doubling the points, the padding, or the extrapolation, extending the range to $`10^7`$ (in units of $`H_0/c`$), or the internal boost at 0.5 against 1 changes the vector by $`\Delta\chi^2 \le 1.8\times10^{-4}`$ under DC1's covariance. The one-loop bias spectra change by less than 0.1% below $`1\,h/\mathrm{Mpc}`$ in every case and by up to 0.33% above it ($`P_{d1s^2}`$ at boost 0.5). With the range extended, two IA rows change by 0.30% ($`P_{\delta E1}`$ at $`0.036\,h/\mathrm{Mpc}`$, the mixed A term at $`1.1\,h/\mathrm{Mpc}`$), and $`P_{d1p3}`$ by 9.6% at $`7.7\,h/\mathrm{Mpc}`$, where `tab_d1d3`'s samples are noise. Part of the change on another grid is the interpolation between grids. The vector does not feel any of it.
3. **The kernel's switch** (`get_FPT_IA`, the two direct convolutions). Make the switch symmetric ($`N_\mathrm{cut}`$ on both sides) and compare the IA spectra; a change below $`10^{-4}`$ relative would make the asymmetry harmless. **Run (Dec 3, 2026), with the translation:** With the switch made symmetric in both direct convolutions, `get_FPT_IA`'s table on DC1's cosmology is the same bytes, so the asymmetry is harmless.
4. **`ta_dE1`'s coefficients** (`get_FPT_IA`). Compute $`P_{\delta E1}`$ with the code and with Python FAST-PT's `IA_ta` on the same linear spectrum and grid; agreement to 0.1% settles the normalization of the pair $`(1, -1)`$, $`(-1, 1)`$. FAST-PT II does not give the tidal-alignment terms (Fang et al. [2017](https://ui.adsabs.harvard.edu/abs/2017JCAP...02..030F), arXiv:1609.05978, Section 3.1). **Run (Dec 3, 2026), with the translation:** On DC1's cosmology, `get_FPT_IA`'s $`P_{\delta E1}`$ equals Python FAST-PT's (version 4.1.1, `IA_ta`, on the same grid and linear spectrum) to $`5\times10^{-7}`$ wherever it is above $`10^{-3}`$ of its peak, so the pair's normalization is settled; $`P_{0E0E}`$ and $`P_{0B0B}`$ agree to $`8\times10^{-5}`$ and $`P_{\delta E2}`$ to $`3\times10^{-4}`$ there.

### fpt_regrid

Moves rows of the internal tables onto the output grid. Both grids share $`k_\mathrm{min}`$ and the span $`L = \ln(k_\mathrm{max}/k_\mathrm{min})`$, with spacings $`\Delta_s = L/N_s`$ and $`\Delta_d = L/N_d`$; output point $`j`$ sits at the fractional source index $`r = j\Delta_d/\Delta_s`$, clamped to the last node, and its value is the natural cubic spline (coefficients $`c_i`$ from `spline_coeffs_uniform`) evaluated in Horner form:
```math
y(r) = y_i + \delta\left(b_i + \delta\left(c_i + \delta d_i\right)\right),\quad \delta = (r - i)\Delta_s,\quad b_i = \frac{y_{i+1} - y_i}{\Delta_s} - \frac{\Delta_s(c_{i+1} + 2c_i)}{3},\quad d_i = \frac{c_{i+1} - c_i}{3\Delta_s}.
```
The values are splined, not their logarithms, because several spectra cross zero (its comment).

### get_FPT_bias

Builds `FPTbias` (above): the grid and $`P_\mathrm{lin}`$ on the internal grid, one `J_abl` call, the five sums (in parallel over the rows), `sigma4`, the regridding, and row 5 by linear interpolation of `tab_d1d3` in $`\ln k`$ (zero outside its range, which contains the whole grid). When regridding, row 7 ($`P_\mathrm{lin}`$) of the output table is computed again on the output grid rather than interpolated.

### Nmax_from_terms

An upper bound on the rows that [`J_table`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_cfastpt.c#L226-L300) writes for a group: for each term, the product of the numbers of integers in the three triangle ranges $`|\ell - \ell_2| \dots \ell + \ell_2`$ ($`J_1`$), $`|\ell_1 - \ell| \dots \ell_1 + \ell`$ ($`J_2`$), $`|\ell_1 - \ell_2| \dots \ell_1 + \ell_2`$ ($`J_k`$). `J_table` steps by 2, so the bound is generous; it only sizes stack arrays.

### get_FPT_IA

Builds `FPTIA` (above). After the `J_abJ1J2Jk` call and the eight sums, it computes the two direct convolutions. With $`\Delta`$ the grid's spacing and $`r = k'/k`$, both are
```math
P(k_i) = \Lambda\,k_i^3\,P_\mathrm{lin}(k_i)\;\Delta\sum_j P_\mathrm{lin}(k_j)\,f\!\left(k_j/k_i\right),
```
computed with `fftconvolve_real` of $`P_\mathrm{lin}`$ and $`f`$ sampled at $`r = e^{-\Delta(n - N + 1)}`$, $`n = 0 \dots 2N - 2`$:
- row 3, $`ta_{dE2}`$: $`\Lambda = 2/(896\pi^2)`$, $`f(r) = r\left[30 + 146r^2 - 110r^4 + 30r^6 + \ln\frac{|r-1|}{r+1}\left(\frac{15}{r} - 60r + 90r^3 - 60r^5 + 15r^7\right)\right]`$, $`f(1) = 96`$;
- row 7, $`mix_B`$: $`\Lambda = 4/(2\pi^2)`$, $`f(r) = \frac r2\left[\frac{2r(225 - 600r^2 + 1198r^4 - 600r^6 + 225r^8) + 225(r^2-1)^4(r^2+1)\ln\frac{|r-1|}{r+1}}{20160\,r^3} - \frac{29}{315}r^2\right]`$, $`f(1) = -\frac1{42}`$.

Within $`|\ln r| \lesssim 3`$ ($`N_\mathrm{cut} = \lfloor 3/\Delta\rfloor`$ points) the closed forms are used; beyond, their series in powers of $`r`$ or $`1/r`$, as the code's comment says FAST-PT does (Tests to run, 3). The leading 2 and 4 are the terms' prefactors, which the comments say FAST-PT's `IA_ta` and `IA_mix` also apply. `FPTIA.sigma4` is set to 0.
