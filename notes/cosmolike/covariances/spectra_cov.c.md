## Explanation

**Purpose.** This file prepares the radial ingredients of the covariance and the Limber angular spectra of every pair of catalog fields, including pairs the data vector never measures, which the Gaussian covariance's Wick pairings still need. It holds four groups (the file's own reading order): readers of the matter power for rows of wavenumbers at one redshift; the lensing efficiency and the field windows; the radial "snapshot" (struct [`radial_cov`](spectra_cov.h.md#radial_cov)) on Gauss–Legendre nodes for Limber or on uniform $`\ln\chi`$ samples for FFTLog; and the all-pairs Limber spectra. It is the covariance code's main reader of the core's global state (a few other files read single fields: [cosmolike/covariances/nonlimber_cov.c](nonlimber_cov.c.md) the flatness and `cosmology.Omega_nu`, [cosmolike/covariances/ia_cov.c](ia_cov.c.md) `nuisance.IA_MODEL`, [cosmolike/covariances/halo_cov.c](halo_cov.c.md) `cosmology.rho_crit`); the Limber and FFTLog stages work on the arrays it returns (the code's comments; the covariance README, "Radial windows").

**How it fits.**
- **Inputs:** the core's initialized tables and settings: the distance table and linear and nonlinear power of [cosmolike/cosmo3D.c](../cosmo3D.c.md) (`cosmology.chi`, `cosmology.lnPL` and its axis fields, `cosmology.coverH0`, `cosmology.Omega_m`, `cosmology.Omega_v`), the photo-z distributions of [cosmolike/redshift_spline.c](../redshift_spline.c.md), the windows `W_gal`, `W_source`, and `W_RSD` of [cosmolike/radial_weights.c](../radial_weights.c.md), the biases `gb1` and `gbmag` of [cosmolike/bias.c](../bias.c.md), the NLA amplitude `IA_A1_Z1` of [cosmolike/IA.c](../IA.c.md), and `redshift.clustering_nbin`, `redshift.shear_nbin`, and `nuisance.IA_MODEL` ([cosmolike/structs.h](../structs.h.md)). All are set by the project interface (for Roman, [roman_real/interface/interface.cpp](../../roman_real/interface/interface.cpp.md)) before the covariance runs. From the caller: scale-factor panel edges, rule sizes, multipoles.
- **Who calls it:** the production interface ([cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md): [`covariance_limber_spectra`](production_interface_cov.cpp.md#cosmolike_interfacecovariance_limber_spectra); [cosmolike/covariances/components_interface_cov.cpp](components_interface_cov.cpp.md): [`covariance_power`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_power), [`covariance_power_logk`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_power_logk), [`covariance_tree_averages_logk`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_tree_averages_logk)), the notebook wrappers of [cosmolike/covariances/components_wrapper_cov.cpp](components_wrapper_cov.cpp.md) and [cosmolike/covariances/cluster_wrapper_cov.cpp](cluster_wrapper_cov.cpp.md), and two C files: [cosmolike/covariances/nonlimber_cov.c](nonlimber_cov.c.md) and [cosmolike/covariances/nonlimber_cluster_cov.c](nonlimber_cluster_cov.c.md) build their FFTLog snapshot with [`radial_logchi_cov`](#radial_logchi_cov), and [`nonlimber_pairs_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L169-L470) calls [`limber_spectra_cov`](#limber_spectra_cov) for the matched Limber subtraction.
- **What it calls:** in [cosmolike/cosmo3D.c](../cosmo3D.c.md), [`p_lin`](../cosmo3D.c.md#p_lin), [`Pdelta`](../cosmo3D.c.md#pdelta), [`p_lin_at_a`](../cosmo3D.c.md#p_lin_at_a), [`Pdelta_at_a`](../cosmo3D.c.md#pdelta_at_a), [`chi`](../cosmo3D.c.md#chi), [`chi_all`](../cosmo3D.c.md#chi_all), [`a_chi`](../cosmo3D.c.md#a_chi), [`f_K`](../cosmo3D.c.md#f_k), [`hoverh0v2`](../cosmo3D.c.md#hoverh0v2), [`growfac`](../cosmo3D.c.md#growfac); [`nz_lens_photoz`](../redshift_spline.c.md#nz_lens_photoz), [`nz_source_photoz`](../redshift_spline.c.md#nz_source_photoz); [`W_gal`](../radial_weights.c.md#w_gal), [`W_source`](../radial_weights.c.md#w_source), [`W_RSD`](../radial_weights.c.md#w_rsd); [`gb1`](../bias.c.md#gb1), [`gbmag`](../bias.c.md#gbmag); [`IA_A1_Z1`](../IA.c.md#ia_a1_z1); [`tree_averages_cov`](perturbation_cov.c.md#tree_averages_cov); the allocators of [cosmolike/basics.c](../basics.c.md) and GSL's fixed Gauss–Legendre rule.
- **Output:** power rows; a heap-owned snapshot (released by [`free_radial_cov`](#free_radial_cov)); spectra rows in the triangular order $`(0,0),(0,1),\dots,(1,1),\dots`$ over fields ordered lenses first, then sources. Higher-order IA (TATT) spectra are added on top by [cosmolike/covariances/ia_cov.c](ia_cov.c.md), which also reads the snapshot's source density window.

**Units.** As in the core: distances in $`c/H_0`$, wavenumbers in $`(c/H_0)^{-1}`$, power in $`(c/H_0)^3`$, windows in $`(c/H_0)^{-1}`$; the spectra are dimensionless.

**The method.**

*1. Lensing efficiency* ([`lensing_efficiency_cov`](#lensing_efficiency_cov)). For each catalog, on a uniform grid in $`a`$ from $`a_\mathrm{min}`$ to 1,

```math
g(\chi)=\int_\chi^\infty d\chi'\,n_\chi(\chi')\left(1-\frac{\chi}{\chi'}\right)=A(\chi)-\chi B(\chi),\qquad A=\int_{a_\mathrm{min}}^a\frac{n_z\,da'}{a'^2},\quad B=\int_{a_\mathrm{min}}^a\frac{n_z\,da'}{a'^2\chi(a')},
```

two cumulative trapezoid integrals carried in the two SIMD lanes. This is the source average in $`q_\kappa^i`$ of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 7); in Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 4.7), whose $`W^\mathrm L`$ carries a further $`1/\chi`$, $`g=\chi\,W^\mathrm L`$. It is the same factorization as `g_tomo` in [cosmolike/redshift_spline.c](../redshift_spline.c.md) but on a grid owned by the covariance. At the observer ($`\chi=0`$) the $`B`$ integrand is set to its assumed limit 0, and a catalog with $`n(z=0)\ne0`$ stops the run.

*2. Windows* ([`fill_radial_cov`](#fill_radial_cov)). At each radial sample, with $`g`$ interpolated linearly in $`a`$ and $`H/H_0=dz/d\chi`$:

| Field | `window[0]` | `window[1]` | `window[2]` |
| --- | --- | --- | --- |
| lens $`i`$ | $`b_1^i(z)\,n_\mathrm{l}^i(z)\,H/H_0`$ | $`b_\mathrm{mag}^i\,\frac32\Omega_\mathrm m\frac{f_K}{a}\,g_\mathrm l^i`$ | 0 |
| source $`j`$ | $`n_\mathrm s^j(z)\,H/H_0`$ | $`W_\kappa=\frac32\Omega_\mathrm m\frac{f_K}{a}\,g_\mathrm s^j`$ | $`A_\mathrm{IA}(z)\,n_\mathrm s^j(z)\,H/H_0`$ (with IA) |

$`W_\kappa`$ is $`q_\kappa^j`$ of Krause & Eifler (2017, Eq. 7) and the density window is $`q_{\delta_\mathrm g}^i`$ (Eq. 5) times the bias; $`A_\mathrm{IA}=-A_1(z)\,\Omega_\mathrm m\,C_1\rho_\mathrm{cr}/D(a)`$, minus [`IA_A1_Z1`](../IA.c.md#ia_a1_z1), is the NLA amplitude of Fang et al. (2020a, Eq. 4.9) with its sign, $`A_1(z)`$ standing for their $`a_\mathrm{IA}[(1+z)/(1+z_0)]^\eta`$ under `IA_REDSHIFT_EVOLUTION`. The lens magnification window is $`b_\mathrm{mag}`$ times the lens catalog's $`W_\kappa`$; with the $`b_\mathrm{mag}/2`$ inside Fang et al.'s $`W^\mathrm M`$ (Eq. 2.6), $`b_\mathrm{mag}\frac32\Omega_\mathrm m\frac{f_K}{a}g_\mathrm l=3\Omega_\mathrm m(1+z)\chi^2W^\mathrm M`$ (constant $`b_\mathrm{mag}`$, flat space). The sample's weight in $`a`$ is converted to a positive distance weight, $`\Delta\chi=\Delta a\,|d\chi/da|`$.

*3. Snapshots.* [`radial_inputs_cov`](#radial_inputs_cov) maps an `nquad`-node Gauss–Legendre rule onto each scale-factor panel (the caller's `a_edges`, strictly inside $`(0,1)`$) for the Limber integrals; [`radial_logchi_cov`](#radial_logchi_cov) samples $`\chi_n=\chi_\mathrm{min}e^{n\Delta}`$ up to $`\chi(a_\mathrm{min})`$, with zero weights, for FFTLog. Both fill the same windows, so the Limber and non-Limber models agree.

*4. Limber spectra* ([`limber_spectra_cov`](#limber_spectra_cov)). For every field pair,

```math
C_{AB}(\ell)=\sum_p\frac{\Delta\chi_p}{f_{K,p}^2}\,P\!\left(\frac{\ell+1/2}{f_{K,p}},a_p\right)W_A(\ell,\chi_p)\,W_B(\ell,\chi_p),
```

the quadrature of Krause & Eifler (2017, Eq. 4) with the extended Limber wavenumber $`(\ell+\frac12)/f_K`$ (the comment cites LoVerde & Afshordi, arXiv:0809.5112), and with the complete windows

```math
W_\mathrm{lens}=b_1n_\mathrm lH/H_0+\frac{\ell(\ell+1)}{(\ell+1/2)^2}\,b_\mathrm{mag}W_\mathrm{mag}\;(+W_\mathrm{RSD}),\qquad W_\mathrm{source}=\frac{\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}}{(\ell+1/2)^2}\left(W_\kappa+A_\mathrm{IA}n_\mathrm sH/H_0\right).
```

The two ratios restore the curved-sky Laplacian and spin-2 factors that $`W_\kappa`$'s flat-sky $`(kf_K)^2=(\ell+\frac12)^2`$ drops; with $`k=(\ell+\frac12)/\chi`$ the windows are Fang et al.'s (2020a) modified transfer functions in units of $`H_0/c`$: $`\tilde\Delta^\mathrm D`$ (Eq. 4.3), $`\tilde\Delta^\mathrm M`$ (Eq. 4.5), $`\tilde\Delta^\gamma`$, and $`\tilde\Delta^\mathrm{IA}`$ (Eqs. 4.12–4.13), and their Limber term $`\frac{2}{2\ell+1}\int dk\,\tilde\Delta_A\tilde\Delta_BP`$ (Eqs. 4.2, 4.11) becomes the sum above, since $`dk=(\ell+\frac12)\,d\chi/\chi^2`$. The power is chosen by `linear`: 0, the core's run-mode `Pdelta` (nonlinear unless the run mode is linear); 1, $`P_\mathrm{lin}(k,a)`$; 2, $`D(a)^2P_\mathrm{lin}(k,1)`$, exactly the separable field that the non-Limber correction subtracts. The RSD window, when requested, is $`\tilde\Delta^\mathrm{RSD}`$ (Fang et al. 2020a, Eq. 4.4) from [`W_RSD`](../radial_weights.c.md#w_rsd), called with $`\ell+\frac12`$ in place of the paper's $`\ell`$ in its prefactors (see [cosmolike/radial_weights.c](../radial_weights.c.md), question 1); it is added to each lens wherever it appears, so gg and gs describe the same field; it needs a second shell at $`\chi(\ell+\frac32)/(\ell+\frac12)`$, and the run stops if that shell lies beyond the distance table. These are the core's harmonic conventions; the real-space operators of [cosmolike/covariances/operators_cov.c](operators_cov.c.md) need a further per-source-leg factor (see its question 1). No noise is included.

*5. Power rows.* [`power_rows_cov`](#power_rows_cov) reads $`P(k,a)`$ for rows of wavenumbers at one $`a`$ through the core's batched readers. [`linear_power_logk_rows_cov`](#linear_power_logk_rows_cov) is a faster linear reader for the connected-covariance angle grid, whose wavenumbers at every shell are one fixed table times $`1/f_K`$: It takes $`\log_{10}`$ of the magnitudes once and a shift $`-\log_{10}f_K`$ per call, and interpolates the stored $`\ln P`$ in $`z`$ once per call into a small slice. Its results differ from `p_lin_at_a` in the last bits (the comment lists why). [`tree_averages_logk_cov`](#tree_averages_logk_cov) feeds that reader into [`tree_averages_cov`](perturbation_cov.c.md#tree_averages_cov) 128 pairs at a time, so the $`n_\mathrm{pair}\times n_\mathrm{angle}`$ power table (about 127 MB per shell at the production grids) never exists in full; the results are bitwise those of the two separate stages.

**Design.** No cache: A snapshot is rebuilt after any change of cosmology, photo-z, bias, IA, or redshift distributions. Core readers that build lazy tables on first use (the photo-z readers, the run-mode latch of `Pdelta`) are called once serially before each parallel loop. Every entry point must be called outside an OpenMP region. OpenMP workers own whole rows (fields, nodes, or (multipole, pair-group) outputs), and SIMD lanes hold either $`A`$ and $`B`$ or two independent spectra, each summed over nodes in increasing order, so the results do not depend on the thread count. The Python survey assembly calls `limber_spectra_cov` in batches of 512 multipoles to bound memory, bitwise identical to one call (`cosmolike_notebook_utils/covariance/README.md`, [lines 361–365](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/README.md#L361-L365); the batch size and the bitwise check are in the developers' working notes, `references/covariance_limber_batches.md`).

## Questions for the experts

1. **Spectra from $`\ell=1`$ only.** [`limber_spectra_cov`](#limber_spectra_cov) accepts $`\ell\ge1`$, where the shear factor is zero. Does the survey assembly ever pass $`\ell=0`$ for the $`w`$ row's monopole, which [cosmolike/covariances/operators_cov.c](operators_cov.c.md) keeps? **Our reading (Nov 6, 2026, from the papers and code):** No: The survey assembly starts at $`\ell=2`$, `cosmolike_notebook_utils/covariance/survey.py`, [line 537](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/survey.py#L537) (`np.arange(2, ell_max+1)`).

## Tests to run

1. **Flat geometry and neutrinos** ([`radial_inputs_cov`](#radial_inputs_cov)). Run the Roman covariance with massive neutrinos ($`\sum m_\nu = 0.06`$ and $`0.3`$ $`\mathrm{eV}`$); the flatness check $`|\Omega_\mathrm m+\Omega_\Lambda-1|\le10^{-10}`$ should pass, which shows whether `cosmology.Omega_m` holds the neutrinos. **Run (Dec 3, 2026):** The Roman covariance cannot be run with massive neutrinos as worded: Its Python layer refuses them before any C is called (`cosmolike_notebook_utils/covariance/forecast.py`, line 197: "the full halo forecast currently requires mnu=0"; read, not run). On the state that `set_cosmology` leaves (the translation, 0.06 eV and 0.3 eV), `cosmology.Omega_m + cosmology.Omega_v - 1` is exactly 0, since `cosmology.Omega_v` is set to $`1 - \Omega_\mathrm{m}`$. `cosmology.Omega_m` is the value passed (0.25004 at both masses, built by the tests' CAMB inputs with the neutrinos inside it), and the neutrinos are also held in `cosmology.Omega_nu` (0.00128 and 0.00640). A run of Nov 20, 2026, with the translation, built the radial inputs at both masses, so the check passes.
2. **`radial_logchi_cov` relies on its caller's checks.** Call [cosmolike/covariances/nonlimber_cov.c](nonlimber_cov.c.md) and [cosmolike/covariances/nonlimber_cluster_cov.c](nonlimber_cluster_cov.c.md) in a fresh process without a Limber snapshot, with a curved cosmology; they should stop with an error rather than return values. **Run (Nov 20, 2026), with the C and an added binding:** With a curved cosmology ($`\Omega_\Lambda`$ lowered by 0.01) and no Limber snapshot, [nonlimber_spectra_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L99-L139) stops at its own check of the cosmology, before it reads the snapshot or calls `radial_logchi_cov`, with or without DC1's neutrinos; `cluster_nonlimber_cov` makes the same check first (read, not run: The cluster code is not in the Roman build). With a flat massless cosmology and no snapshot, the call ends in a segmentation fault instead (a `NULL` `radial`, which no caller in the library passes).
3. **The $`a_\mathrm{min}`$ cut and the efficiency grid.** For the Roman covariance (the defaults of `survey.py`), double `nwindow` and lower $`a_\mathrm{min}`$ below the sources' far edge; the efficiency $`g`$ should change by less than 0.1%, and the covariance by less than 1%. **Run (Dec 3, 2026), with pycosmolike's translation, as two full-accuracy covariances of DC1:** With `nwindow` doubled (16,385 to 32,769), no diagonal element changes by more than $`2.1\times10^{-4}`$ of its value (the connected part; the total $`1.0\times10^{-4}`$). With the far end of the radial panels moved from $`z = 4`$ to 4.1, beyond the $`n(z)`$ files' last cell, the total's diagonal changes by at most $`8.1\times10^{-5}`$ (the super-sample part $`2.9\times10^{-4}`$), and the mean signal by at most 0.7% ($`8.0\times10^{-5}`$ with `nwindow` doubled). The covariance changes far less than the 1% named here. Not compared: the efficiency itself.

### power_rows_cov

$`P(k,a)`$ for `nrow` independent rows at one scale factor, linear (`p_lin_at_a`) or the run-mode nonlinear power (`Pdelta_at_a`). One serial call first sets the core's run-mode latch; then one OpenMP worker per row.

### piecewise_index

The $`z`$ bracket on the core's piecewise-uniform redshift grid, a verbatim copy of the static helper in [cosmolike/cosmo3D.c](../cosmo3D.c.md). Clamps to $`[0,n-2]`$.

### linear_power_logk_rows_cov

Linear $`P`$ at $`k=10^{\log_{10}k+\mathrm{shift}}`$ for rows of base-10 log wavenumbers (method, step 5). Builds the $`z`$-interpolated slice of `cosmology.lnPL` (column $`i`$: the $`\log_{10}k`$ axis value and $`\ln P`$) serially, then reads it in parallel; returns $`e^{\ln P}/(c/H_0)^3`$.

### tree_averages_logk_cov

[`tree_averages_cov`](perturbation_cov.c.md#tree_averages_cov) fed one even block of 128 pairs at a time by `linear_power_logk_rows_cov`, with one reusable buffer. The comment explains, with a worked example of the SIMD lanes, why any split of the pairs gives identical doubles. Call serially.

### lensing_efficiency_cov

The cumulative efficiency $`g=A-\chi B`$ of every catalog on `nwindow` uniform-$`a`$ points (method, step 1). Returns a `malloc2d` table the caller frees. Static to the file.

### fill_radial_cov

Fills a snapshot's distances ($`\chi`$, $`f_K`$), converts its weights from $`da`$ to $`d\chi`$, and fills the window table above at every sample. Warms the lazy core readers serially first; stops on a nonpositive $`f_K`$ or $`|d\chi/da|`$. Static to the file.

### radial_inputs_cov

The Limber snapshot: validates the setup (panels, flatness, `nquad` in the supported list, IA model NLA or TATT when `include_ia` is 1, edges strictly increasing inside $`(0,1)`$), maps the rule onto each panel, then calls `fill_radial_cov` with $`a_\mathrm{min}`$ = `a_edges[0]`. $`n_\mathrm{node}=n_\mathrm{panel}\,n_\mathrm{quad}`$.

### radial_logchi_cov

The FFTLog snapshot: `nchi` samples uniform in $`\ln\chi`$ from `chi_min` to $`\chi(a_\mathrm{min})`$, the last set to $`a_\mathrm{min}`$ exactly, with zero weights. Checks only its own grid (Tests to run, 2).

### free_radial_cov

Frees the snapshot's two grouped arrays and the struct.

### limber_spectra_cov

All $`n_\mathrm{field}(n_\mathrm{field}+1)/2`$ Limber spectra on the snapshot's rule (method, step 4). Scratch `power[2][nnode][nell]` (role 0 first holds $`k`$, then $`\Delta\chi P/f_K^2`$) and `window[nell][nfield][nnode]`; the parallel loop over nodes forms the complete windows, the second, collapsed over (multipole, pair group), integrates two pairs per SIMD vector.
