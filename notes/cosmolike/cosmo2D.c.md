## Explanation

**Purpose.** This file computes the projected two-point functions of the data vector: the angular power spectra $`C_\ell`$ of every probe pair, in the Limber approximation and, for clustering and galaxy–galaxy lensing at low $`\ell`$, beyond it with FFTLog; and from them the real-space functions $`\xi_\pm(\theta)`$, $`\gamma_t(\theta)`$, $`w(\theta)`$, and the CMB-lensing cross-correlations, averaged over the angular bins. The probes are named by their two fields: ss (shear $`\times`$ shear), gs (galaxy density $`\times`$ shear), gg (clustering), gk (galaxy $`\times`$ CMB lensing), ks (CMB lensing $`\times`$ shear), kk (CMB lensing auto). It is the central file of the code: The comment at [lines 138–182](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L138-L182) maps it.

**How it fits, across files.**
- **Who calls it:** the data vectors of [cosmolike/generic_interface.hpp](generic_interface.hpp.md) (`compute_X_N_masked`: the real-space functions, or the `_nointerp_ells` and `_ells` functions for the Fourier-space projects) and [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md); the pybind11 notebook wrappers of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md); the scale-cut responses of [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md) and [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md); and the cluster probes of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md), which reuse `limber_fill_interp` and the two FFTLog phases. The switches `include_HOD_GX` and `include_halo_IA` are set from the yaml through [cosmolike/generic_interface.cpp](generic_interface.cpp.md). Declarations are in [cosmolike/cosmo2D.h](cosmo2D.h.md).
- **What it calls:** the radial kernels of [cosmolike/radial_weights.c](radial_weights.c.md) ($`W_\kappa`$, $`W_\mathrm{source}`$, $`W_\mathrm{gal}`$, $`W_\mathrm{mag}`$, $`W_\mathrm{RSD}`$, $`W_k`$); distances, growth, and power spectra of [cosmolike/cosmo3D.c](cosmo3D.c.md) (`chi_all`, `growfac`, `growfac_all`, `hoverh0v2`, `Pdelta`, `Pdelta_at_a`, `p_lin`); the IA amplitudes of [cosmolike/IA.c](IA.c.md) ($`C_1`$, $`C_2`$, $`b_\mathrm{TA}`$); the galaxy biases of [cosmolike/bias.c](bias.c.md); the FAST-PT tables `FPTIA` and `FPTbias` of [cosmolike/pt_cfastpt.c](pt_cfastpt.c.md); the halo-model spectra and halo IA of [cosmolike/halo.c](halo.c.md); the bin maps, integration ranges, and $`n(z)`$ of [cosmolike/redshift_spline.c](redshift_spline.c.md); the bin averages, interpolation, spline, and allocators of [cosmolike/basics.c](basics.c.md); GSL's fixed Gauss–Legendre tables, FFTW, and SIMDe for the vector code.
- **Global state read:** `cosmology` (`h0`, `coverH0`), `redshift` (`shear_nbin`, `clustering_nbin`, the $`n(z)`$ supports), `tomo` (`shear_Npowerspectra`, `ggl_Npowerspectra`, `clustering_Npowerspectra`), `nuisance` (`photoz`, `gb`, `IA_MODEL`, `IA_code`), `Ntable` (`Ntheta`, `LMAX`, `N_ell`, `high_def_integration`, `NL_Nchi`), `limits` (`LMIN_tab` = 20, `LMAX_NOLIMBER` = 150, `a_min` at $`z = 40`$), `cmb` (`fwhm`, `lk_wxk`, `healpixwin`), and the cache tags `*.random*` ([cosmolike/structs.h](structs.h.md)). It writes none of them.
- **Output:** numbers returned to the callers and static tables; nothing is written to disk.

**The Limber spectra.** Every Limber $`C_\ell`$ is a Gauss–Legendre sum in the scale factor $`a`$ (Krause & Eifler [2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 4, with $`d\chi = |d\chi/da|\,da`$):

```math
C^{ij}_{AB}(\ell) = \epsilon_A(\ell)\,\epsilon_B(\ell)\sum_p w_p\,\frac{|d\chi/da|_p}{\chi_p^2}\,q^i_A(a_p)\,q^j_B(a_p)\,P_{AB}\!\left(k = \frac{\ell+\frac12}{\chi_p},\,a_p\right),
```

with distances in units of $`c/H_0`$ (the cosmology is flat: `cosmology.Omega_v` is $`1-\Omega_m`$, so $`f_K(\chi) = \chi`$). The curved-sky prefactors $`\epsilon`$ (the comments cite arXiv:1812.05995, Eqs. 74–79) are $`\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}/(\ell+\frac12)^2`$ for a shear field, $`\ell(\ell+1)/(\ell+\frac12)^2`$ for a convergence or magnification field, and 1 for galaxy density. Each probe has the same chain of functions:

| Step | ss | gs | gg | gk | ks | kk |
| --- | --- | --- | --- | --- | --- | --- |
| integrand at one node | [EE](#int_for_c_ss_tomo_limber_tatt_ee_core), [BB](#int_for_c_ss_tomo_limber_tatt_bb_core) | [tatt_core](#int_for_c_gs_tomo_limber_tatt_core) | (inline) | (inline) | [core](#int_for_c_ks_tomo_limber_core) | [int_for](#int_for_c_kk_limber) |
| engine (all pairs, all $`\ell`$) | [work](#c_ss_tomo_limber_work) | [work](#c_gs_tomo_limber_work) | [work](#c_gg_tomo_limber_work) | [work](#c_gk_tomo_limber_work) | [work](#c_ks_tomo_limber_work) | [nointerp](#c_kk_limber_nointerp) |
| exact $`C_\ell`$ at listed $`\ell`$ | [ells](#c_ss_tomo_limber_nointerp_ells) | [ells](#c_gs_tomo_limber_nointerp_ells) | [ells](#c_gg_tomo_limber_nointerp_ells) | [ells](#c_gk_tomo_limber_nointerp_ells) | [ells](#c_ks_tomo_limber_nointerp_ells) | |
| cached table, interpolated | [table](#c_ss_tomo_limber) | [table](#c_gs_tomo_limber) | [table](#c_gg_tomo_limber) | [table](#c_gk_tomo_limber) | [table](#c_ks_tomo_limber) | [table](#c_kk_limber) |
| real space | [xi_pm_tomo](#xi_pm_tomo) | [w_gammat_tomo](#w_gammat_tomo) | [w_gg_tomo](#w_gg_tomo) | [w_gk_tomo](#w_gk_tomo) | [w_ks_tomo](#w_ks_tomo) | |

The engines invert the loops of a plain quadrature: [`create_cosmo_nodes`](#create_cosmo_nodes) evaluates $`\chi`$, $`D`$, $`H/H_0`$, and $`|d\chi/da|`$ once at the nodes, each engine then stores the kernels, biases, IA amplitudes, and $`P(k, a)`$ per node (and per $`\ell`$ where $`k`$ depends on it), and the sum over nodes is a branch-free SIMD loop, threaded with OpenMP over ($`\ell`$, pair). Source integrals run over the whole source range, $`a \in [1/(1+z_\mathrm{max}), 1/(1+z_\mathrm{lo})]`$; lens integrals over each lens bin's photo-z-padded range, split into two panels when magnification reaches into the foreground ([`create_cosmo_nodes_lens`](#create_cosmo_nodes_lens)). The quadrature order (64 to 8192 nodes) is chosen by $`|`$`Ntable.high_def_integration`$`|`$, with a different ladder per probe (Tests to run, 1).

**The physics in the integrands.**
- **Cosmic shear:** $`(W_\kappa - W_\mathrm{source}\,I)`$ on both legs, with the NLA or TATT alignment model (TATT of Blazek et al. [2019](https://ui.adsabs.harvard.edu/abs/2019PhRvD.100j3506B), with FAST-PT's one-loop tables times $`D^4`$; B modes only from TATT), or the halo-model alignments of Fortuna et al. ([2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.501.2983F)) with `include_halo_IA` (the code's comments; NLA only).
- **Galaxy–galaxy lensing:** lens leg $`W_\mathrm{gal}b_1 + W_\mathrm{mag}\epsilon_\kappa b_\mathrm{mag} + W_\mathrm{RSD}`$, source leg as in shear, plus the one-loop bias $`\frac12D^4(b_2P_{d1d2} + b_{s^2}P_{d1s2} + b_3P_{d1p3}) + b_Kk^2P`$ on the linear IA only; or the HOD spectrum $`p_{gm}`$ of [cosmolike/halo.c](halo.c.md) with `include_HOD_GX`.
- **Clustering:** the square of the lens leg times $`P`$, plus the one-loop terms of the squared bias expansion with the $`k\to0`$ limits ($`\sigma_4`$) subtracted; or the HOD spectra.
- **RSD** uses the extended-Limber kernel of [`W_RSD`](radial_weights.c.md#w_rsd) at $`\chi_0 = (\ell+\frac12)/k`$ and $`\chi_1 = (\ell+\frac32)/k`$ (question 1 on [cosmolike/radial_weights.c](radial_weights.c.md) concerns its prefactors). It is compiled in for gg only (`include_RSD_GG = 1`; GS, GK 0; `include_RSD_GY` is never read).

**Tables for the real-space sums.** The real-space functions need $`C_\ell`$ at every integer $`\ell`$ up to `Ntable.LMAX` (about $`10^5`$). Below `limits.LMIN_tab` the exact quadrature runs at each integer ($`\ell = 1..19`$, the `_nointerp_batch` functions); above, each probe keeps a table at `Ntable.N_ell[NODES_DENSE]` (512) log-spaced multipoles, refreshed when its inputs change, and the `_fill` functions read it at every integer by linear interpolation in $`\ln\ell`$, four multipoles per vector instruction ([`limber_fill_interp`](#limber_fill_interp)). The ss, gs, gk, and ks tables may instead compute `Ntable.N_ell[NODES_COARSE]` (192) exact points and fill the dense table with a natural cubic spline in $`\ln\ell`$; gg keeps exact points for its BAO wiggles. Builder and reader share the table through file-scope structs (`ss_`, `gs_`, `gg_`, `gk_`, `ks_`), so a `_fill` call is valid only after its builder has run.

**The real-space functions** sum $`C_\ell`$ against bin-averaged kernels, closed forms in Legendre polynomials at the bin edges $`x = \cos\theta`$ from [`set_bin_average`](basics.c.md#set_bin_average) (Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eqs. 5.6–5.8; the comments cite Friedrich et al. [2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.508.3125F)):

```math
\xi_\pm(\theta_i) = \sum_{\ell} \overline{G^\pm_\ell}(i)\left[C^{EE}_\ell \pm C^{BB}_\ell\right],\qquad \gamma_t(\theta_i) = \sum_\ell \frac{2\ell+1}{4\pi\ell(\ell+1)}\,\overline{P^2_\ell}(i)\,C^{gs}_\ell,\qquad w(\theta_i) = \sum_\ell \frac{2\ell+1}{4\pi}\,\overline{P_\ell}(i)\,C^{gg}_\ell,
```

the same spin-0 kernel for $`w_{g\kappa}`$ and the spin-2 one for $`w_{\kappa s}`$, whose $`C_\ell`$ are first multiplied by the CMB beam and pixel window. Each function computes every pair and angular bin at once ([`legendre_sums`](#legendre_sums), [`legendre_sums_xipm`](#legendre_sums_xipm)) and returns one entry per call.

**Beyond Limber** (gg and gs, $`\ell \lt{}`$ `limits.LMAX_NOLIMBER` = 150, when `like.adopt_limber` is 0): the split of Fang et al. (2020a, Eq. 2.10, Sec. 4.2), $`C_\ell = C^\mathrm{FFTLog}_\ell(P_\mathrm{lin}) + C^\mathrm{Limber}_\ell(P_\delta) - C^\mathrm{Limber}_\ell(P_\mathrm{lin})`$, where the first term is the exact double-Bessel projection of the linear spectrum with separable growth, pivoted at each lens bin's mean redshift, and the third uses the same separable spectrum, so that the two cancel at high $`\ell`$. The FFTLog transforms are [`cfftlog_ells_p1`](#cfftlog_ells_p1) (forward, once) and [`cfftlog_ells_p2`](#cfftlog_ells_p2) (inverse, blocks of 16 multipoles); [`C_cl_tomo_core`](#c_cl_tomo_core) and [`C_gs_tomo_core`](#c_gs_tomo_core) assemble them, and stop a bin or pair once it agrees with Limber within a tolerance (0.002 for $`w`$, 0.01 for $`\gamma_t`$: Tests to run, 5). The Fourier-space projects take the non-Limber correction at band centers from [`C_gg_tomo_ells`](#c_gg_tomo_ells) and [`C_gs_tomo_ells`](#c_gs_tomo_ells), without the early stop.

**Caches.** The comment at [lines 835–856](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L835-L856) states the scheme every cached function follows: Each group of global parameters carries a 64-bit tag (`cosmology.random`, `nuisance.random_photoz_shear`, `nuisance.random_ia`, `nuisance.random_galaxy_bias`, `redshift.random_shear`, `redshift.random_clustering`, `Ntable.random`, `cmb.random`, …) that the interface redraws when the group changes; a function keeps the tags it last used and recomputes when one differs ([cosmolike/basics.h](basics.h.md), `fdiff2`). Two tiers: allocations and angular kernels on `Ntable.random` (suspected bug 1), values on the physics tags. The `###` notes list each function's tags.

**Design.** The developers' working notes treat this file as a model: its cache conditions (`SKILL.md`, the rule on cache reuse), `limber_fill_interp`, the `legendre_sums` pair, and the FFTLog phases (`SKILL.md`, "Codebase map"; `references/covariance_rewrite.md`; `references/covariance_nonlimber_study.md`); `SKILL.md` also notes that the gg engine has not had the node refactor of ss and gs, while the code now gives gg its per-bin nodes too. Every engine starts with a single-threaded "warm-up" call of each callee, so that their lazily built static tables exist before the OpenMP regions. Errors stop the program (`log_fatal`, `exit(1)`). The developers' working notes, `references/fable_review_growth_factor.md`, review the growth factor at this file's $`D^4`$ factors of the one-loop terms and the $`1/D`$ of the IA amplitudes. Compile-time switches: `COSMO2D_LENS_SINGLE_RULE` (one rule per lens bin), `COSMO2D_FKEM_PIVOT_Z0` (pivot at $`z = 0`$), and the `include_RSD_*` flags.

## Not called on the paths documented here

- [C_ss_tomo_limber_nointerp](#c_ss_tomo_limber_nointerp), [C_gs_tomo_limber_nointerp](#c_gs_tomo_limber_nointerp), [C_gg_tomo_limber_nointerp](#c_gg_tomo_limber_nointerp) (with [C_gg_tomo_limber_linpsopt_nointerp](#c_gg_tomo_limber_linpsopt_nointerp), which only it calls), [C_ks_tomo_limber_nointerp](#c_ks_tomo_limber_nointerp): no caller in the compiled code (the comments keep them for notebooks).
- `include_RSD_GY`: set to 0 and never read (no gy probe in this file).

## Questions for the experts

1. **Two spin factors in $`\xi_\pm`$, $`\gamma_t`$, $`w_{\kappa s}`$.** The bin-averaged kernels of `xi_pm_tomo` carry $`(\ell-1)(\ell+2)/[\ell(\ell+1)]`$ relative to $`\frac{2\ell+1}{4\pi}d^\ell_{2,\pm2}`$, and $`C^{EE}_\ell`$ already carries $`(\ell-1)\ell(\ell+1)(\ell+2)/(\ell+\frac12)^4`$ from `C_ss_tomo_limber_work`; for $`\gamma_t`$ and $`w_{\kappa s}`$ the square roots of both. The comments state that "the code applies both factors". At $`\ell = 2`$ the kernel factor is 2/3 for $`\xi_\pm`$ (0.82 for $`\gamma_t`$). The code follows Fang et al. (2020a) here: Their Eq. 5.5 has the same prefactor $`(2\ell+1)/[2\pi\ell^2(\ell+1)^2]`$ on $`G^\pm_{\ell,2}`$, and their $`C^{ee}_\ell`$ carries $`\sqrt{(\ell+2)!/(\ell-2)!}/(\ell+\frac12)^2`$ per leg (Eqs. 4.12, 5.2), so the paper applies both factors too. Which spectrum do the $`G^\pm_{\ell,2}`$ of Stebbins ([1996](https://ui.adsabs.harvard.edu/abs/1996astro.ph..9149S), arXiv:astro-ph/9609149) expect, and how does the prefactor of Eq. 5.5 absorb the spin factor? Whether the code's numbers show the factor once or twice is Tests to run, 7.
2. **Intrinsic alignments in ks.** `int_for_C_ks_tomo_limber_core` uses the NLA amplitude $`C_1`$ under every IA model, while ss and gs use TATT when it is chosen; halo-model IA stops the program. Under TATT, is the NLA-only $`w_{\kappa s}`$ acceptable, or should it gain the TATT terms?
3. **RSD switches.** `include_RSD_GS` and `include_RSD_GK` are compile-time 0 and `include_RSD_GY` is never read. The gs Limber RSD has no reach mask, unlike gg and gk. Do gs and gk RSD stay off in the analyses, and could the switches be runtime settings like `include_HOD_GX`?
4. **The tidal-torquing amplitude under NLA.** The tables of the shear and galaxy-galaxy lensing spectra evaluate `IA_A2_Z1` and `IA_BTA_Z1` for every source bin whatever `nuisance.IA_MODEL` is (lines [2622](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L2622) and [2674](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L2674), and five more calls of `IA_A2_Z1`). Under `IA_NLA_LF`, for which [cosmolike/IA.c](IA.c.md) computes neither amplitude (both stop with an error), a data vector with a shear probe therefore stops with "IA_NLA_LF TT not supported" even when NLA is chosen (**run, Dec 8, 2026, with the C:** [cosmolike/IA.c](IA.c.md), suspected bug 1). Are these evaluations meant to be made under NLA too, or only under TATT?
5. **The units of $`b_K`$.** The higher-derivative term $`b_K k^2 P`$ of [`int_for_C_gs_tomo_limber_bias_oneloop_core`](#int_for_c_gs_tomo_limber_bias_oneloop_core) ([line 3781](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L3781)) takes $`k = \ell/f_K`$ in units of $`H_0/c`$, and it is part of the one-loop piece, which enters only when some lens bin has $`b_2 \neq 0`$ ([`has_b2_galaxies`](#has_b2_galaxies)). A $`b_K`$ of 0.1 is then about $`9\times10^5`$ $`(\mathrm{Mpc}/h)^2`$. **Run (Dec 8, 2026), with the C and pycosmolike:** With $`b_2`$ nonzero and $`b_K`$ from 0.02 to 0.16 on DC1's real-space setup, entries of the data vector reach $`-3718.87`$ where DC1's own is 0.0376, in the C's default build as in the Python. Is $`b_K`$ meant in units of $`(c/H_0)^2`$, and is it meant to have no effect when every $`b_2`$ is zero?

## Tests to run

1. **Quadrature ladders and edges.** Give every spectrum the same node counts (128 at level 0), the same lower edge in $`\ln\ell`$, and the same lower redshift; the $`C_\ell`$ should change by less than 0.01% over the multipoles used, or the differences matter. **Run in part (Nov 20, 2026), with the translation:** With 128 nodes at level 0 in the Limber ladders of the shear spectra ($`C^{EE}_\ell`$, 96 now) and the galaxy-shear spectra ($`C_{gs}`$, 64 now), those spectra change by up to 0.032% and 0.038% (medians $`7\times10^{-6}`$ and $`5\times10^{-6}`$) over $`\ell = 20`$ to 3,000, on entries above $`10^{-3}`$ of the largest, and DC1's vector by $`\Delta\chi^2 = 1.3\times10^{-4}`$; the lower edges in $`\ln\ell`$ and redshift were not changed. **Run in part (Dec 3, 2026), with the C:** Raising the integration accuracy from 0 to 1 (every ladder one level up) moves 191 of DC1's 1,950 kept entries by more than 0.01%, 156 of them in $`\gamma_t`$ (up to 7%, at its smallest values), but by at most 0.008 error bars. **Run (Dec 8, 2026), with the translation:** The test's other two differences (the run of Nov 20 made the node counts the same), on DC1's vector: Starting the shear table at $`\ln 20`$, as the other tables do, in place of $`\ln 19`$ changes $`C^{EE}_\ell`$ by at most 0.006% and DC1's vector by $`\Delta\chi^2 = 3\times10^{-6}`$; ending the shear integrals at $`z = 0.001`$, as `amax_source` does for the ks spectra, in place of DC1's $`z_\mathrm{lo} = 10^{-5}`$, changes $`C^{EE}_\ell`$ by up to 0.028% (median $`7\times10^{-6}`$) and the vector by $`\Delta\chi^2 = 3\times10^{-5}`$. With all three made the same (the node counts too, which give nearly the run of Nov 20's figures), $`\Delta\chi^2 = 2.2\times10^{-4}`$, and no kept entry moves by more than 0.0025 of an error bar. So the node counts and the lower redshift matter by the test's 0.01%, the lower edge in $`\ln\ell`$ does not, and none matters for DC1's $`\chi^2`$. The lens-side spectra ($`C_{gs}`$, $`C_{gg}`$) integrate over the lens bins' own ranges, so they have no such redshift edge.
2. **The RSD reach mask** (`C_gg_tomo_limber_work`, `C_gk_tomo_limber_work`). Count the nodes dropped for the Roman lens bins; if none, the mask is inert. Otherwise drop only their RSD term and compare. **Run (Dec 3, 2026), with the translation:** On DC1, the mask drops nodes only at the lowest multipoles: none above $`\ell = 20`$; at $`\ell = 0`$ for lens bins 3 to 7 of the 8, counted from 1 (25 to 87 of the 128 nodes), and at $`\ell = 0`$ and 1 for bin 8, the last (137 multipole-node points; 411 in all). With only the RSD term dropped at those nodes, 13 of the 120 points of $`w(\theta)`$ change, by at most $`4.3\times10^{-9}`$ of their value, and $`\Delta\chi^2`$ under DC1's covariance is $`7\times10^{-16}`$. By the code, the mask can act for Roman's lens bins only at $`\ell = 0`$ (bins 3 to 8), which `w_gg_tomo` sets to 0, and at $`\ell = 1`$ (bin 8's deepest nodes), which reaches $`w(\theta)`$ in the full-Limber mode and, as the run shows, in DC1's mode too, whose Limber batch covers the multipoles 0 to 149. The mask does not matter for DC1.
3. **Per-bin source nodes** (`C_ks_tomo_limber_nointerp_ells`, `dC_ks_dlnk_tomo_limber_work`). Check that `amin_source` and `amax_source` return the same range for every bin in every configuration; if so, one node set gives identical results. **Run (Dec 3, 2026), with the translation:** `amin_source`, `amax_source`, and `amax_source_IA` return one range for all 8 source bins of DC1 ($`a`$ from 0.19983 to 0.99900). By the code, `amin_source` and `amax_source` do not depend on the bin: They read only the whole sample's range (`zmax_source_photoz()` and `redshift.shear_zdist_zall`), so one node set gives identical results in every configuration.
4. **The FFTLog $`\chi`$ grid ends at $`z = 4`$** (`C_cl_tomo_core`, `C_gs_tomo_core`). Move the end to $`z = 6`$ for the Roman lens and source samples; the non-Limber $`C_\ell`$ should change by less than 0.1%. **Run (Nov 20, 2026), with the translation (no early stop):** With the grid ending at $`z = 6`$, the non-Limber $`C_{gs}`$ changes by more than 0.1% in 34 of 56 pairs, by up to 12% at $`\ell = 2`$ in the pairs of lens bin 8 (the last, which reaches $`z = 4`$), and $`C_{gg}`$ of that bin by 0.47% (on entries above $`10^{-3}`$ of each pair's largest). Changing only the spacing by the same amount (`NL_Nchi` 512 to 501 on the grid ending at $`z = 4`$) moves those pairs by at most 0.5%, so their change comes from the grid's end; the spacing alone moves some other pairs of $`C_{gs}`$ by up to 3.7% (at $`\ell = 30`$). **Run (Dec 3, 2026), with the translation:** With the grid of both non-Limber engines ending at $`z = 6`$ and the same number of samples (so the grid is also coarser), $`w(\theta)`$ changes by at most 0.24% (0.042 of an error bar) and $`\gamma_t`$ by $`3.5\times10^{-5}`$, among the points above 1% of their block's largest value; $`\Delta\chi^2`$ is 0.004. The spectra themselves are compared in the run of Nov 20.
5. **Tolerances of the early stop** (`w_gammat_tomo` 0.01, `w_gg_tomo` 0.002, tested once per block of 16). Rerun $`\gamma_t`$ with 0.002 and with no early stop; the step at the switch should stay below 0.1%, as it does for $`w`$. **Run (Nov 20, 2026), with the translation, on the spectra:** Against no early stop, over $`\ell = 2`$ to 149, $`C_{gs}`$ at the galaxy-shear tolerance 0.01 differs by up to 1.4% (34 of 61 pairs above 0.1%), and at 0.002 by up to 0.19% (19 pairs above 0.1%); $`C_{gg}`$ at its own 0.002 differs by up to 0.19% (6 of 8 pairs). So the step stays above 0.1% at 0.002, for $`w`$ as well. **Run (Dec 3, 2026), with the translation, on the data vector:** With the galaxy-shear tolerance at 0.002 in place of 0.01, $`\gamma_t`$ changes by at most 0.013 of an error bar and $`\Delta\chi^2`$ is 0.015 (0.037 with no early stop); for $`w(\theta)`$, no early stop in place of 0.002 gives at most 0.015 of an error bar and $`\Delta\chi^2`$ 0.005. The largest relative changes, among the points above 1% of their block's largest value, are 0.4% to 0.45% in $`\gamma_t`$ and 0.16% in $`w(\theta)`$: The choice does not matter for DC1's $`\chi^2`$, though the vector moves by more than 0.1%.
6. **The ends of the FAST-PT tables.** Extend the `FPTIA` and `FPTbias` tables to $`k`$ ten times higher and compare the one-loop IA and bias terms at the highest $`\ell`$ and lowest $`z`$ used; a change above 0.1% of the spectra shows that the drop to 0 matters. **Run (Nov 20, 2026), with the translation (DC1's setup with $`b_2`$ in every lens bin from the Lazeyras et al. (2016) fit):** With the tables extended from $`10^6`$ to $`10^7`$ (in units of $`H_0/c`$), the Limber $`C_{gg}`$ of lens bin 1 changes by at most $`2\times10^{-5}`$ below $`\ell = 10^4`$, by 0.5% at $`\ell = 4.9\times10^4`$, and by 3.5% at $`8\times10^4`$, inside the sums of $`w(\theta)`$, which run to $`\ell = 10^5`$; in $`w(\theta)`$ of that bin, one angular bin (about 13 arcmin) moves by 0.8% and the others by less than 0.1%. **Run (Dec 3, 2026), with the translation:** With both tables extended to $`k`$ ten times higher at the same spacing, the IA and bias spectra change by up to 0.3% (two IA rows), the bias rows by 0.09% except $`P_{d1p3}`$, by 9.6% at $`7.7\,h/\mathrm{Mpc}`$, where its samples are noise (compared on the tables' grid from $`10^{-3}`$ to $`10\,h/\mathrm{Mpc}`$, part of the change being the interpolation between the two grids, and through the vector), and DC1's vector with one-loop bias ($`b_2 = 0.1`$ in lens bin 8 alone) and TATT by $`\Delta\chi^2 = 1.8\times10^{-4}`$. So the drop to 0 changes the spectra by more than 0.1% in places; the vector moves only where the lowest lens bin carries one-loop bias, by 0.8% in one angular bin of its $`w(\theta)`$ (the run of Nov 20, with $`b_2`$ in every lens bin).
7. **The spin factor in $`\xi_\pm`$** (`xi_pm_tomo`). At $`\theta \to 0`$, $`d^\ell_{22}(0) = 1`$ makes the exact $`\xi_+(0) = \sum_\ell \frac{2\ell+1}{4\pi}C^{EE}_\ell`$; compare the code's $`\xi_+`$ in the smallest bin with this sum. If it falls short by the weight $`(\ell-1)(\ell+2)/[\ell(\ell+1)]`$ at low $`\ell`$, the factor is applied twice (in $`\gamma_t`$ and $`w_{\kappa s}`$ too). **Run (Dec 3, 2026), with the translation,** taking the covariance's real-space operator (`realspace_operator_cov`) as the independent sum, in place of the limit $`\theta \to 0`$: The kernel of `xi_pm_tomo` is the operator's times $`(\ell-1)(\ell+2)/[\ell(\ell+1)]`$ (0.666667 at $`\ell = 2`$, 0.833333 at 3, and 0.981818 at 10), and $`\xi_\pm`$ summed with the operator's kernels times that factor equal the code's to $`6\times10^{-12}`$ ($`\xi_+`$) and $`2\times10^{-11}`$ ($`\xi_-`$). Without the factor, $`\xi_+`$ would differ by 0.1% in the smallest angular bin and up to 6.2% in the largest, and $`\Delta\chi^2`$ of $`\xi_\pm`$ under DC1's covariance would be 0.009. For $`\gamma_t`$, the kernel is the operator's times the square root of that factor, as question 1 states; against the operator's own, $`\Delta\chi^2`$ is $`2\times10^{-4}`$. By this test's wording, given that the spectra already carry the curved-sky factor (as stated above from the code), this is the case "the factor is applied twice"; whether that is intended stays question 1.

## Bugs, by priority

1. **(b)** **Suspected.** Allocation tiers keyed on `Ntable.random` alone: `xi_pm_tomo`, `w_gammat_tomo`, `w_gg_tomo`, `w_gk_tomo`, `w_ks_tomo`, the tables of `C_ss_tomo_limber`, `C_gs_tomo_limber`, `C_gg_tomo_limber`, `C_gk_tomo_limber`, `C_ks_tomo_limber`, and `C_cl_tomo_core` ([lines 9012–9016](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L9012-L9016)) size their static arrays by `tomo.*_Npowerspectra` or `redshift.*_nbin`, but rebuild them only when `Ntable.random` changes. `set_lens_sample_size` and `set_source_sample_size` ([cosmolike/generic_interface.cpp](generic_interface.cpp.md)) change the bin counts without redrawing `Ntable.random`, so a process that loads a sample with more bins after the tables exist may write past their ends, unless some other setter happens to redraw the tag in between (`initial_setup` resets it to 0 and the `init_ntable_*` setters redraw it; `init_ntomo_powerspectra` does not). [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md) has the same pattern (its suspected bug 1). Only `C_gs_tomo_core` ([lines 9622–9628](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L9622-L9628)) keys on its sizes. **Run (Dec 3, 2026), with the C:** After DC1's 8-bin spectra, 10-bin tables loaded in the same process (with one more redshift row, to pass the comparison of [cosmolike/generic_interface.cpp](generic_interface.cpp.md), suspected bug 1) end the process with a segmentation fault in `xi_pm_tomo`; loaded in a fresh process, the same tables give the 10-bin spectra. **A possible fix:** Store the sizes the arrays were built with and add them to each rebuild condition, as `C_gs_tomo_core` does.

### set_include_HOD_GX

Sets the file's static flag `include_HOD_GX` (0 or 1; any other value stops the program). With 1, the Limber $`C^{gg}_\ell`$ reads the halo-model (HOD) spectra `p_gg` and `p_gm` of [cosmolike/halo.c](halo.c.md), and $`C^{gs}_\ell`$ reads `p_gm`, in place of the perturbative bias model. Called by [`init_include_HOD_GX`](generic_interface.cpp.md#cosmolike_interfaceinit_include_hod_gx), which also redraws `nuisance.random_galaxy_bias` on a flip so that the projections ($`w`$, $`\gamma_t`$) rebuild; the $`C_\ell`$ tables of [`C_gg_tomo_limber`](#c_gg_tomo_limber) and [`C_gs_tomo_limber`](#c_gs_tomo_limber) key on the flag itself.

### get_include_HOD_GX

Returns `include_HOD_GX`.

### set_include_halo_IA

Sets the static flag `include_halo_IA` (0 or 1): halo-model intrinsic alignments (the comment cites Fortuna et al. 2021; the `ia_*` readers of [cosmolike/halo.c](halo.c.md)) in the Limber $`C^{ss}_\ell`$ and $`C^{gs}_\ell`$. Called by [`init_include_halo_IA`](generic_interface.cpp.md#cosmolike_interfaceinit_include_halo_ia), which redraws `nuisance.random_ia` on a flip.

### get_include_halo_IA

Returns `include_halo_IA`.

### halo_IA_unsupported

Stops the program when `include_halo_IA` is 1 in a path that has no halo-model IA: the Limber $`C^{\kappa s}_\ell`$, the scale-cut responses `dC_ss_dlnk_tomo_limber_work` and `dC_ks_dlnk_tomo_limber_work`, and the non-Limber `C_gs_tomo_core`.

### beam_cmb

The Gaussian beam of the CMB lensing map, $`B_\ell = \exp[-\ell(\ell+1)\sigma^2]`$ with $`\sigma = \mathrm{FWHM}/\sqrt{16\ln 2}`$ (`cmb.fwhm`, in radians), which equals the usual $`\exp[-\ell(\ell+1)\sigma_b^2/2]`$ with $`\sigma_b = \mathrm{FWHM}/\sqrt{8\ln 2}`$ (the comment derives it). Returns 0 outside $`[\,`$`cmb.lk_wxk[RANGE_MIN]`, `cmb.lk_wxk[RANGE_MAX]`$`\,]`$, so the beam doubles as the multipole cut of the CMB cross-correlations.

### w_pixel

The HEALPix pixel window at $`\ell`$, read from `cmb.healpixwin` (0 beyond `cmb.healpixwin_ncls`); stops the program if the window was never loaded. [`w_gk_tomo`](#w_gk_tomo) and [`w_ks_tomo`](#w_ks_tomo) call it only when `cmb.healpixwin_ncls > 0`.

### has_b2_galaxies

1 if any lens bin has a nonzero $`b_2`$ (`nuisance.gb[1][i]`): the one-loop bias terms (FAST-PT's `d1d2`, `d1s2`, `d1p3`) and the $`b_K k^2 P`$ counterterm are then computed in the gs, gg, and gk Limber engines.

### limber_fill_interp

Linear interpolation in $`\ln\ell`$ of `ntab` log-spaced $`C_\ell`$ tables at every integer $`\ell`$ from `lmin` to `lmax`$`-1`$. With $`r = (\ln\ell - \ln\ell_0)/\Delta`$ and $`i_c = \min(\max(\lfloor r\rfloor, 0), n-2)`$, $`t = r - i_c`$:

```math
C_\ell = T[i_c] + t\,(T[i_c+1] - T[i_c]),
```

so a multipole past the grid extrapolates the last segment. Four multipoles per pass with SIMDe AVX2 gathers (the indices differ per lane), a scalar tail for the rest; the comment notes that on arm64 the tail and the vector lanes can differ in the last bit (fused against unfused multiply-add). Called by every `C_*_tomo_limber_fill` and by [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) and [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md). The developers' working notes (`SKILL.md`, and `references/covariance_optimization_review.md`) hold it up as the model for shared-index table reads.

### legendre_sums

$`w[n_z, i] = \sum_{\ell=\ell_\mathrm{min}}^{\ell_\mathrm{max}-1} P_\ell(i)\,C_\ell[n_z]`$ for every spectrum $`n_z`$ and angular bin $`i`$, the last step of $`\gamma_t`$, $`w`$, $`w_{gk}`$, and $`w_{\kappa s}`$. The loop takes 4 spectra by 4 angular bins per pass over $`\ell`$, so that each array is fetched fewer times; each of the 16 sums keeps the order of the plain loop, and the comment states the results are bitwise those of it. Threaded with OpenMP over the groups; it must be called outside a parallel region.

### legendre_sums_xipm

The same for $`\xi_\pm`$: $`\xi_+ = \sum_\ell G^+_\ell (C^{EE}_\ell + C^{BB}_\ell)`$, $`\xi_- = \sum_\ell G^-_\ell (C^{EE}_\ell - C^{BB}_\ell)`$, two shear pairs by four angular bins per pass (chosen by measurement, the comment says). Also called by [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md).

### xi_pm_tomo

$`\xi_\pm^{ij}(\theta)`$ in angular bin `nt` for source bins `ni`, `nj`: the cosmic-shear entry of the data vector. It keeps every pair's $`\xi_\pm`$ for every angular bin in static arrays and returns one entry, so the first call after a change computes all of them.

The kernels are the bin averages, over $`x = \cos\theta`$ between the bin's edges $`x_\mathrm{min} = \cos\theta_\mathrm{min} \gt{} x_\mathrm{max} = \cos\theta_\mathrm{max}`$ (from [`set_bin_average`](basics.c.md#set_bin_average)), of

```math
\frac{2\ell+1}{2\pi\,\ell^2(\ell+1)^2}\,G^\pm_\ell(x),\qquad G^\pm_\ell(x) = \tfrac{1}{2}\,\frac{(\ell+2)!}{(\ell-2)!}\,d^\ell_{2,\pm2}(x),
```

written as seven terms in $`P_{\ell\pm1}`$, $`P_\ell`$, and their derivatives at the two edges (the comment at [lines 910–1001](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L910-L1001) maps each term to its antiderivative). This is the bin-averaged $`\overline{G^+_{\ell,2}\pm G^-_{\ell,2}}`$ of Fang et al. (2020a, Eq. 5.8); the code's comment cites Friedrich et al. (2021, arXiv:2012.08568). Then

```math
\xi_+(\theta_i) = \sum_{\ell=1}^{L-1} G^+_\ell(i)\,\left[C^{EE}_\ell + C^{BB}_\ell\right],\qquad \xi_-(\theta_i) = \sum_{\ell=1}^{L-1} G^-_\ell(i)\,\left[C^{EE}_\ell - C^{BB}_\ell\right],
```

with $`L`$ = `Ntable.LMAX`. Relative to the exact $`(2\ell+1)/(4\pi)\,d^\ell_{2,\pm2}`$ sum, the kernel carries $`(\ell-1)(\ell+2)/[\ell(\ell+1)]`$, and $`C_\ell`$ carries the curved-sky factor $`(\ell-1)\ell(\ell+1)(\ell+2)/(\ell+\frac12)^4`$ from [`C_ss_tomo_limber_work`](#c_ss_tomo_limber_work): The comment says "the code applies both factors" (question 1).

$`C_\ell`$ for $`\ell = 1, \dots,`$ `limits.LMIN_tab`$`-1`$ comes from the exact quadrature ([`C_ss_tomo_limber_nointerp_batch`](#c_ss_tomo_limber_nointerp_batch)); above it, from the table of [`C_ss_tomo_limber`](#c_ss_tomo_limber), read by [`C_ss_tomo_limber_fill`](#c_ss_tomo_limber_fill); the sum is [`legendre_sums_xipm`](#legendre_sums_xipm). `limber = 0` stops the program. Two cache tiers (the comment at [lines 835–856](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L835-L856) explains the scheme for the whole file): the kernels and arrays on `Ntable.random`; $`C_\ell`$ and the sums on `cosmology.random`, `nuisance.random_photoz_shear`, `nuisance.random_ia`, `redshift.random_shear`, and `Ntable.random`. Shear calibration $`m^i`$ is not applied here.

### w_gammat_tomo

$`\gamma_t^{ij}(\theta)`$ for lens bin `ni` and source bin `nj`. The kernel is the bin average of $`(2\ell+1)/[4\pi\ell(\ell+1)]\,P^2_\ell(\cos\theta)`$, from the antiderivative

```math
\int P^2_\ell\,dx = \left(\ell+\frac{2}{2\ell+1}\right)P_{\ell-1} + (2-\ell)\,x\,P_\ell - \frac{2}{2\ell+1}P_{\ell+1},
```

the $`\overline{P^2_\ell}`$ of Fang et al. (2020a, Eq. 5.7). With `limber = 1` (the default, `like.adopt_limber[LIMBER_GS]`), $`C^{gs}_\ell`$ is the Limber quadrature below `limits.LMIN_tab` and the table of [`C_gs_tomo_limber`](#c_gs_tomo_limber) above; with `limber = 0`, [`C_gs_tomo`](#c_gs_tomo) gives the non-Limber $`C_\ell`$ for $`\ell \lt{}`$ `limits.LMAX_NOLIMBER` (tolerance 0.01) and the Limber table the rest. Pairs that fail [`test_zoverlap`](redshift_spline.c.md#test_zoverlap) return 0. Its cache adds the clustering photo-z and $`n(z)`$, `nuisance.random_galaxy_bias`, and the `limber` flag to those of `xi_pm_tomo`.

### w_gg_tomo

$`w^i(\theta)`$, auto pairs only (`ni != nj` stops the program). The kernel is the bin-averaged Legendre polynomial,

```math
\overline{P_\ell}(i) = \frac{1}{4\pi}\,\frac{P_{\ell+1}(x_\mathrm{min}) - P_{\ell+1}(x_\mathrm{max}) - P_{\ell-1}(x_\mathrm{min}) + P_{\ell-1}(x_\mathrm{max})}{x_\mathrm{min} - x_\mathrm{max}},
```

which is $`(2\ell+1)/(4\pi)`$ times Fang et al. (2020a, Eq. 5.6). With `limber = 0` (the default in the real-space projects, says the comment), [`C_cl_tomo`](#c_cl_tomo) gives $`\ell \lt{}`$ `limits.LMAX_NOLIMBER` with tolerance 0.002; the comment ([lines 1545–1555](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L1545-L1555)) explains that the tolerance bounds a physical step at the switch to Limber: At 0.01 it reaches 0.25–0.96% of $`C_\ell`$ at the switch. The cache also keys on `redshift.random_shear`, since with magnification the lens range ends at the source sample's lower edge.

### w_gk_tomo

$`w^{i}_{g\kappa}(\theta)`$: lens bin `ni` against CMB lensing, the same spin-0 kernel as `w_gg_tomo`. $`C^{g\kappa}_\ell`$ (Limber only) is multiplied by [`beam_cmb`](#beam_cmb) and, when loaded, [`w_pixel`](#w_pixel) before the sum; the cache adds `cmb.random`. Called only by the data vector of [cosmolike/generic_interface.hpp](generic_interface.hpp.md) (no pybind11 wrapper of its own).

### w_ks_tomo

$`w^{i}_{\kappa s}(\theta)`$: CMB lensing against source bin `ni`, with the spin-2 kernel of `w_gammat_tomo` and the CMB filter of `w_gk_tomo`. Limber only; NLA intrinsic alignments enter through [`C_ks_tomo_limber_work`](#c_ks_tomo_limber_work).

### cosmo_nodes

The quadrature nodes of a Limber integral in the scale factor: `npts` nodes (the rule's size, or twice it for a split lens bin) and `data[param][p]` with the columns `CN_A` ($`a`$), `CN_WT` (weight), `CN_FK` ($`\chi(a)`$, in $`c/H_0`$; equal to $`f_K`$ since the cosmology is flat), `CN_GROWFAC` (`growfac`, the linear growth factor $`D(a)`$), `CN_HOVERH0` ($`H/H_0`$), `CN_DCHIDA` ($`|d\chi/da|`$). Everything that depends only on $`a`$ is computed once per call and shared by every multipole and bin pair.

### create_cosmo_nodes

Fills a `cosmo_nodes` from a GSL Gauss–Legendre table on $`[a_\mathrm{min}, a_\mathrm{max}]`$, calling [`chi_all`](cosmo3D.c.md#chi_all), [`growfac`](cosmo3D.c.md#growfac), and [`hoverh0v2`](cosmo3D.c.md#hoverh0v2) at every node, single-threaded so that their lazy tables are built safely.

### free_cosmo_nodes

Frees the `data` block of a `cosmo_nodes`.

### amax_lens_nz

The near edge (largest $`a`$) of lens bin `ni`'s padded $`n(z)`$ support:

```math
z_\mathrm{min} = (z^i_\mathrm{lo} - \bar z^i)\,s^i + \bar z^i,\qquad a_{nz} = \frac{1}{1 + \max(z_\mathrm{min} - 2|\Delta z^i|,\ 0.001)},
```

with stretch $`s^i`$ = `nuisance.photoz[1][1][ni]` and shift $`\Delta z^i`$ = `nuisance.photoz[1][0][ni]`. The comment says it must stay the same double as [`amax_lens`](redshift_spline.c.md#amax_lens) without magnification, written with the same operations: two copies of one formula.

### create_cosmo_nodes_lens

The nodes of lens bin `ni` on $`[`$`amin_lens`, `amax_lens`$`]`$ ([cosmolike/redshift_spline.c](redshift_spline.c.md)). With magnification ($`b_\mathrm{mag}^i \neq 0`$), `amax_lens` reaches the lower edge of the source sample, and one rule would spread its nodes over the whole foreground; the range is then split at $`a_{nz}`$ ([`amax_lens_nz`](#amax_lens_nz)) into the $`n(z)`$ panel and the foreground panel, each a full rule, nodes $`0..n-1`$ then $`n..2n-1`$. Without magnification, with an empty foreground, or with `COSMO2D_LENS_SINGLE_RULE` defined, one rule covers the range. The developers' working notes (`SKILL.md`, "The b_mag = 0 a-range trap") warn that crossing $`b_\mathrm{mag} = 0`$ is therefore a discrete change of the quadrature, so tests use a small nonzero $`b_\mathrm{mag}`$ for "magnification off".

### int_for_C_ss_tomo_limber_tatt_EE_core

The EE integrand at one node, without the Limber amplitude and weight. With $`W_\kappa`$ (`WK`), $`W_\mathrm{source}`$ (`WS`), the IA amplitudes $`C_1`$, $`C_2`$, $`b_\mathrm{TA}`$ (`C1`, `C2`, `bta`), and the FAST-PT one-loop terms times $`D^4`$:

```math
\begin{aligned}
I^{EE} ={}& W_{\kappa,1}W_{\kappa,2}P - W_{s,1}W_{\kappa,2}\left[C_{1,1}P + C_{1,1}b_{\mathrm{TA},1}(P_{ta,dE1}+P_{ta,dE2}) - 5C_{2,1}(P_{mixA}+P_{mixB})\right] - (1\leftrightarrow2)\\
&+ W_{s,1}W_{s,2}\Big[C_{1,1}C_{1,2}P + C_{1,1}C_{1,2}\big(b_{\mathrm{TA},1}b_{\mathrm{TA},2}P_{ta} + (b_{\mathrm{TA},1}+b_{\mathrm{TA},2})(P_{ta,dE1}+P_{ta,dE2})\big)\\
&\quad - 5(C_{1,1}C_{2,2}+C_{1,2}C_{2,1})(P_{mixA}+P_{mixB}) - 5(C_{1,1}b_{\mathrm{TA},1}C_{2,2}+C_{1,2}b_{\mathrm{TA},2}C_{2,1})P_{mixEE} + 25\,C_{2,1}C_{2,2}P_{tt}\Big].
\end{aligned}
```

The comment explains the factors 5 and 25: Blazek et al. (2019) define $`C_2`$ with a factor 5 that [`IA_A2_Z1`](IA.c.md#ia_a2_z1) leaves out, so it is applied here once per power of $`C_2`$. For NLA the one-loop terms are zero and this reduces to $`(W_{\kappa,1} - W_{s,1}C_{1,1})(W_{\kappa,2} - W_{s,2}C_{1,2})P`$, the NLA form.

### int_for_C_ss_tomo_limber_tatt_BB_core

The BB integrand: $`W_{s,1}W_{s,2}\,[C_{1,1}C_{1,2}b_{\mathrm{TA},1}b_{\mathrm{TA},2}P^{BB}_{ta} - 5(C_{1,1}b_{\mathrm{TA},1}C_{2,2}+C_{1,2}b_{\mathrm{TA},2}C_{2,1})P^{BB}_{mix} + 25\,C_{2,1}C_{2,2}P^{BB}_{tt}]`$; zero for NLA. `PK`, `WK1`, `WK2` are unused arguments.

### C_ss_tomo_limber_nointerp

One $`C^{EE}_\ell`$ or $`C^{BB}_\ell`$ at one $`\ell`$ by exact quadrature. It computes every pair and returns one, so the comment warns never to loop over it; nothing in the compiled code calls it.

### C_ss_tomo_limber_work

The engine of every Limber $`C^{ss}_\ell`$. Given the nodes and a list of multipoles, it fills `table[EE/BB][pair][ell]`:

```math
C^{EE,ij}_\ell = \frac{(\ell-1)\ell(\ell+1)(\ell+2)}{(\ell+\frac12)^4}\sum_p w_p\,\frac{|d\chi/da|_p}{\chi_p^2}\;I^{EE}\!\left(k = \frac{\ell+\frac12}{\chi_p},\,a_p\right),
```

the Limber integral of Krause & Eifler (2017, Eq. 4) in $`a`$, with $`k = (\ell+\frac12)/\chi`$ and the curved-sky prefactor of two spin-2 fields (the comment cites arXiv:1812.05995, Eqs. 74–79). The precompute stores per (bin, node) $`W_\kappa`$, $`W_\mathrm{source}`$, $`C_1`$, $`C_2`$, $`b_\mathrm{TA}`$ (`WC`), and per ($`\ell`$, node) $`P_\delta`$ (one [`Pdelta_at_a`](cosmo3D.c.md#pdelta_at_a) call per node) and the TATT tables of `FPTIA` linearly interpolated in $`\ln k`$ times $`D^4`$ (`KIA`); the sum runs with OpenMP over ($`\ell`$, pair) and SIMD over the nodes. The TATT core serves NLA as well. With `include_halo_IA` (NLA only), each IA leg becomes $`f_\mathrm{rc}C_1P\,f_\mathrm{2h}(k) + P_\mathrm{1h,dI}`$ and the IA–IA term $`f_\mathrm{rc}^2C_{1,1}C_{1,2}P\,f_\mathrm{2h} + P_\mathrm{1h,II}`$, from [cosmolike/halo.c](halo.c.md), and BB is 0. A warm-up at the first node builds the callees' lazy tables before the parallel loops. A $`k`$ beyond the top of the FPTIA table reads its penultimate sample (comment at [lines 2689–2696](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L2689-L2696)); a $`k`$ outside the table's range gets no one-loop IA term at all.

### C_ss_tomo_limber_nointerp_ells

$`C^{EE}_\ell`$, $`C^{BB}_\ell`$ at any list of multipoles, by exact quadrature: the Gauss–Legendre rule (96 to 8192 nodes, chosen by $`|`$`Ntable.high_def_integration`$`|`$: 0→96, 1→128, 2→256, … 6→4096, above→8192; rebuilt on `Ntable.random`) on $`a \in [1/(1+z_\mathrm{max}),\ 1/(1+\max(z_\mathrm{lo}, 10^{-6}))]`$ of the source sample ([`zmax_source_photoz`](redshift_spline.c.md#zmax_source_photoz), `redshift.shear_zdist_zall`), new nodes each call. Called by the Fourier-space data vector and by `C_ss_tomo_limber_cubes` of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md).

### C_ss_tomo_limber_nointerp_batch

The same at the integer multipoles `lmin`..`lmax`$`-1`$, written at index $`\ell`$ (`Cl[EE/BB][pair][l]`): the low-$`\ell`$ part of `xi_pm_tomo`.

### dC_ss_dlnk_tomo_limber_work

The scale-cut response $`dC^{ss}_\ell/d\ln k`$ on a grid of ($`\ln k`$, $`\ell`$) (the comment cites arXiv:2011.06469, Eq. 17). At fixed $`\ell`$ the Limber relation picks one node, $`\chi = (\ell+\frac12)/k`$, so there is no sum:

```math
\frac{dC_\ell}{d\ln k} = \frac{(\ell-1)\ell(\ell+1)(\ell+2)}{(\ell+\frac12)^4}\,\frac{1}{\chi}\,I^{EE}(k, a(\chi)),
```

with $`k`$ given in $`h/\mathrm{Mpc}`$ and converted with `cosmology.coverH0`; nodes outside the source support give 0. With `normalize = 1` it also computes $`C_\ell`$ by the same quadrature as `C_ss_tomo_limber_work` and returns $`d\ln C_\ell/d\ln k`$, with the guard that a $`|dC| \lt{} 10^{-30}`$ or $`|C| \lt{} 10^{-30}`$ gives 0. No cache; halo IA unsupported. Called by [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md) and [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md).

### C_ss_tomo_limber

The cached, interpolated $`C^{EE}_\ell`$ or $`C^{BB}_\ell`$. Its table holds every pair at `Ntable.N_ell[NODES_DENSE]` multipoles log-spaced from $`\max(\ell_\mathrm{tab}-1, 1)`$ to $`L+1`$ ($`\ell_\mathrm{tab}`$ = `limits.LMIN_tab`, $`L`$ = `Ntable.LMAX`); a call returns [`interpol1d`](basics.c.md#interpol1d) in $`\ln\ell`$, with a warning outside the range. When `Ntable.N_ell[NODES_COARSE]` is between 4 and the dense size, the quadrature runs on that many coarse nodes and a natural cubic spline in $`\ln\ell`$ ([`spline_coeffs_uniform`](basics.c.md#spline_coeffs_uniform), Horner evaluation at precomputed offsets) fills the dense table; the comment explains why: The real-space sums can afford only a linear read, which needs a dense table, and a spline needs fewer exact nodes. The table and its geometry are published in the file-scope struct `ss_` for [`C_ss_tomo_limber_fill`](#c_ss_tomo_limber_fill). Rebuilt on `cosmology.random`, `nuisance.random_photoz_shear`, `nuisance.random_ia`, `redshift.random_shear`, `Ntable.random`, `include_halo_IA`, and `nuisance.random_ia_halo`.

### C_ss_tomo_limber_fill

Reads the `ss_` table at every integer $`\ell`$ in [`lmin`, `lmax`) through [`limber_fill_interp`](#limber_fill_interp), EE and BB together. It requires `C_ss_tomo_limber` to have been called first (`xi_pm_tomo` does, with a dummy call).

### int_for_C_gs_tomo_limber_bias_oneloop_core

The one-loop part of the galaxy–matter spectrum at one node:

```math
P^{\mathrm{1loop}}_{gm} = \tfrac12 D^4\left(b_2P_{d1d2} + b_{s^2}P_{d1s2} + b_3P_{d1p3}\right) + b_K k^2 P_\delta,
```

with the FAST-PT correlators of `FPTbias` and the higher-derivative counterterm $`b_K k^2 P`$. The comment derives the $`\frac12`$ from the expansion $`\delta_g = b_1\delta + \frac{b_2}{2}\delta^2 + \frac{b_{s^2}}{2}s^2 + \frac{b_3}{2}\psi_3 + \dots`$. The tree-level $`b_1P`$ is added by the caller.

### int_for_C_gs_tomo_limber_tatt_core

The galaxy–shear integrand at one node, without the Limber amplitude and weight. With the IA field $`I = C_1P + C_1b_\mathrm{TA}(P_{ta,dE1}+P_{ta,dE2}) - 5C_2(P_{mixA}+P_{mixB})`$:

```math
I^{gs} = W_\mathrm{gal}\left[b_1(W_\kappa P - W_sI) + P^{\mathrm{1loop}}_{gm}(W_\kappa - W_sC_1)\right] + W_\mathrm{RSD}(W_\kappa P - W_sI) + W_\mathrm{mag}\,\frac{\ell(\ell+1)}{(\ell+\frac12)^2}\,b_\mathrm{mag}(W_\kappa P - W_sI).
```

The one-loop bias meets only the linear IA, since its product with the TATT terms would be two-loop (the comment). For NLA and no one-loop bias it is $`(W_\mathrm{gal}b_1 + W_\mathrm{mag}\,\ell(\ell+1)/(\ell+\frac12)^2\,b_\mathrm{mag} + W_\mathrm{RSD})(W_\kappa - W_sC_1)P`$: the galaxy–lensing spectrum of Krause & Eifler (2017, Eqs. 4, 9) with the IA term of their Eqs. 25–26 in NLA form, plus magnification and RSD.

### C_gs_tomo_limber_nointerp

One $`C^{gs}_\ell`$ at one $`\ell`$ by exact quadrature, computing every pair (a diagnostic; stops the program for a pair the data vector excludes). Nothing in the compiled code calls it.

### C_gs_tomo_limber_work

The engine of every Limber $`C^{gs}_\ell`$:

```math
C^{ij}_\ell = \frac{\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}}{(\ell+\frac12)^2}\sum_{p\,\in\,\mathrm{lens\ bin}\ i} w_p\,\frac{|d\chi/da|_p}{\chi_p^2}\,I^{gs}\!\left(k = \frac{\ell+\frac12}{\chi_p},\,a_p\right).
```

Each lens bin has its own nodes ([`create_cosmo_nodes_lens`](#create_cosmo_nodes_lens)), possibly of different counts; arrays are padded to the largest. Per (lens bin, node) it stores $`W_\mathrm{gal}`$, $`W_\mathrm{mag}`$, $`b_1`$, $`b_\mathrm{mag}`$ and, with one-loop bias, $`b_2`$, $`b_{s^2}`$, $`b_3`$, $`b_K`$ (from [cosmolike/bias.c](bias.c.md)); per (lens bin, source bin, node) $`W_\kappa`$, $`W_\mathrm{source}`$, $`C_1`$, $`C_2`$, $`b_\mathrm{TA}`$; per (lens bin, $`\ell`$, node) $`P_\delta`$, the RSD kernel [`W_RSD`](radial_weights.c.md#w_rsd) at $`\chi_0 = (\ell+\frac12)/k`$ and $`\chi_1 = (\ell+\frac32)/k`$ (only if the compile-time `include_RSD_GS` is 1; it is 0), the TATT and one-loop bias tables (linear in $`\ln k`$). It can fill two outputs in one pass: `table`, the full model, and `table_lin`, the Limber counterpart of the non-Limber FFTLog term,

```math
P \to \left(\frac{D(a)}{D(a_\mathrm{piv})}\right)^2 P_\mathrm{lin}(k, a_\mathrm{piv}),\qquad a_\mathrm{piv} = \frac{1}{1+\bar z^i},
```

with no one-loop bias and no TATT terms, so that the FFTLog and Limber linear terms cancel at high $`\ell`$ (comment at [lines 4271–4278](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L4271-L4278); `COSMO2D_FKEM_PIVOT_Z0` moves the pivot to $`z = 0`$). Two other modes: `include_HOD_GX` (lens leg $`W_\mathrm{gal}\,p_{gm}(k,a) + W_\mathrm{mag}\,\ell(\ell+1)/(\ell+\frac12)^2\,b_\mathrm{mag}P`$ from [`p_gm`](halo.c.md#p_gm), NLA only, no RSD or one-loop bias, Limber only) and `include_halo_IA` (source leg $`W_\kappa P - W_s(f_\mathrm{rc}C_1P f_\mathrm{2h} + P_\mathrm{1h,dI})`$, NLA, perturbative bias, Limber only); the incompatible combinations stop the program.

### C_gs_tomo_limber_nl_lin_nointerp_ells

Builds the per-lens-bin nodes (rule size 64 to 8192 from $`|`$`Ntable.high_def_integration`$`|`$, rebuilt on `Ntable.random`: Tests to run, 1) and the prefactors $`\ell(\ell+1)/(\ell+\frac12)^2`$ and $`\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}/(\ell+\frac12)^2`$ (0 at $`\ell \le 1`$), then calls [`C_gs_tomo_limber_work`](#c_gs_tomo_limber_work) for the full model, the linear term, or both. [`C_gs_tomo_core`](#c_gs_tomo_core) asks for both at once.

### C_gs_tomo_limber_linpsopt_nointerp_ells

One of the two outputs: `use_linear_ps = 0` the full model, 1 the linear term.

### C_gs_tomo_limber_nointerp_ells

The full Limber model at a list of multipoles: the Fourier-space data vector ([cosmolike/generic_interface.hpp](generic_interface.hpp.md)), `C_gs_tomo_limber_cpp` of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md), and the batch below.

### C_gs_tomo_limber_nointerp_batch

The full model at $\ell = $ `lmin`..`lmax`$`-1`$, written at index $`\ell`$: the low-$`\ell`$ part of `w_gammat_tomo`.

### C_gs_tomo_limber

The cached $`C^{gs}_\ell`$ table, as [`C_ss_tomo_limber`](#c_ss_tomo_limber) (dense log grid from `limits.LMIN_tab` to $`L+1`$, optional coarse grid with cubic upsampling, interpolation in $`\ln\ell`$, published in the struct `gs_`), returning 0 for a pair that fails `test_zoverlap`. Its lower edge is $`\ln\ell_\mathrm{tab}`$, where `C_ss_tomo_limber`'s is $`\ln(\ell_\mathrm{tab}-1)`$ (Tests to run, 1). Refilled on the cosmology, both photo-z, and both $`n(z)`$ tags, `nuisance.random_ia`, `nuisance.random_galaxy_bias`, `Ntable.random`, `include_HOD_GX`, `include_halo_IA`, and `nuisance.random_ia_halo`.

### C_gs_tomo_limber_fill

Reads the `gs_` table at every integer $`\ell`$ in [`lmin`, `lmax`) through `limber_fill_interp`.

### C_gg_tomo_limber_linpsopt_nointerp

One $`C^{gg}_\ell`$ of lens bin `ni` at one $`\ell`$ (auto pairs only), full model or linear term, computing every bin: a diagnostic. Called only by [`C_gg_tomo_limber_nointerp`](#c_gg_tomo_limber_nointerp).

### C_gg_tomo_limber_nointerp

The full model of the above; nothing in the compiled code calls it.

### C_gg_tomo_limber_work

The engine of every Limber $`C^{gg}_\ell`$ (auto spectra). Per lens bin $`i`$ and multipole:

```math
C^{ii}_\ell = \sum_{p\,\in\,\mathrm{bin}\ i} w_p\,m_p\,\frac{|d\chi/da|_p}{\chi_p^2}\left[\left(W_\mathrm{gal}b_1 + W_\mathrm{mag}\frac{\ell(\ell+1)}{(\ell+\frac12)^2}b_\mathrm{mag} + W_\mathrm{RSD}\right)^2 P + P^{\mathrm{1loop}}_{gg}\right],
```

$`k = (\ell+\frac12)/\chi_p`$: Krause & Eifler (2017, Eqs. 4–5, 9) with magnification (Fang et al. 2020a, Eq. 2.6, through [`W_mag`](radial_weights.c.md#w_mag)) and RSD (Eq. 4.4, through `W_RSD`, on by default: `include_RSD_GG = 1`). The one-loop term, when any $`b_2 \neq 0`$, is

```math
P^{\mathrm{1loop}}_{gg} = W_\mathrm{gal}^2\Big[D^4\big(b_1b_2P_{d1d2} + \tfrac14b_2^2\tilde P_{d2d2} + b_1b_{s^2}P_{d1s2} + \tfrac12b_2b_{s^2}\tilde P_{d2s2} + \tfrac14b_{s^2}^2\tilde P_{s2s2} + b_1b_3P_{d1p3}\big) + 2b_1b_Kk^2P\Big],
```

where the tildes mark the $`k\to0`$ limits subtracted ($`2\sigma_4`$, $`\frac43\sigma_4`$, $`\frac89\sigma_4`$, with $`\sigma_4`$ = `FPTbias.sigma4`), so that no constant, shot-noise-like power remains (comment at [lines 5594–5604](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L5594-L5604)). The mask $`m_p`$ is 0 at a node whose second RSD radius $`\chi_1 = (\ell+\frac32)/k`$ lies beyond $`\chi`$(`limits.a_min`) (the distance table's end, $`z = 40`$): The whole node is dropped, density term included (Tests to run, 2). With `include_HOD_GX`: $`W_\mathrm{gal}^2p_{gg} + 2W_\mathrm{gal}W_mp_{gm} + W_m^2P_\delta`$ from [cosmolike/halo.c](halo.c.md), with $`W_m = W_\mathrm{mag}\,\ell(\ell+1)/(\ell+\frac12)^2\,b_\mathrm{mag}`$; no bias factor, RSD, or one-loop terms; Limber only. Like the gs engine, it fills the full model and the linear term ($`P \to (D/D_\mathrm{piv})^2P_\mathrm{lin}(k,a_\mathrm{piv})`$, $`b_1`$ only, RSD and magnification kept) in one pass. The RSD loop is scheduled dynamically, since node costs differ (the comment measures about 4% idle time with a static split).

### C_gg_tomo_limber_nl_lin_nointerp_ells

Builds the per-lens-bin nodes (rule 128 to 8192 from $`|`$`Ntable.high_def_integration`$`|`$, its own ladder: Tests to run, 1), checks $`0 \lt{} a_\mathrm{min} \lt{} a_\mathrm{max} \lt{} 1`$, and calls [`C_gg_tomo_limber_work`](#c_gg_tomo_limber_work) for the full model, the linear term, or both (the non-Limber [`C_cl_tomo_core`](#c_cl_tomo_core) asks for both).

### C_gg_tomo_limber_linpsopt_nointerp_ells

One of the two outputs (`use_linear_ps`).

### C_gg_tomo_limber_nointerp_ells

The full Limber model at a list of multipoles: the table of `C_gg_tomo_limber`, the Fourier-space data vector, `C_gg_tomo_limber_cpp` of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md), and the low-$`\ell`$ batch.

### C_gg_tomo_limber_nointerp_batch

The full model at $\ell = $ `lmin`..`lmax`$`-1`$, written at index $`\ell`$: the low-$`\ell`$ part of `w_gg_tomo`.

### C_gg_tomo_limber

The cached $`C^{gg}_\ell`$ table (auto spectra), shared through `gg_` with [`C_gg_tomo_limber_fill`](#c_gg_tomo_limber_fill). Unlike ss and gs, it never uses the coarse grid: The comment says a spline would smooth the BAO wiggles. Refilled on `cosmology.random`, `nuisance.random_photoz_clustering`, `redshift.random_clustering`, `Ntable.random`, `nuisance.random_galaxy_bias`, `include_HOD_GX`, and `redshift.random_shear`.

### C_gg_tomo_limber_fill

Reads the `gg_` table at every integer $`\ell`$ in [`lmin`, `lmax`).

### C_gk_tomo_limber_work

The engine of the Limber galaxy $`\times`$ CMB-lensing spectrum, per lens bin:

```math
C^{i\kappa}_\ell = \frac{\ell(\ell+1)}{(\ell+\frac12)^2}\sum_{p} w_p\,m_p\,\frac{|d\chi/da|_p}{\chi_p^2}\,W_k\left[\left(W_\mathrm{gal}b_1 + W_\mathrm{mag}\frac{\ell(\ell+1)}{(\ell+\frac12)^2}b_\mathrm{mag} + W_\mathrm{RSD}\right)P + W_\mathrm{gal}P^{\mathrm{1loop}}_{gm}\right],
```

with $`W_k`$ the CMB-lensing kernel ([`W_k`](radial_weights.c.md#w_k), the CMB at $`z = 1090`$) and the one-loop term of [`int_for_C_gs_tomo_limber_bias_oneloop_core`](#int_for_c_gs_tomo_limber_bias_oneloop_core). RSD is off (`include_RSD_GK = 0`) and, when on, uses the reach mask of the gg engine; `include_HOD_GX = 1` stops the program. The first prefactor is the convergence leg's, the second the magnification's.

### C_gk_tomo_limber_nointerp_ells

Per-lens-bin nodes (rule 64 to 8192), checks $`0 \lt{} a \lt{} 1`$ on each bin's range, the prefactor $`\ell(\ell+1)/(\ell+\frac12)^2`$, then [`C_gk_tomo_limber_work`](#c_gk_tomo_limber_work). Also called by `C_gk_tomo_limber_cpp` of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md).

### C_gk_tomo_limber_nointerp_batch

$`C^{g\kappa}_\ell`$ at $\ell = $ `lmin`..`lmax`$`-1`$, written at index $`\ell`$: the low-$`\ell`$ part of `w_gk_tomo`.

### C_gk_tomo_limber_nointerp

One $`C^{g\kappa}_\ell`$ at one $`\ell`$, computing every bin (a diagnostic); called by `C_gk_tomo_limber_cpp`.

### C_gk_tomo_limber

The cached $`C^{g\kappa}_\ell`$ table (dense log grid from `limits.LMIN_tab`, with the coarse-grid spline when set: The comment judges the BAO features of a cross-spectrum mild enough), shared through `gk_`; no beam or pixel window. Refilled on `cosmology.random`, `nuisance.random_photoz_clustering`, `redshift.random_clustering`, `Ntable.random`, `nuisance.random_galaxy_bias`, and `redshift.random_shear`.

### C_gk_tomo_limber_fill

Reads the `gk_` table at every integer $`\ell`$ in [`lmin`, `lmax`).

### int_for_C_ks_tomo_limber_core

$`(W_\kappa - W_\mathrm{source}C_1)\,W_k\,P`$: the CMB lensing $`\times`$ shear integrand with NLA alignments; the comment says the TATT terms are not implemented for this probe, so NLA is used under every IA model (question 2).

### C_ks_tomo_limber_nointerp

One $`C^{\kappa s}_\ell`$ at one $`\ell`$, computing every source bin (a diagnostic); nothing in the compiled code calls it.

### C_ks_tomo_limber_work

The engine of the Limber CMB lensing $`\times`$ shear spectrum:

```math
C^{\kappa i}_\ell = \frac{\ell(\ell+1)}{(\ell+\frac12)^2}\,\frac{\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}}{(\ell+\frac12)^2}\sum_p w_p\,\frac{|d\chi/da|_p}{\chi_p^2}\,(W^i_\kappa - W^i_\mathrm{source}C^i_1)\,W_k\,P_\delta(k, a_p).
```

Halo-model IA stops the program. $`P_\delta`$ is read node by node with [`Pdelta`](cosmo3D.c.md#pdelta), not batched with `Pdelta_at_a` as in the other engines.

### C_ks_tomo_limber_nointerp_ells

Builds one node set per source bin on [`amin_source`, `amax_source`] (rule 64 to 8192) and calls [`C_ks_tomo_limber_work`](#c_ks_tomo_limber_work). The comments say the limits differ per bin, but both functions in [cosmolike/redshift_spline.c](redshift_spline.c.md) return the same range for every bin, so the node sets are identical copies (Tests to run, 3). Also called by `C_ks_tomo_limber_cpp` of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md).

### C_ks_tomo_limber_nointerp_batch

$`C^{\kappa s}_\ell`$ at $\ell = $ `lmin`..`lmax`$`-1`$, written at index $`\ell`$: the low-$`\ell`$ part of `w_ks_tomo`.

### dC_ks_dlnk_tomo_limber_work

The scale-cut response $`dC^{\kappa s}_\ell/d\ln k`$ on a ($`\ln k`$, $`\ell`$) grid, as [`dC_ss_dlnk_tomo_limber_work`](#dc_ss_dlnk_tomo_limber_work): one node per ($`k`$, $`\ell`$), amplitude $`\ell(\ell+1)\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}/[(\ell+\frac12)^4\chi]`$, kernels zero outside each bin's source range; `normalize = 1` divides by $`C^{\kappa s}_\ell`$ from its own quadrature. Called by [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md) and [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md).

### C_ks_tomo_limber

The cached $`C^{\kappa s}_\ell`$ table, as [`C_gk_tomo_limber`](#c_gk_tomo_limber) (coarse-grid spline when set), shared through `ks_`; refilled on `cosmology.random`, `nuisance.random_photoz_shear`, `nuisance.random_ia`, `redshift.random_shear`, and `Ntable.random`.

### C_ks_tomo_limber_fill

Reads the `ks_` table at every integer $`\ell`$ in [`lmin`, `lmax`).

### int_for_C_kk_limber

The CMB-lensing auto integrand in $`a`$, $`W_k^2\,P_\delta(k,a)\,|d\chi/da|/\chi^2\,[\ell(\ell+1)/(\ell+\frac12)^2]^2`$ at $`k = (\ell+\frac12)/\chi`$, for GSL.

### C_kk_limber_nointerp

$`C^{\kappa\kappa}_\ell`$ by GSL fixed Gauss–Legendre quadrature (64 to 8192 nodes) over $`a \in [1.00001\,a_\mathrm{min}, 0.99999]`$, with $`a_\mathrm{min}`$ = `limits.a_min` ($`z = 40`$); with `init = 1` it only evaluates the integrand once, to build the callees' lazy tables. Called by [`C_kk_limber`](#c_kk_limber), the data vector of [cosmolike/generic_interface.hpp](generic_interface.hpp.md), and `C_kk_limber_cpp` of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md).

### C_kk_limber

The cached $`C^{\kappa\kappa}_\ell`$ table (one row, `Ntable.N_ell[NODES_DENSE]` log-spaced points from `limits.LMIN_tab` to $`L+1`$, filled in parallel), read by `interpol1d`; refilled on `cosmology.random` and `Ntable.random`. No beam or pixel window.

### next_fft_size

The smallest integer $`\ge n`$ with no prime factor above 7, so that FFTW's fast codelets apply; padding with zeros does not change the transform's read-out (the comment).

### cfftlog_ells_p1

Phase 1 of the non-Limber FFTLog (Fang et al. 2020a, Eqs. 3.1–3.6), independent of $`\ell`$. Each active row $`f_{ij}(\chi_q)`$ on the log-spaced $`\chi`$ grid is biased by $`\chi^{-\nu}`$, zero-padded (`N[j][0]` zeros in front, then up to the FFT size `N[j][2]`), forward-transformed with FFTW (real to complex), and tapered at the top of its spectrum by the window

```math
W(t) = t - \frac{\sin 2\pi t}{2\pi},\qquad t = \frac{k}{k_\mathrm{max}},\ k_\mathrm{max} = \left\lfloor\tfrac{N}{2}\,c_\mathrm{ww}\right\rfloor,
```

entry $`N/2 - k`$ multiplied by $`W(k/k_\mathrm{max})`$, so that the Nyquist mode goes to zero ($`c_\mathrm{ww}`$ = `c_window_width`, about 0.25). It also returns the frequencies $`\eta_m = 2\pi m/(N\,\Delta\ln\chi)`$. Inactive slots get zero coefficients without a transform. The FFTW plans and window tables are static, rebuilt only when the number of components or an FFT size changes; they are shared by [`C_cl_tomo_core`](#c_cl_tomo_core), [`C_gs_tomo_core`](#c_gs_tomo_core), and the cluster code of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md). The developers' working notes (`references/sigma_fftlog_study.md`, "cosmo2D.c's non-Limber FFTLog threading") describe its plans and threading.

### cfftlog_ells_p2

Phase 2 of the FFTLog, for a block of multipoles `ks`..`ke`$`-1`$ (at most 16). For each row $`i`$, component $`j`$, and multipole $`\ell`$, it computes on the reversed grid $`y_q = (\ell+1)/\chi_{N-1-q}`$

```math
F_{ij}(\ell, y) = \int\frac{d\chi}{\chi}\,f_{ij}(\chi)\,j^{(d)}_\ell(y\chi),
```

as the inverse FFT of the forward coefficients times the phase $`e^{-i\eta_m\ln(\chi_\mathrm{base}y_0)}`$ and the kernel

```math
g_\ell(z) = 2^{z}\,\frac{\Gamma\left(\frac{\ell+z}{2}\right)}{\Gamma\left(\frac{3+\ell-z}{2}\right)},\qquad z = \nu + i\eta_m,
```

for $`d = 0`$ (the $`g_\ell`$ of Fang et al. 2020a, Eq. 3.6), and its derivative forms $`-(z-1)\,2^{z-1}\Gamma(\frac{\ell+z-1}{2})/\Gamma(\frac{4+\ell-z}{2})`$ ($`d = 1`$) and $`(z-1)(z-2)\,2^{z-2}\Gamma(\frac{\ell+z-2}{2})/\Gamma(\frac{5+\ell-z}{2})`$ ($`d = 2`$, the $`j''_\ell`$ of the RSD term; Fang et al. 2020a, Eqs. 3.7–3.12); then $`F = \frac{\sqrt\pi}{4N}\,y^{-\nu}\times`$ the transform, read past the front guard band. $`\ln\Gamma`$ is the Lanczos approximation ($`g = 7`$, nine coefficients) with the reflection formula for $`\mathrm{Re}\,a \lt{} \frac12`$, computed for the block's first two multipoles only; the others follow from $`\Gamma(a+1) = a\,\Gamma(a)`$: $`g_\ell = g_{\ell-2}\,(\ell-2+z-d)/(\ell+1-z+d)`$. The phase is rotated by complex multiplication, recomputed exactly every 1024 steps. Rows flagged converged are skipped, inactive slots are zero-filled. The FFTW plans, kernel array, and per-thread buffers are static, rebuilt when the thread count, sizes, or block length grow.

### C_cl_tomo_core

The non-Limber $`C^{gg}_\ell`$ (auto spectra) on runs of integer multipoles, by the split of Fang et al. (2020a, Eq. 2.10 and the $`C^{gg}_\ell`$ form below it):

```math
C_\ell = \frac{2}{\pi}\int d\ln k\;k^3\,\frac{P_\mathrm{lin}(k, a_\mathrm{piv})}{D(a_\mathrm{piv})^2}\,F_\ell(k)^2 \;+\; C^\mathrm{Limber}_\ell(P_\delta) - C^\mathrm{Limber}_\ell(P_\mathrm{lin}),
```

```math
F_\ell(k) = \int d\ln\chi\left[f_D\,j_\ell(k\chi) + f_\mathrm{RSD}\,j''_\ell(k\chi)\right] + b_\mathrm{mag}\,\frac{\ell(\ell+1)}{k^2}\int d\ln\chi\,f_M\,j_\ell(k\chi),
```

with the radial kernels on a log grid of `Ntable.NL_Nchi` points in $`\chi`$ (in $`\mathrm{Mpc}`$) from $`z = 0.002`$ to $`z = 4`$:

```math
f_D = \chi\,n^i(z)\,D\,\frac{H}{H_0}\,b_1,\qquad f_\mathrm{RSD} = -\chi\,n^i(z)\,D\,\frac{H}{H_0}\,f,\qquad f_M = \frac{W_\mathrm{mag}}{\chi}\,\frac{D}{(c/H_0)^2},
```

nonzero only on the bin's Limber range [`amin_lens`, `amax_lens`] (including the magnification foreground, so that the FFTLog and Limber terms keep the same content), $`D, f`$ from [`growfac_all`](cosmo3D.c.md#growfac_all), $`n^i`$ from [`nz_lens_photoz`](redshift_spline.c.md#nz_lens_photoz). These are the $`S^g`$ of Fang et al. (2020a, Eq. 4.1). The magnification slot is dropped (and zeroed) when every $`|b_\mathrm{mag}| \lt{} 10^{-12}`$; RSD follows `include_RSD_GG` and is off under HOD. The pivot $`a_\mathrm{piv} = 1/(1+\bar z^i)`$ makes the separable growth exact at the bin's mean; the comment estimates the non-separability of CAMB's $`P_\mathrm{lin}`$ (massive neutrinos) at 0.7–1.6% for $`z = 0.3`$–1, which the Limber $`P_\delta`$ term carries. The developers' working notes (`references/fable_review_growth_factor.md`, "Non-Limber FKEM separable term") reviewed this choice. Both Limber terms come from one call of [`C_gg_tomo_limber_nl_lin_nointerp_ells`](#c_gg_tomo_limber_nl_lin_nointerp_ells). FFTLog settings: $`\nu = 1`$ (density, magnification) and 1.01 (RSD), window width 0.25, guard bands $`N_\mathrm{pad} = \lceil 200\,n_\chi/512\rceil`$ and $`\lceil 500\,n_\chi/512\rceil`$, scaled with the grid so that the band keeps its length in $`\ln\chi`$ (the comment reports a $`\chi^2`$ shift of +27 at accuracy boost 5 with a constant pad). After each run, a bin with $`|C_L/C^\mathrm{Limber}_L(P_\delta) - 1| \lt{}`$ `tol` at the run's last multipole $`L`$ is frozen. Returns the static table of Limber $`C_\ell(P_\delta)`$.

### C_cl_tomo

The non-Limber $`C^{gg}_\ell`$ for $`\ell = 0..`$`LMAX_NOLIMBER`$`-1`$ (blocks of 16, tolerance from the caller: 0.002 from `w_gg_tomo`); the multipoles of a frozen bin take the Limber values (the exact batch up to `limits.LMIN_tab`, [`C_gg_tomo_limber`](#c_gg_tomo_limber) above). Also called by `C_gg_tomo_cpp` of [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md), with tolerance 0.01, so the notebook value can differ from the data vector's (that page, Tests to run, 1).

### C_gg_tomo_ells

$`C^{gg}_\ell`$ at band centers for the Fourier-space data vector with non-Limber clustering: the Limber value at $`\ell`$ plus the non-Limber correction $`\Delta C = C^\mathrm{nonLimber} - C^\mathrm{Limber}`$ interpolated linearly between $`\lfloor\ell\rfloor`$ and $`\lfloor\ell\rfloor+1`$; only those integers are computed, with `tol = 0` (no early exit: The comment reports that the exit's truncation moved the roman_kl 3x2pt $`\chi^2`$ by 1.9). Band centers below 1 or at `LMAX_NOLIMBER`$`-1`$ and above keep the Limber value.

### C_gs_tomo_core

The non-Limber $`C^{gs}_\ell`$ for every lens–source pair on runs of integer multipoles (the split of Fang et al. 2020a, Sec. 4.2, Eq. 4.11):

```math
C_\ell = \frac{2}{\pi}\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}\int d\ln k\;k^3\,\frac{P_\mathrm{lin}(k,a_\mathrm{piv})}{D(a_\mathrm{piv})^2}\,F^\mathrm{lens}_\ell(k)\,\frac{1}{k^2}\int d\ln\chi\,f_\mathrm{src}\,j_\ell(k\chi) + C^\mathrm{Limber}_\ell(P_\delta) - C^\mathrm{Limber}_\ell(P_\mathrm{lin}),
```

with $`F^\mathrm{lens}`$ as in [`C_cl_tomo_core`](#c_cl_tomo_core) and the source kernel $`f_\mathrm{src} = (W_\kappa - W_\mathrm{source}C_1)\,D/[\chi\,(c/H_0)^2]`$ (lensing and NLA alignment together; $`C_1`$ carries $`1/D`$). The grid has the lens rows and then the source rows (slot 2 only); an activity mask skips the slots that are identically zero (RSD off, magnification off, source slots 0 and 1). $`P_\mathrm{lin}`$ and $`1/y^2`$ are tabulated once per (lens bin, $`\ell`$, $`y`$). $`C_\ell = 0`$ for $`\ell \lt{} 2`$. Convergence is tested per pair; a row is skipped once every pair using it is frozen. The header gives an example (lsst_y1, tolerance 0.01): Pairs with the lens in front freeze at $`\ell = 16`$ or $`32`$; same-bin pairs between 32 and 128; 8 of the 10 pairs with the source in front never freeze. Halo-model IA stops the program.

### C_gs_tomo

The non-Limber $`C^{gs}_\ell`$ for $`\ell = 0..`$`LMAX_NOLIMBER`$`-1`$ (tolerance 0.01 from `w_gammat_tomo`); the multipoles of a frozen pair take the Limber batch value below `limits.LMIN_tab` and the [`C_gs_tomo_limber`](#c_gs_tomo_limber) table from there on.

### C_gs_tomo_ells

$`C^{gs}_\ell`$ at band centers for the Fourier-space data vector: Limber at $`\ell`$ plus the non-Limber correction interpolated between the neighboring integers, `tol = 0` (as [`C_gg_tomo_ells`](#c_gg_tomo_ells)); band centers below 2 keep the Limber value.
