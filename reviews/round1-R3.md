# Pages cosmolike/cosmo2D.c to cosmolike/cosmo3D.h

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R3; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

## cosmolike/cosmo2D.c

The page was checked by its claims, not read against the whole file: the callers and calls against `callgraph.json`, and by `grep` the line references (138–182, 835–856, 1545–1555, 2689–2696, 4271–4278, 5594–5604, 9012–9016, 9622–9628), the quadrature ladders (96/64/128 at level 0), `LMIN_tab` = 20, `LMAX_NOLIMBER` = 150, `a_min` at $z = 40$, the `N_ell` defaults (512, 192), the `include_RSD_*` switches, the FFTLog $z$ range (0.002 to 4), the gg tolerance 0.002, the $\sigma_4$ subtractions, the `C_cl_tomo_core` radial kernels, and the serial `Pdelta` warm-ups before the parallel regions. All hold. The page already points to `radial_weights.c` question 1 for `W_RSD` and notes the out-of-date gg remark of `SKILL.md`.

1. **Question 1 (two spin factors), the equation tied to a paper.** The page asks about the double application of the spin factors in $\xi_\pm$ without saying that the code follows Fang et al. (2020a) here: Eq. 5.5 has the same prefactor $(2\ell+1)/[2\pi\ell^2(\ell+1)^2]$ on $G^\pm_{\ell,2}$, and their $C^{ee}_\ell$ carries $\sqrt{(\ell+2)!/(\ell-2)!}/(\ell+\frac12)^2$ per leg (Eqs. 4.12, 5.2). Not a bug of kind (a) on the code's own evidence: The code reproduces the paper, and the comment flags it. **Fix:** Say so in the question, and ask whether the $G^\pm$ form of Stebbins (1996) expects a convergence-like spectrum.
2. **Suspected bug 1's priority (kind corrected).** Arrays sized by the bin counts but rebuilt only on `Ntable.random` are written past their ends when the bin count grows: memory corruption or a crash, kind (b), not (d) (fragile code). Checked in `generic_interface.cpp`: `set_source_sample_size`, `set_lens_sample_size`, and `init_ntomo_powerspectra` do not redraw `Ntable.random`; `initial_setup` resets it to 0 (`reset_Ntable_struct`) and the `init_ntable_*` setters redraw it, so a full re-initialization is safe and a bare sample-size change is not. `cosmo2D_scuts.c` has the same pattern and files it as (b). **Fix:** Make it (b), name the setters that do and do not redraw the tag, and link the scale-cut page.
3. **`C_cl_tomo`, added:** `C_gg_tomo_cpp` of `cosmo2D_wrapper.cpp` calls it with tolerance 0.01 (wrapper line 630), not the 0.002 of `w_gg_tomo`. **Fix:** Say so and point to that page's question 1.

Revised: Question 1 now ties the code to Fang et al. (2020a, Eqs. 4.12, 5.2, 5.5); suspected bug 1 is (b), with the setters that do and do not redraw `Ntable.random` and a link to `cosmo2D_scuts.c`; `C_cl_tomo` names the wrapper's tolerance.

## cosmolike/cosmo2D.h

1. **Unclear:** `cfftlog_config.nu` was called "the bias by which the input is divided"; the header's comment divides $f(x)$ by $x^\nu$. **Fix:** Say so.

Revised: the `nu` sentence.

## cosmolike/cosmo2D_scuts.c

Checked: the callers (only `cosmo2D_scuts_wrapper.cpp` from outside), the cache keys of every table (lines 416–2229), the $dC/d\ln k$ amplitudes against `cosmo2D.c` (lines 3176–3179 and 7433–7439: $\ell(\ell-1)(\ell+1)(\ell+2)/(\ell+\frac12)^4/f_K$ and $\ell(\ell+1)\sqrt{\cdot}/(\ell+\frac12)^4/f_K$), the $\xi_\pm$ sums of `legendre_sums_xipm`, the defaults of `Ntable.dCX_dlnk_*` (`structs.c` 291–294), and the three suspected bugs. Suspected bug 1 holds (the tables of lines 416, 631, 821, 1005, 1749, 2181 are sized by bin counts and rebuilt on `Ntable.random` only); suspected bug 2 holds (the comment at lines 2033–2037 states it); suspected bug 3 holds (lines 2428 and 2546 divide without the guard of lines 1304 and 1424). This file repeats the pattern of `cosmo2D.c` suspected bug 1, as suspected bug 1 here.

1. **Suspected bug 1, unsettled trigger.** The page said whether a new $n(z)$ bumps `Ntable.random` "is not visible in this file". `generic_interface.cpp` settles it: `set_source_sample_size` and `init_ntomo_powerspectra` do not. **Fix:** Name them, and link `cosmo2D.c` suspected bug 1.
2. **Question 4 (the absolute value), partly answered by the code.** The comment at lines 157–163 attributes the absolute value to Eq. 17 of arXiv:2011.06469 and says the denominator only makes its "fraction of the total" explicit. **Fix:** State the comment's attribution, and ask instead whether a cut at $\mathrm{RF} = \alpha$ still bounds the change of $X$ where the negative part is large.
3. **Question 6 repeats another page's question.** Whether a new baryon scenario bumps a cache key is `baryons.c` question 1. **Fix:** Link it.
4. **Unclear:** "the root-finding happens downstream, in Python": The comment says only "downstream of the cosmo2D_scuts_wrapper.cpp exports". **Fix:** Use the comment's wording.

Revised: Suspected bug 1 names the setters and links `cosmo2D.c`; question 4 states the comment's attribution and asks the remaining question; question 6 links `baryons.c`; the root-finding sentence follows the comment.

## cosmolike/cosmo2D_scuts.h

No findings: every declaration and its grouping checked against the header.

No change.

## cosmolike/cosmo3D.c

Checked: the callers of every definition against `callgraph.json`; `piecewise_index`, `chi_all` (the centered slopes and the `jc` shift), `dchi_dz`, `hoverh0`, `hoverh0v2`, `norm_growfac`, `f_growth`, `f_K` (thresholds $\pm10^{-6}$), `PkRatio_baryons` (GSL bilinear, `baryons.c` line 9720), `MG_Sigma`, `pdelta_dispatch` (lines 976–988; suspected bug 1, kind (c), holds), and in `sigma2_fields_build` the bias 0.8, $k$ from $10^{-7}$ to $10^{25}\,h/\mathrm{Mpc}$, the 16 spline-margin nodes, the taper above 0.75 of the frequencies, and the Mellin factor against the comment's derivation. Question 6 is real: `set_growth` checks sizes and NaN but not that the first redshift is 0.

1. **Unclear, a clash of symbols.** The page called the normalized growth factor "the $D(z)$ of the NLA amplitude (Fang et al. 2020a, Eq. 4.9) and the $G(z)$ of Eq. 2.9", while Fang et al. write $G(z)$ in both, and the code's `cosmology.G` is a different quantity, $D/a$ unnormalized. **Fix:** Say that the code's normalized $D$ is the paper's $G$, and that the table's $G$ is not.
2. **Added cross-file connection:** `covariances/spectra_cov.c` keeps a verbatim copy of `piecewise_index` and reads the `lnPL` layout directly. **Fix:** Say so in the `piecewise_index` note.

Revised: the growth paragraph and the `piecewise_index` note.

## cosmolike/cosmo3D.h

No findings: the declarations, the double declaration of `PkRatio_baryons`, the undefined `set_run_mode`, and the undeclared `norm_growfac_all` checked against the header and `callgraph.json`.

No change.

## Notes on other pages

- `cosmolike/generic_interface.cpp`: The growth table's sampling $k$ is unsettled by these pages; `cosmo3D.c` defers to the developers' working notes, `references/fable_review_growth_factor.md`, which recommends moving it from $5\times10^{-4}$ to $0.05/\mathrm{Mpc}$ in the Python side.

Added after the round, from R6's "Notes on other pages" (Nov 5, 2026): `cosmolike/cosmo3D.c`'s Growth paragraph now states the Roman likelihood's sampling wavenumber, 0.05/Mpc, and question 9 asks about the developers' note. Revised.
