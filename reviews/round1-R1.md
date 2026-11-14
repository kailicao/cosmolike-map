# Pages roman_real/interface/interface.cpp to cosmolike/basics.h

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R1; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

## roman_real/interface/interface.cpp

1. **Corrected.** The table of scale-cut derivatives gives `rf_C_ss_tomo_limber` as $\int_{-\infty}^{\ln k}\lvert d\ln C/d\ln k'\rvert\,d\ln k'$ and `rf_xi_tomo_limber` as "the same integral". The engines divide by the integral over the whole tabulated range: `RF_C_ss_tomo_limber_work` (`cosmo2D_scuts.c`, lines 1242–1313) stores `num/dden` with `dden = cum[nlnk-1]`, and `RF_xi_tomo_limber_work` (line 2366 on) likewise; the banner of `cosmo2D_scuts_wrapper.cpp` (lines 669–681) writes the ratio. Fix: Give the ratio as an equation, its $k$ range (`Ntable.dCX_dlnk_k`, $10^{-5}$ to $10^{2}\,h/\mathrm{Mpc}$, `structs.c` lines 292–293), and say that RF runs from 0 to 1.
2. **Added.** The bindings' docstrings say "int from -infty to k of |dlnX_dlnk|", without the normalization, and `rf_xi_tomo_limber`'s says "(fourier - limber)" for a real-space quantity (lines 728, 740, 768, 780). Fix: Add both to question 1 (docstrings that differ from what the functions return).
3. **Added.** The docstring of `bgal` (line 847) says "HOD bias-weighted integral"; `bgal_cpp` (`halo_wrapper.cpp`, lines 458–479) returns the number-weighted mean galaxy bias, a table in $(\text{bin}, a)$ read from `hod_.tab[1]` (`halo.c`, `bgal`). Fix: Add to question 1.
4. **Format.** The notebook wrappers are named in backticks, while their page exists. Fix: Link [[roman_real/interface/cosmolike_roman_real_notebook_wrappers.py]].
5. Checked and holding: 91 Python names in 102 `m.def` calls ("about 90"); the default `lmax = 75000` (line 67); the 2115 rows ($15\times(72+61+8)$, also in `covariance/README.md` and `roman_real_covariance.py`); `main` (lines 1066–1070); the unfinished sentence of `set_omp_threads` (line 319). The defaults of `init_fpt_internal_boost` and the Limber flags (`init_ntable_nm_internal`) are already questions 2–4.

Revised: findings 1–4 applied (the RF equation added before the halo-model paragraph, the table rows point to it; question 1 extended; the link added).

## roman_real/interface/cosmolike_roman_real_interface.py

1. **Unclear.** "The stub can only fail usefully" says the opposite of what is meant (it cannot succeed where it is needed). Fix: "The stub cannot succeed where it would be needed: Without the `.so` the loader has nothing to load, …".
2. **Format.** "the notebook wrappers" unlinked. Fix: Link their page.
3. Checked and holding: every importer named (`grep` of `import cosmolike_roman_real_interface`); the `imp` and `pkg_resources` imports.

Revised: findings 1–2 applied.

## roman_real/likelihood/cosmic_shear.py

1. **Added.** The comparison with `combo_3x2pt.yaml` leaves out that `cosmic_shear.yaml` has none of the galaxy-probe options (`adopt_limber_gs`, `adopt_limber_gg`, `include_HOD_GX`, `include_halo_IA`, `bias_model`) and that `speed` is 3 against 1. Fix: Add them.
2. **Added.** Not only `combo_3x2pt.yaml` points `filename_baryon_pca` to `./projects/desy1xplanck/chains/pca.txt`: Three files do (`cosmic_shear.yaml` line 51, `combo_3x2pt.yaml` line 63, `combo_xi_ggl.yaml` line 56), two point to `roman_real` (`combo_2x2pt.yaml`, `combo_xi_gg.yaml`). Fix: a question 2 here, with the five files, linking `_cosmolike_prototype_base.py` question 6.
3. Checked and holding: The mask zeroes the disabled probes' blocks (`generic_interface.hpp`, lines 918–921 and 1709–1730).

Revised: findings 1–2 applied.

## roman_real/likelihood/combo_3x2pt.py

1. **Added.** The other project's `filename_baryon_pca` (line 63 of `combo_3x2pt.yaml`). Fix: one sentence linking `cosmic_shear.py` question 2.
2. Checked and holding: the yaml options named (dataset, IA model and evolution, Limber flags, `ggl_exclude`, `bias_model`, parameter blocks) and the benchmark (the developers' working notes, `SKILL.md` line 588, `references/patterns.md` line 4).

Revised: finding 1 applied.

## roman_real/covariance/compute_covariance.py

1. **Corrected.** "with three project pieces:" is followed by four arguments (`interface`, `survey`, `default_space`, `joint`). Fix: "with four arguments:".
2. **Unclear.** Step 3 reads as if the imports also happened only when run as a script; only the call to `run_covariance` sits under `if __name__ == "__main__"`. Fix: Reword.

Revised: findings 1–2 applied.

## roman_real/covariance/roman_real_covariance.py

1. **Unclear.** "`data/example1.nz` (one column per bin …)": The file has a $z$ column and then 8 bin columns (9 in all). Fix: Say so.
2. **Added.** Question 1 asks whether the shared lens and source file is a placeholder; the likelihood's own `data/example1.dataset` names the same file for both (`nz_lens_file`, `nz_source_file`, lines 4–5), which the question should say. Fix: Add it.
3. Checked and holding: the cosmology, survey, and layout values; 141 and 105 two-point functions ($72+61+8$, $36+61+8$); the $a$ panels.

Revised: findings 1–2 applied.

## cosmolike/structs.h

1. **Corrected.** Question 3 asks whether slot 5 of `like.galaxy_bias_model` is read; `bias.c` reads it (`switch(like.galaxy_bias_model[5])`, line 195). Fix: State that, and ask only whether the field's comment should list bK; name the six slots in the `likepara` note.
2. **Unclear.** Question 1 says `like.Rmin_bias` "is read by `redshift_spline.c`"; its only reader is `test_kmax`, which nothing calls (callgraph), and with the 0 it keeps $k_\mathrm{max} = 2\pi/R_\mathrm{min}$ is infinite. Fix: Say so.
3. Checked and holding: 11 typedefs and 12 globals (lines 570–592); the fields never set or never read (`grep` over the core); the slot macros; the `N_M` comment (lines 90–95); `pdeltaparams.runmode` "Halofit". `survey.area_conversion_factor`: The `sur` note already says it.

Revised: findings 1–2 applied.

## cosmolike/structs.c

1. **Corrected (quotation).** The comment of `reset_Ntable_struct` is quoted as "multiples of 8 (cache line; OpenMP; AVX2)"; it reads "Multiples of 8 (cache line; OpenMP Core usually set to 4/8; AVX2)" (line 253). Fix: Quote it exactly.
2. **Added.** Question 1 asks where 0.01389 comes from; the comment of `IA_A1_Z1Z2` (`IA.c`) names "the SuperCOSMOS normalization (Bridle & King 2007)". Fix: Add it; `IA.c` question 1 links here instead of repeating the question.
3. Suspected bug 1 **(d)** (the four tables dropped without `free`): holds. The setters free a non-NULL table before allocating (`generic_interface.cpp` lines 2589, 2687, 2900, 3169), so after the reset they allocate anew and the old blocks leak. Kept as (d).

Revised: findings 1–2 applied.

## cosmolike/radial_weights.c

1. **Corrected.** The magnification sentence calls $g_\mathrm{lens}^i$ "the magnification kernel $W^\mathrm{M}$ of Fang et al. (2020a, Eq. 2.6) without its $b_\mathrm{mag}/2$". With `g_lens` $=\int n\,(\chi'-\chi)/\chi'$ (`redshift_spline.c`, its comment), $W^\mathrm{M} = (b_\mathrm{mag}/2)\,g_\mathrm{lens}/\chi$: A factor $\chi$ differs. Derived: with $k = (\ell+1/2)/\chi$, Eq. 4.5's $\tilde\Delta^\mathrm{M} = b_\mathrm{mag}\,\ell(\ell+1)/(\ell+1/2)^2\,W_\mathrm{mag}$, the two factors the callers apply (`cosmo2D.c` line 5272). Fix: Write that relation.
2. **Added.** Callers: `cluster_nonlimber_cov` (`covariances/nonlimber_cluster_cov.c`) calls `W_gal` (callgraph). Fix: Add it.
3. **Added.** Question 3 on the hard-coded $\sigma_\mathrm{T}$: CODATA's $6.6525\times10^{-29}\,\mathrm{m}^2$ is $6.987\times10^{-74}\,\mathrm{Mpc}^2$, 0.4% below the code's 7.012 (the energy conversion agrees to 0.05%). Fix: Add to the question.
4. Checked: the RSD kernel against Fang et al. (2020a, Eq. 4.4): The callers pass $\ell+1/2$ (`cosmo2D.c` lines 4289–4302, `spectra_cov.c` line 1357), so the distances match the paper and the prefactors are taken at $\ell+1/2$ (question 1 holds). $W_\kappa$ is $q_\kappa$ of Krause & Eifler (2017, Eq. 7), $W_\mathrm{gal}$ their $q_{\delta_\mathrm{g}}$ (Eq. 5).

Revised: findings 1–3 applied.

## cosmolike/radial_weights.h

1. **Corrected.** Question 1 says the bin index is `nz` "in every function" and names only `W_gal` as differing; `W_k` and `W_y` take no bin, and the definitions of `W_source` and `W_RSD` also name it `ni`. Fix: Reword.

Revised: finding 1 applied.

## cosmolike/IA.c

1. **Corrected (detail).** Suspected bug 1 says the six luminosity-function parameters, $\beta$, and $\eta_\mathrm{high}$ are never set; under `IA_NLA_LF`, `set_nuisance_IA` sets none of `ia[0][0..9]`, the amplitude and $\eta$ included (`generic_interface.cpp` lines 3779–3816). Fix: Say so. Suspected bug 1 **(b)** holds (the program stops in `f_red_LF`); kept. Suspected bug 2 **(d)** (`M_abs`'s unlocked lazy table, lines 90–104) holds; kept.
2. **Unclear.** Question 5 ignores the code's own reason for the clamp ("the k+e table ends at z = 3, and beyond it there is no meaningful IA model either"). Fix: Quote it and ask whether to stop or warn instead.
3. **Format.** Question 1 repeats `structs.c` question 1. Fix: Link it.
4. Checked and holding: the amplitude table by `nuisance.IA` (`IA_NLA_LF` stops in `IA_A2_Z1Z2` and `IA_BTA_Z1Z2`, lines 411–415, 477–481), $C_1$ and $C_2$ with $1/D$ and $1/D^2$, the callers (callgraph).

Revised: findings 1–3 applied.

## cosmolike/covariances/gaussian_cov.c

No findings. Checked: the Wick covariance, the pair area (lines 446–494), and the noise table (lines 564–621) against the code; the auto-shear $4\sigma_\mathrm{comp}^4/N_\mathrm{ordered}$ (a short derivation agrees); callers (callgraph); the developers' working notes cited.

No change.

## cosmolike/covariances/gaussian_cov.h

No findings (the enum values and the `probe*nbin+bin` rows of `operators_cov.c` checked).

No change.

## cfastpt/utils_cfastpt.c

No findings. Checked: `coeff_B` (lines 236–290), the closed form of the 3-$j$ symbol, the 6-$j$ triads, and sum limits against Racah's formula, the repeated comment (lines 170–173), the only caller `get_FPT_IA`.

No change.

## cosmolike/basics.h

No findings. Checked: `fdiff` (line 395), the `interpol2d` extrapolation (comment and `basics.c`), the includes before the guard, the line references 182–207 and 488–503, the inline macros.

No change.

## Notes on other pages

- `roman_real/likelihood/_cosmolike_prototype_base.py`, question 6: Not only `combo_3x2pt.yaml` points `filename_baryon_pca` to `desy1xplanck`; `cosmic_shear.yaml` and `combo_xi_ggl.yaml` do too, and only `combo_2x2pt.yaml` and `combo_xi_gg.yaml` point to `roman_real`. The question should name the three files.
- `cosmolike/cosmo2D_scuts.c`: The two real-space RF engines divide `num/dden` without a guard (lines 2429 and 2546), while the Fourier-space ones return 0 when `fabs(dden) <= 1e-300` (lines 1304–1305, 1424), so a real-space point with zero total response gives NaN. Worth a question on that page.
