# Pages cosmolike/halo.c to cosmolike/pt_cfastpt.h

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R4; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

## cosmolike/halo.c

Checked against the code: the HOD ($N_c$ with `erf` and no $\sqrt2$, $N_s=N_c[(M-M_0)/M_1]^\alpha$, `HOD_fc`), the weights and the 2-halo terms of `p_gm` and `p_gg` (lines 3036–3049, 3225, 3568–3569, 3667), the Tinker 2010 bias literals and shape scalings (lines 291–294, 466–469), the concentrations (lines 794, 801), the IA constants (lines 3808–3818) and the floor radius $r_e=\max(r_\mathrm{floor},r_\Delta\sqrt{|a_\mathrm{1h}|/0.3})$ (line 5109), the Cooray & Sheth Eq. 81 citation, both suspected bugs, and questions 8 (the comment "One parallel region per bin", line 2769, against the `collapse(2)` loop at line 2989; the glossary's `*_work`, `int_for_*`, `int_*` at lines 163–165). The equations tied to Krause & Eifler (2017) match the paper (Eqs. 12, 22–24, A9–A10). The Tinker scalings at lines 466–468, clamped at $a\ge0.25$, agree with this page (`fnu_shape` unclamped, `fnu_params_at` clamps).

1. **Format: a paper cited by an abbreviation.** The page defines "F21" and cites "F21 Eq. 20", "F21 Eqs. B1–B2", and "F21's floor", against the convention (Settled by the pilot: never an abbreviation, even where the code's comments use one). **Fix:** "Fortuna et al. (2021)" throughout, the equation numbers marked as the code's citations.

Revised: "F21" replaced by Fortuna et al. (2021) in the four places, the equation numbers given as the code's comment cites them.

## cfastpt/cfastpt.c

**The suspected (a) bug, verified independently.** `J_abl` (lines 1203–1219): `out` is the output of `fftw_execute_dft_r2c` with a plan from `fftw_plan_dft_r2c_1d(N, …)` (line 1099), so `out[m]` is the coefficient of frequency $m$, $m=0\dots N/2$, with the Nyquist frequency at `halfN`. The weights are `s_abl_c_win[i]` $=W(i/N_\mathrm{cut})$, $W(t)=t-\sin(2\pi t)/(2\pi)$ (lines 1069–1073): $W(0)=0$, $W(1)=1$. The first loop, `out[halfN - Ncut + i] *= c_win[i]`, gives weight 0 to mode `halfN - Ncut` and 1 to the Nyquist mode; the second, `out[i] *= c_win[Ncut - i]`, gives 1 to mode 0 and 0 to mode `Ncut`. At the default grid (`halfN` = 1280, `Ncut` = 832) the product of the two is 1.00 at $m=0$, 0.92 at $m=200$, 0.76 at $m=300$, below 0.005 from $m=448$ to $m=832$, 0.80 at $m=1000$, and 1.00 at the Nyquist mode. `J_abJ1J2Jk` (lines 533–535, 552–554) applies `fft_tmp[halfN-i] *= s_c_win[i]`: 0 at Nyquist, 1 at `halfN - Ncut`, modes below untouched, as both comments say. The suspected bug holds as (a).

1. **Corrected: an outside source in suspected bug 1.** It cites "FAST-PT's window, which tapers only the highest $|m|$"; FAST-PT's code is not in the checkouts, so the page may not state it. The suspicion rests on the code's own comment and on `J_abJ1J2Jk`. **Fix:** Drop the FAST-PT clause; add the verification above (the FFT output's order, the weights at each end, the resulting profile), and correct the lines (1212–1219, not 1214–1221).
2. **Unclear: Question 2** asks about the reversed window, while suspected bug 1 already describes it. **Fix:** Keep only the question whether the developers' comparisons (`references/project_test_transfer.md`) cover the bias spectra, which would show the suspected bug's size.
3. Checked and correct: suspected bugs 2–4 (the rounding $2550\to2560$ at the default 550 internal points with `N_pad` 750 and 250 extrapolation points each side; `s_abl_gm_count = 0` at line 1118 with frees only in the rebuild block, line 989; no check of `J` against `GM_J_MAX`), the FFT sizes of question 4 ($5101\to5103$, $5121\to5145$), questions 1, 5, 6, and 7, and the `J_abl` kernels and prefactor (lines 1380–1413).

Revised: suspected bug 1 rewritten with the verification and the right lines, the FAST-PT clause removed; question 2 narrowed.

## cfastpt/cfastpt.h

1. **Corrected: "Included by `pt_cfastpt.c`, the only caller."** `cosmolike/cosmo2D.c` and `cosmolike/cosmo2D_scuts.c` also include it and use nothing from it. **Fix:** Say so; `pt_cfastpt.c` stays the only caller.

Revised: the two other includers named.

## cfastpt/utils_cfastpt.h

1. **Added:** `cfastpt/cfastpt.c` and `cfastpt/utils_complex_cfastpt.c` include the header without using `J_table`. **Fix:** one sentence.

Revised: the two includers named.

## cfastpt/utils_complex_cfastpt.c

No findings. Checked: the Lanczos formula (with $z$ shifted by one), the canceled $\tfrac12\ln2\pi$, $f_z$ through `g_m_vals(0.5, z - 0.5, …)`, the edge $\mathrm{Re}\,a=0.5$ of question 1 for the 13 bias terms (all with $\alpha+\beta=0$), the normalization of `fftconvolve_real`, and the `malloc` output of `get_FPT_IA` in question 4.

No change.

## cfastpt/utils_complex_cfastpt.h

No findings.

No change.

## cosmolike/IA.h

No findings (the six macros' values, the six declarations, `init_IA_fastpt` setting `nuisance.IA_MODEL` and `nuisance.IA`, `generic_interface.cpp` lines 1711, 1723).

No change.

## cosmolike/pt_cfastpt.c

Checked: the callers against `callgraph.json` and the warm-up conditions in `cosmo2D.c`; the 13 bias coefficients and the row map (lines 153–165); `sigma4`; the prefactors $2/(896\pi^2)$ and $4/(2\pi^2)$ and $f(1)$ of the two direct convolutions (lines 985–1105); the regridding of rows 6–7 and 10–11.

1. **Added: a call.** The calls omit `fdiff2` of [[cosmolike/basics.h]], which compares the cache stamps (lines 171, 206–207, 233). **Fix:** Add it.

Revised: `fdiff2` added to "What it calls".

## cosmolike/pt_cfastpt.h

No findings (800 samples; $\ln(10^{-5}\,c/H_0)=-3.507$; the sign changes from sample 606; the includers of question 3).

No change.

## Notes on other pages

None.
