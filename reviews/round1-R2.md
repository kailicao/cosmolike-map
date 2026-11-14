# Pages cosmolike/baryons.c to cosmolike/tinker_emulator.h

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R2; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

## cosmolike/tinker_emulator.c

1. **How firmly the code supports "the fifth training column is $\sigma_8$" (suspected bug 2, question 2).** Checked with a short script on the static arrays. Firm: The fifth column of `emu_tinker_bias_cosmopars` and `emu_tinker_hmf_cosmopars` (the two arrays are identical) runs from 0.575 to 0.964, mean 0.806, so it is not $\ln(10^{10}A_s)\approx3$; the sixth runs from 61.7 to 74.8, so it is $H_0$ in km/s/Mpc, matching the public functions' `100.0*cosmology.h0`. Not firm: that the fifth is $\sigma_8$. The code never names $\sigma_8$, and the same range fits $\ln(10^{9}A_s)$ just as well ($A_s$ from $1.78$ to $2.62\times10^{-9}$, mean $2.24\times10^{-9}$). The code's own names differ: `predict_tinker_bias_parameters` and `predict_tinker_hmf_parameters` name their arguments `(…, n_s, H0, ln_10_10_A_s, N_eff)`, $H_0$ fifth, while the public functions and the training data put it sixth. **Fix:** Question 2 states the evidence and lists both candidates, with the argument-name difference; suspected bug 2's fix names neither as settled.
2. **Suspected bug 2's kind.** Its mechanism holds whatever the column is: With the fiducial $\ln(10^{10}A_s) = 3.04$ in that slot and every other parameter at the training mean, $\chi^2 = 4.9\times10^{4}$ (computed from the stored $C^{-1}$), so the public functions always return the plain fit `massfunc`/`B1`. But that is the fallback model the code is designed to return outside its range, not an altered number: The emulator is silently bypassed. **Fix:** Downgrade from (a) to (c), silent misbehavior.
3. **Suspected bug 1 verified** (line 664, `emulate_all(cosmo_emu, ystar, 0)` in the mass-function routine; `ystar` has six slots from `malloc`, type 0 writes four). Kept as (a).
4. **Added: The stored $C^{-1}$ does not fit the training sample.** `emu_tinker_inv_covariance_cosmosample` is not the inverse of the 40 training cosmologies' sample covariance (its diagonal is 4 to 5 times larger for five parameters, 12 times for the fifth), and 11 of the 40 training cosmologies have $\chi^2 > 45$ (only 28 below 40): The emulator, even once suspected bug 2 is fixed, would reject a quarter of its own training points. **Fix:** a new question.
5. **Suspected bugs 3 and 4 verified** (lines 467, 541; line 502). No change.
6. **Equations checked:** the kernel, the Gaussian-process mean, $f(\sigma)$, and its $B$ (Eq. 2 of arXiv:1804.05866 as the comment names it), the bias (Eq. 7 of arXiv:1907.13167), the blend weights, and the parameter assignments of the `predict_*` notes all match the code. No change.

Revised: question 2 rewritten with the evidence; question 5 added (the stored inverse covariance); suspected bug 2 downgraded to (c), its fix reworded.

## cosmolike/tinker_emulator.h

No findings: The sizes, cuts, and comments match `tinker_emulator.c` (lines 328–341); `*_nparam_redshift` is read nowhere, and no other file includes the header.

No change.

## cosmolike/halo.h

1. **Added (minor).** The table says `tinker_alpha`'s cache key reads `like.halo_model[0]`; it reads `[1]` too (`halo.c` lines 560–570, and its comment: "rebuilt when like.halo_model[0] or [1] … differ"). **Fix:** Add the cache key to the halo-bias row.

The macros, the defaults (`structs.c` lines 87–90), the `halo_cluster.c` checks (lines 419, 2008), and the declarations match the code.

Revised: the halo-bias row names `tinker_alpha`'s cache key.

## cosmolike/bias.h

No findings: The codes match `bias.h` lines 7–24.

No change.

## cosmolike/baryons.h

No findings beyond those on `baryons.c` below.

No change.

## cosmolike/redshift_spline.h

No findings: The declarations and the undeclared helpers (`zdistr_histo_n`, `pf_histo_n`, the static `nz_histogram_akima`) match the code.

No change.

## cosmolike/bias.c

The models of $b_1$ (the passive-evolution case included: $1+(b_i-1)D(z_\mathrm{mid})/D(z)$), the formulas of $b_2$, $b_{s^2}$, $b_3$, the callers (against `callgraph.json`), and question 5 (`generic_interface.cpp` line 1379) match the code.

1. **Suspected bug 1's kind.** The `ni = -1` read is real, but no call in the code passes $-1$ (grep of every `gb*(…, -1)`): latent, so fragile code rather than silent misbehavior. **Fix:** Downgrade from (c) to (d) and say that no caller passes $-1$ today.
2. **Unclear (minor).** `gbK` is the "higher-derivative bias coefficient" here and in `cosmo2D.c`'s comments, but `init_bias`'s comment calls slot 5 the "nonlocal bias". **Fix:** Mention the other name in the `gbK` note.

Revised: suspected bug 1 downgraded to (d) and reworded; the `gbK` note gives the other name.

## cosmolike/baryons.c

The table of scenarios (labels, dimensions), the readers of `bary` (`cosmo3D.c` lines 856, 952, 1131–1147, $k$ divided by `cosmology.coverH0`, `gsl_interp2d_eval_extrap_e`), the cache handling of the PCA code (`generic_interface.hpp` lines 1612–1631), and both suspected bugs (the `H5S_ALL` reads; the dataset-open failures that exit without `H5Fclose`; `log_fatal(gsl_strerror(status2))`) match the code. Question 1 (`init_baryons_contamination`) holds.

1. **Unclear.** Question 3 says $S$ grows "to 1.5–220" at $1500\ h/\mathrm{Mpc}$; checked with a script on the tables, that is the range at $z=0$ only (from 1.5 for `mb2` to 220 for `BAHAMAS_T76`); at higher snapshots the tables reach about 2,500 (`BAHAMAS_T80`). **Fix:** Say so.
2. **Unclear.** Question 6 says the `logkBins` arrays of each suite "are said to be identical"; they are (checked). **Fix:** State it.

Revised: questions 3 and 6 reworded.

## cosmolike/basics.c

The spline system (`spline_coeffs_uniform`, lines 1111–1148), `interpol2d`, and its suspected bug (lines 1598–1651: The $y$ extrapolations read `f[i + 1]` with no `i + 1 == nx` test; the comment says they "need x < bx"), the FFTLog kernel $U_\mu$ (lines 1736–1766: $2^{q+\mathrm{i}x}\,\Gamma(a_1)/\Gamma(a_2)$, `(int)(mu + 0.1)`), `fmin`/`fmax` and NaN, the log-spaced bins of `set_bin_average`, and the six functions without callers all match the code and `callgraph.json`.

1. **Corrected.** The callers' table lists `generic_interface.cpp` for `spline2d_upsample_uniform`, and `generic_interface.cpp` and `structs.c` for `set_bin_average`; those files name the functions only in comments (`generic_interface.cpp` lines 542, 1510; `structs.c` line 262). `callgraph.json` and `grep` give `cosmo2D_scuts.c` alone for the first and `cosmo2D.c`, `cosmo2D_cluster.c`, `cosmo2D_scuts.c` for the second. **Fix:** Correct both rows.

Revised: the two rows corrected.

## cosmolike/redshift_spline.c

Checked against the code: `zmax_source_photoz`, `zmax_lens_photoz` (lines 89–136), `amin_lens`, `amax_lens` (the `gbmag` branch returns the value of `amax_source`), the lens shift and stretch with $1/\sigma^i$ in `nz_lens_photoz`, `g_tomo` (lines 2264–2346: $P - \chi Q$, $x = 60(1+|h|)$, $a_\mathrm{max} = 0.999999$, the near-end cut of question 7), `g_cmb` ($z = 1090$), and the pair-index formula. Suspected bug 1 holds: `set_source_sample_size` and `set_lens_sample_size` (`generic_interface.cpp` lines 4052, 3850) set the bin counts without `Ntable.random`, and the sample setters redraw only `redshift.random_shear` / `random_clustering` (lines 4200, 3989), so `g_tomo`'s arrays keep the old row count. Question 6 (the pilot's `test_kmax`) holds.

1. **Added.** The comments of `cosmo2D.c` speak of per-bin source limits, while `amin_source` and `amax_source` are the same for every bin; this page says so, but does not point to `cosmo2D.c`, question 6. **Fix:** Link it from the `amin_source` note.
2. **Unclear.** The page calls the photo-z model that "of the notation's table (g)" and "the shift model of Fang et al. (2020a, §5.1.3)"; the table has the shift only, and the lens stretch is the code's own addition. **Fix:** Say so.

Revised: The `amin_source` note links `cosmo2D.c`, question 6; the photo-z sentence separates the shift (the papers') from the stretch (the code's).
