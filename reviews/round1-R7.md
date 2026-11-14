# Pages cosmolike/covariances/assembly_cov.c to cosmolike/covariances/notebook_bindings_cov.hpp

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R7; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

## cosmolike/covariances/non_gaussian_cov.c

**The two statements checked closely.** (1) The 2h(1+3) factor: Takada & Hu (2013, Eqs. 28–29) write $T_{13}=P(k_1)I_1^1(k_1)I_3^1(k_2,k_3,k_4)+3$ perm.; on $(\mathbf k,-\mathbf k,\mathbf q,-\mathbf q)$ the isolated leg $\mathbf k$ and $-\mathbf k$ give the same product $P_KI_1^1(K)I_3^1(K,Q,Q)$, and $\pm\mathbf q$ give $P_QI_1^1(Q)I_3^1(K,K,Q)$, so the sum is $2[\dots+\dots]$, which is what lines 425–449 compute (`vtwo` times `vleft13 + vright13`). That this is twice CosmoCov's `tri_2h_13_cov` is the comment's and the developers' working notes' statement (`references/covariance_didactic_review.md`; measured in `references/covariance_projection_measurements.md`); CosmoCov's code is not in the checkouts, so it cannot be confirmed here. (2) The response: Krause & Eifler (2017) source, Eq. A11 (matter) and A13 (multi-probe), has $\frac{68}{21}-\frac12\,d\ln(k^3P_\mathrm{lin})/d\ln k = \frac{73}{42}-\frac n2$; the code computes $(g-d\,n_X)P_\mathrm{2h}+I_2^1$ with $g,d$ passed in, and the core's Python passes $47/21$, $1/3$ on the slope of $P_\mathrm{2h}$ (`survey.py` line 360, `halo.py` line 268), i.e. $\frac{68}{21}-\frac13\,d\ln(k^3P_\mathrm{2h})/d\ln k$. The difference holds: coefficient $\frac13$ against $\frac12$, and $P_\mathrm{2h}$ against $P_\mathrm{lin}$. The table of terms, the response formula, the validity checks, and the callers (`callgraph.json`) match the code.

1. **Corrected: the equation number.** The page cites Krause & Eifler (2017, Eq. A11) for the form with $-[b_A+b_B]P_{AB}$; in the paper's source that is Eq. A13; Eq. A11 is the matter response without bias terms. **Fix:** Cite A11 for the matter response and A13 for the multi-probe one, and give $\frac{73}{42}-\frac n2$ there too.
2. **Added: what the developers' working notes measured, for question 1.** `references/covariance_projection_measurements.md` compares the old half-strength 1+3 with the four partitions (eigenvalues 0.888–1.130, a Phase-0 diagnostic, not production). **Fix:** Say that the factor follows from Takada & Hu's partitions, that CosmoCov's half cannot be checked in the checkouts, cite the measurement, and ask only about the Roman matrix and the earlier CosmoCov matrices.
3. **Corrected: Question 3 asks what the code answers.** `survey.py` (lines 350–361) and `halo.py` (lines 264–271) pass `fractional=True` with the nonlinear `covariance_power(linear=False)` as $P_\mathrm{target}$. **Fix:** State this; keep only the question whether it is the frozen default for Roman.
4. **Unclear: Question 2** calls Krause & Eifler's response "the original CosmoLike response", which the code does not show. **Fix:** "probably that of the earlier CosmoLike code".

Revised: the equation numbers corrected (A11, A13); questions 1 and 3 rewritten as above; question 2 cites both equations and marks the inference.

## cosmolike/covariances/halo_cov.c

Checked against the code: the validity checks (lines 238–289), the tail detection (edges $\ln 10^{-40+4e}$ within $10^{-12}$, lines 294–305), the tail rule (32 nodes for `nquad` $\le96$, else `nquad`/2, line 310), $\nu = 1.686/\sigma_\mathrm{cb}$ and the five weights (lines 429–455), the completion $1-E(0)$ (line 489), the developers' convergence table (`references/covariance_halo.md`), and the README's cutoff table (below $2.4\times10^{-7}$). The callers match `callgraph.json`.

1. **Unclear:** "the first twelve edges are $\ln(10^{-40+4e})$, …, to $10^{-12}$" reads as an upper edge of $10^{-12}$. **Fix:** "(within $10^{-12}$ in $\ln M$)".

Revised: the phrase reworded.

## cosmolike/covariances/halo_cov.h

No findings: the moment definition, roles, and units ($L^3$, $L^3$, $L^6$, $L^6$, $L^9$, consistent with $dn\,V^\mu$) match the header.

No change.

## cosmolike/covariances/non_gaussian_cov.h

No findings.

No change.

## cosmolike/covariances/fftlog_cov.c

Checked the mathematics independently: $M_\ell(s) = \sqrt\pi\,2^{s-2}\Gamma(\frac{\ell+s}2)/\Gamma(\frac{\ell+3-s}2)$ follows from the Mellin transform of $J_{\ell+1/2}$; the lensing ratio $M_\ell(s)/M_\ell(s-2) = (\ell+s-2)(\ell+3-s)$, the recurrence $M_{\ell+2}/M_\ell = (\ell+s)/(\ell+3-s)$, and the redshift-space factor $(s-1)(s-2)$ all hold, as do the expansion and the phase $(\chi_\mathrm{origin}k_\mathrm{origin})^{-i\eta_j}$ = `origin*k0` (lines 296–330, 440–475); the taper width `nfft/8` (line 245) and the reset every 64 frequencies (line 457).

1. **Unclear:** The developers' tests are described as "at $\ell$ = 2 to 111 for both kernels"; the notes list nine multipoles (2, 3, 17, 32, 33, 47, 96, 97, 111) and "both kernel choices", which does not say whether the redshift-space kernel is among them. **Fix:** Say "nine multipoles", and ask whether the $j_\ell''$ kernel is tested.

Revised: the sentence reworded; question 3 added.

## cosmolike/covariances/fftlog_cov.h

No findings ($k_0 = (\ell+1)/\chi_\mathrm{max}$, blocks of 1 to 16, `FFTLOG_RSD_COV` = 4 checked).

No change.

## cosmolike/covariances/nonlimber_cov.c

Checked: the transfers (lens: density, $\ell(\ell+1)$ times the spin input, minus the redshift-space input; source: $\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}$, lines 355–380), the grid (`padding` = $n_\chi-1$, FFT length $4(n_\chi-1)$, `extra` = $(n_\chi-1)/4$, lines 266–283), the model checks (lines 116–130), the correction on rows whose first field is a lens and the truncation of $\ell$ (lines 515–530, question 3), and the callers in `callgraph.json`.

No findings.

No change.

## cosmolike/covariances/nonlimber_cov.h

No findings.

No change.

## cosmolike/covariances/mask_cov.c

Checked: $8\pi^2\Delta x_b\sum_LC_L^WK_{b,L} = 2\pi\sum_L(2L+1)C_L^W\int_b\sin\theta P_L$, the full-sky limit $8\pi^2\Delta x_b$, the raw-mask guard ($10^{-8}$, line 136), the missing `if(!omp_in_parallel())` (line 169), and the developers' resolution table (`references/covariance_mask.md`).

No findings.

No change.

## cosmolike/covariances/mask_cov.h

No findings.

No change.

## cosmolike/covariances/ia_cov.c

Checked: the unconditional `get_FPT_IA` (line 144), which question 1 already asks about; the last-cell clamp (lines 192–202) and the same clamp in `cosmo2D.c` (lines 2694–2701); $g_I$, $ii_E$, $ii_B$, and the three pair cases (lines 295–352) term by term; the glossary candidate `FPTIA.tab` agrees with the page.

No findings.

No change.

## cosmolike/covariances/ia_cov.h

No findings.

No change.

## cosmolike/covariances/moments_cluster_cov.c

1. **Corrected: Question 1 asks what the code answers.** Both bindings check every input for finiteness and the weights for $\ge0$ before calling C (`cluster_interface_cov.cpp` lines 393–409, `cluster_wrapper_cov.cpp` lines 505–516). **Fix:** State it in Design ("only a direct C caller is unchecked") and drop the question.

Revised: Design states the bindings' checks; the question removed (question 2 renumbered 1).

## cosmolike/covariances/moments_cluster_cov.h

No findings ($J_{03}(K,K,Q)$ before $J_{03}(K,Q,Q)$, header line 19).

No change.

## cosmolike/covariances/counts_cluster_cov.c

1. **Corrected: "`counts_cluster.py` (in `cosmolike_notebook_utils/covariance/`, not in the checkouts)".** The file is tracked in the core checkout (`git ls-files`); it is only not mapped on this site. Its `count_statistics` calls `interface.covariance_counts_shell`. **Fix:** "in the core's `cosmolike_notebook_utils/covariance/`, which this site does not map", naming `count_statistics`.

Revised: as proposed.

## cosmolike/covariances/counts_cluster_cov.h

No findings.

No change.

## cosmolike/covariances/halo_cluster_cov.c

Checked: the fixed-mode factor and its scalings (lines 162–173) against `cosmolike/halo.c` (lines 466–468).

No findings.

No change.

## cosmolike/covariances/halo_cluster_cov.h

No findings.

No change.

## cosmolike/covariances/nonlimber_cluster_cov.c

Checked: $q_c$ and $b_c$ (lines 75–90), the Kaiser inputs (`W_gal` for lenses, $q_c$ for clusters, lines 195–213), the zero source–source rows (lines 225–235), the model checks (lines 136–160).

No findings.

No change.

## cosmolike/covariances/nonlimber_cluster_cov.h

No findings.

No change.

## cosmolike/covariances/assembly_cov.c

Checked: the B-mode sign (lines 152–212), the connected measure $\Delta\chi/(\Omega_\mathrm s f_K^6)$ (line 298), and the units (dimensionless result from $L^{-4}\,L^9\,L^{-5}$), the benchmark sizes of question 4 (`references/covariance_interface_rollout.md`, line 62), the callers in `callgraph.json`.

1. **Corrected: `cosmolike_notebook_utils/covariance/` "(not in the checkouts)".** It is in the core checkout, not mapped on the site. **Fix:** Say so.

Revised: as proposed.

## cosmolike/covariances/assembly_cov.h

No findings.

No change.

## cosmolike/covariances/cluster_interface_cov.cpp

Checked: the eleven Python names against the `m.def` calls; suspected bug 1 (the comment at line 52) and suspected bug 2 (the readers report `covariance_cluster_halo_samples`, lines 657–691) hold.

1. **Corrected: `counts_cluster.py` and `forecast_cluster.py` "not in the checkouts".** Both are in the core checkout. **Fix:** "in the core's `cosmolike_notebook_utils/covariance/`, which this site does not map".

Revised: as proposed.

## cosmolike/covariances/cluster_wrapper_cov.cpp

1. **Corrected: Question 1 asks what the code answers.** [[cosmolike/covariances/nonlimber_cluster_cov.c#cluster_nonlimber_cov|`cluster_nonlimber_cov`]] stops unless the cosmology is flat with $\Omega_\nu = 0$ and `cluster.magnification` is 0 (`nonlimber_cluster_cov.c` lines 136–152), so nothing passes silently. **Fix:** Say so in the `###` note and drop the question.
2. **Unclear: Question 2** asks whether the `nquad` list is the one `spectra_cov.c` supports; `radial_inputs_cov` checks the same list (spectra_cov.c lines 932–940). **Fix:** State that, and ask only whether the copy can be dropped.

Revised: question 1 removed, its answer in the note on `covariance_cluster_nonlimber_cpp`; question 2 (now 1) rewritten.

## cosmolike/covariances/cluster_wrapper_cov.hpp

1. **Added:** "the wrapper itself checks only that the samples and cosmology tables exist" leaves the other requirements unchecked in appearance; the C routine checks them. **Fix:** Say so, linking `cluster_nonlimber_cov`.

Revised: as proposed.

## cosmolike/covariances/components_interface_cov.cpp

Checked: the sixteen Python names against the `m.def` calls; suspected bugs 1 (line 1040) and 2; the background variance against `ssc_cov.c` (lines 44–58).

1. **Corrected: the survey assembly "not in the checkouts".** **Fix:** as on the other pages.
2. **Unclear: Question 2** suggests the binding alone requires $P_\mathrm{halo}>0$ in absolute mode; `halo_response_cov` has the same unconditional check (non_gaussian_cov.c lines 113–121). **Fix:** Say so, and ask whether the check is wanted in absolute mode.
3. **Added:** The halo-response line compares with Krause & Eifler (2017, Eq. A11) without the link to the question asked about it. **Fix:** Link [[cosmolike/covariances/non_gaussian_cov.c]], question 2.

Revised: as proposed.

## cosmolike/covariances/components_wrapper_cov.cpp

1. **Unclear: Question 1** asks whether the RSD restriction is "still needed", citing the README's optional Kaiser term; in the code the galaxy path, `apply_nonlimber_cov` → `nonlimber_spectra_cov`, passes no RSD rows, so the restriction is needed as the code stands. **Fix:** State the reason and ask whether a galaxy correction with RSD is planned, noting that `include_rsd` defaults to true.

Revised: question 1 rewritten.

## cosmolike/covariances/covariance_wrapper_cov.cpp

No findings (question 1 covers shear noise).

No change.

## cosmolike/covariances/covariance_wrapper_cov.hpp

No findings.

No change.

## cosmolike/covariances/matrix_interface_cov.cpp

Checked: Suspected bug 1 (line 130) holds; the three Python names.

No findings.

No change.

## cosmolike/covariances/generic_interface_cov.cpp

Checked: the defaults (lines 99–108) and `has_covariance` in the Roman `interface.cpp` (lines 53–57).

No findings.

No change.

## cosmolike/covariances/generic_interface_cov.hpp

No findings.

No change.

## cosmolike/covariances/generic_interface_cluster_cov.cpp

Checked: "The four notebook bindings below" (line 20) against five registrations.

No findings.

No change.

## cosmolike/covariances/generic_interface_cluster_cov.hpp

No findings.

No change.

## cosmolike/covariances/notebook_bindings_cov.hpp

Checked: suspected bug 1 ("raises ValueError", line 26, against `std::exit(1)`, line 58).

No findings.

No change.

## Notes on other pages

- The "Notes on other pages" sections of the finished files (R1–R5) name none of these pages.
- `cosmolike_notebook_utils/covariance/` is tracked in the core checkout at 3ab49b0; four pages of this group said it was "not in the checkouts". Other pages that say so of that folder should say "not mapped on this site" (none found outside this group by `grep`).
