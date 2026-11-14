# Pages cosmolike/covariances/operators_cov.c to roman_real/likelihood/combo_xi_ggl.py

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R8; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

## roman_real/likelihood/_cosmolike_prototype_base.py

Checked against the code: the grids (lines 200–218), the requirements of the three paths (lines 471–585), the growth normalization (lines 685–689), the baryon-suppression loop (lines 718–748), the emulator path's point-mass branch (lines 1062–1065), and the size messages of question 8 (lines 1076–1128).

1. **Corrected: the kind of suspected bug 1, verified and changed from (a) to (b).** Suspected bug 1 holds in substance: `set_cosmo_related` does everything under `if not (self.use_emulator == 1)` (line 618; `ci.set_cosmology` at line 754 is inside it), so on path 1 no distance reaches CosmoLike, and `PointMass::get_pm` (`generic_interface.cpp` lines 5163–5167) calls `chi(a_lens)` before `g_tomo`. But the outcome is not a silently altered value: `initial_setup` calls `reset_cosmology_struct` (`structs.c` lines 117–118: `chi_nz = 0`, `chi = NULL`); in `chi_all` (`cosmo3D.c` lines 189–230) `piecewise_index` returns $-2$, `jc` becomes $-3$, and `cosmology.chi[0][jc]` dereferences a null pointer, a segmentation fault at the first sample with a nonzero point mass. The page said "probably … wrong values or a stop". **Fix:** kind (b), the mechanism stated; the fix names the existing `ci.set_distances` binding (`interface.cpp` line 322) with $\chi$ in $\mathrm{Mpc}/h$.
2. **Corrected (R1's "Notes on other pages"):** Question 6 says only `combo_3x2pt.yaml` points `filename_baryon_pca` to `desy1xplanck`. Three do (`cosmic_shear.yaml` line 51, `combo_xi_ggl.yaml` line 56, `combo_3x2pt.yaml` line 63); `combo_2x2pt.yaml` and `combo_xi_gg.yaml` point to `roman_real`. **Fix:** Name the three files.
3. **Corrected:** `get_requirements`' note says path 0 asks for "the same" as path 2 plus `omnuh2`; path 0 does not request `mnu` (only with `non_linear_emul = 1`, lines 571–576). **Fix:** Say so.
4. **Unclear:** Question 1 asks about "a `set_distances`-only branch" without saying the binding exists. **Fix:** Name `ci.set_distances`.

Revised: suspected bug 1 now (b), with the null-pointer mechanism and the fix through `ci.set_distances`; questions 1 and 6 and the `get_requirements` note corrected.

## cosmolike/covariances/spectra_cov.c

Checked against the code and Fang et al. (2020a) (`main.tex`, Sections 2 and 4, equations counted by section): `lensing_efficiency_cov` (lines 500–551: $A$, $B$, and the $n(z=0)$ stop), the windows of `fill_radial_cov` (lines 709–850), and `limber_spectra_cov` (lines 1190–1468: the factors $\ell(\ell+1)/(\ell+\frac12)^2$ and $\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}/(\ell+\frac12)^2$, the three power modes, the RSD shell $\chi(\ell+\frac32)/(\ell+\frac12)$, and its stop). The ties the batch derived hold: With $k=(\ell+\frac12)/\chi$ and $dk=(\ell+\frac12)d\chi/\chi^2$, Fang et al.'s Limber term $\frac{2}{2\ell+1}\int dk\,\tilde\Delta_A\tilde\Delta_BP$ (Eqs. 4.2, 4.11) is the code's sum; the source window is $\tilde\Delta^\gamma+\tilde\Delta^\mathrm{IA}$ (Eqs. 4.12–4.13) in $H_0/c$ units; the lens window is $\tilde\Delta^\mathrm D+\tilde\Delta^\mathrm M$ (Eqs. 4.3, 4.5), the magnification matching because their $W^\mathrm M$ (Eq. 2.6) carries $b_\mathrm{mag}/2$; the IA sign matches $A_\mathrm{IA}$ (Eq. 4.9), `IA_A1_Z1` being $+A_1\Omega_\mathrm mC_1\rho_\mathrm{cr}/D$ (`IA.c` lines 349–350).

1. **Corrected:** "This is … $W^\mathrm L$ of Fang et al. (2020a, Eq. 4.7)": Their $W^\mathrm L=\int dz'\,n(\chi'-\chi)/(\chi'\chi)$ has a further $1/\chi$, so $g=\chi W^\mathrm L$. **Fix:** Say so.
2. **Corrected:** The IA window is tied to "the NLA term of $\tilde\Delta^\mathrm{IA}$ (Eq. 4.9)": Eq. 4.9 is $A_\mathrm{IA}$, $\tilde\Delta^\mathrm{IA}$ is Eq. 4.13. **Unclear:** The page calls `IA_A1_Z1` "$C_1(z)$", the symbol Fang et al. use for the constant in $C_1\rho_\mathrm{cr}\simeq0.0134$. **Fix:** Write the window as $A_\mathrm{IA}n_\mathrm sH/H_0$ with $A_\mathrm{IA}$ minus `IA_A1_Z1`, in the table and in $W_\mathrm{source}$.
3. **Added:** the magnification check (the factor 3 against $\frac32 b_\mathrm{mag}$ through $W^\mathrm M$'s $b_\mathrm{mag}/2$), the density term (Eq. 4.3), and the conversion of the paper's $k$ integral into the code's $\chi$ sum; without them the reader cannot see why the windows "match". **Fix:** Add them.
4. **Added:** `limber_spectra_cov` passes $\ell+\frac12$ to `W_RSD` (line 1357, `W_RSD(ell_shift, a, a_shift, field)`), so the RSD prefactors use $\ell+\frac12$ where Fang et al. (Eq. 4.4) have $\ell$. **Fix:** Name Eq. 4.4 and link `radial_weights.c`, question 1.
5. **Corrected:** "the one covariance file that reads the core's global state": `nonlimber_cov.c` (lines 125–126, `cosmology.Omega_nu`, flatness), `ia_cov.c` (line 105, `nuisance.IA_MODEL`), and `halo_cov.c` (line 314, `cosmology.rho_crit`) read globals too. **Fix:** "the main reader", naming the others.
6. **Unclear:** question 5's title "Spectra above $\ell=1$ only", where the code accepts $\ell\ge1$. **Fix:** "from $\ell=1$".

Revised: items 1–6 applied in the Explanation and question 5.

## cosmolike/covariances/operators_cov.c

Checked: the Jacobi forms of the rotation matrices and the $d^\ell_{20}$ normalization (comment lines 89–91, against the standard Jacobi form of $d^\ell_{m'm}$), the panel count $\lceil\ell_\mathrm{max}\Delta\theta/128\rceil$ (line 219), the `nquad` list, the band weights; Fang et al. (2020a), Section 5, equations counted: 5.12–5.14 are $\overline{P^w_\ell}$, $\overline{P^{\gamma_t}_\ell}$, $\overline{G^+\pm G^-}$.

1. **Corrected (an equation tied to a paper):** The kernel is called "the bin-averaged weight $\overline{P^\Xi_\ell}$ of Fang et al. (2020a, Eqs. 5.12–5.14) written with rotation matrices". This holds for $w$ only. Fang et al.'s $\gamma_t$ weight is $\frac{2\ell+1}{4\pi\ell(\ell+1)}P^2_\ell=\frac{2\ell+1}{4\pi}\sqrt{\frac{(\ell-1)(\ell+2)}{\ell(\ell+1)}}d^\ell_{20}$, the core's convention that the page's next paragraph contrasts with this file's kernels (and likewise for $\xi_\pm$). **Fix:** Tie the kernel to Eq. 5.12 for $w$ only, and say that Eqs. 5.13–5.14 carry the core's factor.

Revised: the sentence replaced as proposed.

## cosmolike/covariances/operators_cov.h

No findings.

No change.

## cosmolike/covariances/perturbation_cov.c

Checked: $\langle F_2\rangle=6/7$ under the planar measure (against $17/21$ for $d\mu/2$), the two branches of $\bar F_3$ and their limits (lines 49–75), the $\frac{12}{7}$ and the multiplicities (lines 117–121), the Bernardeau et al. (2002) citation (line 33).

1. **Corrected (incomplete):** "On the diagonal $K=Q$, $G\to13P_K/14$." The comment (lines 110–111) gives this limit as $c\to0$ with $P_K=P_Q$; at other angles on the diagonal $G=\frac3{14}P_K-\frac57\mu P_K$ (from the page's own formula). **Fix:** State the limit's condition.

Revised: the limit's condition added, with the diagonal's general value.

## cosmolike/covariances/perturbation_cov.h

No findings.

No change.

## cosmolike/covariances/production_interface_cov.cpp

Checked: the defaults (lines 393–403, the alias at line 403), every check's `critical` message names `covariance_limber_spectra` (lines 102–214, so no helper here prints another function's name), the comment above the first check (line 102), and the non-Limber and TATT conditions.

No findings.

No change.

## cosmolike/covariances/production_interface_cov.hpp

Checked: the contract's "raise a Python exception" (lines 18–19), stated on the page and in suspected bug 1 of `production_interface_cov.cpp`.

No findings.

No change.

## cosmolike/covariances/python_components_cov.cpp

Checked: the nineteen registrations (sixteen components, three assemblers), the noise comment of question 1 (line 415), and the "observed-shear" docstring of question 2 (line 448); no comment here promises a Python exception.

No findings.

No change.

## cosmolike/covariances/spectra_cluster_cov.c

Checked: the shear factor (line 267), the size-only check (lines 122–128) behind question 1, the comment "Calls at this entry point are serial" (line 80) against the two parallel loops (lines 156, 233).

No findings.

No change.

## cosmolike/covariances/spectra_cluster_cov.h

No findings.

No change.

## cosmolike/covariances/spectra_cov.h

No findings.

No change.

## cosmolike/covariances/ssc_cov.c

Checked: the monopole check $C^W_0=\Omega_W^2/4\pi$ within $10^{-8}$ (lines 111–114), the weight $(2L+1)C^W_L/\Omega_W^2$ and the final division by $f_K^2$ (lines 191, 210–213).

No findings.

No change.

## cosmolike/covariances/ssc_cov.h

No findings.

No change.

## roman_real/interface/cosmolike_roman_real_notebook_wrappers.py

Checked: Suspected bug 1, kind (b), holds: `get_chi2` (lines 740–753) calls `_set_state` without `binning`, which keeps the last `init_binning` (lines 372–373), while the real-space wrappers pass it (lines 521, 657, 703, 837, 911); `IP::get_chi2` stops on a size mismatch (`generic_interface.cpp` line 4704). Question 1: `ci.set_cosmology` at lines 379–389 passes neither `omegab` nor `lnP_linear_cb`, the binding's defaults being 0 and empty (`interface.cpp`, `set_cosmology`). Question 3's numbers ($B^2=9.61$, integration accuracy 25, $\ell_\mathrm{max}\approx272000$) follow from lines 350–353 and `get_dv`'s call. Question 4's `kmax` defaults (7.5 at lines 717 and 1242, 10 elsewhere). `_CONFIG` (lines 153–170).

No findings.

No change.

## roman_real/likelihood/__init__.py

No findings (the file is empty, 0 bytes).

No change.

## roman_real/likelihood/combo_2x2pt.py

Checked against `combo_3x2pt.yaml` (a diff without comments): Only `use_emulator: 0` and `filename_baryon_pca` differ, as the page says; the inactive $\xi_\pm$ block is zeroed in the mask by `like.probe` (`generic_interface.hpp` lines 1709–1730).

No findings.

No change.

## roman_real/likelihood/combo_xi_gg.py

1. **Added link:** The different `filename_baryon_pca` is the subject of `_cosmolike_prototype_base.py` question 6. **Fix:** Link it.

Revised: the link added.

## roman_real/likelihood/combo_xi_ggl.py

1. **Corrected:** The page says `combo_xi_ggl.yaml` differs from `combo_3x2pt.yaml` in `filename_baryon_pca`, "which here points to the `roman_real` project". Both point to `./projects/desy1xplanck/chains/pca.txt` (`combo_xi_ggl.yaml` line 56, `combo_3x2pt.yaml` line 63); the other differences (`lmax`, the three options left out, `IA_code: 1`) hold. **Fix:** Remove it from the differences; say it points to `desy1xplanck` like `combo_3x2pt.yaml` and `cosmic_shear.yaml`, linking question 6.

Revised: as proposed.

## Notes on other pages

- `roman_real/likelihood/cosmic_shear.py` and `combo_3x2pt.py` (R1's pages): R1's correction holds (`filename_baryon_pca` of `cosmic_shear.yaml`, `combo_xi_ggl.yaml`, and `combo_3x2pt.yaml` points to `desy1xplanck`); `_cosmolike_prototype_base.py` question 6 now names the three files.
- `cosmolike/radial_weights.c`, question 1 (`W_RSD` at $\ell+\frac12$): `spectra_cov.c` now links it (line 1357 of the code passes `ell_shift`).
