## Explanation

**Purpose.** This file completes the Gaussian covariance's Limber spectra for the TATT intrinsic-alignment model (tidal alignment and tidal torquing; Blazek et al., arXiv:1708.09247, as the comment cites). The NLA part (GG, GI+IG, and II through the signed source window) is already in the E spectra built by [cosmolike/covariances/spectra_cov.c](spectra_cov.c.md); this file adds only the higher-order pieces, for every source–source and lens–source pair, crossed pairs included, and the B-mode spectra of the source pairs. It reads the core's FAST-PT tables, with their normalization and growth convention, as [cosmolike/cosmo2D.c](../cosmo2D.c.md) does for the data vector (the covariance README, "Intrinsic shapes in Gaussian covariance").

**How it fits.**
- **Inputs:** the radial snapshot [`radial_cov`](spectra_cov.h.md#radial_cov) (lens windows, the source density window `window[0]`, the lensing window `window[1]`, $`f_K`$, and the $`d\chi`$ weights) and the E spectra on the same multipoles; the one-loop table `FPTIA.tab` (filled by [`get_FPT_IA`](../pt_cfastpt.c.md#get_fpt_ia)), `FPTIA.krange`, and `FPTIA.N`; the amplitudes of [cosmolike/IA.c](../IA.c.md) ([`IA_A1_Z1`](../IA.c.md#ia_a1_z1), [`IA_A2_Z1`](../IA.c.md#ia_a2_z1), [`IA_BTA_Z1`](../IA.c.md#ia_bta_z1)); $`D(a)`$ from [`growfac`](../cosmo3D.c.md#growfac); `nuisance.IA_MODEL`, which must be `IA_MODEL_TATT`.
- **Who calls it:** the spectrum builders of both interfaces, [`covariance_limber_spectra`](production_interface_cov.cpp.md#cosmolike_interfacecovariance_limber_spectra) and [`covariance_limber_spectra_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_limber_spectra_cpp), when `include_ia` is set with TATT (both reject TATT with RSD).
- **Output:** `ee` corrected in place and `bb` overwritten, `[npair][nell]`; `bb` is zero for every pair with a lens. Both go to the Gaussian assembly ([`gaussian_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L57-L258)), which applies the B signs.

**The model.** With the core's amplitudes $`C_1 = A_1(z)\,\Omega_\mathrm m\,c_1\rho_\mathrm{crit}/D`$, $`C_2 = A_2(z)\,\Omega_\mathrm m\,c_1\rho_\mathrm{crit}/D^2`$, and $`b_\mathrm{TA}`$, the intrinsic shape field is
```math
I = -\big[C_1\,s + C_1 b_\mathrm{TA}\,(\delta s) - 5\,C_2\,(ss)\big],
```
with $`s`$ the tidal field, $`(\delta s)`$ the density-weighted tidal field, and $`(ss)`$ the trace-free quadratic tidal field; $`C_2`$ omits the factor 5 of Blazek et al., which the code writes explicitly (25 where two quadratic fields meet). The ten FAST-PT rows, at $`z = 0`$ in $`(c/H_0)^3`$, scaled by $`D^4`$ (each one-loop term holds two linear powers): 0/1 $`(ss)`$ auto, E/B; 2+3 $`\delta\times(\delta s)`$, E; 4/5 $`(\delta s)`$ auto, E/B; 6+7 $`\delta\times(ss)`$, E; 8/9 $`(\delta s)\times(ss)`$, E/B. The E part of the linear tidal field is proportional to $`\delta`$, so rows 2+3 and 6+7 also give the $`s\times(\delta s)`$ and $`s\times(ss)`$ terms.

**The method.** At each radial node (shell) and each $`\ell`$, the ten rows are interpolated linearly in $`\ln k`$ at $`k = (\ell+\tfrac12)/f_K`$, and are zero outside the table's support (the NLA matter power stays). With $`g_I = C_1 b_\mathrm{TA}\,P_{2+3} - 5C_2\,P_{6+7}`$ (the $`\delta`$–$`I`$ power beyond NLA, without its minus sign), the spin factor of one source leg $`\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}/(\ell+\tfrac12)^2`$, and $`W_g = W_\delta + \frac{\ell(\ell+1)}{(\ell+1/2)^2}\,b_\mathrm{mag}W_\mathrm{mag}`$ for a lens, each shell adds, times $`\Delta\chi/f_K^2`$:

| Pair | $`\Delta C^{EE}`$ | $`\Delta C^{BB}`$ |
| --- | --- | --- |
| lens $`g`$, source 2 | $`-\mathrm{spin}\;W_g\,n_2\,g_{I,2}`$ | 0 |
| source 1, source 2 | $`\mathrm{spin}^2\,\big(-n_1W_{\kappa,2}\,g_{I,1} - n_2W_{\kappa,1}\,g_{I,2} + n_1n_2\,ii_E\big)`$ | $`\mathrm{spin}^2\,n_1n_2\,ii_B`$ |
| lens, lens | 0 | 0 |

where $`n`$ is a source's density window and
```math
ii_E = C_{1,1}C_{1,2}\big[b_1b_2P_4 + (b_1+b_2)P_{2+3}\big] - 5(C_{1,1}C_{2,2}+C_{1,2}C_{2,1})P_{6+7} - 5(C_{1,1}b_1C_{2,2}+C_{1,2}b_2C_{2,1})P_8 + 25\,C_{2,1}C_{2,2}P_0,
```
```math
ii_B = C_{1,1}C_{1,2}b_1b_2P_5 - 5(C_{1,1}b_1C_{2,2}+C_{1,2}b_2C_{2,1})P_9 + 25\,C_{2,1}C_{2,2}P_1
```
($`b_1`$, $`b_2`$ here the $`b_\mathrm{TA}`$ of the two sources, not galaxy biases). $`ii_E`$ leaves out $`C_{1,1}C_{1,2}P`$, already in the NLA input; $`ii_B`$ has no linear term, since the linear tidal field has no B mode. Parity forbids gB and EB.

**Design.** `get_FPT_IA` runs once, serially, before the parallel loops, because FAST-PT holds persistent state (FFTW plans); it recomputes the table only when the cosmology or settings changed. Stage 1 (parallel over nodes) stores the amplitudes `amplitude[3][source][node]` and the interpolated rows `loop[nell][node][10]`; stage 2 (parallel over $`\ell`$ and pairs) sums each pair's E and B in the two lanes of one SIMD register, in increasing node order, so the result does not depend on the thread count. The developers' working notes, `references/covariance_nonlimber_ia_plan.md` ("Gaussian TATT component"), record agreement with the data-vector projection at $`3.4\times10^{-5}`$ (E) and $`9.7\times10^{-5}`$ (B) of each pair's peak, and that NLA is recovered bitwise when $`A_2 = b_\mathrm{TA} = 0`$.

## Questions for the experts

1. **The $`\ell`$ range.** The spin factor vanishes at $`\ell = 1`$ and the comment allows $`\ell\ge1`$; the Gaussian assembly starts at $`\ell\ge2`$. Is $`\ell = 1`$ ever requested? **Our reading (Nov 6, 2026, from the papers and code):** No, in the survey assembly: `cosmolike_notebook_utils/covariance/survey.py` builds $`\ell`$ from 2 ([line 537](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/survey.py#L537)).

## Tests to run

1. **The FAST-PT table from Python.** With a table installed from Python (`IA_code = 1`), compute the data vector before and after a covariance call, and compare the C and Python tables; the data vector should not change, and the tables should agree to 0.1%. **Run in part (Dec 3, 2026), with the C:** With the translation's own tables installed in Python FAST-PT's units, `IA_code` 1 and 0 differ by up to 0.12 error bars on DC1's real-space vector (TATT; 0.094 with one-loop bias), because the C reads an installed table as $`N`$ steps from kmin to kmax while cocoa_roman_real passes the last node as kmax (see [roman_real/likelihood/_cosmolike_prototype_base.py](../../roman_real/likelihood/_cosmolike_prototype_base.py.md)); with kmax one step beyond the last node, they agree to $`4\times10^{-13}`$ (bias) and $`1.6\times10^{-5}`$ (IA) of an error bar. The covariance call between two vectors was not run.
2. **The last cell of the table.** Read the last sample instead of the penultimate for $`\ln k`$ beyond it, here and in [cosmolike/cosmo2D.c](../cosmo2D.c.md); the IA spectra should change by less than 0.01%. **Run (Dec 3, 2026), with pycosmolike's translation:** Under TATT on DC1's real-space setup, reading the last sample in the table's last cell in [cosmolike/cosmo2D.c](../cosmo2D.c.md) leaves the vector and the shear spectra the same bytes; the branch is reached in 2 of about 200,000 reads. The read here was changed too but not run, since DC1's covariance has no TATT terms.
