## Explanation

**Purpose.** This file gives the redshift-dependent amplitudes of the intrinsic-alignment (IA) model: the amplitude $`C_1`$ of the linear (tidal alignment, NLA) term, the amplitude $`C_2`$ of the tidal-torquing term, and the density-weighting coefficient $`b_\mathrm{TA}`$ of the TATT model. It does not compute any power spectrum: The callers multiply these amplitudes into their Limber integrands, where the IA spectra themselves are the matter power spectrum (NLA) or the one-loop FAST-PT tables of `FPTIA` (TATT). The file also keeps an older luminosity-function model of the NLA amplitude (Joachimi et al. [2011](https://ui.adsabs.harvard.edu/abs/2011A%26A...527A..26J), with the parameters of Krause, Eifler & Blazek [2016](https://ui.adsabs.harvard.edu/abs/2016MNRAS.456..207K), as the comment at the top says), which no current setup reaches (suspected bug 1).

**How it fits.**
- **Inputs:** the scale factor $`a`$, the growth factor $`D(a)`$ passed by the caller (`growfac_a`, normalized to $`D(1) = 1`$), the bin indices, and the globals `nuisance.IA` (the redshift model, [cosmolike/IA.h](IA.h.md)), `nuisance.ia[row][column]`, `nuisance.oneplusz0_ia`, `nuisance.c1rhocrit_ia`, and `cosmology.Omega_m` ([cosmolike/structs.h](structs.h.md)). They are set by [`init_IA_fastpt`](generic_interface.cpp.md#cosmolike_interfaceinit_ia_fastpt) (the model, once) and [`set_nuisance_IA`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_ia) (the amplitudes, at every sample; it also sets $`1+z_0 = 1.62`$ under `IA_REDSHIFT_EVOLUTION` and $`C_1\rho_\mathrm{cr} = 0.01389`$), which Python reaches as `ci.init_IA` and `ci.set_nuisance_ia` ([roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md)).
- **Who calls it:** the Limber builders of [cosmolike/cosmo2D.c](cosmo2D.c.md) (`C_ss_tomo_limber_work`, `C_gs_tomo_limber_work`, `C_ks_tomo_limber_work`, the scale-cut `dC_ss_dlnk_tomo_limber_work`, and `dC_ks_dlnk_tomo_limber_work`, the non-Limber `C_gs_tomo_core`), the cluster–source spectra of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md), and the covariance ([`tatt_spectra_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/ia_cov.c#L95-L392), [`fill_radial_cov`](covariances/spectra_cov.c.md#fill_radial_cov)). Only the one-bin forms `IA_A1_Z1`, `IA_A2_Z1`, and `IA_BTA_Z1` are called from outside.
- **What it calls:** [`interpol1d`](basics.c.md#interpol1d), and [`chi_all`](cosmo3D.c.md#chi_all) and [`f_K`](cosmo3D.c.md#f_k) for the luminosity distance of the luminosity-function model.
- **Output:** numbers; nothing is cached except the $`k`$+$`e`$-correction table of [`M_abs`](#m_abs).

**The amplitudes.** With $`z = 1/a - 1`$ and $`\bar C_1\rho_\mathrm{cr}`$ = `nuisance.c1rhocrit_ia`,

```math
C_1^i(z) = A_1^i(z)\,\frac{\Omega_m\,\bar C_1\rho_\mathrm{cr}}{D(z)},\qquad C_2^i(z) = A_2^i(z)\,\frac{\Omega_m\,\bar C_1\rho_\mathrm{cr}}{D(z)^2},\qquad b_\mathrm{TA}^i,
```

returned by [`IA_A1_Z1Z2`](#ia_a1_z1z2), [`IA_A2_Z1Z2`](#ia_a2_z1z2), and [`IA_BTA_Z1Z2`](#ia_bta_z1z2). $`C_1`$ is the NLA amplitude of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 4.9), $`A_\mathrm{IA} = -C_1\rho_\mathrm{cr}\Omega_m a_\mathrm{IA}/G(z)\,[(1+z)/(1+z_0)]^\eta`$, with $`G`$ there the growth factor, but without the minus sign: The code's comment says the callers apply it, by subtracting `W_source * IA_A1_Z1` from the lensing kernel. $`C_2`$ leaves out the factor 5 of the TATT amplitude of Blazek et al. ([2019](https://ui.adsabs.harvard.edu/abs/2019PhRvD.100j3506B)), which the callers apply; it carries one power of $`\Omega_m`$, not $`\Omega_m^2/\Omega_{m,\mathrm{fid}}`$ (the comment gives the reason). The $`1/D`$ per power of the tidal field keeps the alignment at its value at galaxy formation.

$`A_1`$, $`A_2`$, and $`b_\mathrm{TA}`$ depend on the redshift model `nuisance.IA`:

| `nuisance.IA` | $`A_1^i(z)`$ | $`A_2^i(z)`$ | $`b_\mathrm{TA}^i`$ |
| --- | --- | --- | --- |
| `NO_IA` (0) | 0 | 0 | 1 |
| `IA_NLA_LF` (1) | `A_IA_Joachimi(a)`, the same for all bins | stops with an error | stops with an error |
| `IA_REDSHIFT_BINNING` (2) | `ia[0][i]` | `ia[1][i]` | `ia[2][i]` |
| `IA_REDSHIFT_EVOLUTION` (3) | $`a_1\left[(1+z)/(1+z_0)\right]^{\eta_1}`$, $`a_1`$ = `ia[0][0]`, $`\eta_1`$ = `ia[0][1]` | $`a_2\left[(1+z)/(1+z_0)\right]^{\eta_2}`$, `ia[1][0]`, `ia[1][1]` | `ia[2][0]` |

with $`1+z_0`$ = `nuisance.oneplusz0_ia`. The Roman yaml files select `IA_REDSHIFT_EVOLUTION` (`IA_redshift_evolution: 3`) and NLA (`IA_model: 0`), so a Roman 3x2pt run uses only the last row's $`A_1`$.

**The luminosity-function model** (`IA_NLA_LF`). The amplitude of the red galaxies, averaged over a Schechter luminosity function above the survey's limiting magnitude $`m_\mathrm{lim}`$ (`survey.m_lim`), times the red fraction:

```math
A_1(z) = A_\mathrm{IA}\,\left\langle (L/L_0)^\beta \right\rangle_\mathrm{red}\,f_\mathrm{red}(z)\,\left(\frac{1+z}{1+z_0}\right)^{\eta}\left[\left(\frac{1+z}{1.75}\right)^{\eta_\mathrm{high}}\ \text{for } z>0.75\right],
```

where ([`A_LF`](#a_lf), [`f_red_LF`](#f_red_lf)), with $`x = L_\mathrm{lim}/L^*`$ and $`\Gamma(s,x)`$ the upper incomplete gamma function,

```math
\left\langle (L/L_0)^\beta\right\rangle_\mathrm{red} = \left(\frac{L^*}{L_0}\right)^{\beta}\frac{\Gamma(\alpha+\beta+1,x)}{\Gamma(\alpha+1,x)},\qquad f_\mathrm{red} = \frac{\phi^*_\mathrm{red}\,\Gamma(\alpha_\mathrm{red}+1,x_\mathrm{red})}{\phi^*_\mathrm{all}\,\Gamma(\alpha_\mathrm{all}+1,x_\mathrm{all})},
```

$`L_0`$ the luminosity of $`M = -22`$, and the luminosity functions evolving as $`\phi^*(z) = \phi^*\,10^{0.4Pz}`$, $`M^*(z) = M^* - Q(z-0.1)`$, with GAMA (or DEEP2) coefficients plus the nuisance shifts `ia[0][4..9]`. [`M_abs`](#m_abs) converts $`m_\mathrm{lim}`$ to an absolute magnitude with the luminosity distance $`f_K/a`$ (in $`\mathrm{Mpc}/h`$ through `coverH0`) and the early-type $`k`$+$`e`$ correction of Poggianti ([1997](https://ui.adsabs.harvard.edu/abs/1997A%26AS..122..399P)), tabulated in `KE` at $`z = 0, 0.1, \dots, 3`$. The code's comment attributes the model to Krause, Eifler & Blazek (2016, arXiv:1506.08730); its parameter count, four IA and six luminosity-function parameters, is that of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), §4.4).

**Design.** The luminosity-function coefficients are file-level `static` arrays, set only by [`set_LF_GAMA`](#set_lf_gama) or [`set_LF_DEEP2`](#set_lf_deep2); until then `LF_coefficients[0][0]` is $`-1`$, which `f_red_LF` and `A_LF` read as "missing". The functions are pure apart from that state and the lazy table of `M_abs`.

## Not called on the paths documented here

- [check_LF](#check_lf): no caller (its magnitude test, made only at the starting $`a`$, never runs).

## Questions for the experts

1. **$`C_1\rho_\mathrm{cr}`$.** `set_nuisance_IA` and [cosmolike/structs.c](structs.c.md) set 0.01389, where Fang et al. (2020a, Eq. 4.9) write $`C_1\rho_\mathrm{cr}\simeq0.0134`$: See [cosmolike/structs.c](structs.c.md), question 1. **Our partial reading (Nov 6, 2026, from the papers and code):** See the answer under that question.
2. **`oneplusz0_ia` before the first sample.** It is 0 after the reset and becomes 1.62 only in `set_nuisance_IA` under `IA_REDSHIFT_EVOLUTION`. Under `IA_NLA_LF` nothing sets it, and `A_IA_Joachimi` divides by it. Is the pivot a parameter, or always 1.62? **Our reading (Nov 6, 2026, from the papers and code):** The pivot of the luminosity-function model is fixed at $`z_0 = 0.3`$, so under `IA_NLA_LF` the model's value is $`1+z_0 = 1.3`$, neither a sampled parameter nor the 1.62 of `IA_REDSHIFT_EVOLUTION` (Joachimi et al. 2011, arXiv:1008.3491, Eq. 19; Krause et al. 2016, arXiv:1506.08730, Eq. 7). Leaving it at 0 is suspected bug 3.
3. **The red-fraction normalization.** `f_red_LF` takes the ratio of the two luminosity functions' $`\phi^*`$ and their incomplete gamma functions, $`\Gamma(\alpha+1,x)`$, which is the number density above $`L_\mathrm{lim}`$ only up to the factor $`\phi^*`$ and with the same $`x`$ convention for both. Is the ratio the fraction of red galaxies above the limit, and is the cap at $`f_\mathrm{red}\le1`$ in `check_LF` the only guard? **Our reading (Nov 6, 2026, from the papers and code):** Yes: The ratio is the fraction of red galaxies above the limit, and for Schechter functions the integral above $`L_\mathrm{lim}`$ is $`\phi^\ast\thinspace\Gamma(\alpha+1, L_\mathrm{lim}/L^\ast)`$, which `f_red_LF` computes (Krause et al. 2016, arXiv:1506.08730, Section 4.1, Eq. 25). The paper adds a second guard that the code lacks, a 5% prior on the number densities of all and of red galaxies at each bin's mean redshift (Section 5); `check_LF` itself has no caller (not called on the paths documented here).
4. **`IA_REDSHIFT_EVOLUTION` for $`A_2`$** is written `pow(1.0/(a*oneplusz0_ia), eta)` and for $`A_1`$ `pow((1.0/a)/oneplusz0_ia, eta)`: the same number. Only a style difference? **Our reading (Nov 6, 2026, from the papers and code):** Yes: Since $`1/a = 1+z`$, both are $`[(1+z)/(1+z_0)]^\eta`$; only the writing differs (`IA.c`, lines [338](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/IA.c#L338) and [426](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/IA.c#L426)).

## Tests to run

1. **The $`k`$+$`e`$ clamp at $`z = 2.99`$** (`M_abs`). Extend a source distribution to $`z = 4`$ and compare the IA terms with the clamp against the same run with the IA kernel set to 0 above $`z = 3`$; the shear spectra should differ by less than 0.1% at every $`\ell`$ used, or the clamp matters for deep samples. **Run (Nov 20, 2026), with a modified C build** (a binding that sets the luminosity-function model's inputs, as suspected bug 1's fix proposes, and `IA_A2_Z1Z2` and `IA_BTA_Z1Z2` made to return 0 and 1 under it, since the shear kernels call both under every model and both stop for `IA_NLA_LF`; DC1's source $`n(z)`$, which reaches $`z = 3.99`$; GAMA's luminosity functions, $`A_\mathrm{IA} = 1`$, $`m_\mathrm{lim}`$ = 25 and 27): Setting the IA kernel to 0 above $`z = 3`$ changes the shear $`C_\ell`$ ($`\ell`$ = 10 to 20,000) and $`\xi_\pm`$ by at most $`2\times10^{-8}`$ and $`\gamma_t`$ by $`3.4\times10^{-6}`$, while the IA terms are 3.5% to 7.5% of $`\xi_\pm`$: The clamp does not matter for these samples. **Not runnable with the unmodified code (Dec 3, 2026):** `M_abs` is called only by the luminosity-function model, which stops at its first evaluation (suspected bug 1).

## Bugs, by priority

1. **(b)** **Suspected.** The luminosity-function model is accepted but appears unable to run. [`init_IA_fastpt`](generic_interface.cpp.md#cosmolike_interfaceinit_ia_fastpt) accepts `IA_NLA_LF` (1), and the Roman yaml files list it ("1 = IA_NLA_LF"), but nothing in the library calls `set_LF_GAMA` or `set_LF_DEEP2`, `set_nuisance_IA` sets none of the model's parameters `ia[0][0..9]` (the amplitude, $`\eta`$, $`\eta_\mathrm{high}`$, $`\beta`$, and the six luminosity-function shifts: Under this model it changes nothing but `c1rhocrit_ia`), and `survey.m_lim` and `nuisance.oneplusz0_ia` stay 0. The first evaluation of [`IA_A1_Z1Z2`](#ia_a1_z1z2) then stops the program with "Missing Luminosity function" (from `f_red_LF`). **Run (Dec 3, 2026), with the C:** With `init_IA(ia_model=0, ia_redshift_evolution=1)` on DC1's real-space setup, the first data vector stops the program at `IA.c`, line 168, with "Missing Luminosity function," as described. **Run (Dec 8, 2026), with the C:** With the model's inputs written into the global structures (`set_LF_GAMA`, `survey.m_lim` = 28.0, the ten entries of `nuisance.ia[0]`, and `nuisance.oneplusz0_ia` = 1.3), the first data vector with a shear probe stops instead in [`IA_A2_Z1Z2`](#ia_a2_z1z2), [line 413](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/IA.c#L413), with "IA_NLA_LF TT not supported": The shear and galaxy-galaxy lensing tables evaluate the tidal-torquing amplitude under NLA as well ([cosmolike/cosmo2D.c](cosmo2D.c.md), question 4). So the model's inputs alone do not make it run with shear. **A possible fix:** Either reject `IA_NLA_LF` in `init_IA_fastpt` with a clear message, or wire the model: a setter for $`m_\mathrm{lim}`$ and the LF choice (calling `set_LF_GAMA`), `set_nuisance_IA` filling `ia[0][0..9]` and the pivot under `IA_NLA_LF`, and the tidal-torquing and density-weighting amplitudes returning 0 under it (or evaluated only under TATT).
2. **(d)** **Suspected.** [`M_abs`](#m_abs) fills its `static` table on the first call without a lock. If the first call happens inside an OpenMP region, two threads can each allocate and fill it (a leak and a race). **A possible fix:** Use the file-level `KE` array directly (the table is a copy of it), or fill the table in a serial setup step.
3. **(d)** **Suspected.** [`A_IA_Joachimi`](#a_ia_joachimi), lines [249](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/IA.c#L249) and [254](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/IA.c#L254): The pivot `nuisance.oneplusz0_ia` is reset to 0 by [cosmolike/structs.c](structs.c.md) and set (to 1.62) only by `set_nuisance_IA` under `IA_REDSHIFT_EVOLUTION`, so under `IA_NLA_LF` the amplitude is scaled by $`(1+z)/0`$: An infinite amplitude for $`\eta \gt{} 0`$, 1 for $`\eta = 0`$, and 0 for $`\eta \lt{} 0`$. The path cannot run today, since suspected bug 1 stops it first in `A_LF` or `f_red_LF`; it would affect the results once suspected bug 1 is addressed. The model's own pivot is $`1+z_0 = 1.3`$ (question 2). **A possible fix:** Set `oneplusz0_ia = 1.3` in `set_nuisance_IA` under `IA_NLA_LF`, and stop with an error in `A_IA_Joachimi` when the pivot is not positive.

### set_LF_GAMA

Copies the GAMA luminosity-function coefficients ($`\phi^*`$, $`\alpha`$, $`M^*`$, $`Q`$, $`P`$ for red and all galaxies, from arXiv:1111.0166, Table 5) into the active `LF_coefficients`. Not called.

### set_LF_DEEP2

The same with $`P`$ and $`Q`$ from DEEP2 (B band), the rest from GAMA. Not called.

### M_abs

The absolute magnitude of apparent magnitude `mag` at scale factor $`a`$, $`M = m - 5\log_{10}\!\left(\frac{f_K}{a}\,\frac{c}{H_0}\right) - 25 - K\!E(z)`$, in $`h = 1`$ units, with the luminosity distance $`f_K/a`$ in $`\mathrm{Mpc}/h`$ and the $`k`$+$`e`$ correction interpolated linearly from `KE`. Keeps a lazy copy of `KE` (suspected bug 2).

### f_red_LF

The red fraction $`f_\mathrm{red}(z)`$ of galaxies brighter than `mag` (equation above). Stops if no luminosity function is set.

### A_LF

The mean $`(L/L_0)^\beta`$ of red galaxies brighter than `mag`, $`\beta`$ = `ia[0][3]` (equation above).

### check_LF

Returns 1 if the luminosity-function parameters, with their nuisance shifts, are unphysical for the source sample (the survey limit brighter than $`M^*`$, or $`f_\mathrm{red} \gt{} 1`$), scanning $`a`$ from $`1/(1+z_\mathrm{max})+0.005`$ to 1 in steps of 0.01. Not called (not called on the paths documented here).

### A_IA_Joachimi

The luminosity-function NLA amplitude $`A_1(z)`$ (equation above), with an extra power law $`\left[(1+z)/1.75\right]^{\eta_\mathrm{high}}`$ beyond $`z = 0.75`$ for "uncertainty in extrapolation of redshift scaling." Its red fraction and luminosity average call GSL's incomplete gamma function at orders $`\alpha + 1`$ (for all galaxies, $`-0.23`$ with GAMA's $`\alpha = -1.23`$) and small arguments, where GSL's value is several $`10^{-6}`$ from the exact one ($`5.8\times10^{-6}`$ at $`\Gamma(-0.23, 10^{-4})`$, against mpmath at 30 digits); against an exact incomplete gamma function (the translation's), the amplitude differs by up to $`7.8\times10^{-6}`$ relative over $`z`$ = 0.05 to 3.2 (at $`m_\mathrm{lim} = 28`$), the most near $`z = 0.1`$ (pycosmolike's `tests/results.md` on its `legacy` branch, Dec 8, 2026).

### IA_A1_Z1Z2

$`C_1`$ for two source bins at once, `res[0]` for bin `n1` and `res[1]` for `n2` (table above). Positive for $`A_1\gt{}0`$; the callers subtract it. The "COCOA (WARNING)" comment records the sign difference from `C1_TA` of the original CosmoLike TATT code.

### IA_A1_Z1

`IA_A1_Z1Z2` for one bin.

### IA_A2_Z1Z2

$`C_2`$ for two bins, with $`1/D^2`$ and without the factor 5 (applied by the callers: $`5C_2`$ in the terms linear in $`C_2`$, 25 in the $`C_2^2`$ term).

### IA_A2_Z1

`IA_A2_Z1Z2` for one bin.

### IA_BTA_Z1Z2

$`b_\mathrm{TA}`$ for two bins: the coefficient of the density-weighted tidal-alignment term, $`C_{1\delta} = b_\mathrm{TA}C_1`$ (Blazek et al. 2019, as the comment says). `a` and `growfac_a` are unused.

### IA_BTA_Z1

`IA_BTA_Z1Z2` for one bin.
