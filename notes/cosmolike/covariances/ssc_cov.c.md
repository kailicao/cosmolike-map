## Explanation

**Purpose.** This file holds the two building blocks of the super-sample covariance (SSC): the strength of the survey-averaged long-wavelength density at each radial distance, computed from the mask's angular power spectrum, and the response of each measured angular spectrum to that background, shell by shell. Their product, integrated over distance, is the SSC term $`\mathrm{Cov^{SSC}}`$ of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. A7), generalized from a disk (their Eq. A8) to any mask. Both functions are stateless and work on caller-supplied tables; the halo-model response and the survey assembly are elsewhere (the code's comments; `cosmolike/covariances/README.md`, [lines 742–811](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L742-L811), "Super-sample covariance").

**How it fits.**
- **Inputs:** the raw mask spectrum $`C^W_L`$ and the mask's area in steradians; transverse comoving distances $`f_K`$; the linear power at $`k=(L+\frac12)/f_K`$ for every distance and mask multipole; for the responses, the products of the two fields' windows $`W_AW_B`$, the mean-response windows $`U_A+U_B`$, the matter power response $`D=\partial P/\partial\delta_b`$ (for example from [`halo_response_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/non_gaussian_cov.c#L92-L258)) and the mean-model spectrum $`C_{AB}(\ell)`$.
- **Who calls it:** the production interface, [`covariance_ssc_mask_variance`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_ssc_mask_variance) and [`covariance_ssc_shell_response`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_ssc_shell_response), and the notebook wrappers [`covariance_ssc_mask_variance_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_ssc_mask_variance_cpp) and [`covariance_ssc_shell_response_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_ssc_shell_response_cpp). No C file calls them; the Python survey assembly feeds their outputs to the connected projection of [cosmolike/covariances/assembly_cov.c](assembly_cov.c.md), which reuses [`gaussian_project_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431) with $`\Phi`$ as both operators and $`\Delta\chi\,\sigma_b^2`$ as the weight (the developers' working notes, `references/covariance_ssc.md`, "Projection and the general radial kernel").
- **What it calls:** SIMDe intrinsics and `log_fatal`.
- **Output:** caller-owned arrays: $`\sigma_b^2(\chi)`$ per node, in length units, and $`\Phi`$ per (field pair, $`\ell`$) row and node, in inverse length.

**The method.**

*1. Background strength* ([`ssc_mask_variance_cov`](#ssc_mask_variance_cov)). Expanding the mask $`W(\hat n)=\sum w_{LM}Y_{LM}`$ with raw spectrum $`C^W_L=\sum_M|w_{LM}|^2/(2L+1)`$ and applying the Limber approximation to the long modes makes the background covariance local in distance, $`\langle\delta_b(\chi)\delta_b(\chi')\rangle=\delta_\mathrm D(\chi-\chi')\,\sigma_b^2(\chi)`$, with

```math
\sigma_b^2(\chi)=\frac{1}{\Omega_W^2f_K^2(\chi)}\sum_{L=0}^{L_\mathrm{max}}(2L+1)\,C^W_L\,P_\mathrm{lin}\!\left(\frac{L+1/2}{f_K(\chi)},a(\chi)\right),
```

where $`\Omega_W`$ is the mask's area (`area_sr`, the $`\Omega_\mathrm s`$ of Krause & Eifler 2017). It has units of length, because the Dirac $`\delta`$ carries inverse length; it is not the dimensionless variance of a finite shell. The comment cites Takada & Hu ([2013](https://ui.adsabs.harvard.edu/abs/2013PhRvD..87l3504T), Appendix A, Eq. 54) and Barreira, Krause & Schmidt ([2018](https://ui.adsabs.harvard.edu/abs/2018JCAP...06..015B), Eqs. 60–62) for the form and normalization, and calls the long-mode Limber step an approximation "even at L=0".

*2. Shell response* ([`ssc_shell_response_cov`](#ssc_shell_response_cov)). The first-order change of a measured spectrum, $`\delta C_{AB}(\ell)=\int d\chi\,\Phi_{AB}(\ell,\chi)\,\delta_b(\chi)`$, has

```math
\Phi_{AB}(\ell,\chi)=\frac{W_A(\chi)W_B(\chi)}{f_K^2(\chi)}\,D\!\left(\frac{\ell+1/2}{f_K},\chi\right)-\left[U_A(\chi)+U_B(\chi)\right]C_{AB}(\ell).
```

The first term is the projected matter response (the $`q_A^iq_B^j\,\partial P_{AB}/\partial\delta_b/\chi^2`$ of Krause & Eifler 2017, Eq. A7); the second comes from dividing counts by their survey mean, $`U_A`$ being the response of catalog A's mean, $`\delta\bar n_A/\bar n_A=\int d\chi\,U_A\delta_b`$, and zero for shear. For a narrow galaxy slice it reduces to the familiar $`D-2bP`$ (Takada & Hu 2013, Eq. 23, as the comment says; compare Krause & Eifler 2017, Eq. A12). The full covariance is then

```math
\mathrm{Cov^{SSC}}_{ij}=\int d\chi\,\sigma_b^2(\chi)\,\Phi_i(\chi)\,\Phi_j(\chi),
```

positive semidefinite as long as all blocks use the same responses (the README warns against dropping cross-lens blocks).

**Design.** Both functions check sizes, distances, and (for the mask) the monopole: $`C^W_0`$ must equal $`\Omega_W^2/4\pi`$ within $`10^{-8}`$, so a mask spectrum normalized to $`C_0=1`$ stops the run instead of rescaling the SSC silently. Each OpenMP worker owns two radial nodes (mask variance, one per SIMD lane, each summing $`L`$ in increasing order) or one whole row (response, two adjacent nodes per vector step, a scalar `fma` for an odd tail), so the results do not depend on the thread count. The developers' working notes record the tests and component timings.

## Questions for the experts

1. **Long-mode Limber.** The comment and the README call the local radial kernel an approximation that needs "its own accuracy assessment", and the developers' working notes describe a general factorized kernel $`K=B^\mathsf TB`$ as a separate task. Has the Roman footprint (large, with low mask multipoles) been checked against a beyond-Limber or tidal SSC? **Our partial reading (Nov 6, 2026, from the papers and code):** Not for Roman: For $`f_\mathrm{sky} \approx 0.3`$ and one source plane at $`z_S = 1`$, the flat-sky Limber approximation underestimates the super-sample term by about 10%, and super-survey tidal fields add about 5% of the lensing covariance at $`\ell_1, \ell_2 \gtrsim 300`$ (Barreira et al. 2018, arXiv:1711.07467, abstract); these figures depend on the survey geometry. What remains: The Roman footprint (Tests to run, 2).
2. **"Report 10".** The comment cites "the external study's derivation, report 10, Section 3.5" for the radial mean subtraction (also cited in [cosmolike/covariances/perturbation_cov.c](perturbation_cov.c.md), question 1). Where is it kept?

## Tests to run

1. **Zero-IA Limber spectra in the mean term** (the super-sample term). Recompute the Roman super-sample covariance with $`C_{AB}`$ including IA and the non-Limber terms; the lens-bin blocks should change by less than 1%. **Run (Nov 20, 2026), with the C and a patched copy of `cosmolike_notebook_utils/covariance/survey.py`, the Roman covariance at DC1's maximum-likelihood point, full accuracy, NLA with constant amplitudes per bin taken from DC1's power law:** With the Gaussian part's spectra (IA and non-Limber) in the super-sample mean term in place of the zero-IA Limber ones, only blocks with a lens field change. In the total covariance, 9 of 818 $`\gamma_t`$ variances change by more than 1%, all in the first $`\gamma_t`$ bin pair at its smallest angles, by up to 7% (where the super-sample term rises from 41% to 45% of the variance); every other entry changes by less than $`10^{-4}`$ of its block's largest. In the super-sample term alone, every block stays under 1% of its largest entry except $`\gamma_t \times w`$ (1.1%). Which of IA and the non-Limber terms drives the change was not separated.
2. **Long-mode Limber and the tidal term** (the super-sample kernel). For the Roman mask, compute the super-sample covariance with the local Limber kernel and with the full-sky long-mode kernel of Barreira et al. (2018), with and without the tidal term, and compare the parameter errors; above 5% of the errors, the beyond-Limber kernel is needed.

### ssc_mask_variance_cov

$`\sigma_b^2(\chi_p)`$ at each of `nnode` distances from `nmask` mask multipoles (equation above). The weight $`(2L+1)C^W_L/\Omega_W^2`$ is computed once per $`L`$ and shared by the two lanes; the division by $`f_K^2`$ comes last. No $`d\chi`$ weight is included: The SSC integral applies it.

### ssc_shell_response_cov

$`\Phi`$ for `nrow` rows (one field pair at one multipole each) at `nnode` shared nodes (equation above). `pair_window` must already carry the chosen spin convention, and `power_response` is the dimensional $`D`$, not $`D/P`$. No mask variance, noise, or halo-model choice is inserted.
