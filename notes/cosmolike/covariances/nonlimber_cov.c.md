## Explanation

**Purpose.** This file corrects the Limber angular spectra of the Gaussian covariance at low multipoles. It computes, for every pair of observed fields (lens bins, then source bins, crossed pairs included), the exact projection of the linear matter field without the Limber approximation, and the Limber projection of the same linear field; their difference, added to the nonlinear Limber spectrum, gives the hybrid spectrum of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), §2.2, as the comment cites):

```math
C^\mathrm{hybrid}_{AB}(\ell) = C^\mathrm{Limber,\,nonlin}_{AB}(\ell) + C^\mathrm{exact,\,lin}_{AB}(\ell) - C^\mathrm{Limber,\,lin}_{AB}(\ell).
```

At high $`\ell`$ the two linear terms cancel; at low $`\ell`$ the exact term replaces the Limber projection of the linear part, while the nonlinear excess over linear power stays Limber. Only pairs with at least one galaxy (lens) field are corrected; shear–shear stays Limber (the covariance README, "Non-Limber galaxy spectra").

**How it fits.**
- **Inputs:** the radial snapshot [`radial_cov`](spectra_cov.h.md#radial_cov) built by [`radial_inputs_cov`](spectra_cov.c.md#radial_inputs_cov) (the Limber quadrature rule, the windows, and the lens and source counts), and the same windows on a logarithmic grid from [`radial_logchi_cov`](spectra_cov.c.md#radial_logchi_cov); the linear power at $`a = 1`$ from [`p_lin_at_a`](../cosmo3D.c.md#p_lin_at_a), the growth $`D(a)`$ from [`growfac`](../cosmo3D.c.md#growfac), $`f(a)`$ from [`f_growth`](../cosmo3D.c.md#f_growth), $`\chi(a)`$ from [`chi`](../cosmo3D.c.md#chi). It reads `cosmology.Omega_nu`, `cosmology.Omega_m`, and `cosmology.Omega_v` to check the model.
- **Who calls it:** [`apply_nonlimber_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L490-L535) is called by the spectrum builders of both interfaces, [`covariance_limber_spectra`](production_interface_cov.cpp.md#cosmolike_interfacecovariance_limber_spectra) and [`covariance_limber_spectra_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_limber_spectra_cpp), when `nonlimber_lmax` $`\ge2`$; [`nonlimber_pairs_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L169-L470) is also called by the cluster forecast's [`cluster_nonlimber_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cluster_cov.c#L119-L243), with the clusters inserted as lens-type fields and a Kaiser term.
- **What it calls:** [`limber_spectra_cov`](spectra_cov.c.md#limber_spectra_cov) (the matched term, power mode 2), and the transforms of [cosmolike/covariances/fftlog_cov.c](fftlog_cov.c.md).
- **Output:** caller-owned rows `exact[pair][l-2]` and `matched[pair][l-2]`, $`\ell = 2,\dots,\ell_\mathrm{max}`$, or, through `apply_nonlimber_cov`, the spectra rows modified in place.

**The method.** With a separable linear field $`\delta(\mathbf k,a) = D(a)\,\delta(\mathbf k,1)`$, $`D(1) = 1`$, the plane-wave expansion and isotropy give (the comment's derivation)

```math
C^\mathrm{exact}_{AB}(\ell) = \frac{2}{\pi}\int d\ln k\;k^3\,P_\mathrm{lin}(k,1)\,F_A(\ell,k)\,F_B(\ell,k),
```

with the transfer of each observed field

```math
F_\mathrm{lens}(\ell,k) = \int d\chi\,W_\delta D\,j_\ell(k\chi) + \ell(\ell+1)\int d\chi\,W_\mathrm{mag} D\,\frac{j_\ell(k\chi)}{(k\chi)^2}\;\Big[-\int d\chi\,W_\mathrm{RSD}\,f(a)\,D\,j_\ell''(k\chi)\Big],
```
```math
F_\mathrm{source}(\ell,k) = \sqrt{\frac{(\ell+2)!}{(\ell-2)!}}\int d\chi\,(W_\kappa + W_\mathrm{IA})\,D\,\frac{j_\ell(k\chi)}{(k\chi)^2}.
```

Here $`W_\delta`$ is `window[0]` (the bias $`b_1`$ times the lens distribution per unit distance), $`W_\mathrm{mag}`$ and $`W_\kappa`$ are `window[1]` (the lensing window, times $`b_\mathrm{mag}`$ for a lens), $`W_\mathrm{IA}`$ is the signed NLA window `window[2]` (zero for lenses), and the bracketed Kaiser term enters only when `rsd` is given ($`W_\mathrm{RSD}`$ the unbiased density per unit distance). The $`1/k^2`$ of Poisson's equation, paired with the $`\chi^2`$ of the projection, gives the kernel $`j_\ell/(k\chi)^2`$. The matched term is the Limber limit $`j_\ell(x)\to\sqrt{\pi/(2\ell+1)}\,\delta_\mathrm D(\ell+\tfrac12-x)`$ of the same expression,
```math
C^\mathrm{Limber,\,lin}_{AB}(\ell) = \int d\chi\,\frac{W_AW_B}{\chi^2}\,D^2\,P_\mathrm{lin}\!\left(\frac{\ell+1/2}{\chi},1\right)
```
(each lensing leg with its angular factor over $`(\ell+\tfrac12)^2`$), computed by `limber_spectra_cov` with power mode 2 and without RSD. Both linear terms use $`P_\mathrm{lin}(k,1)`$ and the same $`D(a)`$: Using the run's $`P_\mathrm{lin}(k,a)`$ in the subtraction alone would spoil the cancellation if its growth were scale dependent.

**The steps** of [`nonlimber_pairs_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L169-L470):
1. The matched term at $`\ell = 2,\dots,\ell_\mathrm{max}`$; then the radial inputs $`\chi\,W D`$ on $`\chi_i = \chi_\mathrm{min}e^{i\Delta\ln\chi}`$, $`\Delta\ln\chi = \ln(\chi(a_\mathrm{min})/\chi_\mathrm{min})/(n_\chi-1)`$: one density input per lens, one spin input per field, and with `rsd` one redshift-space input per lens. The FFTLog grid has `padding` = $`n_\chi-1`$ zero samples below $`\chi_\mathrm{min}`$, the FFT length $`4(n_\chi-1)`$, and `extra` = $`(n_\chi-1)/4`$ output samples beyond each end; these widths in $`\ln\chi`$, and the Fourier period $`4\ln(\chi_\mathrm{max}/\chi_\mathrm{min})`$, stay fixed when $`n_\chi-1`$ doubles, so refinement adds nodes without moving the old ones.
2. Per block of up to 16 multipoles: the component transfers ([`fftlog_execute_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/fftlog_cov.c#L330-L546)), the $`k`$ weights $`\frac2\pi\,\Delta\ln\chi\,k^3P_\mathrm{lin}(k,1)`$ with the trapezoid's halves at both ends, and the observed-field transfers above, combined in place.
3. Every pair, $`C^\mathrm{exact}_{AB} = \sum_k w_k\,F_A(k)F_B(k)`$, two pairs per SIMD step, each lane summing one pair in increasing $`k`$. Because $`w_k\ge0`$ is common to all pairs, the exact spectra at one $`\ell`$ form a Gram matrix $`FWF^\mathsf T`$, positive semidefinite with crossed bins included; the comment notes that this does not make the hybrid matrix positive.

**Design.** The supported model only: [`nonlimber_spectra_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L99-L139) stops unless the cosmology is flat ($`|\Omega_\mathrm m+\Omega_\Lambda-1|\le10^{-10}`$) with $`\Omega_\nu = 0`$, $`\ell_\mathrm{max}\ge2`$, $`n_\chi-1`$ a power of two $`\ge64`$, and $`\chi_\mathrm{min}\gt{}0`$. Every temporary is created and freed here; each output is summed by one worker in a fixed order, so the result does not depend on the thread count. The exact term omits shells closer than $`\chi_\mathrm{min}`$ and beyond $`\chi(a_\mathrm{min})`$; the Limber subtraction covers the whole quadrature rule. The developers' working notes, `references/covariance_nonlimber_ia_plan.md` ("All-pairs gg/gs component", "Shared workflows and tested non-Limber baselines"), record the tests: agreement with direct spherical-Bessel quadrature to about $`10^{-6}`$ of the variance normalization, bitwise agreement on one and eight threads, and, for the projects' full Gaussian matrices, changes below 0.02% when the cutoff and the radial samples are doubled (Roman real space: cutoff 1000, 8193 radial samples).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **The foreground below $`\chi_\mathrm{min}`$** ($`10^{-6}\ c/H_0`$). Lower `chi_min` by a factor of 100; the corrected lensing and magnification spectra at $`\ell \le 10`$ should change by less than 0.1%. **Run (Dec 3, 2026), with pycosmolike's translation:** With $`\chi_\mathrm{min}`$ lowered by a factor of 100, the corrected spectra at $`\ell \le 10`$ change by at most $`6.3\times10^{-5}`$ of the fields' auto spectra (relative to themselves, by up to 0.8%, on cross spectra near zero); DC1's Gaussian covariance changes by up to 0.37% on its smallest elements (median $`3\times10^{-8}`$), and the $`\chi^2`$ of a draw by 0.008.
2. **Negative modes of the hybrid.** Compute the noiseless field matrices with the ss pairs corrected too; if the negative low-$`\ell`$ modes vanish, they come from correcting gg and gs alone. **Run (Nov 20, 2026), with the C and a one-line change, the Roman forecast's spectra at DC1's maximum-likelihood point, zero IA, $`\ell`$ from 2 to 200:** With the correction on gg and gs only, the noiseless field matrices have one negative mode at every $`\ell`$ from 2 to 55, the most negative eigenvalue of the correlation matrix $`-0.012`$ at $`\ell = 2`$. With the ss pairs corrected too (the condition `if (first < radial->nlens)` at [line 520](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L520) dropped), they vanish except at $`\ell = 2`$ and 3, where $`-4\times10^{-7}`$ and $`-1\times10^{-8}`$ remain, at the level of these nearly singular matrices' smallest eigenvalues elsewhere ($`4\times10^{-8}`$; read as numerical, not traced). Multipoles from 201 to the default cutoff of 1,000 were not examined.
