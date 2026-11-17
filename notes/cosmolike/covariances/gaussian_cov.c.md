## Explanation

**Purpose.** This file holds the four numerical building blocks of the Gaussian covariance: the covariance of two angular power spectra at each integer multipole (the two Wick pairings of a Gaussian field), its projection into angular bins or multipole bands by two linear operators, the angular pair area of a survey without edges, and the pure shot- and shape-noise covariance of real-space estimators from pair counts. They are stateless: No global structure is read, nothing is cached or allocated, and the caller supplies every spectrum, kernel, and scratch array (the code's comments, lines [89–91](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L89-L91) and [226](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L226)).

**How it fits.**
- **Inputs:** arrays supplied by the caller: the four cross-spectra $`C_{AC}`$, $`C_{BD}`$, $`C_{AD}`$, $`C_{BC}`$ on a grid of consecutive integer multipoles (from [cosmolike/covariances/spectra_cov.c](spectra_cov.c.md)), white-noise levels, the projection operators (bin-averaged spherical kernels for real space, band weights for Fourier space, built by [cosmolike/covariances/operators_cov.c](operators_cov.c.md)), the survey area, and the catalog identities. The estimator labels are the enum `probe_cov` of [cosmolike/covariances/gaussian_cov.h](gaussian_cov.h.md).
- **Who calls it:** the matrix assembly of [cosmolike/covariances/assembly_cov.c](assembly_cov.c.md): [`gaussian_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L57-L258) calls the Wick covariance, the projection, and the pair noise for every block, and [`connected_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L291-L455) reuses the projection for the connected terms (with radial shells in place of $`\ell`$). The pybind11 wrappers expose each block to Python for tests and notebooks: [`covariance_gaussian_wick_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_gaussian_wick_cpp), [`covariance_project_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_project_cpp), [`covariance_noise_pair_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_noise_pair_cpp) (and the same in [cosmolike/covariances/components_interface_cov.cpp](components_interface_cov.cpp.md)). In the Roman project they run when [roman_real/covariance/compute_covariance.py](../../roman_real/covariance/compute_covariance.py.md) or the covariance notebook computes the matrix.
- **What it calls:** nothing of the library; SIMDe intrinsics (portable SSE2 and FMA) in the projection, and `log_fatal` on invalid input.
- **Output:** arrays the caller owns; [`annulus_pair_area_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L471-L495) and [`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622) return a number.

**The method.**

*1. Harmonic covariance* ([`gaussian_wick_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L99-L168)). For two measured spectra $`C_{AB}`$ and $`C_{CD}`$ (each of $`A,B,C,D`$ a tracer in a tomographic bin) at the same integer $`\ell`$,

```math
G_{AB,CD}(\ell) = \frac{(C_{AC}+N_{AC})(C_{BD}+N_{BD}) + (C_{AD}+N_{AD})(C_{BC}+N_{BC})}{(2\ell+1)\,f_\mathrm{sky}},
```

which is $`\mathrm{Cov^G}`$ of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. A2) with $`\Delta l = 1`$, $`f_\mathrm{sky} = \Omega_\mathrm{s}/4\pi`$, and $`N_{AC}`$ standing for $`\delta_{AC}\delta_{ik}N_A^i`$ (the code's comment cites "Eq. 28 in the arXiv v1 text"). The noise is $`1/n`$ for galaxy density and $`\sigma_\mathrm{comp}^2/n`$ for shear, with $`n`$ per steradian and $`\sigma_\mathrm{comp}`$ the dispersion of one ellipticity component; $`N_{AC} = 0`$ unless $`A`$ and $`C`$ are the same catalog. Different multipoles are uncorrelated in this approximation. The code keeps the signal–signal, signal–noise, and noise–noise products separate (it never subtracts a large $`NN`$ from $`(C+N)(C+N)`$), and drops the noise–noise term when `include_noise_noise` is 0: The real-space path adds it exactly from pair counts instead (step 3), because a white-noise term summed to a finite $`\ell_\mathrm{max}`$ represents its very localized angular covariance poorly.

*2. Projection* ([`gaussian_project_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431)). If the measured rows are linear in the spectra, $`x_i = \sum_\ell K^\mathrm{L}_{i\ell}\,C(\ell)`$ and $`y_j = \sum_\ell K^\mathrm{R}_{j\ell}\,C'(\ell)`$, then with a covariance diagonal in $`\ell`$,

```math
\mathrm{Cov}(x_i, y_j) = \sum_\ell K^\mathrm{L}_{i\ell}\,G(\ell)\,K^\mathrm{R}_{j\ell}.
```

For real space, $`K`$ holds the bin-averaged Legendre kernels with their $`(2\ell+1)/4\pi`$ normalization, so this is the curved-sky sum of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 5.11), $`\mathrm{Cov}(\Xi^{ij}(\theta),\Theta^{km}(\theta')) = \sum_\ell \overline{P^\Xi_\ell}\,\overline{P^\Theta_\ell}\,\mathrm{Cov}(C_\Xi^{ij}(\ell), C_\Theta^{km}(\ell))`$ restricted to its diagonal; for Fourier bands, $`K`$ holds the normalized band weights. The code first forms $`K^\mathrm{L}_{i\ell}G(\ell)`$ once per left row, then computes each entry as a dot product over $`\ell`$, sixteen entries at a time (four left by four right rows), each SIMD lane accumulating a different entry in increasing $`\ell`$, so the result does not depend on the number of threads.

*3. Pure noise in real space* ([`annulus_pair_area_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L471-L495), [`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622)). For a survey of solid angle $`\Omega_\mathrm{s}`$ without edges, the ordered pairs with separations in $`[\theta_\mathrm{lo},\theta_\mathrm{hi}]`$ cover the pair area

```math
A_\mathrm{pair} = \Omega_\mathrm{s}\cdot 2\pi(\cos\theta_\mathrm{lo}-\cos\theta_\mathrm{hi}) = 4\pi\,\Omega_\mathrm{s}\,\sin\frac{\theta_\mathrm{lo}+\theta_\mathrm{hi}}{2}\,\sin\frac{\theta_\mathrm{hi}-\theta_\mathrm{lo}}{2}
```

in $`\mathrm{sr}^2`$ (the sine form avoids subtracting two cosines close to 1 at small angles). With $`N_A N_B/A_\mathrm{pair}`$ the variance of one pair term per shear component, $`\delta_\mathrm{dir} = \delta_{AC}\delta_{BD}`$ and $`\delta_\mathrm{exch} = \delta_{AD}\delta_{BC}`$ on catalog identities, the pure-noise covariance in one angular bin is

| Estimators | Pure noise |
| --- | --- |
| $`w`$, $`w`$ | $`(\delta_\mathrm{dir}+\delta_\mathrm{exch})\,N_AN_B/A_\mathrm{pair}`$ |
| $`\gamma_t`$, $`\gamma_t`$ | $`\delta_\mathrm{dir}\,N_AN_B/A_\mathrm{pair}`$ |
| $`\xi_+`$, $`\xi_+`$ and $`\xi_-`$, $`\xi_-`$ | $`2(\delta_\mathrm{dir}+\delta_\mathrm{exch})\,N_AN_B/A_\mathrm{pair}`$ |
| any two different estimators | 0 |

which is the pair-count form of the sampling terms of Friedrich et al. ([2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.508.3125F), arXiv:2012.08568, §§6.10.1–6.10.3), as the comment says. For auto shear it gives $`4\sigma_\mathrm{comp}^4/N_\mathrm{pairs}`$, the same as $`\sigma_e^4/N_\mathrm{pairs}`$ in papers that define $`\sigma_e^2 = 2\sigma_\mathrm{comp}^2`$; the noise passed in must always use the per-component $`\sigma_\mathrm{comp}`$. Disjoint angular bins get 0 from the caller. Edges are neglected here; a masked survey's pair area comes from [`mask_pair_area_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/mask_cov.c#L98-L253) instead, and nothing in the compiled code calls `annulus_pair_area_cov` (not called on the paths documented here).

**Design.** All four functions check their arguments and stop (`log_fatal`, `exit(1)`) on invalid sizes, a non-finite or out-of-range $`f_\mathrm{sky}`$ or area, negative noise or catalog identities. The two array functions open an OpenMP team only when no parallel region is active (`if(!omp_in_parallel())`): Called alone they spread multipoles or output tiles over threads; called by a worker of the assembly they run serially on that worker, which owns its whole block (the developers' working notes, `references/covariance_gaussian_scaling.md`, record the measured speedup and the bitwise-identical results of this layout). The comment beside every SIMDe call follows the developers' documentation rule ("Every SIMDe call needs an immediately adjacent explanation": the developers' working notes, `references/covariance_didactic_review.md`).

## Not called on the paths documented here

- [annulus_pair_area_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L471-L495): no C caller (only a comment in `mask_cov.c` and the covariance README name it).

## Questions for the experts

1. **The equation reference.** The comment of `gaussian_wick_cov`, [line 52](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L52), cites Krause & Eifler (2017), "Eq. 28 in the arXiv v1 text"; the PDF of arXiv v1 and the published paper give this covariance as Eq. A2. Is "Eq. 28" the number of the equation in arXiv's HTML rendering of v1, which numbers equations continuously and which the developers' working notes link to (`references/covariance_rewrite.md`, [line 62](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/.claude/skills/cosmolike-dev/references/covariance_rewrite.md#L62); `references/covariance_operators.md`, [line 43](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/.claude/skills/cosmolike-dev/references/covariance_operators.md#L43): arxiv.org/html/1601.05779v1)? If so, would the comment give Eq. A2 beside it, for readers of the PDF or the journal? **Our reading (Nov 6, 2026, revised Nov 13, from the papers and code):** The PDF numbers its main-text equations 1 to 26 and gives this covariance as Eq. A2 (Krause & Eifler 2017, arXiv:1601.05779, Appendix A); the HTML numbering was not checked, so this is a question, not a suspected bug.
2. **The $`f_\mathrm{sky}`$ mode count.** The covariance divides by $`(2\ell+1)f_\mathrm{sky}`$ and couples no multipoles; the code's comment says this "does not describe general mask-induced coupling between multipoles". For the Roman footprint, is the effect of mode coupling on the real-space covariance known to be small, or is a mask-coupled Gaussian term planned? **Our partial reading (Nov 6, 2026, from the papers and code):** A shape-noise term built from the survey mask instead of $`f_\mathrm{sky}`$ raised the KiDS-450 shape noise by more than a factor of three on the largest scales measured (Troxel et al. [2018](https://ui.adsabs.harvard.edu/abs/2018MNRAS.479.4998T), arXiv:1804.10663, abstract), but KiDS-450 is a small, patchy survey; nothing is known for a large contiguous footprint. What remains: The size of the effect for Roman (Tests to run, 2).

## Tests to run

1. **Overlapping angular bins.** Check the bin edges of every Roman data vector; if no two bins overlap, the equal-bin convention suffices.
2. **The mask in the shape-noise term** (the pair area of `mask_pair_area_cov`). For the Roman footprint, compute the shape-noise term from the mask's pair counts and from the $`f_\mathrm{sky}`$ form, bin by bin, and compare the parameter errors; a change below 5% of the errors means the $`f_\mathrm{sky}`$ form suffices. Mode coupling of the cosmic-variance term needs a separate test, with a pseudo-$`C_\ell`$ coupling matrix.
