## Explanation

**Purpose.** This file assembles whole covariance matrices from the building blocks of [cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md): the Gaussian covariance of every measured pair of catalogs, projected into angular bins or multipole bands, and the connected (trispectrum) covariance, projected from radial shells with the catalogs' windows. It owns the loops over observable blocks and their OpenMP scheduling, so that neither C++ interface holds a second implementation (`cosmolike/covariances/README.md`, [lines 102–103](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L102-L103): "Numerical kernels and matrix assembly are implemented once, in C"). Like the building blocks, it reads no global structure and keeps no cache: Every spectrum, operator, and window comes from the caller.

**How it fits.**
- **Inputs:** the field cross-spectra of every catalog pair (from [cosmolike/covariances/spectra_cov.c](spectra_cov.c.md), with the non-Limber and intrinsic-alignment corrections of [cosmolike/covariances/nonlimber_cov.c](nonlimber_cov.c.md) and [cosmolike/covariances/ia_cov.c](ia_cov.c.md) added by the Python survey assembly), white-noise powers, the bin or band operators of [cosmolike/covariances/operators_cov.c](operators_cov.c.md), the survey area, and the pair areas of [cosmolike/covariances/mask_cov.c](mask_cov.c.md); for the connected term, the pair windows $`W_AW_B`$, the angularly projected matter trispectrum (from [cosmolike/covariances/non_gaussian_cov.c](non_gaussian_cov.c.md), projected by the Python survey assembly), and the radial measure.
- **Who calls it:** the production bindings of [cosmolike/covariances/matrix_interface_cov.cpp](matrix_interface_cov.cpp.md) and the notebook wrappers of [cosmolike/covariances/covariance_wrapper_cov.cpp](covariance_wrapper_cov.cpp.md) ([`gaussian_matrix_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L62-L224), [`covariance_project_connected_cpp`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/covariance_wrapper_cov.cpp#L290-L358)). From Python they run inside the shared survey assembly, the core's `cosmolike_notebook_utils/covariance/` (not mapped on this site), which [roman_real/covariance/compute_covariance.py](../../roman_real/covariance/compute_covariance.py.md) and [roman_real/covariance/roman_real_covariance.py](../../roman_real/covariance/roman_real_covariance.py.md) drive.
- **What it calls:** [`gaussian_wick_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L99-L168), [`gaussian_project_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431) and [`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622); `malloc2d` ([cosmolike/basics.c](../basics.c.md)); SIMDe SSE2 intrinsics; `log_fatal`.
- **Output:** the full square matrix, rows and columns ordered observable first, bin second (row `r*nbin + i`), overwritten in full; both triangles hold the same number, with no averaging and no repair of eigenvalues.

**The method.**

*1. Gaussian matrix* ([`gaussian_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L57-L258)). An observable $`r`$ is a catalog pair $`AB`$ measured by probe $`p_r`$ (`rows[3*r]`, the enum `probe_cov` of [cosmolike/covariances/gaussian_cov.h](gaussian_cov.h.md)). For two observables $`r=AB`$ and $`s=CD`$, the harmonic covariance $`G_{rs}(\ell)`$ is the Wick pairing of [cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md) (Krause & Eifler [2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. A2, with $`\Delta l = 1`$ and $f_\mathrm{sky} = $ `area_sr`$`/4\pi`$), built from the four spectra $`C_{AC}`$, $`C_{BD}`$, $`C_{AD}`$, $`C_{BC}`$. The internal spectra cover every catalog pair, also pairs excluded from the data vector, and the noise $`N_{AC}`$ enters only when the two catalog identities coincide. The measured row $`x_{(r,i)} = \sum_\ell K_{p_r,i}(\ell)\,C_{AB}(\ell)`$ is linear in the spectrum, so

```math
\mathrm{Cov}\left[x_{(r,i)}, x_{(s,j)}\right] = \sum_\ell K_{p_r,i}(\ell)\,G_{rs}(\ell)\,K_{p_s,j}(\ell) + \delta_{ij}\,N^\mathrm{pair}_{rs}(\theta_i),
```

the curved-sky sum of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 5.11) restricted to its diagonal in $`\ell`$. In real space (`realspace = 1`) the operator rows are `kernels + p*nbin` and the noise–noise product is left out of $`G`$: The last term adds it exactly from pair counts on equal bins, with the pair area `pair_area[i]` in $`\mathrm{sr}^2`$, because the white-noise tail reaches beyond any finite $`\ell_\mathrm{max}`$. For Fourier bands (`realspace = 0`) every observable uses the one operator (probe 0, `nbin` rows), the noise–noise term stays in the harmonic sum, and `pair_area` may be `NULL`.

*B modes.* When `b_spectra` is given, real space and both probes are $`\xi_\pm`$, a second Wick pairing $`G^{BB}_{rs}`$ of the B-mode spectra (without its noise–noise term, which the pair noise already holds) is added with a sign: $`\xi_\pm`$ measures $`C^{EE} \pm C^{BB}`$, so

```math
G_{rs} = G^{EE}_{rs} + \sigma\,G^{BB}_{rs},\qquad \sigma = +1 \text{ for equal probes},\ -1 \text{ for } \xi_+ \text{ with } \xi_-.
```

*2. Connected matrix* ([`connected_matrix_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/assembly_cov.c#L291-L455)). With the radial integral done as a sum over nodes $`n`$ (shells in $`\chi`$),

```math
C\left[(r,i),(s,j)\right] = \sum_n W_r(\chi_n)\,W_s(\chi_n)\;T_{p_r i,\,p_s j}(\chi_n)\;\mu_n,\qquad W_r = W_AW_B,\quad \mu_n = \frac{\Delta\chi_n}{\Omega_\mathrm{s}\,f_K^6(\chi_n)},
```

the discrete form of Krause & Eifler (2017, Eq. A3) with $`W_A = q_A^i`$ and the bin averages of $`T`$ taken by the caller's angular transforms. $`T`$ (`projected`, indexed `[(p*nbin+i)*(4*nbin) + q*nbin+j]`) depends only on the probes and bins, not on the catalogs, so for each angular block the code forms $`\mu_n T(\chi_n)`$ once and contracts it with all catalog windows of the two probes through `gaussian_project_cov`: the same both-sides contraction as the Gaussian case, with nodes in place of multipoles and windows in place of operators. Units, from [cosmolike/covariances/covariance_wrapper_cov.hpp](covariance_wrapper_cov.hpp.md): $`W_AW_B`$ in $`(c/H_0)^{-2}`$, $`T`$ in $`(c/H_0)^9`$. Only blocks with $`p_r \le p_s`$ (and $`i \le j`$ for equal probes) are read, so $`T`$ must be symmetric under exchanging its two indices.

**Design.** Both functions build a flat list of independent blocks (observable pairs $`r \le s`$; or probe pairs and bin pairs) and share it over one OpenMP team; each worker has private scratch and writes a block and its transpose, which no other task touches. Inside the team the helpers of `gaussian_cov.c` see `omp_in_parallel()` true and run serially, so each sum over $`\ell`$ or $`\chi`$ stays on one worker in increasing order and the result does not depend on the number of threads; with a single task the region is inactive and the helpers spread their own work (the developers' working notes, `references/covariance_gaussian_scaling.md` and `references/covariance_connected_scaling.md`, record the speedups). The connected tasks are dealt round-robin (`schedule(static, 1)`), because probe groups hold very different numbers of catalogs. A diagonal block copies only its upper triangle and mirrors it, since $`K_iGK_j`$ and $`K_jGK_i`$ round differently. The two SIMD loops (the signed B-mode sum, $`\mu_nT_n`$) act lane by lane and round once, as the scalar line in their comments does.

## Questions for the experts

1. **B modes in Fourier space.** The B-mode term is added only in real space. For Fourier bands of $`C^{ee}`$, is the B-mode leakage of TATT not wanted, or is it handled elsewhere?

## Tests to run

1. **The Fourier operator's conventions.** Compare the Fourier-band Gaussian covariance with an independent code (CosmoCov, say) for the same spectra, with and without the source spin factor; agreement to 1% shows which convention matches.
