## Explanation

**Purpose.** This file computes the single-Bessel FFTLog transforms of the non-Limber Gaussian spectra: for each radial function $`f(\chi)`$ (a galaxy, lensing, or redshift-space window times $`\chi`$) and each integer multipole $`\ell`$, the function $`F_\ell(k)`$ on a logarithmic $`k`$ grid (definition in [cosmolike/covariances/fftlog_cov.h](fftlog_cov.h.md)). It follows the single-Bessel construction of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F)), and keeps the lensing denominator $`1/(k\chi)^2`$ inside the kernel, as N5K (Leonard et al., arXiv:2212.04291, Eq. 24, cited by the comment) does, so that the input is never divided by a vanishing $`\chi^2`$ near the observer (the covariance README, "Spherical-Bessel transforms").

**How it fits.**
- **Inputs:** radial samples `radial[field][nchi]` $`= \chi W`$ on a uniform $`\ln\chi`$ grid, one kernel choice per field (`inverse_power`: 0, 2, or `FFTLOG_RSD_COV`), and the grid sizes; all from the caller.
- **Who calls it:** only [`nonlimber_pairs_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cov.c#L169-L470), which creates one workspace, executes it in blocks of up to 16 multipoles, contracts the transfers into the spectra of every field pair, and frees it.
- **What it calls:** the allocators of [cosmolike/basics.c](../basics.c.md) ([`malloc2d`](../basics.c.md#malloc2d), [`malloc2d_fftwc`](../basics.c.md#malloc2d_fftwc), [`malloc1d_int`](../basics.c.md#malloc1d_int)), FFTW (one real-to-complex and one complex-to-real plan), GSL's complex log-gamma, and SIMDe for the final normalization.
- **Output:** `wave[nell][nk]` and `transfer[nell][field][nk]`, $`n_k = n_\chi + 2\,n_\mathrm{extra}`$ (`extra` samples beyond each end), owned by the caller; the workspace keeps nothing the outputs point to.

**The method.** With $`N = n_\mathrm{fft}`$, the array period $`L = N\Delta\ln\chi`$, $`\eta_j = 2\pi j/L`$, and $`s_j = 1+i\eta_j`$ (the bias $`\nu = 1`$):

1. *Expansion* ([`fftlog_create_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/fftlog_cov.c#L96-L257)). The array holds $`f(\chi_m)/\chi_m`$ at $`\chi_m = \chi_\mathrm{origin}e^{m\Delta\ln\chi}`$, $`\chi_\mathrm{origin} = \chi_\mathrm{min}e^{-\mathrm{padding}\,\Delta\ln\chi}`$, zero outside the physical interval; its forward FFT $`X_j`$ is saved once per field, so that
```math
f(\chi) = \frac1N\sum_j X_j\,\chi_\mathrm{origin}^{-i\eta_j}\,\chi^{s_j}.
```
The top quarter of the stored frequencies is tapered by $`W(x) = x - \sin(2\pi x)/2\pi`$, $`x`$ falling from 1 to 0 at the Nyquist frequency (the window of McEwen et al., arXiv:1603.04826, as the comment cites), which also removes the Nyquist coefficient.
2. *Bessel integral of each power* ([`fftlog_execute_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/fftlog_cov.c#L330-L546)). With $`t = k\chi`$, $`\int d\ln\chi\,\chi^s j_\ell(k\chi)/(k\chi)^p = k^{-s}M_\ell(s-p)`$, where
```math
M_\ell(s) = \int_0^\infty dt\,t^{s-1}j_\ell(t) = \sqrt\pi\,2^{s-2}\,\frac{\Gamma\!\left(\frac{\ell+s}{2}\right)}{\Gamma\!\left(\frac{\ell+3-s}{2}\right)}.
```
The lensing kernel is $`M_\ell(s-2) = M_\ell(s)/[(\ell+s-2)(\ell+3-s)]`$; the redshift-space kernel, from two integrations by parts, is $`(s-1)(s-2)\,M_\ell(s-2)`$. $`M_\ell`$ is seeded for the first even and the first odd $`\ell`$ of the block from GSL's complex $`\ln\Gamma`$ (a ratio of Gammas that would overflow or underflow separately) and advanced by $`M_{\ell+2}(s) = \frac{\ell+s}{\ell+3-s}M_\ell(s)`$, at most seven steps in a block of 16. The strip $`\mathrm{Re}\,s = 1`$ lies inside the convergence range of all three kernels for $`\ell\ge2`$.
3. *Sum over powers.* $`F_\ell(k) = \frac{1}{Nk}\sum_j X_j\,M_\ell(s_j-p)\,(\chi_\mathrm{origin}k)^{-i\eta_j}`$, evaluated by one inverse FFT per field and multipole on the output grid $`k_n = k_\mathrm{origin}e^{n\Delta\ln\chi}`$, $`k_\mathrm{origin} = k_0e^{-\mathrm{padding}\,\Delta\ln\chi}`$, $`k_0 = (\ell+1)/\chi_\mathrm{max}`$. The phase $`(\chi_\mathrm{origin}k_\mathrm{origin})^{-i\eta_j}`$ (`origin*k0` in the code) is advanced by a constant rotation and recomputed every 64 frequencies to bound the round-off; the coefficients are conjugated because FFTW's inverse uses $`e^{+2\pi i jn/N}`$ while the sum has $`e^{-2\pi ijn/N}`$.
4. *Normalization.* $`F_\ell(k_q)`$ is the inverse sum divided by $`N k_q`$, two output nodes per SIMD step, bitwise equal to the scalar division the comment gives.

Output node $`n_\mathrm{extra}`$ holds $`k_0`$, below which even the farthest shell has $`k\chi\lt{}\ell+1`$; node $`n_k-1-n_\mathrm{extra}`$ holds $`(\ell+1)/\chi_\mathrm{min}`$.

**Design.** FFTW plans are made serially with `FFTW_ESTIMATE` (the planner is not thread safe), then executed on new arrays by every worker: the forward plan once per field in parallel, then destroyed; the inverse plan kept for every block. Each worker writes only its own rows (`real`, `scratch`), indexed by `omp_get_thread_num()`, so the results do not depend on the number of threads. The redshift-space kernel is used only by the cluster forecast ([cosmolike/covariances/nonlimber_cluster_cov.c](nonlimber_cluster_cov.c.md), through `nonlimber_pairs_cov`); the galaxy spectra reject RSD. The developers' working notes, `references/covariance_nonlimber_ia_plan.md` ("FFTLog transform component"), record the component tests: analytic Gaussian–Bessel integrals at nine multipoles from $`\ell`$ = 2 to 111 for "both kernel choices" (probably density and lensing: The notes do not name the redshift-space kernel), an observer-endpoint lensing integral, reuse across blocks, and bitwise agreement on one and eight threads, with peak-scaled errors below $`10^{-8}`$ and a floor of about $`3\times10^{-9}`$ that doubling the radial resolution did not remove.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **The taper and the radial support.** For the Roman windows, vary the taper width ($`N/8`$) and the padding one at a time by a factor of two; the Gaussian matrices should change by less than $`10^{-6}`$ relative. **Run (Dec 3, 2026), with pycosmolike's translation:** On DC1's covariance at full accuracy, a zero guard twice as wide changes the Gaussian matrices by $`2\times10^{-12}`$; the taper's width halved changes them by $`6\times10^{-7}`$, and doubled by $`1.8\times10^{-6}`$, just above $`10^{-6}`$; the $`\chi^2`$ of a draw from the covariance moves by less than $`10^{-4}`$ in every case.
2. **The $`3\times10^{-9}`$ floor.** In the high-$`\ell`$ test, vary the taper, the log-gamma seed's accuracy, and the phase recurrence (against direct evaluation) one at a time; the one that moves the floor is its source.
3. **The $`j_\ell''`$ kernel** (`FFTLOG_RSD_COV`). Compare it with a direct integral of a smooth window for several $`\ell`$; agreement to $`10^{-6}`$ relative validates it.
