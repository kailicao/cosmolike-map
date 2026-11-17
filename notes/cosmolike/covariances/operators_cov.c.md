## Explanation

**Purpose.** This file builds the two linear operators that turn harmonic quantities on an integer multipole grid into measured rows: bin-averaged full-sky kernels for the four real-space estimators $`\xi_+`$, $`\xi_-`$, $`\gamma_t`$, and $`w`$, and mode-weighted averages over Fourier bands. They depend only on geometry (bin edges, band limits, $`\ell_\mathrm{max}`$, and the quadrature rule), not on cosmology, so a caller builds them once and keeps them across cosmologies. No global structure is read and nothing is cached (the code's comments; `cosmolike/README.md`, [lines 462–463](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L462-L463); `cosmolike/covariances/README.md`, [lines 997–1070](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L997-L1070), "From spectra to measured bins").

**How it fits.**
- **Inputs:** angular bin edges in radians, $`\ell_\mathrm{max}`$, and a Gauss–Legendre node count (real space); the integer grid and inclusive band limits (Fourier space). The output rows are caller-owned, possibly padded (row pointers, as `malloc2d` of [cosmolike/basics.c](../basics.c.md) gives). Row order follows the enum [`probe_cov`](gaussian_cov.h.md#probe_cov): row `probe*nbin+bin`.
- **Who calls it:** the production interface, [`covariance_realspace_operator`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_realspace_operator) and [`covariance_bandpower_operator`](components_interface_cov.cpp.md#cosmolike_interfacecovariance_bandpower_operator), and the notebook wrappers, [`covariance_realspace_operator_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_realspace_operator_cpp) and [`covariance_bandpower_operator_cpp`](components_wrapper_cov.cpp.md#cosmolike_interfacecovariance_bandpower_operator_cpp) (registered for Python in [cosmolike/covariances/python_components_cov.cpp](python_components_cov.cpp.md)). No C file calls them: The Python survey assembly builds the operators and hands them to the matrix assemblers of [cosmolike/covariances/assembly_cov.c](assembly_cov.c.md), which apply them through [`gaussian_project_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L235-L431).
- **What it calls:** `malloc1d_int`, `malloc3d`, and `malloc_gslint_glfixed` of [cosmolike/basics.c](../basics.c.md); GSL's fixed Gauss–Legendre rule; SIMDe intrinsics.
- **Output:** the operator rows, overwritten in full.

**The method.**

*1. Real-space kernels* ([`realspace_operator_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/operators_cov.c#L163-L564)). A correlation predicted from a spectrum is $`X(\theta)=\sum_\ell \frac{2\ell+1}{4\pi}\,d^\ell_{m'm}(\theta)\,C_\ell`$, with $`d^\ell_{m'm}`$ Wigner's small rotation matrix: $`d^\ell_{22}`$ for $`\xi_+`$ (acting on EE+BB), $`d^\ell_{2,-2}`$ for $`\xi_-`$ (EE−BB), $`d^\ell_{20}`$ for $`\gamma_t`$, and $`d^\ell_{00}=P_\ell`$ for $`w`$. The operator is the area average of this kernel over the bin,

```math
K_{b\ell}=\frac{2\ell+1}{4\pi}\,\frac{\int_{\theta_\mathrm{lo}}^{\theta_\mathrm{hi}}d\theta\,\sin\theta\,d^\ell_{m'm}(\theta)}{\cos\theta_\mathrm{lo}-\cos\theta_\mathrm{hi}},
```

For $`w`$ this is the bin-averaged weight $`\overline{P^w_\ell}`$ of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 5.12). Their weights for $`\gamma_t`$ and $`\xi_\pm`$ (Eqs. 5.13–5.14) are those of the core's convention below: Since $`P^2_\ell=\sqrt{(\ell+2)!/(\ell-2)!}\,d^\ell_{20}`$, their $`\frac{2\ell+1}{4\pi\ell(\ell+1)}P^2_\ell`$ is $`\frac{2\ell+1}{4\pi}\sqrt{\frac{(\ell-1)(\ell+2)}{\ell(\ell+1)}}\,d^\ell_{20}`$, not this file's kernel. With $`x=\cos\theta`$, $`s=\sin(\theta/2)`$, $`c=\cos(\theta/2)`$, and $`n=\ell-2`$, the code evaluates

```math
d^\ell_{22}=c^4P_n^{(0,4)}(x),\quad d^\ell_{2,-2}=s^4P_n^{(4,0)}(x),\quad d^\ell_{20}=s^2c^2\sqrt{\frac{(\ell+2)(\ell+1)}{\ell(\ell-1)}}\,P_n^{(2,2)}(x),\quad d^\ell_{00}=P_\ell(x),
```

with $`P_n^{(\alpha,\beta)}`$ Jacobi polynomials advanced by their three-term recurrence $`P_{n+1}=(A_nx+B_n)P_n-C_nP_{n-1}`$ (coefficients from DLMF 18.9.1–2, built once per probe and degree). The half-angle factors are computed from $`\sin(\theta/2)`$ directly, so the $`\theta^4`$ smallness of $`d^\ell_{2,-2}`$ survives at tiny separations; the denominator is written $`2\sin\frac{\theta_\mathrm{hi}+\theta_\mathrm{lo}}{2}\sin\frac{\theta_\mathrm{hi}-\theta_\mathrm{lo}}{2}`$ for the same reason. The integral is numerical: Each bin is split into $`\lceil\ell_\mathrm{max}(\theta_\mathrm{hi}-\theta_\mathrm{lo})/128\rceil`$ equal panels, each integrated with the same `nquad`-node rule (64 to 8192 nodes), and every panel's weights are divided by the whole bin's area. Spin rows are zero at $`\ell=0,1`$; the $`w`$ row keeps its monopole and dipole. All angles are in radians; the kernels are dimensionless.

*The spectrum convention.* The kernels act on the spectra of the observed fields (shear normalized so that white shape noise is $`\sigma_\mathrm{comp}^2/n`$). The core's real-space transforms use instead $`\frac{(\ell-1)(\ell+2)}{\ell(\ell+1)}d^\ell_{2,\pm2}`$ for $`\xi_\pm`$ and the square root of that factor times $`d^\ell_{20}`$ for $`\gamma_t`$, so a core spectrum must be multiplied by $`\sqrt{(\ell-1)(\ell+2)/[\ell(\ell+1)]}`$ per source leg, never on the noise, to match them. The code's comment leaves the survey's choice to "its own validation" (question 1).

*2. Fourier bands* ([`bandpower_operator_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/operators_cov.c#L598-L692)). Each integer $`\ell`$ of an inclusive band $`[\ell_1,\ell_2]`$ gets the weight

```math
O_{b\ell}=\frac{2\ell+1}{N_b},\qquad N_b=\sum_{\ell=\ell_1}^{\ell_2}(2\ell+1)=(\ell_2-\ell_1+1)(\ell_2+\ell_1+1),
```

and every column outside the band is zero. Projected on both sides of a Gaussian covariance $`X/[(2\ell+1)f_\mathrm{sky}]`$ with constant $`X`$, it gives $`X/(f_\mathrm{sky}N_b)`$, the $`\Omega_\mathrm{s}(2l+1)\Delta l/4\pi`$ mode count of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. A2) summed over the band; a connected matrix gets no second mode-count division. Overlapping bands are allowed and come out correlated.

**Design.** Both functions validate their arguments and stop with `log_fatal` and `exit(1)`. Each OpenMP worker owns whole output rows, and the two SIMD lanes hold either two quadrature nodes of one bin (their subtotals added once, in a fixed order) or two adjacent multipoles of a band (stored separately), so on one machine the results do not depend on the thread count; the comments note that the last bits can differ between x86 and arm64, where SIMDe does not fuse `fmsub`. Unlike [cosmolike/covariances/gaussian_cov.c](gaussian_cov.c.md), the real-space loop has no `if(!omp_in_parallel())` guard: It allocates one scratch block per `omp_get_max_threads()` and is meant to be called outside a parallel region. The developers' working notes, `references/covariance_operators.md`, record the checks (against 60-digit rotation matrices, SciPy through $`\ell=50000`$, 256 against 512 nodes) and the timing. Mask-dependent weighting of pair separations is not included (the comment).

## Questions for the experts

1. **The spectrum convention for real space.** The operators expect observed-shear spectra, and a core spectrum must be multiplied by $`\sqrt{(\ell-1)(\ell+2)/[\ell(\ell+1)]}`$ per source leg to reproduce the core's transforms; the comment says "which convention a survey should adopt needs its own validation". Which convention does the Roman covariance use, and where is the conversion applied: in [cosmolike/covariances/spectra_cov.c](spectra_cov.c.md) or in the Python survey assembly? **Our reading (Nov 6, 2026, from the papers and code):** The Python survey assembly applies it, not [cosmolike/covariances/spectra_cov.c](spectra_cov.c.md): `survey.py` multiplies by the source-leg factor (lines [120–124](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/survey.py#L120-L124) and [617](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/survey.py#L617)).
2. **Scalar low modes.** The $`w`$ row keeps $`\ell=0,1`$, and the comment asks that an estimator removing them remove them from signal and noise alike. Does the survey assembly remove the monopole and dipole, and in both places? **Our reading (Nov 6, 2026, from the papers and code):** Yes: `survey.py` drops the kernels' columns $`\ell = 0`$ and $`1`$ ([line 650](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike_notebook_utils/covariance/survey.py#L650)), and the Gaussian calls pass `ell_min=2`.

## Tests to run

1. **Called inside a parallel region.** Add an assertion `!omp_in_parallel()` at the entry of `realspace_operator_cov` and build a Roman covariance; it should never fire.
