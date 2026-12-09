## Explanation

**Purpose.** This file holds the radial weight functions (the line-of-sight kernels) of the Limber integrals: for each tracer, the function of distance by which the three-dimensional power spectrum is weighted when it is projected onto the sky. In the notation of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 4),

```math
C_{AB}^{ij}(l)=\int d\chi\,\frac{q_A^i(\chi)\,q_B^j(\chi)}{\chi^2}P_{AB}(l/\chi,z(\chi)),
```

and these functions are the $`q_A^i`$: the lensing convergence, the galaxy density, magnification, redshift-space distortions (RSD), CMB lensing, and the thermal SZ effect. Each is a thin evaluation of a table built elsewhere (the $`n(z)`$ and lensing efficiencies of `redshift_spline.c`, the growth rate of `cosmo3D.c`) times a prefactor.

**How it fits.**
- **Inputs:** the scale factor $`a`$ and, from the caller, $`f_K(\chi(a))`$ or $`H(a)/H_0`$ (passed in so that the caller computes them once per quadrature node); the globals `cosmology.Omega_m`, `cosmology.coverH0`, `cosmology.h0`, `redshift.shear_nbin`, and `redshift.clustering_nbin` ([cosmolike/structs.h](structs.h.md)).
- **Who calls it:** the Limber $`C_\ell`$ builders of [cosmolike/cosmo2D.c](cosmo2D.c.md) (`C_ss_tomo_limber_work`, `C_gs_tomo_limber_work`, `C_gg_tomo_limber_work`, `C_gk_tomo_limber_work`, `C_ks_tomo_limber_work`, the scale-cut `dC_*_dlnk_tomo_limber_work`, and the non-Limber cores `C_gs_tomo_core`, `C_cl_tomo_core`), the cluster files [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) and [cosmolike/covariances/nonlimber_cluster_cov.c](covariances/nonlimber_cluster_cov.c.md) (`cluster_nonlimber_cov`), and the covariance's radial fills ([`fill_radial_cov`](covariances/spectra_cov.c.md#fill_radial_cov), [`limber_spectra_cov`](covariances/spectra_cov.c.md#limber_spectra_cov)). The callers fill tables of kernel values at their Gauss–Legendre nodes once per cosmology and reuse them for every multipole.
- **What it calls:** [`g_tomo`](redshift_spline.c.md#g_tomo), [`g2_tomo`](redshift_spline.c.md#g2_tomo), [`g_lens`](redshift_spline.c.md#g_lens), [`g_cmb`](redshift_spline.c.md#g_cmb), [`nz_lens_photoz`](redshift_spline.c.md#nz_lens_photoz), [`nz_source_photoz`](redshift_spline.c.md#nz_source_photoz), [`f_growth`](cosmo3D.c.md#f_growth), and [`hoverh0`](cosmo3D.c.md#hoverh0). Those functions keep the caches (keyed on `redshift.random_*`, `nuisance.random_photoz_*`, and `cosmology.random`); this file has none.
- **Output:** a number per call; nothing is written.

**The kernels.** Distances are in units of $`c/H_0`$, so $`H_0/c = 1`$ and the lensing prefactor $`3H_0^2\Omega_m/(2c^2)`$ of Krause & Eifler (2017, Eq. 7) becomes `1.5*cosmology.Omega_m`. With $`f_K = f_K(\chi(a))`$:

```math
W_\kappa^i(a) = \frac{3}{2}\Omega_m\,\frac{f_K}{a}\,g^i(a),\qquad W_\mathrm{mag}^i(a) = \frac{3}{2}\Omega_m\,\frac{f_K}{a}\,g_\mathrm{lens}^i(a),\qquad W_\mathrm{CMB}(a) = \frac{3}{2}\Omega_m\,\frac{f_K}{a}\,g_\mathrm{CMB}(a),
```

where $`g^i`$ (`g_tomo`) is the lensing efficiency of source bin $`i`$, the integral in Krause & Eifler (2017), Eq. 7, so that $`W_\kappa^i`$ is their $`q_\kappa^i(\chi)`$; $`g_\mathrm{lens}^i`$ (`g_lens`) is the same integral over the lens $`n(z)`$, related to the magnification kernel of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 2.6) by $`W^\mathrm{M} = (b_\mathrm{mag}/2)\,g_\mathrm{lens}^i/\chi`$ for a constant $`b_\mathrm{mag}`$ (flat space); with $`k = (\ell+1/2)/\chi`$ it follows that their $`\tilde\Delta^\mathrm{M}`$ (Eq. 4.5) is $`b_\mathrm{mag}\,\ell(\ell+1)/(\ell+1/2)^2\,W_\mathrm{mag}^i`$, the two factors the callers apply ([`W_mag`](#w_mag)); and $`g_\mathrm{CMB}(a) = f_K(\chi_\mathrm{CMB}-\chi)/f_K(\chi_\mathrm{CMB})`$, the efficiency of the CMB source plane (the comment of [`W_k`](#w_k)).

The galaxy-density kernels convert a redshift distribution into a distribution in distance, $`dz/d\chi = H(z)/H_0`$ in these units:

```math
W_\mathrm{gal}^i(a) = n_\mathrm{lens}^i(z)\,\frac{H(z)}{H_0},\qquad W_\mathrm{source}^i(a) = n_\mathrm{source}^i(z)\,\frac{H(z)}{H_0},\qquad z = 1/a-1,
```

which is $`q_{\delta_\mathrm{g}}^i(\chi)`$ of Krause & Eifler (2017, Eq. 5) when $`n^i`$ is normalized ($`\bar n^i = 1`$); whether `nz_lens_photoz` returns a normalized $`n(z)`$ is settled in `redshift_spline.c`. Galaxy bias is applied by the callers. `W_source` enters the intrinsic-alignment terms, where the callers combine it with the IA amplitude of [`IA_A1_Z1`](IA.c.md#ia_a1_z1).

**RSD** ([`W_RSD`](#w_rsd)) is the Limber form of the RSD transfer function of Fang et al. (2020a, Eq. 4.4), with the density kernel $`\tilde\Delta^\mathrm{D} = n\,b\,H/c`$ times $`f/b`$:

```math
W_\mathrm{RSD}^i = \frac{1+8l}{(2l+1)^2}\,n^i(z_0)\,\frac{H(z_0)}{H_0}\,f(z_0) - \frac{4}{2l+3}\sqrt{\frac{2l+1}{2l+3}}\;n^i(z_1)\,\frac{H(z_1)}{H_0}\,f(z_1),
```

with $`f = d\ln D/d\ln a`$ the growth rate (`f_rsd`), $`z_0`$ at $`\chi_0 = l/k`$ and $`z_1`$ at $`\chi_1 = (l+1)/k`$. The callers pass $`l = \ell + 1/2`$ (comments in `cosmo2D.c` near [line 4290](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L4290) and in `spectra_cov.c`), so the two points are $`\chi_\ell = (\ell+1/2)/k`$ and $`\chi_{\ell+1} = (\ell+3/2)/k`$ as in the paper; the prefactors, however, are then evaluated at $`\ell+1/2`$ where the paper has $`\ell`$ (question 1).

**tSZ** ([`W_y`](#w_y)): $`W_y(a) = \sigma_\mathrm{T}/(m_ec^2\,a^2)`$ in code units, after Eq. D9 of arXiv:2005.00009 (the code's comment).

**Design.** Every function except `W_y` checks $`0\lt{}a\lt{}1`$ and the bin index and stops the program (`log_fatal`, `exit(1)`) on a bad value, so a kernel evaluated exactly at $`a = 1`$ ($`z = 0`$) is an error, not 0. `W2_kappa` is defined but not declared in [cosmolike/radial_weights.h](radial_weights.h.md), and nothing calls it.

## Not called on the paths documented here

- [`W2_kappa`](#w2_kappa): no caller, and not declared in the header.
- [`W_y`](#w_y): no caller in the compiled code (the tSZ probes are in `future_port_unfinished/`).

## Questions for the experts

1. **The RSD prefactors at $`\ell+1/2`$.** `W_RSD` uses its argument `l` both for the distances, $`\chi_0 = l/k`$, and for the prefactors $`(1+8l)/(2l+1)^2`$ and $`4/(2l+3)\sqrt{(2l+1)/(2l+3)}`$. The callers pass $`l = \ell+1/2`$, which places the distances where Fang et al. (2020a, Eq. 4.4) place them, but evaluates the prefactors at $`\ell+1/2`$ instead of the integer $`\ell`$ of the paper. The difference is of order $`1/\ell`$ relative (suspected bug 1 says where it enters). Does a reference evaluate the prefactors at $`\ell+1/2`$, or should they take $`\ell = l - 1/2`$? **Our reading (Nov 6, 2026, from the papers and code):** Fang et al. evaluate the distances at $`\chi_\ell = (\ell+\frac12)/k`$ but the prefactors at the integer $`\ell`$, from the recurrence relations of the spherical Bessel functions, and give no reason for $`\ell+\frac12`$ (Fang et al. 2020a, arXiv:1911.11947, Eq. 4.4 and the text after Eq. 4.5). By the paper, the prefactors would take $`\ell = l - \frac12`$ (suspected bug 1).
2. **`W_y` constants.** The Thomson cross-section $`7.012\times10^{-74}`$ ($`\mathrm{Mpc}^2`$) and the conversion $`5.6131\times10^{-38}`$ from $`\mathrm{MeV}`$ to $`G(M_\odot/h)^2/(c/H_0)`$ are hard-coded (the Thomson cross-section of CODATA, $`6.6525\times10^{-29}\,\mathrm{m}^2`$, is $`6.987\times10^{-74}\,\mathrm{Mpc}^2`$, 0.4% below the code's value; which value applies?); `W_y` has no check of $`a`$, and nothing in the compiled code calls it (the tSZ probes are in `future_port_unfinished/`). Should it stay in the compiled library? **Our reading (Nov 6, 2026, from the papers and code):** The CODATA value applies: $`\sigma_\mathrm{T} = 6.6524587\times10^{-29}\,\mathrm{m}^2`$ is $`6.987\times10^{-74}\,\mathrm{Mpc}^2`$, and the code's $`7.012\times10^{-74}`$ is what a megaparsec rounded to $`3.08\times10^{22}\,\mathrm{m}`$ gives (CODATA 2022, the NIST value of the Thomson cross section; suspected bug 2). `W_y` has no caller (not called on the paths documented here).

## Tests to run

1. **The range check at $`a = 1`$** (the kernels). Log the largest $`a`$ each caller passes for the Roman setup, including the covariance's radial panels (last edge at $`z = 10^{-5}`$); every value should stay strictly below 1, or the run would stop. **Run (Nov 20, 2026), with the translation:** In DC1's real-space vector in pure Python (every call seen), the largest scale factors are 0.99987 (`W_kappa`, `W_source`), 0.998 (`W_mag`), and 0.993 (`W_gal`, `W_RSD`); in the covariance at the coarse setting, 0.999999 in the calls made from Python (`W_gal`, `W_source`; calls inside the compiled kernels were not seen). **Run (Dec 3, 2026), with the translation:** In one real-space data vector of DC1 (the plain loops), the largest scale factor passed to a radial kernel is 0.99987 (`W_kappa` and `W_source`, from `C_ss_tomo_limber_work`); in the covariance's first stage at full accuracy, 0.9999990. All stay below 1. Not covered: the Fourier-space vector, and the covariance after its first stage.
2. **The RSD prefactors** (suspected bug 1). Compute the Roman 3x2pt data vector with the prefactors at $`l`$ and at $`l - \frac12`$ and take $`\Delta\chi^2`$ under the Roman covariance; a value far below 1 means the choice does not matter for Roman. **Run (Nov 20, 2026), with the translation:** With the prefactors at $`l - \frac12`$, DC1's real-space vector moves by $`\Delta\chi^2 = 1.1\times10^{-6}`$ (only $`w(\theta)`$, by at most $`1.8\times10^{-5}`$ of an entry), and the Roman Fourier project's vector by $`2.4\times10^{-9}`$ (only $`C_{gg}`$), each under the challenge's covariance. **Run (Dec 3, 2026):** DC1's data vector with the prefactors at $`\ell`$ in place of $`\ell + \frac12`$ (the two line-of-sight points unchanged) differs by $`\Delta\chi^2 = 1.1\times10^{-6}`$ under DC1's covariance; only $`w(\theta)`$ changes, by at most $`1.1\times10^{-4}`$ of an error bar. So, for DC1's vector, suspected bug 1 does not matter. Not covered: the covariance's call (`spectra_cov.c`), and a setup with smaller angular scales kept in $`w(\theta)`$.

## Bugs, by priority

1. **(a)** **Suspected; small on DC1's data vector ($`\Delta\chi^2 = 1.1\times10^{-6}`$, test 2), not measured in the covariance.** [`W_RSD`](#w_rsd), [lines 223–227](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/radial_weights.c#L223-L227): The callers pass $`l = \ell+\frac12`$, which places the distances $`\chi_0 = l/k`$ and $`\chi_1 = (l+1)/k`$ where Fang et al. (2020a, Eq. 4.4) place them, but the same $`l`$ enters the prefactors $`(1+8l)/(2l+1)^2`$ and $`4/(2l+3)\sqrt{(2l+1)/(2l+3)}`$, which the paper evaluates at the integer $`\ell`$ (question 1). The paths that run by default are clustering ([cosmolike/cosmo2D.c](cosmo2D.c.md), `C_gg_tomo_limber_work`, [line 5586](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L5586), under `include_RSD_GG = 1`) and the covariance ([cosmolike/covariances/spectra_cov.c](covariances/spectra_cov.c.md), [line 1357](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/spectra_cov.c#L1357), with `ell_shift = l+0.5`, [line 1324](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/spectra_cov.c#L1324)); the galaxy–galaxy lensing call (`cosmo2D.c`, [line 4302](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L4302)) is off by default (`include_RSD_GS = 0`, [line 62](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L62)). Each prefactor is then changed by about $`-1/(2\ell)`$ relative at large $`\ell`$; since the kernel is a difference of two nearly equal terms, the change of the kernel itself is of order $`1/\ell`$ and not computed here. For Roman, clustering is non-Limber below $`\ell = 150`$ (`adopt_limber_gg: 0`, `likelihood/combo_3x2pt.yaml`, [line 23](https://github.com/CosmoLike/cocoa_roman_real/blob/0559522/likelihood/combo_3x2pt.yaml#L23); `LMAX_NOLIMBER = 150`, [cosmolike/structs.c](structs.c.md), [line 42](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.c#L42)), where this Limber kernel enters only through the difference $`C^\mathrm{Limber}(P_\mathrm{NL}) - C^\mathrm{Limber}(P_\mathrm{lin})`$ (`cosmo2D.c`, [lines 172–181](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L172-L181)); so the effect is not obviously largest at the lowest multipoles. The convention is already in the earliest commit of the core's history (69e5aeb, Nov 13, 2020, `radial_weights.c`, [line 68](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/radial_weights.c#L68) there), so it predates the CoCoA history. A test: compute $`\Delta\chi^2`$ of the Roman data vector between the two choices of the prefactors under the Roman covariance. **A possible fix:** Evaluate the prefactors at $`\ell = l - \frac12`$ (or pass $`\ell`$ and $`\chi_0`$ separately).
2. **(d)** **Suspected.** Matters only if `W_y` is kept: [`W_y`](#w_y), [line 275](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/radial_weights.c#L275), takes the Thomson cross-section as $`7.012\times10^{-74}\,\mathrm{Mpc}^2`$, 0.4% above the CODATA value, $`6.987\times10^{-74}\,\mathrm{Mpc}^2`$, as a megaparsec rounded to $`3.08\times10^{22}\,\mathrm{m}`$ gives (question 2). **A possible fix:** Use $`6.987\times10^{-74}`$; the core defines no megaparsec in meters from which to compute it.

### W_kappa

The convergence kernel of source bin `nz`, $`\frac{3}{2}\Omega_m\,(f_K/a)\,g^i(a)`$: Krause & Eifler (2017), Eq. 7, in units of $`c/H_0`$.

### W2_kappa

$`\left(\frac{3}{2}\Omega_m f_K/a\right)^2 g_2^i(a)`$, with `g2_tomo` the integral of the squared efficiency over the source $`n(z)`$, not the square of the integral. Not called.

### W_mag

The magnification kernel of lens bin `nz`: the convergence prefactor times the lensing efficiency of the lens sample, `g_lens`. The magnification bias $`b_\mathrm{mag}^i`$ (`nuisance.gb[4][i]`) and the multipole prefactor $`\ell(\ell+1)/(\ell+1/2)^2`$ are applied by the callers.

### W_gal

$`n_\mathrm{lens}^i(z)\,H/H_0`$: the lens bin's density per unit comoving distance. The photo-z shift and stretch enter inside `nz_lens_photoz`.

### W_source

$`n_\mathrm{source}^i(z)\,H/H_0`$, for the intrinsic-alignment terms.

### f_rsd

The growth rate $`f(z) = d\ln D/d\ln a`$ at $`z = 1/a-1`$, read from the third row of `cosmology.G` by [`f_growth`](cosmo3D.c.md#f_growth). The developers' working notes (`references/fable_review_growth_factor.md`, "Growth rate f") discuss the accuracy of this $`f`$ when the growth table is sampled at a horizon-scale $`k`$.

### W_RSD

The Limber RSD kernel (equation above), evaluated at two scale factors `a0`, `a1` that the caller computes from $`\chi_0`$ and $`\chi_1`$. Each call reads the lens $`n(z)`$, $`H/H_0`$, and $`f`$ twice.

### W_k

The CMB-lensing convergence kernel, with the CMB as a single source plane.

### W_y

The Compton-$`y`$ kernel $`\sigma_\mathrm{T}/(m_ec^2a^2)`$, with $`\sigma_\mathrm{T}`$ converted from $`\mathrm{Mpc}^2`$ to $`(c/H_0)^2`$ through `coverH0/h0` (the Hubble distance in $`\mathrm{Mpc}`$) and the electron rest energy, $`0.511\,\mathrm{MeV}`$, to $`G(M_\odot/h)^2/(c/H_0)`$.
