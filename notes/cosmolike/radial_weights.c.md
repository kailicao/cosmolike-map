## Explanation

**Purpose.** This file holds the radial weight functions (the line-of-sight kernels) of the Limber integrals: for each tracer, the function of distance by which the three-dimensional power spectrum is weighted when it is projected onto the sky. In the notation of Krause & Eifler (2017, Eq. 4),

$$C_{AB}^{ij}(l)=\int d\chi\,\frac{q_A^i(\chi)\,q_B^j(\chi)}{\chi^2}P_{AB}(l/\chi,z(\chi)),$$

and these functions are the $q_A^i$: the lensing convergence, the galaxy density, magnification, redshift-space distortions (RSD), CMB lensing, and the thermal SZ effect. Each is a thin evaluation of a table built elsewhere (the $n(z)$ and lensing efficiencies of `redshift_spline.c`, the growth rate of `cosmo3D.c`) times a prefactor.

**How it fits.**
- **Inputs:** the scale factor $a$ and, from the caller, $f_K(\chi(a))$ or $H(a)/H_0$ (passed in so that the caller computes them once per quadrature node); the globals `cosmology.Omega_m`, `cosmology.coverH0`, `cosmology.h0`, `redshift.shear_nbin`, and `redshift.clustering_nbin` ([[cosmolike/structs.h]]).
- **Who calls it:** the Limber $C_\ell$ builders of [[cosmolike/cosmo2D.c]] (`C_ss_tomo_limber_work`, `C_gs_tomo_limber_work`, `C_gg_tomo_limber_work`, `C_gk_tomo_limber_work`, `C_ks_tomo_limber_work`, the scale-cut `dC_*_dlnk_tomo_limber_work`, and the non-Limber cores `C_gs_tomo_core`, `C_cl_tomo_core`), the cluster files [[cosmolike/cosmo2D_cluster.c]] and [[cosmolike/covariances/nonlimber_cluster_cov.c]] (`cluster_nonlimber_cov`), and the covariance's radial fills ([[cosmolike/covariances/spectra_cov.c#fill_radial_cov|`fill_radial_cov`]], [[cosmolike/covariances/spectra_cov.c#limber_spectra_cov|`limber_spectra_cov`]]). The callers fill tables of kernel values at their Gauss–Legendre nodes once per cosmology and reuse them for every multipole.
- **What it calls:** [[cosmolike/redshift_spline.c#g_tomo|`g_tomo`]], [[cosmolike/redshift_spline.c#g2_tomo|`g2_tomo`]], [[cosmolike/redshift_spline.c#g_lens|`g_lens`]], [[cosmolike/redshift_spline.c#g_cmb|`g_cmb`]], [[cosmolike/redshift_spline.c#nz_lens_photoz|`nz_lens_photoz`]], [[cosmolike/redshift_spline.c#nz_source_photoz|`nz_source_photoz`]], [[cosmolike/cosmo3D.c#f_growth|`f_growth`]], and [[cosmolike/cosmo3D.c#hoverh0|`hoverh0`]]. Those functions keep the caches (keyed on `redshift.random_*`, `nuisance.random_photoz_*`, and `cosmology.random`); this file has none.
- **Output:** a number per call; nothing is written.

**The kernels.** Distances are in units of $c/H_0$, so $H_0/c = 1$ and the lensing prefactor $3H_0^2\Omega_m/(2c^2)$ of Krause & Eifler (2017, Eq. 7) becomes `1.5*cosmology.Omega_m`. With $f_K = f_K(\chi(a))$:

$$W_\kappa^i(a) = \frac{3}{2}\Omega_m\,\frac{f_K}{a}\,g^i(a),\qquad W_\mathrm{mag}^i(a) = \frac{3}{2}\Omega_m\,\frac{f_K}{a}\,g_\mathrm{lens}^i(a),\qquad W_\mathrm{CMB}(a) = \frac{3}{2}\Omega_m\,\frac{f_K}{a}\,g_\mathrm{CMB}(a),$$

where $g^i$ (`g_tomo`) is the lensing efficiency of source bin $i$, the integral in Krause & Eifler (2017), Eq. 7, so that $W_\kappa^i$ is their $q_\kappa^i(\chi)$; $g_\mathrm{lens}^i$ (`g_lens`) is the same integral over the lens $n(z)$, related to the magnification kernel of Fang et al. (2020a, Eq. 2.6) by $W^\mathrm{M} = (b_\mathrm{mag}/2)\,g_\mathrm{lens}^i/\chi$ for a constant $b_\mathrm{mag}$ (flat space); with $k = (\ell+1/2)/\chi$ it follows that their $\tilde\Delta^\mathrm{M}$ (Eq. 4.5) is $b_\mathrm{mag}\,\ell(\ell+1)/(\ell+1/2)^2\,W_\mathrm{mag}^i$, the two factors the callers apply ([[#W_mag|`W_mag`]]); and $g_\mathrm{CMB}(a) = f_K(\chi_\mathrm{CMB}-\chi)/f_K(\chi_\mathrm{CMB})$, the efficiency of the CMB source plane (the comment of [[#W_k|`W_k`]]).

The galaxy-density kernels convert a redshift distribution into a distribution in distance, $dz/d\chi = H(z)/H_0$ in these units:

$$W_\mathrm{gal}^i(a) = n_\mathrm{lens}^i(z)\,\frac{H(z)}{H_0},\qquad W_\mathrm{source}^i(a) = n_\mathrm{source}^i(z)\,\frac{H(z)}{H_0},\qquad z = 1/a-1,$$

which is $q_{\delta_\mathrm{g}}^i(\chi)$ of Krause & Eifler (2017, Eq. 5) when $n^i$ is normalized ($\bar n^i = 1$); whether `nz_lens_photoz` returns a normalized $n(z)$ is settled in `redshift_spline.c`. Galaxy bias is applied by the callers. `W_source` enters the intrinsic-alignment terms, where the callers combine it with the IA amplitude of [[cosmolike/IA.c#IA_A1_Z1|`IA_A1_Z1`]].

**RSD** ([[#W_RSD|`W_RSD`]]) is the Limber form of the RSD transfer function of Fang et al. (2020a, Eq. 4.4), with the density kernel $\tilde\Delta^\mathrm{D} = n\,b\,H/c$ times $f/b$:

$$W_\mathrm{RSD}^i = \frac{1+8l}{(2l+1)^2}\,n^i(z_0)\,\frac{H(z_0)}{H_0}\,f(z_0) - \frac{4}{2l+3}\sqrt{\frac{2l+1}{2l+3}}\;n^i(z_1)\,\frac{H(z_1)}{H_0}\,f(z_1),$$

with $f = d\ln D/d\ln a$ the growth rate (`f_rsd`), $z_0$ at $\chi_0 = l/k$ and $z_1$ at $\chi_1 = (l+1)/k$. The callers pass $l = \ell + 1/2$ (comments in `cosmo2D.c` near line 4290 and in `spectra_cov.c`), so the two points are $\chi_\ell = (\ell+1/2)/k$ and $\chi_{\ell+1} = (\ell+3/2)/k$ as in the paper; the prefactors, however, are then evaluated at $\ell+1/2$ where the paper has $\ell$ (question 1).

**tSZ** ([[#W_y|`W_y`]]): $W_y(a) = \sigma_\mathrm{T}/(m_ec^2\,a^2)$ in code units, after Eq. D9 of arXiv:2005.00009 (the code's comment).

**Design.** Every function except `W_y` checks $0<a<1$ and the bin index and stops the program (`log_fatal`, `exit(1)`) on a bad value, so a kernel evaluated exactly at $a = 1$ ($z = 0$) is an error, not 0. `W2_kappa` is defined but not declared in [[cosmolike/radial_weights.h]], and nothing calls it.

## Not called on the paths documented here

- [[#W2_kappa|`W2_kappa`]]: no caller, and not declared in the header.
- [[#W_y|`W_y`]]: no caller in the compiled code (the tSZ probes are in `future_port_unfinished/`).

## Questions for the experts

1. **The RSD prefactors at $\ell+1/2$.** `W_RSD` uses its argument `l` both for the distances, $\chi_0 = l/k$, and for the prefactors $(1+8l)/(2l+1)^2$ and $4/(2l+3)\sqrt{(2l+1)/(2l+3)}$. The callers pass $l = \ell+1/2$, which places the distances where Fang et al. (2020a, Eq. 4.4) place them, but evaluates the prefactors at $\ell+1/2$ instead of the integer $\ell$ of the paper. The difference is of order $1/\ell$ relative (suspected bug 1 says where it enters). Does a reference evaluate the prefactors at $\ell+1/2$, or should they take $\ell = l - 1/2$? **Our reading (Nov 6, 2026, from the papers and code):** Fang et al. evaluate the distances at $\chi_\ell = (\ell+\frac12)/k$ but the prefactors at the integer $\ell$, from the recurrence relations of the spherical Bessel functions, and give no reason for $\ell+\frac12$ (Fang et al. 2020a, arXiv:1911.11947, Eq. 4.4 and the text after Eq. 4.5). By the paper, the prefactors would take $\ell = l - \frac12$ (suspected bug 1).
2. **`W_y` constants.** The Thomson cross-section $7.012\times10^{-74}$ ($\mathrm{Mpc}^2$) and the conversion $5.6131\times10^{-38}$ from MeV to $G(M_\odot/h)^2/(c/H_0)$ are hard-coded (the Thomson cross-section of CODATA, $6.6525\times10^{-29}\ \mathrm{m}^2$, is $6.987\times10^{-74}\ \mathrm{Mpc}^2$, 0.4% below the code's value; which value applies?); `W_y` has no check of $a$, and nothing in the compiled code calls it (the tSZ probes are in `future_port_unfinished/`). Should it stay in the compiled library? **Our reading (Nov 6, 2026, from the papers and code):** The CODATA value applies: $\sigma_\mathrm{T} = 6.6524587\times10^{-29}\ \mathrm{m}^2$ is $6.987\times10^{-74}\ \mathrm{Mpc}^2$, and the code's $7.012\times10^{-74}$ is what a megaparsec rounded to $3.08\times10^{22}\ \mathrm{m}$ gives (CODATA 2022, the NIST value of the Thomson cross section; suspected bug 2). `W_y` has no caller (not called on the paths documented here).

## Tests to run

1. **The range check at $a = 1$** (the kernels). Log the largest $a$ each caller passes for the Roman setup, including the covariance's radial panels (last edge at $z = 10^{-5}$); every value should stay strictly below 1, or the run would stop.
2. **The RSD prefactors** (suspected bug 1). Compute the Roman 3x2pt data vector with the prefactors at $l$ and at $l - \frac12$ and take $\Delta\chi^2$ under the Roman covariance; a value far below 1 means the choice does not matter for Roman.

## Bugs, by priority

1. **(a)** **Suspected; small, not measured.** [[#W_RSD|`W_RSD`]], lines 223–227: The callers pass $l = \ell+\frac12$, which places the distances $\chi_0 = l/k$ and $\chi_1 = (l+1)/k$ where Fang et al. (2020a, Eq. 4.4) place them, but the same $l$ enters the prefactors $(1+8l)/(2l+1)^2$ and $4/(2l+3)\sqrt{(2l+1)/(2l+3)}$, which the paper evaluates at the integer $\ell$ (question 1). The paths that run by default are clustering ([[cosmolike/cosmo2D.c]], `C_gg_tomo_limber_work`, line 5586, under `include_RSD_GG = 1`) and the covariance ([[cosmolike/covariances/spectra_cov.c]], line 1357, with `ell_shift = l+0.5`, line 1324); the galaxy–galaxy lensing call (`cosmo2D.c`, line 4302) is off by default (`include_RSD_GS = 0`, line 62). Each prefactor is then changed by about $-1/(2\ell)$ relative at large $\ell$; since the kernel is a difference of two nearly equal terms, the change of the kernel itself is of order $1/\ell$ and not computed here. For Roman, clustering is non-Limber below $\ell = 150$ (`adopt_limber_gg: 0`, `likelihood/combo_3x2pt.yaml`, line 23; `LMAX_NOLIMBER = 150`, [[cosmolike/structs.c]], line 42), where this Limber kernel enters only through the difference $C^\mathrm{Limber}(P_\mathrm{NL}) - C^\mathrm{Limber}(P_\mathrm{lin})$ (`cosmo2D.c`, lines 172–181); so the effect is not obviously largest at the lowest multipoles. The convention is already in the earliest commit of the core's history (69e5aeb, Nov 13, 2020, `radial_weights.c`, line 68 there), so it predates the CoCoA history. A test: compute $\Delta\chi^2$ of the Roman data vector between the two choices of the prefactors under the Roman covariance. **A possible fix:** Evaluate the prefactors at $\ell = l - \frac12$ (or pass $\ell$ and $\chi_0$ separately).
2. **(d)** **Suspected.** Matters only if `W_y` is kept: [[#W_y|`W_y`]], line 275, takes the Thomson cross-section as $7.012\times10^{-74}\ \mathrm{Mpc}^2$, 0.4% above the CODATA value, $6.987\times10^{-74}\ \mathrm{Mpc}^2$, as a megaparsec rounded to $3.08\times10^{22}\ \mathrm{m}$ gives (question 2). **A possible fix:** Use $6.987\times10^{-74}$, or compute it from the CODATA value in metres and the megaparsec of the code's constants.

### W_kappa

The convergence kernel of source bin `nz`, $\frac{3}{2}\Omega_m\,(f_K/a)\,g^i(a)$: Krause & Eifler (2017), Eq. 7, in units of $c/H_0$.

### W2_kappa

$\left(\frac{3}{2}\Omega_m f_K/a\right)^2 g_2^i(a)$, with `g2_tomo` the integral of the squared efficiency over the source $n(z)$, not the square of the integral. Not called.

### W_mag

The magnification kernel of lens bin `nz`: the convergence prefactor times the lensing efficiency of the lens sample, `g_lens`. The magnification bias $b_\mathrm{mag}^i$ (`nuisance.gb[4][i]`) and the multipole prefactor $\ell(\ell+1)/(\ell+1/2)^2$ are applied by the callers.

### W_gal

$n_\mathrm{lens}^i(z)\,H/H_0$: the lens bin's density per unit comoving distance. The photo-z shift and stretch enter inside `nz_lens_photoz`.

### W_source

$n_\mathrm{source}^i(z)\,H/H_0$, for the intrinsic-alignment terms.

### f_rsd

The growth rate $f(z) = d\ln D/d\ln a$ at $z = 1/a-1$, read from the third row of `cosmology.G` by [[cosmolike/cosmo3D.c#f_growth|`f_growth`]]. The developers' working notes (`references/fable_review_growth_factor.md`, "Growth rate f") discuss the accuracy of this $f$ when the growth table is sampled at a horizon-scale $k$.

### W_RSD

The Limber RSD kernel (equation above), evaluated at two scale factors `a0`, `a1` that the caller computes from $\chi_0$ and $\chi_1$. Each call reads the lens $n(z)$, $H/H_0$, and $f$ twice.

### W_k

The CMB-lensing convergence kernel, with the CMB as a single source plane.

### W_y

The Compton-$y$ kernel $\sigma_\mathrm{T}/(m_ec^2a^2)$, with $\sigma_\mathrm{T}$ converted from $\mathrm{Mpc}^2$ to $(c/H_0)^2$ through `coverH0/h0` (the Hubble distance in Mpc) and the electron rest energy, 0.511 MeV, to $G(M_\odot/h)^2/(c/H_0)$.
