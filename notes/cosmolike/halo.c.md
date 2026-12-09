## Explanation

**Purpose.** This file is CosmoLike's halo model: the halo mass function, the linear halo bias, and the concentration (the "halo demographics"), the Fourier transform of the NFW profile, the halo occupation distribution (HOD) of the lens galaxies, and from these the galaxy-matter and galaxy-galaxy power spectra $`P_\mathrm{gm}(k,a)`$ and $`P_\mathrm{gg}(k,a)`$ used when the galaxy bias model is the HOD. A last section tabulates the halo-model intrinsic alignments of Fortuna et al. ([2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.501.2983F), arXiv:2003.02700), the satellites' 1-halo terms. The file's own comments are long and precise (the developers' working notes, `SKILL.md`, take "the detailed function headers in `halo.c`" as their documentation model); this page summarizes them and links the pieces. The halo-model matter spectrum $`P_\mathrm{mm}`$ and the tSZ spectra (`p_mm`, `p_my`, `p_yy`, the gas profiles `u_KS`) are no longer here: The file header says they are kept, not compiled, in `future_port_unfinished/` (`halo_pmm.c`, `halo_tsz.c`), outside the site.

**How it fits.**
- **Inputs:** the cold-matter variance $`\sigma^2_\mathrm{cb}(M,a)`$ and its mass slope from [`sigma2`](cosmo3D.c.md#sigma2) and [`dlnsigma_dlnm_field`](cosmo3D.c.md#dlnsigma_dlnm_field), the cold density parameter from [`omega_halo_field`](cosmo3D.c.md#omega_halo_field), the nonlinear matter spectrum [`Pdelta`](cosmo3D.c.md#pdelta), the lens and source ranges in $`a`$ from [`amin_lens`](redshift_spline.c.md#amin_lens), [`amax_lens`](redshift_spline.c.md#amax_lens), [`amin_source`](redshift_spline.c.md#amin_source), [`amax_source`](redshift_spline.c.md#amax_source), and the globals ([cosmolike/structs.h](structs.h.md)): `like.halo_model[0..3]` (the model menu, defaults 0 in [cosmolike/structs.c](structs.c.md)), `nuisance.hod[ni][0..5]` and `nuisance.gc[ni]` (the lens HOD, set by [`set_nuisance_hod_cpp`](halo_wrapper.cpp.md#cosmolike_interfaceset_nuisance_hod_cpp) or by [`set_HOD`](#set_hod)), `nuisance.ia_halo`, `nuisance.ia_red`, `nuisance.ia_hod` (the IA population, set by [`set_nuisance_ia_halo_cpp`](halo_wrapper.cpp.md#cosmolike_interfaceset_nuisance_ia_halo_cpp)), `limits.halo_m` ($`10^4`$ to $`10^{17}\,M_\odot/h`$), `limits.k_cH0`, `cosmology.rho_crit`, `cosmology.Omega_m`, `cosmology.coverH0`, and the `Ntable.halo_*` sizes and `Ntable.high_def_integration`.
- **Who calls it:** the Limber $`C_\ell`$ builders of [cosmolike/cosmo2D.c](cosmo2D.c.md) ([`C_gs_tomo_limber_work`](cosmo2D.c.md#c_gs_tomo_limber_work) reads `p_gm`; [`C_gg_tomo_limber_work`](cosmo2D.c.md#c_gg_tomo_limber_work) reads `p_gg` and `p_gm`; those two and [`C_ss_tomo_limber_work`](cosmo2D.c.md#c_ss_tomo_limber_work) read the IA readers); the cluster halo tables of [`cluster_mass_tables`](halo_cluster.c.md#cluster_mass_tables), the covariance's halo moments ([`halo_moments_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L226-L825), [`halo_samples_cluster_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cluster_cov.c#L101-L340)) and [`tinker_emulator_massfunc_emuonly`](tinker_emulator.c.md#tinker_emulator_massfunc_emuonly), which use `fnu`, `hb1nu`, `conc`, `dlognudlogm`, and `u_nfw_c`; and the Python bindings of [cosmolike/halo_wrapper.cpp](halo_wrapper.cpp.md), which expose nearly every public function.
- **What it calls in other files:** besides the inputs above, [`spline_coeffs_uniform`](basics.c.md#spline_coeffs_uniform), [`interpol1d`](basics.c.md#interpol1d), [`interpol2d`](basics.c.md#interpol2d), [`simd_horizontal_sum`](basics.c.md#simd_horizontal_sum), [`zmean`](redshift_spline.c.md#zmean), GSL's Gauss–Legendre rules, `gsl_sf_Si`, `gsl_sf_Ci`, and `gsl_sf_erf_e`.
- **Outputs:** numbers per call; [`set_HOD`](#set_hod) also writes `nuisance.hod[ni]`, `nuisance.gc[ni]`, and `nuisance.gb[0][ni]`. Nothing is written to disk.

**Units** (file header). $`k`$ in $`(c/H_0)^{-1}`$, lengths in $`c/H_0`$, masses in $`M_\odot/h`$, $`P(k)`$ in $`(c/H_0)^3`$, and $`\rho_\mathrm{crit}=`$ `cosmology.rho_crit` $`=7.4775\times10^{21}\,M_\odot/h`$ per $`(c/H_0)^3`$. Two constants: $`\delta_c=1.686`$ and $`\Delta=200`$, the overdensity with respect to the mean matter density, $`M=\frac{4\pi}{3}R_\Delta^3\,\Delta\,\rho_\mathrm{crit}\Omega_m`$ (comoving, so $`R_\Delta`$ does not depend on $`a`$). This is the $`\Delta=200\bar\rho`$ of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), §2.1.1).

**Halo demographics.** A halo of mass $`M`$ is labeled by its peak height $`\nu=\delta_c/\sigma_\mathrm{cb}(M,a)`$, with $`\sigma_\mathrm{cb}`$ the variance of the cold dark matter plus baryons (no single growth factor when neutrinos free-stream). The mass function is written through the multiplicity function $`f(\nu)`$ ([`fnu`](#fnu)):

```math
\frac{dn}{d\ln M}=\frac{\rho_\mathrm{cb}}{M}\,\nu f(\nu)\,\frac{d\ln\nu}{d\ln M},\qquad \rho_\mathrm{cb}=\rho_\mathrm{crit}(\Omega_m-\Omega_\nu),
```

the $`dn/dM`$ of Krause & Eifler (2017, §2.1.1), with $`d\ln\nu/d\ln M`$ from [`dlognudlogm`](#dlognudlogm) and $`\rho_\mathrm{cb}`$ from `omega_halo_field`. The defaults are the Tinker et al. ([2010](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T)) $`f(\nu)`$ and bias $`b_\mathrm{h}(\nu)`$ ([`hb1nu`](#hb1nu)) and the Bhattacharya et al. ([2013](https://ui.adsabs.harvard.edu/abs/2013ApJ...766...32B)) concentration $`c(M,a)`$ ([`conc`](#conc)); `like.halo_model[0..2]` select the alternatives (Tinker et al. [2008](https://ui.adsabs.harvard.edu/abs/2008ApJ...688..709T), Sheth, Mo & Tormen [2001](https://ui.adsabs.harvard.edu/abs/2001MNRAS.323....1S), Duffy et al. [2008](https://ui.adsabs.harvard.edu/abs/2008MNRAS.390L..64D); constants in [cosmolike/halo.h](halo.h.md)). The developers' working notes, `references/halo_model_options.md`, record the menu, its validation against pyccl, and its caveats. The amplitude of the Tinker 2010 $`f(\nu)`$ is not fitted but fixed at every $`a`$ by the consistency relation $`\int b(\nu)f(\nu)\,d\nu=1`$ ([`tinker_alpha`](#tinker_alpha)). [`bias_norm`](#bias_norm) measures how much of that integral the finite mass range covers.

**The NFW profile.** [`u_nfw_c`](#u_nfw_c) gives the normalized transform $`\tilde u_\mathrm{m}(k,M)`$ of Krause & Eifler (2017, Eq. 12), truncated at $`r_\Delta`$, with $`x=kr_s=kr_\Delta/c`$ and $`m(c)=\ln(1+c)-c/(1+c)`$:

```math
\tilde u_\mathrm{m}\,m(c)=\sin x\,[\mathrm{Si}(x_u)-\mathrm{Si}(x)]-\frac{\sin cx}{x_u}+\cos x\,[\mathrm{Ci}(x_u)-\mathrm{Ci}(x)],\qquad x_u=(1+c)x.
```

The code writes it through the smooth auxiliary functions $`f(t)`$, $`g(t)`$ of Abramowitz & Stegun 5.2.6–5.2.7, which removes the oscillating parts analytically,

```math
\tilde u_\mathrm{m}\,m(c)=[g(x)-g(x_u)]+2g(x_u)\sin^2(cx/2)+[f(x_u)-1/x_u]\sin(cx),
```

and tabulates $`f`$ and $`G=g+\ln t`$ once on a dense $`\ln t`$ grid ([`nfw_table`](#nfw_table)), with the asymptotic series above $`t=50`$ ([`nfw_um`](#nfw_um)). [`nfw_um4`](#nfw_um4) and its helpers (`nfw_fmadd4`, `nfw_fnmadd4`, `nfw_pos4`, `nfw_read4`, `nfw_sin4`, `nfw_series_step4`, `nfw_G_asym4`) do the same on four mass nodes at once with SIMDe vectors, built so that each lane is bitwise the scalar result (fused multiply-adds exactly where the scalar path fuses).

**The HOD** (the GALAXY PROFILES banner). For lens bin `ni`, with `nuisance.hod[ni]` $`=\{\log_{10}M_\mathrm{min},\sigma_{\lg M},\log_{10}M_1,\log_{10}M_0,\alpha,f_c\}`$:

```math
\langle N|M\rangle=f_c N_c(M)+N_s(M),\quad N_c=\tfrac12\left[1+\mathrm{erf}\!\left(\frac{\log_{10}M-\log_{10}M_\mathrm{min}}{\sigma_{\lg M}}\right)\right],\quad N_s=N_c\left(\frac{M-M_0}{M_1}\right)^{\alpha}
```

([`HOD_nc`](#hod_nc), [`HOD_ns`](#hod_ns), [`HOD_fc`](#hod_fc)). This is the form of Krause & Eifler (2017, Eqs. 22–23), whose $`M_1'`$ is $`M_1`$ here and whose $`\sigma_{\ln M}`$ is a width in $`\log_{10}M`$ here; the code's comments cite Zehavi et al. ([2011](https://ui.adsabs.harvard.edu/abs/2011ApJ...736...59Z), Eq. 7) and Coupon et al. ([2012](https://ui.adsabs.harvard.edu/abs/2012A%26A...542A...5C)), and note that the HOD does not evolve with $`a`$. $`f_c`$ multiplies the centrals only, and the satellites carry the factor $`N_c`$ (no satellites without a central). [`hod_tables`](#hod_tables) tabulates the galaxy density and the mean galaxy bias,

```math
n_\mathrm{g}(a)=\int d\ln M\,\frac{dn}{d\ln M}\langle N|M\rangle,\qquad b_\mathrm{g}(a)=\frac{1}{n_\mathrm{g}}\int d\ln M\,\frac{dn}{d\ln M}\,b_\mathrm{h}(\nu)\langle N|M\rangle,
```

read by [`ngal`](#ngal) and [`bgal`](#bgal) (the $`b_{\mathrm{HOD}}(z)`$ of Krause & Eifler 2017, Eq. 24).

**The galaxy spectra** (the HALO MODEL POWER SPECTRA banner). In the notation of the code's comments (Cooray & Hu [2001](https://ui.adsabs.harvard.edu/abs/2001ApJ...554...56C); the $`I^\alpha_A`$ of Krause & Eifler 2017, Eq. A9), the template is $`P_{XY}=I^0_{XY}+I^1_XI^1_YP_\mathrm{lin}`$ (Eq. A10). The galaxy spectra replace the 2-halo term by $`b_\mathrm{g}`$ times the nonlinear matter spectrum, "DES convention" in the comment:

```math
P_\mathrm{gm}=b_\mathrm{g}P_\delta+\frac{1}{n_\mathrm{g}}\int d\ln M\,\frac{dn}{d\ln M}\,\frac{M}{\rho_m}\tilde u_\mathrm{m}(k,M)\left[N_s\tilde u_\mathrm{s}(k,M)+f_cN_c\right],
```

```math
P_\mathrm{gg}=b_\mathrm{g}^2P_\delta+\frac{1}{n_\mathrm{g}^2}\int d\ln M\,\frac{dn}{d\ln M}\left[N_s^2\tilde u_\mathrm{s}^2+2f_cN_cN_s\tilde u_\mathrm{s}\right],
```

with $`\rho_m=\rho_\mathrm{crit}\Omega_m`$ (total matter in the lensing window $`M/\rho_m`$, cold matter in $`dn/d\ln M`$), $`\tilde u_\mathrm{s}`$ the NFW transform at the satellite concentration $`c_\mathrm{g}=`$ `nuisance.gc[ni]` $`\times\,c(M)`$, and the central at the halo center (window 1). These are the $`P_\mathrm{gm}`$, $`P_\mathrm{gg}`$ of Krause & Eifler (2017, Eq. 24) in this code's form; `p_gg` handles auto-spectra only. [`p_gm`](#p_gm) and [`p_gg`](#p_gg) tabulate $`\ln P`$ per lens bin on a uniform grid in $`a`$ over that bin's $`[`$`amin_lens`, `amax_lens`$`]`$ and in $`\ln k`$, and read it bilinearly. The 1-halo sum is computed exactly only every `k_step`-th $`\ln k`$ node and its logarithm splined in between ([`ln_k_spline_upsample`](#ln_k_spline_upsample)); the 2-halo term is evaluated at every node.

**Halo-model intrinsic alignment.** One IA population (the source sample) has its own HOD (`nuisance.ia_hod`, same layout as `nuisance.hod`) and red fractions per halo mass, $`f_\mathrm{red}=\frac12\{1+\tanh[(\log_{10}M-\log_{10}M_\mathrm{red})/w]\}`$ for centrals and satellites (`nuisance.ia_red`). The red-central fraction $`f_\mathrm{rc}(a)`$ weights the NLA 2-halo term built in [cosmolike/cosmo2D.c](cosmo2D.c.md). Satellites align radially, with the shear profile (Eq. 20 of Fortuna et al. 2021, as the code's comment cites it, with a $`0.3`$ ceiling and a floor radius of $`0.06\,\mathrm{Mpc}/h`$)

```math
\bar\gamma(r)=a_\mathrm{1h}(a)\left[\frac{\max(r,r_e)}{r_\mathrm{vir}}\right]^{-2},\qquad a_\mathrm{1h}(a)=a_\mathrm{1h}\left(\frac{1+z}{1+z_\mathrm{pivot}}\right)^{\eta_\mathrm{1h}}
```

(`nuisance.ia_halo[0..2]`), $`r_\mathrm{vir}=r_\Delta`$. Its density-weighted Fourier transform per unit $`a_\mathrm{1h}`$ is a sum over multipoles $`\ell=2,4,6`$ (`Ntable.halo_ia_lmax`),

```math
\hat\gamma(k|M)=\frac{1}{m(c)}\sum_{\ell}P_\ell K_\ell(kr_s),\qquad K_\ell(t)=\int_0^c g(x)\,\frac{x}{(1+x)^2}\,j_\ell(tx)\,dx,
```

with $`P_2=P_4=-15/8`$ and $`P_6=-273/128`$. [`ia_gamma_hat_m`](#ia_gamma_hat_m) evaluates $`K_\ell`$ exactly, by a closed form at large $`tx`$ and a Taylor series at small $`tx`$ (coefficient tables `IA_S_U` to `IA_R_C_XPOW` in the source). [`ia_tables`](#ia_tables) tabulates

```math
S_\mathrm{dI}=\int d\ln M\,\frac{dn}{d\ln M}\frac{M}{\rho_m}\tilde u_\mathrm{m}\frac{N_\mathrm{rs}}{n_\mathrm{g}}|\hat\gamma|,\qquad S_\mathrm{II}=\int d\ln M\,\frac{dn}{d\ln M}\left(\frac{N_\mathrm{rs}}{n_\mathrm{g}}\right)^2\hat\gamma^2,
```

and the readers return $`P^\mathrm{1h}_\mathrm{dI}=a_\mathrm{1h}(a)f_\mathrm{1h}(k)S_\mathrm{dI}`$ and $`P^\mathrm{1h}_\mathrm{II}=a_\mathrm{1h}(a)^2f_\mathrm{1h}(k)S_\mathrm{II}`$, with the windows $`f_\mathrm{1h}=1-e^{-(k/k_\mathrm{1h})^2}`$ and $`f_\mathrm{2h}=e^{-(k/k_\mathrm{2h})^2}`$, $`k_\mathrm{1h}=4`$ and $`k_\mathrm{2h}=6\,h/\mathrm{Mpc}`$ (Fortuna et al. 2021, Eqs. B1–B2, as the code's comment cites them). The sign convention: The $`C_\ell`$ cores of `cosmo2D.c` subtract $`P^\mathrm{1h}_\mathrm{dI}`$, as they subtract the NLA term.

**Caches.** Every table is static and rebuilt lazily, keyed on the `random` tags: `Ntable.random` (sizes and quadrature rules), `cosmology.random`, `nuisance.random_galaxy_bias` (the HOD, `gc`, and magnification bias), `redshift.random_clustering`, `nuisance.random_photoz_clustering`, `redshift.random_shear`, `nuisance.random_photoz_shear`, and `nuisance.random_ia_halo`; [`tinker_alpha`](#tinker_alpha) alone is also keyed on `like.halo_model[0..1]`. The builds run OpenMP loops, so each must first be called outside any parallel region: [`halo_warmup`](#halo_warmup) calls them all, serially, before the threaded loops of `p_gm`, `p_gg`, and `ia_tables`. Each table value is one serial sum over its quadrature nodes, so no table depends on the thread count (`cosmolike/README.md`, [lines 474–487](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L474-L487), "Why this helps OpenMP").

**Quadrature** (the developers' working notes, `SKILL.md`, "halo.c numerics", hold the measured accuracy behind each choice). Mass integrals are Gauss–Legendre rules in $`\ln M`$, whose node count steps up with `Ntable.high_def_integration`: 128 to 1024 for `hod_tables` and `hod_bgal_direct`, 128 to 512 for `bias_norm`, `Ntable.halo_nm` (64 by default) to 1024 for the spectra and the IA tables. Their mass ranges differ (Tests to run, 1). `tinker_alpha` uses a trapezoid rule in $`\ln\nu`$.

**Design.** The file is a library of lazily filled tables with no flowchart of its own: A caller asks for $`P_\mathrm{gm}(k,a)`$ and the chain of tables fills itself. The `*_params_at` / `*_core` split of `hb1nu` and `fnu` computes the $`\nu`$-independent coefficients once per $`a`$ and is bitwise identical for batched and scalar callers (the comment, [lines 202–207](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo.c#L202-L207)). Neutrinos: Halo statistics use the cold field throughout (the core's `README.md`, [lines 891–905](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/README.md#L891-L905)); the developers' working notes, `references/fable_review_neutrino_halos.md` and `references/fable_review_concentration_growth.md`, review which field each consumer should use, and note that the galaxy spectra's 2-halo term multiplies the total-matter `Pdelta`.

## Not called on the paths documented here

- [`set_HOD`](#set_hod): called only through the binding `set_HOD` ([cosmolike/halo_wrapper.cpp](halo_wrapper.cpp.md)), which only a test of the Roman project (`tests/data_vector/test_halo.py`) uses; its fixed values cover bins 0–4.

## Questions for the experts

1. **The bias option rescales the mass function.** [`tinker_alpha`](#tinker_alpha) normalizes the Tinker 2010 $`f(\nu)`$ with the bias fit selected by `like.halo_model[1]`, so choosing `HALO_BIAS_SHETH_MO_TORMEN_2001` lowers $`\alpha`$ from 0.368 to 0.321 at $`z=0`$ and changes every mass-function consumer (the code's header says so; the developers' working notes, `references/halo_model_options.md`, Caveat 2, call it a policy still to choose). Should the normalization pin the Tinker bias, or should this combination be refused? **Our reading (Nov 6, 2026, from the papers and code):** Tinker et al. obtain $`\alpha`$ from the integral constraint $`\int b(\nu)f(\nu)\thinspace d\nu = 1`$ with their own bias function, which gives the 0.368 at $`z = 0`$ (Tinker et al. 2010, arXiv:1001.3162, Eqs. 6–8). The normalization should therefore pin the Tinker 2010 bias, whatever bias the user selects for the 2-halo terms.
2. **Two densities.** $`dn/d\ln M`$ uses $`\rho_\mathrm{cb}`$, while the lensing window $`M/\rho_m`$ and $`r_\Delta`$ use total matter, and the 2-halo terms multiply the total nonlinear `Pdelta` (POWER SPECTRA banner, "DES convention"). With massive neutrinos, does this mix hold for $`P_\mathrm{gm}`$, which then does not tend to $`b_\mathrm{g}P_\delta`$ consistently with its own 1-halo normalization? The developers' working notes, `references/fable_review_neutrino_halos.md`, §6, recommend $`b\,P_\mathrm{cb}`$ for $`P_\mathrm{gg}`$. **Our partial reading (Nov 6, 2026, from the papers and code):** The mass function is universal when written with the cold-matter density and variance, and the large-scale bias when defined with respect to the cold-matter spectrum (Castorina [2014](https://ui.adsabs.harvard.edu/abs/2014JCAP...02..049C), arXiv:1311.1212, Eq. 2.16 and Sections 4–5); this supports $`\rho_\mathrm{cb}`$ in $`dn/d\ln M`$ and $`b\thinspace P_\mathrm{cb}`$ in the 2-halo terms, not $`b`$ times the total $`P_\delta`$. What remains: The paper does not treat lensing, so whether the window $`M/\rho_m`$ and $`P_\mathrm{gm}`$ should use total matter is open (Tests to run, 3).
3. **The HOD width.** $`N_c`$ uses $`\mathrm{erf}[(\log_{10}M-\log_{10}M_\mathrm{min})/\sigma_{\lg M}]`$, a width in $`\log_{10}M`$ with no $`\sqrt2`$ (the code's comment); Krause & Eifler (2017, Eq. 22) write $`\sigma_{\ln M}`$. Are the values passed in (and the Coupon et al. table of [`set_HOD`](#set_hod)) always in this convention? **Our reading (Nov 6, 2026, from the papers and code):** Yes: Coupon et al. write $`N_c`$ with $`\mathrm{erf}[(\log M - \log M_\mathrm{min})/\sigma_{\log M}]`$, a width in $`\log_{10}M`$ with no $`\sqrt2`$, and their Table B.1 holds the values of `set_HOD` (Coupon et al. 2012, arXiv:1107.0616, Eq. 11 and Table B.1). The $`\sigma_{\ln M}`$ of Krause & Eifler (2017, Eq. 22) is then a difference of notation there, not checked; values a user passes in are in the caller's hands.

## Tests to run

1. **Three lower mass limits** ([`hod_tables`](#hod_tables), [`p_gm`](#p_gm), [`p_gg`](#p_gg)). Set all three lower limits to `limits.halo_m[RANGE_MIN]`, for a narrow and a wide $`\sigma_{\lg M}`$; $`P_\mathrm{gm}`$ and $`P_\mathrm{gg}`$ should change by less than 0.1%. **Run (Nov 20, 2026), with the translation (DC1's real-space vector with HOD galaxies: the built-in HOD of lens bins 1 to 5, bin 5's for bins 6 to 8):** Setting the lower limits of `hod_tables` and `p_gm` to `limits.halo_m[RANGE_MIN]` (`p_gg` already starts there) changes $`P_\mathrm{gm}`$ by $`5\times10^{-5}`$ with the built-in HOD, and by 1.3% with $`\sigma_{\lg M} = 0.6`$ ($`\gamma_t`$ by up to 0.13 error bars, $`\Delta\chi^2 = 0.32`$); $`P_\mathrm{gg}`$ changes by less than $`6\times10^{-5}`$. With $`\sigma_{\lg M} = 0.15`$, the change is 1.7% with the default mass quadrature (128 nodes) but $`2.5\times10^{-6}`$ with 512, so there it reflects the quadrature over the wider range, not the limit; at that width the default quadrature is itself 3.1% from the 512-node $`P_\mathrm{gg}`$.
2. **The concentration's $`\delta_c`$** ([`conc`](#conc)). Evaluate $`c(M)`$ with $`\delta_c = 1.673`$ instead of 1.686 and recompute the 1-halo terms; check that the change of the halo-model spectra stays below 0.1% over the scales used. **Run (Nov 20, 2026), with the translation (DC1's real-space vector with HOD galaxies):** $`P_\mathrm{gm}`$ and $`P_\mathrm{gg}`$ change by up to 0.12% at $`k \approx 10\,h/\mathrm{Mpc}`$, the end of the scales tabulated, and by less than $`10^{-7}`$ at large scales; the vector by $`\Delta\chi^2 = 1\times10^{-3}`$. **Run (Dec 3, 2026), with the translation:** With $`\delta_c = 1.673`$ in the concentration, DC1's super-sample covariance changes by up to 1.2% and the connected part by up to 0.43% (the $`\chi^2`$ of a draw by 0.023), above 0.1%. Measured on the covariance's halo terms; DC1's own data vectors do not use the halo model.
3. **Neutrinos in $`P_\mathrm{gm}`$** (the 2-halo terms). At $`\sum m_\nu = 0.06`$ and $`0.3`$ $`\mathrm{eV}`$, compute $`P_\mathrm{gm}`$ with the current mix and with $`b\thinspace P_\mathrm{cb,m}`$ and $`\rho_\mathrm{cb}`$ throughout, and compare $`\gamma_t`$ over the scales kept; a change below a tenth of the error bars means the mix does not matter.
4. **The IA floor radius** (`IA_R_FLOOR_MPCH`). Run the 1-halo IA term with the floor at $`0.06`$ and at $`0.06/a\ \mathrm{Mpc}/h`$ comoving, and compare $`\xi_\pm`$ and $`\gamma_t`$ over the scales kept; a change below a tenth of the errors means the choice does not matter. Fortuna et al. set the floor from the minimum separation for a shape measurement and do not say whether it is comoving or physical (Fortuna 2021, arXiv:2003.02700, Eq. 20). **Run (Nov 20, 2026), with the translation:** On DC1's real-space setup with the halo model's alignments (Limber $`\gamma_t`$, the Roman project's test values of their parameters), the floor at $`0.06/a`$ comoving in place of $`0.06\,\mathrm{Mpc}/h`$ moves $`\xi_\pm`$ and $`\gamma_t`$ by at most 0.008 of an error bar ($`\Delta\chi^2 = 1.4\times10^{-3}`$): The choice does not matter there.

## Known limitations, documented by the developers

1. **Tables not keyed on the model menu.** `bias_norm`, `hod_tables`, `p_gm`, `p_gg`, and `ia_tables` check the `random` tags but not `like.halo_model[0..2]`; only `tinker_alpha` does. Changing the mass function, bias, or concentration in the same process may return tables built for the previous choice. The developers' working notes record this (`references/halo_model_options.md`, Caveat 3) as harmless while no Python setter exposes the menu. **A possible change:** Add `like.halo_model[0..3]` to the cache keys of each table (or bump `cosmology.random` wherever the menu is set).
2. **Per-thread scratch sized at the rebuild.** `p_gm` and `p_gg` allocate `a_tab` and `k_tab` for `omp_get_max_threads()` threads in their rebuild block and index them with `omp_get_thread_num()`, so raising the thread count later requires a new `Ntable.random`, as the code's comment states: "raising OMP_NUM_THREADS afterwards requires an Ntable bump." **A possible change:** Store the allocated thread count and reallocate when `omp_get_max_threads()` exceeds it, or pass `num_threads(n_alloc)` to the parallel loops.

### hb1nu_params

The coefficients of the linear-bias fit at one scale factor: the Tinker 2010 $`A`$, $`a`$, $`\delta_c^a`$, $`B`$, $`C`$, or the Sheth–Mo–Tormen constants, with a `model` tag.

### hb1nu_params_at

Fills [`hb1nu_params`](#hb1nu_params) from `like.halo_model[1]`, as 21-digit literals (no computation per call); aborts on an unknown option. The scale factor is unused (neither fit evolves at fixed $`\nu`$), and a compile-time check stops the build if `Delta` is not 200.

### hb1nu_core

The bias as a function of $`\nu`$: Tinker et al. (2010, Eq. 6),

```math
b(\nu)=1-A\frac{\nu^a}{\nu^a+\delta_c^a}+B\nu^{1.5}+C\nu^{2.4},
```

with $`A=1.00006`$, $`a=0.13245`$, $`B=0.183`$, $`C=0.26523`$ at $`\Delta=200`$; or Sheth, Mo & Tormen (2001, Eq. 8) with $`x=0.707\nu^2`$.

### hb1nu

$`b_\mathrm{h}(\nu)`$ of Krause & Eifler (2017, §2.1.1): `hb1nu_params_at` then `hb1nu_core`.

### fnu_params

The coefficients of the multiplicity function at one $`a`$: the Tinker 2010 amplitude $`\alpha`$ and shape $`\beta,\gamma,\phi,\eta`$, or the Tinker 2008 $`A,q,b,c`$, with a `model` tag.

### fnu_shape

The Tinker 2010 shape parameters at $`a`$ with $`\alpha=1`$ (Eqs. 9–12, Table 4 at $`\Delta=200`$): $`\beta=0.589a^{-0.2}`$, $`\gamma=0.864a^{0.01}`$, $`\phi=-0.729a^{0.08}`$, $`\eta=-0.243a^{-0.27}`$. No clamp, because `tinker_alpha` evaluates it beyond $`[0.25,1]`$ at its spline padding nodes.

### fnu_core

The multiplicity function at $`\nu`$: Tinker et al. (2010, Eq. 8),

```math
f(\nu)=\alpha\left[1+(\beta\nu)^{-2\phi}\right]\nu^{2\eta}e^{-\gamma\nu^2/2},
```

or, for `HMF_TINKER_2008`, $`f(\nu)=f_\mathrm{T08}(\delta_c/\nu)/\nu`$, the conversion from the per-$`\ln(1/\sigma)`$ form of Tinker et al. (2008).

### tinker_alpha

The amplitude $`\alpha(a)=1/\int_0^\infty b(\nu)\tilde f(\nu;a)\,d\nu`$ of the Tinker 2010 $`f(\nu)`$, with $`\tilde f`$ the shape at $`\alpha=1`$. The integral is a trapezoid rule in $`s=\ln\nu`$ on $`[-90,3.5]`$, step 0.1 (936 nodes), at coarse nodes in $`a`$ (with padding beyond each end), then a natural cubic spline onto a dense grid on $`[0.25,1]`$ read linearly; the comment gives 0.3684 at $`z=0`$ and $`5\times10^{-8}`$ relative accuracy. The only table here keyed on `like.halo_model` (its `[0]` and `[1]`). Independent of the cosmology. Question 1.

### fnu_params_at

Fills [`fnu_params`](#fnu_params) at $`a`$, aborting unless $`0\lt{}a\lt{}1`$. For Tinker 2010 the evolution is frozen at $`z=3`$ ($`a`$ is replaced by $`\max(a,0.25)`$) and $`\alpha`$ is read from `tinker_alpha`; Tinker 2008 uses its own amplitude and redshift scaling at every $`a`$, unclamped.

### fnu

$`f(\nu,a)`$: `fnu_params_at` then `fnu_core`. Called by the cluster and covariance halo code and the bindings; this file's own loops call the two halves.

### conc

The NFW concentration. Default (Bhattacharya et al. 2013, Table 2, full sample):

```math
c(M,a)=9.0\,\nu^{-0.29}D_\mathrm{cb}^{1.15},\qquad D_\mathrm{cb}=\sigma_\mathrm{cb}(M,a)/\sigma_\mathrm{cb}(M,1),
```

two `sigma2` reads per call; or Duffy et al. (2008), $`c=10.14\,(M/2\times10^{12})^{-0.081}a^{1.01}`$. The concentration–growth question with neutrinos: the developers' working notes, `references/fable_review_concentration_growth.md`. See Tests to run, 2.

### bias_norm

$`\int_{\nu_\mathrm{min}}^{\nu_\mathrm{max}}b(\nu)f(\nu,a)\,d\nu`$ between the peak heights of `limits.halo_m[RANGE_MIN]` and `[RANGE_MAX]`, tabulated on `Ntable.N_a` nodes in $`a`$ up to $`0.9999999`$ and read linearly. $`1-`$`bias_norm` is the share of matter in halos below $`M_\mathrm{min}`$ (about 0.17 at $`z=0`$, the comment says), which the HMx correction of the uncompiled `p_mm` puts back at $`M_\mathrm{min}`$. In this file only [`halo_warmup`](#halo_warmup) calls it (with `hod = 0`); outside, the bindings. Keyed on `cosmology.random` and `Ntable.random`.

### dlognudlogm

$`d\ln\nu/d\ln M=-d\ln\sigma_\mathrm{cb}/d\ln M`$, read from the FFTLog slope tables of `cosmo3D.c` ([`dlnsigma_dlnm_field`](cosmo3D.c.md#dlnsigma_dlnm_field) with `HALO_FIELD_CB`), not by differencing the interpolated variance.

### nfw_table

Fills the static `nfw_` table: $`f(t)`$ and $`G(t)=g(t)+\ln t`$ from GSL's Si and Ci at `Ntable.halo_nfw_n` nodes (131072 by default) uniform in $`\ln t`$ on $`[10^{-10},50]`$. Rebuilt when `Ntable.random` changes; not thread-safe, so its first call is in `halo_warmup`.

### nfw_pos

The node index and interval fraction of $`\ln t`$ on the `nfw_` grid, clamped below $`t=10^{-10}`$ and onto the last interval.

### nfw_um

$`\tilde u_\mathrm{m}\,m(c)`$ for one halo at one $`k`$ (equation above): linear reads of $`f(x_u)`$, $`G(x_u)`$, $`G(x)`$ in $`\ln t`$, or the asymptotic series (A&S 5.2.34–35, to $`8!/t^8`$ and $`9!/t^8`$) above $`t=50`$; then two sines. The caller passes $`\ln x`$ and $`\ln(1+c)`$ and divides by $`m(c)`$.

### nfw_fmadd4

$`ab+c`$ on four lanes with one rounding: one FMA3 instruction on x86 with FMA, or two fused NEON halves on arm64, so that the vector path rounds where the scalar path's fused multiply-add does.

### nfw_fnmadd4

$`c-ab`$ on four lanes, one rounding, the counterpart of [`nfw_fmadd4`](#nfw_fmadd4).

### nfw_pos4

[`nfw_pos`](#nfw_pos) on four lanes: indices truncated and clamped in double precision, stored for the gather of [`nfw_read4`](#nfw_read4).

### nfw_read4

The linear table read at four positions, gathering each lane's two neighboring nodes.

### nfw_sin4

`sin` from libm on each lane (no vector sine), so that the result is bitwise the scalar one.

### nfw_series_step4

One bracket $`1-r\,v\,(\dots)`$ of the nested asymptotic series on four lanes.

### nfw_G_asym4

The asymptotic series of $`G(t)`$ above $`t=50`$ on four lanes.

### nfw_um4

[`nfw_um`](#nfw_um) on four mass nodes, one per lane: The table-or-series branch is chosen per lane by sign-bit masks and blends, and each lane is bitwise the scalar result. Called by the mass sums of `p_gm` and `p_gg`; the remainder of the nodes (when their count is not a multiple of four) takes the scalar path.

### u_nfw_c

The normalized NFW transform $`\tilde u_\mathrm{m}(k,M)`$ at a given concentration (Cooray & Sheth [2002](https://ui.adsabs.harvard.edu/abs/2002PhR...372....1C), Eq. 81, the code's citation; Krause & Eifler 2017, Eq. 12): $`r_\Delta=(3M/4\pi\Delta\rho_m)^{1/3}`$, $`x=kr_\Delta/c`$, then [`nfw_um`](#nfw_um) divided by $`m(c)`$. The scale factor is unused. Accurate to $`6\times10^{-7}`$ relative for $`c`$ in $`[0.05,100]`$ (the comment). The public entry for the cluster and covariance code; this file's own loops call `nfw_um` directly.

### HOD_nc

$`N_c(M)`$ of the HOD (equation above). Checks $`0\lt{}a\lt{}1`$ and the bin index, and aborts when `nuisance.hod[ni][0]` lies outside $`[10,16]`$, the sign that the bin's HOD was never set.

### HOD_ns

$`N_s(M)=N_c(M)[(M-M_0)/M_1]^\alpha`$ above $`M_0`$, and a floor of $`10^{-15}`$ at or below $`M_0`$ or on underflow, so that $`N_s`$ stays positive.

### HOD_fc

$`f_c=`$ `nuisance.hod[ni][5]`, or 1 when that slot is 0 (unset).

### hod_tables

Fills the static `hod_`: $`n_\mathrm{g}(a)`$ and $`b_\mathrm{g}(a)`$ for every lens bin at once (equations above), Gauss–Legendre in $`\ln M`$ over $`[\ln10^{\lg M_\mathrm{min}-2},\ln M_\mathrm{max}]`$ per bin. The $`a`$ grid is the clustering $`n(z)`$'s range, widened to every bin's $`[`$`amin_lens`, `amax_lens`$`]`$: The comment explains that otherwise `ngal` returns 0 at some rows of `p_gm` and the result is a NaN in every $`\gamma_t`$ and $`w`$ entry (magnification bias and the lens photo-z stretch both move these ranges). Because all bins are built at once, every bin's HOD must be set before the first call. Keyed on six tags (cosmology, Ntable, `nuisance.random_galaxy_bias`, the clustering $`n(z)`$, the lens photo-z, the source $`n(z)`$).

### ngal

$`n_\mathrm{g}(a)`$ of bin `ni` in $`(c/H_0)^{-3}`$, read linearly from [`hod_tables`](#hod_tables); 0 outside its $`a`$ grid.

### bgal

$`b_\mathrm{g}(a)`$ of bin `ni`, read linearly from [`hod_tables`](#hod_tables); 0 outside its $`a`$ grid.

### halo_warmup

One serial call to each lazily built table that the threaded loops read: `sigma2`, `dlognudlogm`, `fnu_params_at` (the `tinker_alpha` table), `nfw_table`, then `ngal` and `Pdelta` (`hod = 1`, the galaxy spectra) or `bias_norm` (`hod = 0`, which `ia_tables` passes). `gas = 1` aborts: The gas tables are not compiled.

### ln_k_spline_multipliers

The Thomas-algorithm multipliers of the natural cubic spline's $`[1\;4\;1]`$ system for `n_coarse` nodes; they depend only on the node count, so each table owner computes them once per rebuild.

### ln_k_spline_upsample

Fills a dense $`\ln k`$ row from a coarse one by a natural cubic spline of the logarithm, as [`spline_coeffs_uniform`](basics.c.md#spline_coeffs_uniform) does, with padding nodes beyond each end that keep the spline's zero-curvature end condition away from the table's range. All storage is the caller's thread-private scratch.

### p_gm

$`P_\mathrm{gm}(k,a)`$ of lens bin `ni` (equation above), in $`(c/H_0)^3`$; 0 outside $`[`$`amin_lens`, `amax_lens`$`]`$ of the bin, and $`\ln P`$ continued with unit slope outside the $`k`$ range by `interpol2d` (the header). The table is `Ntable.halo_na_lens` (51) nodes in $`a`$ per bin by `Ntable.N_k_nlin` in $`\ln k`$. Per (bin, $`a`$ row), threaded: $`\nu`$, $`c`$, and $`c_\mathrm{g}`$ per mass node with the weights $`W_1=w\,\frac{dn}{d\ln M}\frac{M}{\rho_m}\frac{N_s}{m(c)m(c_\mathrm{g})}`$ and $`W_0=w\,\frac{dn}{d\ln M}\frac{M}{\rho_m}\frac{f_cN_c}{m(c)}`$; per coarse $`k`$, the sum $`\sum_q u_m(W_1u_g+W_0)`$ with [`nfw_um4`](#nfw_um4) (one kernel call when `gc` is 1, two otherwise). Aborts on a non-positive 1-halo sum, on `like.halo_model[3]` other than NFW, and on `gc` $`\le0`$. Known limitations, 2; question 2; Tests to run, 1.

### p_gg

$`P_\mathrm{gg}(k,a)`$ of lens bin `ni` (equation above), auto-spectra only (`nj` must equal `ni`), with the same table design as [`p_gm`](#p_gm). The mass rule spans $`[M_\mathrm{min},M_\mathrm{max}]`$ of `limits.halo_m` for every bin, mapped once in the rebuild block; the weights are $`W_2=w\,\frac{dn}{d\ln M}(N_s/m(c_\mathrm{g}))^2`$ and $`W_1=2w\,\frac{dn}{d\ln M}\frac{N_s}{m(c_\mathrm{g})}f_cN_c`$. Known limitations, 2; Tests to run, 1.

### ia_edge

The per-halo constants of one edge $`x`$ of the IA kernel's radial integrals: the series/closed-form switch $`s_\ell(x)`$, the number of series terms, the series coefficients $`a_kM_{\beta+\ell+2k}(x)`$, and the $`x`$-dependent coefficients of $`R_s`$, $`R_c`$.

### ia_halo

The per-halo constants of the IA kernel: $`c`$, $`\ln(1+c)`$, $`r_s`$, the inner and outer weights $`(c/x_e)^2`$ and $`c^2`$, the table weights `w_dI` and `w_II`, and its one or two edges.

### ia_a1h

$`a_\mathrm{1h}(a)=a_\mathrm{1h}[(1+z)/(1+z_\mathrm{pivot})]^{\eta_\mathrm{1h}}`$ from `nuisance.ia_halo[0..2]`, with the sign of $`a_\mathrm{1h}`$.

### ia_window_1h

$`f_\mathrm{1h}(k)=1-e^{-(k/k_\mathrm{1h})^2}`$, $`k_\mathrm{1h}=4\,h/\mathrm{Mpc}`$ times `cosmology.coverH0`, written with `expm1` to avoid cancellation at small $`k`$.

### ia_window_2h

$`f_\mathrm{2h}(k)=e^{-(k/k_\mathrm{2h})^2}`$, $`k_\mathrm{2h}=6\,h/\mathrm{Mpc}`$; exported for the NLA 2-halo leg of `cosmo2D.c`.

### ia_fg_read

$`f(t)`$ and $`g(t)`$ from the `nfw_` table by cubic Hermite interpolation in $`\ln t`$, with exact slopes $`df/d\ln t=-tg`$ and $`dG/d\ln t=tf`$, and a longer asymptotic series (to $`14!/t^{14}`$) above $`t=50`$. The comment explains why: The IA kernel's closed form cancels terms up to about $`10^6`$ times larger than their sum, which would turn the linear read's error into percent-level errors.

### ia_moments

The moments $`M_p(x)=\int_0^xy^p(1+y)^{-2}dy`$, $`p\le87`$, by the recursion $`M_p+2M_{p-1}+M_{p-2}=x^{p-1}/(p-1)`$, run forward from $`M_0`$, $`M_1`$ for $`x\ge1`$ and backward from a convergent series for $`x\lt{}1`$, each in its stable direction.

### ia_horner

Horner evaluation of a polynomial.

### ia_edge_setup

Fills an [`ia_edge`](#ia_edge) for one edge $`x`$ and every multipole: the switch $`s_\ell(x)=\min[\max(U_{\mathrm{min},\ell},T_{\mathrm{min},\ell}x),24]`$, the series length $`\lceil12+1.2s_\ell\rceil`$, the series coefficients from [`ia_moments`](#ia_moments), and the closed form's rational coefficients in $`x`$.

### ia_phase

The per-$`k`$ quantities of one edge shared by every multipole: $`u=tx`$, its sine and cosine, and three $`f`$, $`g`$ combinations.

### ia_poly

The per-$`k`$ polynomials in $`1/t`$ of one multipole and slope.

### ia_closed_G

The closed-form antiderivative $`G(x)`$ at one edge (kernel header, item 1).

### ia_series_E

The series $`E(x)=t^\ell\sum_ka_kM_{\beta+\ell+2k}(x)\,t^{2k}`$ at one edge, Horner in $`t^2`$.

### ia_gamma_hat_m

$`m(c)\hat\gamma(k|M)=\sum_\ell P_\ell K_\ell(t)`$ for one halo at one $`k`$, with

```math
K_\ell(t)=\left(\frac{c}{x_e}\right)^2E^{+1}_\ell(x_\mathrm{in})+c^2\left[E^{-1}_\ell(c)-E^{-1}_\ell(x_\mathrm{in})\right],\qquad x_\mathrm{in}=\min(x_e,c),
```

the second piece only when $`x_e\lt{}c`$; each $`E`$ by the series or the closed form per edge, and $`G(0)`$ left out when both edges of the power-law piece use the closed form (it cancels). The callgraph shows it passing `f_z` of `cfastpt`; that is the generator reading the local variable `f_z` (the $`f`$ read at $`z=t(1+x)`$) as the function's name, not a call.

### ia_tables

Fills the static `ia_`: $`\ln S_\mathrm{dI}`$, $`\ln S_\mathrm{II}`$ on `Ntable.halo_ia_na` (51) nodes in $`a`$ over the union of the source bins' ranges by the $`\ln k`$ grid of the spectra, and $`f_\mathrm{rc}(a)`$ (equations above). Only mass nodes with red satellites ($`N_\mathrm{rs}\gt{}0`$) enter the $`S`$ sums; every node enters $`n_\mathrm{g}`$ and $`f_\mathrm{rc}`$. The halo constants are held for `IA_HALO_SCRATCH` (4096) halos at once, so the $`a`$ rows run in blocks. Aborts on an IA HOD that is not set, a red-fraction width $`\le0`$, `Ntable.halo_ia_lmax` not 2, 4, or 6, no node with red satellites, or $`n_\mathrm{g}=0`$. Keyed on cosmology, Ntable, `nuisance.random_ia_halo`, the source $`n(z)`$, and the source photo-z. See Tests to run, 4.

### ia_f_red_central

$`f_\mathrm{rc}(a)=\int d\ln M\,\frac{dn}{d\ln M}f_cN_cf_\mathrm{red,cen}/n_\mathrm{g}`$, read linearly; 0 outside the source $`a`$ range.

### ia_p1h_dI

$`P^\mathrm{1h}_\mathrm{dI}=a_\mathrm{1h}(a)f_\mathrm{1h}(k)S_\mathrm{dI}(k,a)`$, signed; 0 outside the source $`a`$ range or when $`a_\mathrm{1h}=0`$.

### ia_p1h_II

$`P^\mathrm{1h}_\mathrm{II}=a_\mathrm{1h}(a)^2f_\mathrm{1h}(k)S_\mathrm{II}(k,a)`$, the E mode (the B mode of radial alignment vanishes, the comment says); 0 outside the source $`a`$ range or when $`a_\mathrm{1h}=0`$.

### hod_bgal_direct

$`b_\mathrm{g}`$ of one bin at one $`a`$ by a direct Gauss–Legendre sum (the integral of [`hod_tables`](#hod_tables)), because [`set_HOD`](#set_hod) runs bin by bin, before the other bins' HOD may be set, and so cannot use the all-bin tables. No guard against $`n_\mathrm{g}=0`$.

### set_HOD

Sets the built-in HOD of lens bin `ni` (bins 0–4 only; others abort) from Coupon et al. (2012, Table B.1, the code's comment: galaxies with $`M_g-5\log h\lt{}-21.8`$, slices $`0.2\lt{}z\lt{}0.4`$ to $`1.0\lt{}z\lt{}1.2`$), $`f_c=1`$, `nuisance.gc[ni]` $`=1`$, and stores $`b_\mathrm{g}`$ at the bin's mean redshift ([`zmean`](redshift_spline.c.md#zmean)) in `nuisance.gb[0][ni]`. It does not change `nuisance.random_galaxy_bias` itself; its binding, [`set_HOD_cpp`](halo_wrapper.cpp.md#cosmolike_interfaceset_hod_cpp), does so before calling it (not called on the paths documented here).
