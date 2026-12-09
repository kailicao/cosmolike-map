## Explanation

**Purpose.** This file is CosmoLike's three-dimensional cosmology: the background (comoving distance, $`H(z)/H_0`$, the comoving angular diameter distance $`f_K`$), the linear growth factor and growth rate, the linear and nonlinear matter power spectra, and the variance $`\sigma^2(M,a)`$ of the linear density field smoothed on the scale of a halo of mass $`M`$. It does not solve any equation of the background or of the growth itself: CAMB (through the Python likelihood) supplies the tables, and the functions here read them by interpolation. The one real computation is $`\sigma^2(M,a)`$, done with an FFTLog transform for the halo model.

**How it fits.**
- **Inputs:** the tables installed by the setters of [cosmolike/generic_interface.cpp](generic_interface.cpp.md): `cosmology.chi` by [`set_distances`](generic_interface.cpp.md#cosmolike_interfaceset_distances) (redshift and $`\chi(z)`$ in $`\mathrm{Mpc}/h`$), `cosmology.G` by [`set_growth`](generic_interface.cpp.md#cosmolike_interfaceset_growth) (redshift, $`G(z)`$ with $`D = G\,a`$, and $`f`$), `cosmology.lnPL` and `cosmology.lnP` by [`set_linear_power_spectrum`](generic_interface.cpp.md#cosmolike_interfaceset_linear_power_spectrum) and [`set_non_linear_power_spectrum`](generic_interface.cpp.md#cosmolike_interfaceset_non_linear_power_spectrum) ($`\ln P`$ on a grid of $`\log_{10}k`$ and $`z`$), and the optional `cosmology.lnPL_cb` by [`set_linear_power_spectrum_cb`](generic_interface.cpp.md#cosmolike_interfaceset_linear_power_spectrum_cb) (cold dark matter and baryons). Each setter records the grid's segment metadata (the `*_z_seg_*` and `*_log10k_*` fields of `cosmology`) and bumps `cosmology.random` when its input changed ([cosmolike/structs.h](structs.h.md)). Also read: `cosmology.coverH0`, `Omega_m`, `Omega_v`, `Omega_nu`, `rho_crit`, `bary.is_Pk_bary`, and the baryon table of [cosmolike/baryons.c](baryons.c.md), `pdeltaparams.runmode`, and for $`\sigma^2`$ the grids `limits.halo_m`, `limits.halo_sigma_min`, `limits.a_min`, `Ntable.N_M`, `Ntable.N_a`.
- **Who calls it:** nearly every computing file. The Limber and non-Limber spectra of [cosmolike/cosmo2D.c](cosmo2D.c.md) and [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) (`chi_all`, `a_chi`, `f_K`, `hoverh0v2`, `growfac_all`, `Pdelta_at_a`), the radial weights of [cosmolike/radial_weights.c](radial_weights.c.md) (`hoverh0`, `f_growth`), the lensing efficiencies of [cosmolike/redshift_spline.c](redshift_spline.c.md) (`chi`, `f_K`), [cosmolike/IA.c](IA.c.md) (`growfac`, `chi_all`, `f_K`), the halo model of [cosmolike/halo.c](halo.c.md) and [cosmolike/halo_cluster.c](halo_cluster.c.md) (`sigma2`, `dlnsigma_dlnm_field`, `omega_halo_field`, `Pdelta`), [cosmolike/bias.c](bias.c.md) (`growfac`), FAST-PT in [cosmolike/pt_cfastpt.c](pt_cfastpt.c.md) (`p_lin`), the covariances in [cosmolike/covariances/spectra_cov.c](covariances/spectra_cov.c.md), [cosmolike/covariances/nonlimber_cov.c](covariances/nonlimber_cov.c.md), [cosmolike/covariances/halo_cov.c](covariances/halo_cov.c.md), and others, and the bindings [cosmolike/generic_interface.cpp](generic_interface.cpp.md) (`set_chi_bucket_index`, `sigma2_field`, `PkRatio_baryons`) and [cosmolike/halo_wrapper.cpp](halo_wrapper.cpp.md).
- **What it calls:** only allocators and helpers of [cosmolike/basics.c](basics.c.md), GSL (`gsl_interp2d_eval_extrap_e` for the baryon ratio, `gsl_sf_lngamma_complex_e` for the Mellin factors), and FFTW.
- **Output:** numbers per call, and one cache, the $`\sigma^2`$ tables of [`sigma2_fields_build`](#sigma2_fields_build).

**Units.** The file header states one convention for the whole code: distances in units of $`c/H_0`$ (the tables' $`\mathrm{Mpc}/h`$ divided by `coverH0` $`= 2997.92458`$), wavenumbers in units of $`(c/H_0)^{-1}`$ ($`k`$ in $`h/\mathrm{Mpc}`$ times `coverH0`), and power spectra in $`(c/H_0)^3`$ (the tables' $`(\mathrm{Mpc}/h)^3`$ divided by `coverH0`$`^3`$). The $`\sigma^2`$ section works in $`h/\mathrm{Mpc}`$, $`\mathrm{Mpc}/h`$, and $`M_\odot/h`$ instead.

**Interpolation.** Every redshift axis is a few uniform segments (at most `MAX_GRID_SEGMENTS`), and the $`\log_{10}k`$ axes are uniform. [`piecewise_index`](#piecewise_index) finds the bracket directly, by one scan over the segments and one multiplication, with no binary search, as the comment of the $`P`$ lookup says ([line 668](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L668): "in place of a binary search and its unpredictable branches"); the developers' working notes make this a rule (`SKILL.md`, "Core principles", item 6). Brackets are clamped to the table, so a query outside the grid is a linear extrapolation from the edge interval (of $`\chi`$, $`G`$, $`f`$, or of $`\ln P`$, which makes $`P`$ a power law beyond the table).

**Background.** With $`z = 1/a - 1`$ and the table bracket $`j`$,

```math
\chi(z) = \chi_j + \frac{z - z_j}{z_{j+1}-z_j}\,(\chi_{j+1}-\chi_j),
```

and $`d\chi/dz`$ is the same linear interpolation between two centered finite differences of the table, $`(\chi_{j+1}-\chi_{j-1})/(z_{j+1}-z_{j-1})`$ and $`(\chi_{j+2}-\chi_j)/(z_{j+2}-z_j)`$ ([`chi_all`](#chi_all)). The Hubble rate is taken from the distances, so it agrees with them by construction:

```math
\frac{H(z)}{H_0} = \left(\frac{d\chi}{dz}\right)^{-1}\quad(\chi\ \text{in}\ c/H_0),
```

which is the $`dz/d\chi`$ of the galaxy kernel $`q_{\delta_\mathrm{g}}^i`$ (Krause & Eifler [2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 5). The inverse, $`a(\chi)`$, is [`a_chi`](#a_chi). The comoving angular diameter distance is

```math
f_K(\chi) = \begin{cases}\sin(\sqrt{K}\chi)/\sqrt{K}, & K > 10^{-6},\\ \sinh(\sqrt{-K}\chi)/\sqrt{-K}, & K < -10^{-6},\\ \chi, & \text{otherwise,}\end{cases}\qquad K = \Omega_m + \Omega_v - 1,
```

with $`K`$ in units of $`(H_0/c)^2`$ (the code's comment cites Bartelmann & Schneider [2001](https://ui.adsabs.harvard.edu/abs/2001PhR...340..291B), Eqs. 2.4 and 2.30).

**Growth.** The table holds $`G(z)`$ with $`D(a) = G(z)\,a`$; for Roman, its caller computes it from CAMB's linear power at a single wavenumber, `growth_k`, $`0.05/\mathrm{Mpc}`$ by default ([roman_real/likelihood/_cosmolike_prototype_base.py](../roman_real/likelihood/_cosmolike_prototype_base.py.md), [lines 698–706](https://github.com/CosmoLike/cocoa_roman_real/blob/0559522/likelihood/_cosmolike_prototype_base.py#L698-L706), whose comment explains the choice; Tests to run, 7). The table also holds the growth rate $`f = d\ln D/d\ln a`$ in its third row, which `set_growth` computes from a five-point stencil of $`G`$ (the comment of `f_growth`). The normalized growth factor is

```math
D(a) = \frac{G(z)\,a}{G(0)},\qquad D(1) = 1,
```

([`norm_growfac`](#norm_growfac) and [`growfac`](#growfac)). Beware the clash of symbols: This normalized $`D`$ is the growth factor that Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F)) write $`G(z)`$ (Eq. 2.9, and the NLA amplitude of Eq. 4.9), while the code's table `cosmology.G` holds $`D/a`$ before normalization. Which $`k`$ CAMB's growth is sampled at, and why it matters for $`w \ne -1`$ and massive neutrinos, is the subject of the developers' working notes, `references/fable_review_growth_factor.md` (`SKILL.md` asks that it be read before the growth factor is changed or explained).

**Power spectra.** $`P_\mathrm{lin}`$ ([`p_lin`](#p_lin)), $`P_\mathrm{cb}`$ ([`p_lin_cb`](#p_lin_cb)), and $`P_\mathrm{NL}`$ ([`p_nonlin`](#p_nonlin)) are bilinear interpolations of $`\ln P`$ in $`(\log_{10}k, z)`$:

```math
\ln P = (1-x)(1-y)\ln P_{i,j} + (1-x)\,y\ln P_{i,j+1} + x(1-y)\ln P_{i+1,j} + x\,y\ln P_{i+1,j+1},
```

with $`x`$ and $`y`$ the fractions within the cell. $`P_\mathrm{NL}`$ is multiplied by the baryonic suppression $`P_\mathrm{bary}/P_\mathrm{DMO}`$ of [`PkRatio_baryons`](#pkratio_baryons) when `bary.is_Pk_bary` is 1. [`Pdelta`](#pdelta), the spectrum the rest of the code uses ($`P_\mathrm{mm}`$ of Krause & Eifler 2017, $`P_\delta`$ of Fang et al.), is $`P_\mathrm{lin}`$ when `pdeltaparams.runmode` is `"linear"` and $`P_\mathrm{NL}`$ otherwise. The `_at_a` versions take many wavenumbers at one scale factor and compute the redshift half of the interpolation once; their comments state that they are bitwise equal to the per-call functions.

**The halo variance.** For a mass $`M`$ the Lagrangian radius and the variance are

```math
R = \left(\frac{3M}{4\pi\rho_\mathrm{cr}\Omega_\mathrm{field}}\right)^{1/3},\qquad \sigma^2(R,a) = \int d\ln k\,\Delta^2(k,a)\,W^2(kR),\qquad \Delta^2 = \frac{k^3P(k,a)}{2\pi^2},\qquad W(x) = \frac{3(\sin x - x\cos x)}{x^3},
```

with $`\Omega_\mathrm{field} = \Omega_m`$ and $`P = P_\mathrm{lin}`$ for total matter, or $`\Omega_m - \Omega_\nu`$ and $`P = P_\mathrm{cb}`$ for cold dark matter and baryons ("cb"). [`sigma2_fields_build`](#sigma2_fields_build) computes it for all $`R`$ at once by FFTLog. On a uniform grid in $`u = \ln k`$, the function $`g(u) = k^{-b}\Delta^2`$ (bias $`b = 0.8`$) is expanded in modes $`e^{i\eta u}`$; each mode is then a power law $`k^s`$, $`s = b + i\eta`$, whose variance integral is analytic:

```math
\int d\ln k\;k^s\,W^2(kR) = R^{-s}\,\mathcal{M}(s),\qquad \mathcal{M}(s) = \frac{(9\pi/2)\,\Gamma(4-s)\,\Gamma(s/2)}{2^{4-s}\,\Gamma\!\left(\frac{5-s}{2}\right)^2\,\Gamma(4-s/2)},\quad 0 < \mathrm{Re}\,s < 4.
```

So one forward FFT, the multiplication by $`\mathcal{M}(s)`$ and one inverse FFT give $`\sigma^2`$ on a uniform grid in $`\ln R`$, and a second inverse FFT with $`-s\,\mathcal{M}(s)`$ gives $`d\sigma^2/d\ln R`$ without a finite difference, hence the slope

```math
\frac{d\ln\sigma}{d\ln M} = \frac{1}{6\sigma^2}\frac{d\sigma^2}{d\ln R}.
```

The spectrum is continued beyond its table as a power law, from $`k = 10^{-7}`$ to $`10^{25}\,h/\mathrm{Mpc}`$, before the transform is padded with zeros to a length whose prime factors are 2, 3, 5, and 7; the highest quarter of the Fourier frequencies is tapered. A natural cubic spline with 16 extra nodes at each end carries the results from the $`\ln R`$ grid to the halo-mass grid. The tables store $`\ln(\sigma^2/a^2)`$ and the slope on a grid uniform in $`\ln M`$ and in $`a`$, and [`sigma2_field_read`](#sigma2_field_read) reads them bilinearly. The derivation is the file's own comment (the "MASS VARIANCE" section); the developers' working notes, `references/sigma_fftlog_implementation.md`, record the measured accuracy of the bias, the $`k`$ range, and the mass coverage down to $`10^{-40}\,M_\odot/h`$, and `references/neutrino_growth_plan.md` the physical design. The halo model reads the cb field only: [`sigma2`](#sigma2) is $`\sigma_\mathrm{cb}^2`$.

**Caches.** The table readers keep no state; they read the global tables directly, and the setters keep the tables and their metadata consistent. The $`\sigma^2`$ tables are rebuilt when `cosmology.random` or `Ntable.random` changes, or the number of OpenMP threads; the FFT plans, work arrays, and Mellin factors only when the grids change. The run-mode latch of `Pdelta` is never rebuilt (Tests to run, 1).

**Design.** Two calls must happen serially before any parallel region reads: the first `Pdelta` in a linear run (it writes the latch), and the first `sigma2_field_read` of a cosmology (it builds the tables). The comments name the warm-up calls in `cosmo2D.c`, `cosmo2D_cluster.c`, `covariances/spectra_cov.c`, and `halo_warmup` ([`halo_warmup`](halo.c.md#halo_warmup)). Bad input stops the program (`log_fatal`, `exit(1)`): a $`\chi`$ table that does not increase, a missing linear spectrum, a nonpositive variance, $`M`$ or $`a`$ out of range for $`\sigma^2`$.

## Not called on the paths documented here

- [MG_Sigma](#mg_sigma): returns 0, no caller.
- [p_lin_cb](#p_lin_cb): no caller (`sigma2_fields_build` reads `lnPL_cb` itself).
- `set_run_mode`: declared in [cosmolike/cosmo3D.h](cosmo3D.h.md), defined nowhere.

## Questions for the experts

1. **The curved branches of `f_K`.** $`K = \Omega_m + \Omega_v - 1`$, but `set_cosmological_parameters` sets `cosmology.Omega_v` to $`1-\Omega_m`$ (the glossary entry of `cosmology.Omega_v`), so $`K = 0`$ always and only the flat branch runs. Supporting curvature would need $`\Omega_v`$ from CAMB, and the $`\chi`$ table and $`f_K`$ would need the same curvature (radiation and the neutrinos' own density are not in $`K`$).
2. **A switch of the run mode.** Is a switch of the run mode meant to take effect only when a cosmology or galaxy-bias key changes? In the C and the translation alike, after a nonlinear data vector, `init_cosmo_runmode` with the linear mode leaves the next vector the nonlinear one byte for byte, also with the same parameters set again; only after a galaxy-bias parameter is changed and set back do $`\gamma_t`$ and $`w(\theta)`$ become linear, while $`\xi_\pm`$ stay nonlinear (Tests to run, 1). With the model set up afresh after the switch, the linear vector comes at once. The latch's comment (known limitation 1) describes the switch back to a nonlinear mode, not this delay.

## Tests to run

1. **The run-mode latch** ([`pdelta_dispatch`](#pdelta_dispatch)). In one process, compute a data vector in the nonlinear mode, switch to `"linear"`, recompute, then switch back; each result should equal a fresh process in that mode, except as the latch's comment states (Known limitations, 1). **Run (Nov 20, 2026), with the translation:** Three DC1 models in one process, each set up afresh (the driver's initialization with `initial_setup`, then the run mode, then the parameters): The nonlinear model and then the linear one equal fresh processes bit for bit; the third, nonlinear again, is the linear vector bit for bit, $`\xi_\pm`$ included ($`\Delta\chi^2 = 4.0\times10^4`$ from the nonlinear one), as known limitation 1 states. **Run (Dec 3, 2026), with the translation and with the C, whose comparisons agree line for line:** After the switch back to the nonlinear mode, with a galaxy-bias parameter changed and set back, $`\gamma_t`$ and $`w(\theta)`$ stay linear, as known limitation 1 states for every spectrum ($`\xi_\pm`$ were never linear here). A second effect: A switch to the linear mode alone changes nothing (the next vector is the nonlinear one, byte for byte); only after a galaxy-bias parameter is changed and set back do $`\gamma_t`$ and $`w(\theta)`$ become the linear ones, while $`\xi_\pm`$ stay nonlinear. The two runs differ in what follows a switch: In the run of Nov 20 each model was set up afresh, and the switch to the linear mode took effect at once; in that of Dec 3 only the run mode was switched. Whether this second effect is intended is question 2.
2. **`sigma2` without a cb table.** Run a halo-model data vector with massless neutrinos from the Roman likelihood without requesting `delta_nonu`; it should not stop in [`sigma2_field_read`](#sigma2_field_read). **Settled by reading the code (Dec 3, 2026):** The Roman likelihood always installs the cb table: In its CAMB branch it requests `delta_nonu` whatever the neutrino mass, on the hybrid path (`use_emulator = 2`) it derives $`P_\mathrm{cb}`$ from $`P_\mathrm{lin}`$, and `set_cosmo_related` always passes it. So `sigma2_field_read` stops only for a caller that passes no cb table, which clears it on purpose. **Run (Nov 20, 2026), with the translation:** With $`\sum m_\nu = 0`$ and no cb spectrum passed, $`\sigma^2`$ of the total field is computed (1.76 at $`10^{13}\,M_\odot/h`$), but $`\sigma^2`$ of the cb field and `set_HOD` stop in `sigma2_field_read` ("cb variance needs P_cb; request delta_nonu …"), the C's own stop at lines [1965–1968](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L1965-L1968): A caller without the cb table cannot reach the halo model, even with massless neutrinos, for which the two spectra are the same. Not run: CAMB's `delta_nonu` with massless neutrinos.
3. **$`H(z)`$ from finite differences** (`hoverh0`). Compare it with CAMB's $`H(z)`$ on the default $`\chi`$ grid, and the galaxy kernels and RSD term with each; differences below 0.01% make the finite differences sufficient. **Run (Dec 3, 2026), with the translation:** `hoverh0` against CAMB's $`H(z)/H_0`$ for the same parameters (CAMB 2.0.5), at 20 points inside each interval of the tests' distance grid: From $`z = 0.003`$ to 2.997, they agree to $`10^{-6}`$. Three places exceed 0.01%: the first interval ($`z \lt{} 0.003`$), up to 0.054%; the two intervals where the grid's step changes ($`z`$ from 2.997 to 3.094), up to 1.6%; the coarse grid beyond, up to 0.050%. Not run: the second half (the galaxy kernels and the RSD term with each $`H`$).
4. **$`G(0)`$ at the first node** (`norm_growfac`, `norm_growfac_all`). Start the growth grid at $`z = 0.01`$ instead of 0; the normalized growth should change by less than 0.01%, or `set_growth` must require the grid to start at 0. **Run (Nov 20, 2026), with the translation:** With the growth table starting at its fifth node ($`z = 0.012`$), the normalized growth changes by the same factor, $`-7.5\times10^{-5}`$, at every redshift above that node (0 at $`z = 0`$, where it is normalized), and DC1's vector by $`\Delta\chi^2 = 4.5\times10^{-6}`$ ($`\gamma_t`$ by $`3.7\times10^{-4}`$ at most). **Run (Dec 3, 2026), with the translation:** With the growth table starting at its fourth node ($`z = 0.009`$; the table's step is 0.003), the normalized growth changes by the same factor at every redshift tried, $`-4.5\times10^{-5}`$, below 0.01%, and $`\Delta\chi^2`$ is $`1.6\times10^{-6}`$. Taking the first node as $`G(0)`$ would have given 0.48%, so the code does not do that.
5. **Hard-coded FFTLog settings** of `sigma2_fields_build` (bias 0.8, continuation from $`10^{-7}`$ to $`10^{25}\,h/\mathrm{Mpc}`$, 16 padding nodes, taper over the upper quarter). With the accuracy boost at 2 and 4, vary each setting by a factor of two; $`\sigma^2(M)`$ should change by less than 0.01% over the mass grid. **Run (Nov 20, 2026), with the translation:** At boosts 2 and 4, the continuation range, the padding, and the taper changed by a factor of two move $`\sigma^2(M)`$ by at most $`4\times10^{-14}`$; the bias is stable from 0.6 to 1.2 (at most $`5\times10^{-8}`$, at 0.6), but 0.4 moves $`\sigma^2`$ by up to 15% (at $`10^{16}\,M_\odot/h`$) and 1.6 stops the run on a nonpositive variance. **Run (Dec 3, 2026), with the translation:** At accuracy boosts 2 and 4, halving or doubling $`k_\mathrm{min}`$, $`k_\mathrm{max}`$, the padding, or the taper changes $`\sigma^2(M)`$ by $`5\times10^{-12}`$ at most. The bias is the one that matters: At 0.4, $`\sigma^2`$ changes by 0.3% at $`10^{12}\,M_\odot/h`$ and 73% at $`10^{17}\,M_\odot/h`$, and at 1.6 the variance comes out nonpositive and the run stops. Against a direct integral of $`\Delta^2(k)\,W(kR)^2`$ on the same input, the code's 0.8 agrees to $`2\times10^{-5}`$ at $`a \ge 0.5`$ and $`1.25\times10^{-4}`$ at $`a = 0.25`$, within the 0.01% named here except at $`a = 0.25`$.
6. **The thread test** of `sigma2_fields_build`. Run with `OMP_NUM_THREADS="8,1"` and with 8; the results and run times should agree, or the shared tables are rebuilt by every worker. **Run (Dec 3, 2026), with the C, on DC1's covariance at the tests' coarse setting:** With `OMP_NUM_THREADS=8`, it runs (3.6 s). With `OMP_NUM_THREADS="8,1"`, all five runs crashed, with heap errors ("double free or corruption," "corrupted size vs. prev_size") in four and a segmentation fault in the fifth, the last call entered being the first `covariance_halo_moments`. This is the case that the comment in `sigma2_fields_build` describes (lines 1511 to 1517); the outcome is a crash, not only lost time (Known limitations, 2). That the crash is in the shared tables' rebuild is inferred from the comment and from where the runs stop. Under the same setting, the data vector alone equals the 1-thread vector byte for byte.
7. **The growth table's wavenumber** (`growth_k`, $`0.05/\mathrm{Mpc}`$ against $`5\times10^{-4}/\mathrm{Mpc}`$). Compute the data vector with both, with massive neutrinos; a change above 0.1% shows that the choice matters. **Run (Nov 20, 2026), with the translation:** With DC1's neutrinos (0.06 eV), the growth at $`5\times10^{-4}/\mathrm{Mpc}`$ in place of $`0.05/\mathrm{Mpc}`$ changes $`\xi_\pm`$ by at most 0.07% and $`\gamma_t`$ and $`w(\theta)`$ by up to 0.7% and 0.4%, on small entries (among the entries above $`10^{-3}`$ of their block's largest value), at most 0.006 of an error bar ($`\Delta\chi^2 = 1.0\times10^{-3}`$); with 0.3 eV, by up to 1.3% and 0.8% ($`\Delta\chi^2 = 3.0\times10^{-3}`$). **Run (Dec 3, 2026), with the C:** $`G(z)`$, normalized at $`z = 50`$, differs between $`5\times10^{-4}/\mathrm{Mpc}`$ and $`0.05/\mathrm{Mpc}`$ by up to 4.5% (at $`z = 0`$) for $`w = -1`$ and 5.7% for $`w = -0.9`$ (with massive neutrinos of 0.06 eV). By this test's criterion the choice matters: for $`w = -1`$ in $`\gamma_t`$ only (0.19%, among the points above 1% of their block's largest value; the other blocks 0.03% to 0.07%), and for $`w = -0.9`$ in every block (1.5% in $`\gamma_t`$, 0.4% to 0.8% in the others), at most 0.05 of an error bar; $`\Delta\chi^2`$ is $`10^{-3}`$ and 0.038 (see [cosmolike/generic_interface.cpp](generic_interface.cpp.md), test 5).

## Known limitations, documented by the developers

1. **The run-mode latch.** [`pdelta_dispatch`](#pdelta_dispatch), [lines 976–988](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L976-L988): Once the run mode has read `"linear"`, the static `pdelta_type` stays 3 for the rest of the process, so a later change of `pdeltaparams.runmode` back to a nonlinear mode is not seen and every spectrum stays linear, as the comment above the function ([lines 956–974](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L956-L974)) states in full. **A possible change:** Compare the run mode on every call (the string compare is cheap next to the table read), or have `init_cosmo_runmode` reset the latch, keeping the serial warm-up for the write.
2. **Nested thread counts.** [`sigma2_fields_build`](#sigma2_fields_build), [lines 1511–1523](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L1511-L1523): The cache's fast path compares the stored thread count with `omp_get_max_threads()`, which, as the comment states, assumes a single-valued `OMP_NUM_THREADS`. With a list such as `"8,1"` or `"4,1"`, the call returns 1 inside a consumer's parallel region, so every worker rebuilds the shared tables, work arrays, and FFTW plans at once ([lines 1594–1648](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L1594-L1648)), as the comment predicts. The halo-model covariance reaches this case: [cosmolike/covariances/halo_cov.c](covariances/halo_cov.c.md) builds the tables serially ([line 396](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L396)), then reads them inside a parallel loop ([lines 424–433](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cov.c#L424-L433)). Run, the covariance crashes rather than only losing time: with `"8,1"`, in five of five runs (Tests to run, 6: heap errors in four, a segmentation fault in the fifth), and with `"4,1"`, in three of three runs, on heap corruption; with a single-valued count it completes. **A possible change:** Skip the thread test inside a parallel region (`omp_in_parallel()`), and stop with an error there if the tables are stale, so that only a serial call rebuilds; a copy so patched ran the covariance with `"4,1"` with no AddressSanitizer report, in agreement with the 4-thread run to rounding.

### piecewise_index

The bracket $`j`$ with $`x_j \le q \lt{} x_{j+1}`$ on a grid of a few uniform segments: a scan over the segment starts, then $`j = \mathrm{start}_s + \lfloor (q - x_{\min,s})/\Delta x_s\rfloor`$, clamped to $`[0, n-2]`$. The `len` argument is carried but not read. [cosmolike/covariances/spectra_cov.c](covariances/spectra_cov.c.md) keeps a verbatim copy of this static function (its comment: "Keep the two copies identical") and reads the `lnPL` layout directly, so a change here must be mirrored there.

### chi

$`\chi(a)`$ in units of $`c/H_0`$, the `chi` field of [`chi_all`](#chi_all).

### dchi_da

$`|d\chi/da| = a^{-2}\,d\chi/dz`$, the `dchida` field of `chi_all`; positive, since only the magnitude of $`dz/da = -1/a^2`$ is applied.

### chi_all

$`\chi`$ and $`|d\chi/da|`$ from one bracket of `cosmology.chi` (equations above). Near the top of the table the bracket is moved down one interval (`jc`) so that the $`j+2`$ read stays inside; in the last interval both values are then linear extrapolations from the previous bracket.

### dchi_dz

$`d\chi/dz = a^2\,|d\chi/da| = H_0/H(z)`$.

### hoverh0

$`H(a)/H_0 = 1/(d\chi/dz)`$, one `chi_all` lookup.

### hoverh0v2

$`H/H_0 = 1/(a^2\,|d\chi/da|)`$ from a value the caller already holds, so that the node loops of [`create_cosmo_nodes`](cosmo2D.c.md#create_cosmo_nodes) need one table lookup per node, not two.

### set_chi_bucket_index

Builds the index of [`a_chi`](#a_chi): It checks that $`\chi(z)`$ increases strictly (else stops), cuts $`[\chi_0, \chi_{n-1}]`$ into $`2n`$ equal buckets and stores for each the bracket of its lower edge (`cosmology.chi_bucket`, `chi_bucket_min`, `chi_bucket_inv_dx`, `chi_nbucket`). `set_distances` calls it after every refill of the table. Its comment gives the reason: A binary search in `a_chi` took about 8% of all cycles of a 6x2pt evaluation in a profile.

### a_chi

The inverse, $`a(\chi)`$: The bucket gives a starting bracket, a short walk finds $`\chi_j \le \chi \lt{} \chi_{j+1}`$, then $`z`$ is interpolated linearly in $`\chi`$ and $`a = 1/(1+z)`$. Below the table it uses the first bracket, above it the last (extrapolation). The comment states that the result is bitwise that of the former bisection, NaN included.

### growfac

$`D(a)`$ normalized to $`D(1) = 1`$: `norm_growfac(a, true)`.

### norm_growfac

$`D(a) = G(z)\,a`$, divided by $`G(0)`$ when `normalize_z0` is true; $`G`$ interpolated linearly in $`z`$ (Tests to run, 4).

### f_growth

The growth rate $`f(z) = d\ln D/d\ln a`$, interpolated linearly in the third row of `cosmology.G`. Its argument is the redshift, not $`a`$, unlike its neighbors. The developers' working notes, `references/fable_review_growth_factor.md`, discuss the accuracy of this $`f`$.

### norm_growfac_all

$`D`$ and $`f`$ from one bracket lookup, the formulas of `norm_growfac` and `f_growth` together; it always computes $`G(0)`$, even when `normalize_z0` is false.

### growfac_all

`norm_growfac_all(a, true)`: $`D`$ with $`D(1) = 1`$, and $`f`$. The Limber node loops of `cosmo2D.c` and `cosmo2D_cluster.c` use it.

### p_lin

$`P_\mathrm{lin}(k,a)`$ in $`(c/H_0)^3`$, for $`k`$ in $`(c/H_0)^{-1}`$: bilinear in $`\ln P`$ on $`(\log_{10}k, z)`$, power-law extrapolation outside the table.

### p_lin_cb

$`P_\mathrm{cb}(k,a)`$: `p_lin` with the values of `cosmology.lnPL_cb`, on the grid of `lnPL`. It does not check that the table exists. No caller (not called on the paths documented here).

### omega_halo_field

$`\Omega_\mathrm{cb} = \Omega_m - \Omega_\nu`$, the density of the matter that forms halos. The halo mass functions of [cosmolike/halo.c](halo.c.md), [cosmolike/halo_cluster.c](halo_cluster.c.md), and [cosmolike/covariances/halo_cov.c](covariances/halo_cov.c.md) use $`\rho_\mathrm{cr}\Omega_\mathrm{cb}`$; the comment notes that the radius $`r_\mathrm{200m}`$ and the lensing weight keep total matter.

### p_nonlin

$`P_\mathrm{NL}(k,a)`$ from `cosmology.lnP`, as `p_lin`, times `PkRatio_baryons` when `bary.is_Pk_bary` is 1.

### p_lin_at_a

`p_lin` at one $`a`$ and $`n`$ wavenumbers; the $`z`$ bracket and weight are computed once.

### p_nonlin_at_a

`p_nonlin` at one $`a`$ and $`n`$ wavenumbers, likewise.

### pdelta_dispatch

The latch shared by `Pdelta` and `Pdelta_at_a`: returns 3 (linear) once `pdeltaparams.runmode` has read `"linear"`, $`-1`$ (nonlinear) otherwise (Tests to run, 1; Known limitations, 1).

### Pdelta

The matter power spectrum of the whole code, $`P_\delta(k,a)`$: `p_lin` in a linear run, `p_nonlin` otherwise.

### Pdelta_at_a

`Pdelta` at one $`a`$ and many wavenumbers: The Limber fills call it once per quadrature node with $`k = (\ell+1/2)/f_K`$ for every multipole.

### f_K

The comoving angular diameter distance (equation above), with the flat case for $`|K| \le 10^{-6}`$; the comment estimates the dropped term at a fractional $`|K|\chi^2/6`$ (question 1).

### PkRatio_baryons

$`P_\mathrm{bary}/P_\mathrm{DMO}`$ at $`(k, a)`$: GSL's bilinear interpolation of $`\log_{10}`$ of the ratio on the table of [cosmolike/baryons.c](baryons.c.md) (axes $`\log_{10}k`$ in $`h/\mathrm{Mpc}`$ and $`a`$), extrapolated outside it; 1 when baryons are off. The argument is in $`(c/H_0)^{-1}`$ and divided by `coverH0` inside; the header names it `kintern` with the comment "k in h/Mpc", and explains in a note above it that this is the table's unit, not the argument's.

### MG_Sigma

A hook for the lensing modification $`\Sigma(a)`$ of modified gravity; returns 0 and is not called.

### sigma2_fft_size

The smallest even length $`\ge`$ `length` whose prime factors are only 2, 3, 5, and 7, for an efficient FFTW transform.

### sigma2_spline_coeffs

The natural cubic spline on a uniform grid: solves $`C_{j-1} + 4C_j + C_{j+1} = 3(y_{j-1} - 2y_j + y_{j+1})/h^2`$ with $`C = 0`$ at both ends, by forward elimination and back substitution in caller-supplied arrays; the caller forms the linear and cubic coefficients.

### sigma2_fields_build

Builds $`\ln(\sigma^2/a^2)`$ and $`d\ln\sigma/d\ln M`$ for both fields (matter, and cb when `lnPL_cb` exists) at every scale factor (method above). Its stages: (1) grids, work arrays, FFTW plans, and Mellin factors, rebuilt when `Ntable.random`, the $`k`$ grid, the mass limits, `limits.a_min`, or the thread count change; (2) for each field, the radius origin from $`\rho_\mathrm{cr}\Omega_\mathrm{field}`$ and the Mellin kernel shifted to it, with its derivative kernel; (3) in parallel over (field, $`a`$) rows, $`\ln P`$ interpolated in $`z`$ and continued in $`k`$, one forward and two inverse FFTs, and the spline onto the mass grid. The mass grid starts at `limits.halo_sigma_min` (extra nodes below `limits.halo_m[RANGE_MIN]` at the same $`\ln M`$ spacing) and ends at `limits.halo_m[RANGE_MAX]`; the $`a`$ grid has `Ntable.N_a` uniform nodes from `limits.a_min` to 1. Not thread-safe on a rebuild (Tests to run, 6).

### sigma2_field_read

Reads one of the two tables at $`(M, a)`$, bilinear in $`(\ln M, a)`$, after calling `sigma2_fields_build`. $`M`$ outside the table is clamped to its end; $`a`$ outside $`[a_\mathrm{min}, 1]`$, a nonpositive $`M`$, an unknown field, or a missing cb table stop the program.

### sigma2_field

$`\sigma^2(M,a) = a^2\exp[\ln(\sigma^2/a^2)]`$ for the given field; [cosmolike/generic_interface.cpp](generic_interface.cpp.md) exposes it to Python.

### dlnsigma_dlnm_field

$`d\ln\sigma/d\ln M`$ at $`(M, a)`$ for the given field; read by [cosmolike/halo.c](halo.c.md).

### sigma2

$`\sigma_\mathrm{cb}^2(M, a)`$, the variance every halo statistic uses (Tests to run, 2).
