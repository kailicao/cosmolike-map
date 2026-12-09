## Explanation

**Purpose.** The functions the Roman project's notebooks (`EXAMPLE_EVALUATE*.ipynb`) call to compute and plot CosmoLike's outputs outside Cobaya: angular power spectra, real-space correlation functions, $`\chi^2`$, scale responses, Fisher matrices, and the effect of baryonic suppression. Each spectrum function runs CAMB once, hands the result and the nuisance parameters to the compiled module, and returns NumPy arrays. A notebook uses it as `import cosmolike_roman_real_notebook_wrappers as nw`, then `nw.configure(...)`, `nw.init_cosmolike(...)`, and the wrappers (the module docstring).

**How it fits.**
- **Who calls it:** the project's notebooks (not in this site's map). The developers' working notes, `references/python.md` ("Notebooks and notebook wrappers"), set the rules it follows: A notebook calls the wrappers rather than reimplementing them, and "a wrapper initializes cosmolike exactly as the project's likelihood does", with [roman_real/likelihood/_cosmolike_prototype_base.py](../likelihood/_cosmolike_prototype_base.py.md) as the reference (Tests to run, 1).
- **What it calls:** the compiled module `cosmolike_roman_real_interface` (`ci`, from [roman_real/interface/interface.cpp](interface.cpp.md), whose page names the core function behind each Python name), and the core's shared package `cosmolike_notebook_utils` (`cnu`, outside this site's map; the module puts `$ROOTDIR/external_modules/code/cosmolike_core` first on `sys.path`, so CoCoA must have been started): `cnu.get_camb_cosmology` (the CAMB run and the grids), `cnu.get_ddv`, `cnu.get_Fisher`, `cnu.get_ddv_dkit`, `cnu.get_Fisher2`, `cnu.plot_Fisher`. [`get_baryon_suppression`](#get_baryon_suppression) also builds a Cobaya model with CAMB and the `bfmt` theory block.
- **Inputs:** the `.dataset` file `example1.dataset` in `../../external_modules/data/roman_real` (relative to the notebook's folder; `_CONFIG`), with the $`n(z)`$, covariance, mask, and data files it names.
- **Output:** arrays and figures to the notebook; nothing is written to disk.

**Three layers of state** (the module docstring):
- **CosmoLike's globals.** Every `init_*` and `set_*` call replaces part of them ([cosmolike/structs.h](../../cosmolike/structs.h.md)), and the spectrum bindings read what was set last. So every wrapper rebuilds, through [`_set_state`](#_set_state), the tables, accuracy, cosmology, and the nuisance groups it needs at every call; a group it does not pass keeps what the interface holds (suspected bug 1 for the binning).
- **The fiducial point:** module constants, from the evaluate step of the example yaml files: $`10^9A_s = 2.1`$, $`n_s = 0.96605`$, $`H_0 = 67.32`$, $`\Omega_b = 0.04`$, $`\Omega_m = 0.3`$, $`m_\nu = 0.06\,\mathrm{eV}`$, $`w = w_0 + w_a = -1`$; the NLA amplitude `roman_A1_1 = 0.6` and its redshift index `roman_A1_2 = -1.5`; zero photo-z shifts, shear calibrations, and point masses; and linear biases $`b^i_\mathrm{g}`$ from 1.18 to 2.52 for the eight lens bins. The vectors `A1_FID`, `M_FID`, `B1_FID`, `PM_FID`, `ZEROS8`, … have eight entries, fixed.
- **Per-notebook settings:** `_CONFIG`, changed with [`configure`](#configure): `lmax` (100000; 70000 for the cosmic-shear notebook, per the comment), the angular binning (15 bins between $`2.5`$ and $`250\,\mathrm{arcmin}`$), `non_linear_emul` (2 = halofit), the dataset path, `ggl_exclude` `[[6,0],[7,0],[7,1]]`, `IA_model` 0 (NLA), `IA_redshift_evolution` 3, `IA_code` 0, `bias_model` `[0,0,0,1,0,0]`, and the $`n(z)`$ and FAST-PT options, mirroring the likelihood's yaml keys.

**The accuracy rule** of `_set_state` (the module docstring), with $`B`$ = `AccuracyBoost`, $`B_C`$ = `CLAccuracyBoost`, and $`I`$ = `CLIntegrationAccuracy`:
```math
B_C' = B_C\,B,\qquad I' = \max\left(0,\ I + \left|3\,(B_C'-1)\right|\right),\qquad \ell_\mathrm{max} = \texttt{lmax} + 20000\,(B_C'-1).
```
$`B_C'`$ goes to `init_accuracy_boost`, $`\ell_\mathrm{max}`$ to `init_ntable_lmax` (`Ntable.LMAX`). The comments explain why `init_fpt_internal_boost` always comes before `init_accuracy_boost`: The first `init_accuracy_boost` of the process stores the C FAST-PT internal grid fraction as the base that later boosts multiply.

**The wrappers,** all with the same cosmology, nuisance, and accuracy arguments (the module docstring); nuisance vectors passed as `None` take the fiducial ones ([`_shear_defaults`](#_shear_defaults), [`_clustering_defaults`](#_clustering_defaults)); `kmax` is in $`1/\mathrm{Mpc}`$ before CAMB's boost.

| Wrapper | Nuisance state | Binding | Returns |
| --- | --- | --- | --- |
| [C_ss_tomo_limber](#c_ss_tomo_limber) | shear | `C_ss_tomo_limber` | $`C^{ij}_{EE}(\ell)`$, $`C^{ij}_{BB}(\ell)`$ |
| [xi](#xi) | shear, binning | `xi_pm_tomo` | $`\theta`$, $`\xi_+^{ij}(\theta)`$, $`\xi_-^{ij}(\theta)`$ |
| [C_gs_tomo_limber](#c_gs_tomo_limber) | shear, clustering | `C_gs_tomo_limber` | $`C^{ij}_{\delta_\mathrm{g}\kappa}(\ell)`$ |
| [C_gg_tomo](#c_gg_tomo) | clustering | `C_gg_tomo_limber` or `C_gg_tomo` | $`C^{ii}_{\delta_\mathrm{g}\delta_\mathrm{g}}(\ell)`$, Limber or not |
| [gamma_t](#gamma_t) | all, point mass, binning | `w_gammat_tomo` | $`\theta`$, $`\gamma_t^{ij}(\theta)`$ |
| [w_theta](#w_theta) | clustering, binning | `w_gg_tomo` | $`\theta`$, $`w^{i}(\theta)`$ |
| [get_chi2](#get_chi2) | all, point mass | `compute_data_vector_masked`, `compute_chi2` | $`\chi^2`$ |
| [dlnC_dlss_tomo_limber](#dlnc_dlss_tomo_limber) | shear | `dlnC_ss_dlnk_tomo_limber` | $`d\ln C_{\kappa\kappa}/d\ln k`$ |
| [dlnxi_dlnk_pm_tomo_limber](#dlnxi_dlnk_pm_tomo_limber) | shear, binning | `dlnxi_dlnk_pm_tomo_limber` | $`\theta`$, $`d\ln\xi_\pm/d\ln k`$ |
| [rf_C_ss_tomo_limber](#rf_c_ss_tomo_limber) | shear | `rf_C_ss_tomo_limber` | $`\mathrm{RF}(k_\mathrm{max})`$ of $`C_{\kappa\kappa}`$ |
| [rf_xi_tomo_limber](#rf_xi_tomo_limber) | shear, binning | `rf_xi_tomo_limber` | $`\theta`$, $`\mathrm{RF}(k_\mathrm{max})`$ of $`\xi_\pm`$ |

$`\theta`$ is returned in $`\mathrm{arcmin}`$ (`get_binning_real_space`). **The response functions** (the comment above them) locate the wavenumbers a statistic $`X`$ comes from: $`d\ln X/d\ln k`$ is its log-response to the matter power at $`k`$ (in $`h/\mathrm{Mpc}`$), and the cumulative response
```math
\mathrm{RF}(k_\mathrm{max}) = \frac{\int_{-\infty}^{\ln k_\mathrm{max}} \left|d\ln X/d\ln k\right|\,d\ln k}{\int_{-\infty}^{\infty} \left|d\ln X/d\ln k\right|\,d\ln k}
```
is the fraction of the response from $`k \lt{} k_\mathrm{max}`$; the comment attributes it to arXiv:2011.06469, Eq. 17.

**The Fisher forecast** (cosmic shear). One flat parameter vector, `FISHER_PARAM_FID`, holds 23 entries in this order: $`10^9A_s`$, $`n_s`$, $`H_0`$, $`\Omega_b`$, $`\Omega_m`$, the two NLA numbers, the eight source photo-z shifts (indices 7–14), and the eight shear calibrations (15–22); `FISHER_PARAM_NAMES` and `FISHER_PARAM_LABELS` follow it. The Fisher matrix is
```math
F_{\alpha\beta} = \frac{\partial t^T}{\partial p_\alpha}\,C^{-1}\,\frac{\partial t}{\partial p_\beta} + \text{priors},
```
with $`t`$ the masked data vector of [`get_dv`](#get_dv) and $`C^{-1}`$ from `ci.get_inv_cov_masked`; the formula and the way priors enter are in `cnu.get_Fisher`, outside this site (probably the Gaussian priors add $`1/\sigma^2`$ on the diagonal). The priors: Gaussian, $`\sigma = 0.005`$ on each shear calibration and $`0.002`$ on each source photo-z shift (`FISHER_GAUSSIAN_PRIORS`); flat ranges on the cosmology and the NLA numbers, used only to truncate the sample clouds of the contour plots (`FISHER_FLAT_PRIORS`). The plots draw from `_FISHER_RNG`, a generator seeded with 0 once per kernel.

**Baryons.** [`get_baryon_suppression`](#get_baryon_suppression) evaluates $`S(k,z) = P_\mathrm{baryons}/P_\mathrm{DMO}`$ of the `bfmt` block at the fiducial cosmology, and [`compute_probes`](#compute_probes) applies it as the likelihood does, $`\ln P_\mathrm{NL}(k,z_i) \mathrel{+}= \ln S(k,z_i)`$, and returns the spectra, correlation functions, and $`\chi^2`$.

## Questions for the experts

1. **`get_dv`'s docstring** calls the vector "the masked cosmic-shear data vector", but `compute_data_vector_masked` returns the probe set chosen in `init_cosmolike`; the Fisher forecast is cosmic shear only if `CLprobe="xi"`. Should it say so, or check? **Our reading (Nov 6, 2026, from the papers and code):** The vector is the probe set chosen in `init_cosmolike`: `compute_data_vector_masked` returns it, so the forecast is cosmic shear only with `CLprobe="xi"`, and the docstring should say so.

## Tests to run

1. **Not quite the likelihood's state** (`_set_state`, `compute_probes`). Pass `omegab` and `lnP_linear_cb` as the likelihood does, and compare the notebook's outputs (the halo-model quantities first) with and without them; any change above 0.1% means both must be passed. **Run (Nov 20, 2026), with the translation, DC1's maximum-likelihood point with $`\sum m_\nu = 0.06\,\mathrm{eV}`$:** With `lnP_linear_cb`, the cold-matter variance $`\sigma^2`$ exceeds the total matter's by 0.7% to 0.9% at the masses and scale factors tried ($`10^{10}`$ to $`10^{15}\,M_\odot/h`$, $`a`$ = 0.5 and 1), so a fallback to the total-matter spectrum would be off by that much; without it, the cold-matter variance stops, and with it the HOD. **Run (Dec 3, 2026), with the C:** Without `omegab` and `lnP_linear_cb`, DC1's vector and the total-matter halo quantities are the same bytes; the quantities that need the cold-matter field (its variance, the concentration) stop with "cb variance needs P_cb."
2. **Two binnings** ([`init_cosmolike`](#init_cosmolike), `_CONFIG`). Compare the angular bins of the `.dataset` file with `_CONFIG`'s (15 bins, $`2.5\text{–}250\,\mathrm{arcmin}`$); they must agree, or the real-space wrappers compute on another binning than the data, mask, and covariance. **Settled by reading the code (Dec 3, 2026):** `_CONFIG`'s binning (15 bins, 2.5 to 250 arcmin) agrees with every real-space `.dataset` file in the checkouts, so the two agree for every dataset present; a dataset with another binning would leave `xi`, `gamma_t`, and `w_theta` on `_CONFIG`'s bins and the rest on the file's. **Run (Dec 8, 2026), with the C:** All 15 real-space `.dataset` files present (13 in cocoa_roman_real, and two in the data challenge, one of them deprecated) give 15 bins from 2.5 to 250 arcmin, the same doubles as `_CONFIG`. DC1's vector computed with the binning of its file and again after `init_binning` with `_CONFIG`'s, as `xi`, `gamma_t`, and `w_theta` set it, is the same bytes, and so are the bin centers of `get_binning_real_space`. So the two binnings agree for every dataset present.
3. **The boost of the Fisher derivatives** ([`get_dv`](#get_dv)). Compute the Fisher matrix with CosmoLike's boost $`B`$ instead of $`B^2 = 9.61`$ (default $`B = 3.1`$); the marginalized errors should change by less than 1% if the square is only a costlier margin. **Run (Nov 20, 2026), with the C, the cosmic-shear forecast (`"xi"`) at the wrappers' fiducial point with DC1's data files and covariance:** With CosmoLike's boost $`B = 3.1`$ in place of $`B^2 = 9.61`$ (CAMB's own boost the same in both), the derivatives change by at most $`1.2\times10^{-4}`$ of each one's largest entry, and the marginalized errors of all 23 parameters by at most 0.018% ($`\Omega_b`$); one evaluation at $`B^2`$ takes 1.6 times as long. Not run for the 3x2pt probe set.
4. **Different defaults of `kmax`** ([`get_chi2`](#get_chi2), `compute_probes`). Compute the data vector with `kmax` = 7.5 and 10; the change should be below 0.1% for the two defaults to be interchangeable. **Run (Nov 20, 2026), with the translation, the CAMB settings of pycosmolike's tests otherwise:** From `kmax` = 7.5 to 10, 34 of DC1's kept entries change by more than 0.1% (up to 1.3%, all $`\xi_-`$ at its smallest angles), the other blocks by less than 0.03%, and $`\chi^2`$ by $`3.0\times10^{-3}`$ under DC1's covariance. **Run (Dec 3, 2026), with pycosmolike's object-oriented version:** The same 34 entries and 1.3%, by at most 0.01 error bars.
5. **`compute_probes` and the bias model.** Call [`init_cosmolike`](#init_cosmolike) with `"xi"`, then `compute_probes`, and once with `sup` computed on another redshift grid; both should fail with a clear error, not a wrong result or a bare `KeyError`. **Run (Nov 20, 2026), with the C, DC1's files:** After `init_cosmolike("xi", with_data=True)`, `compute_probes()` returns with no error, its $`C^{gs}_\ell`$ and $`\gamma_t`$ the same bytes as with the 3x2pt setup, since `compute_probes` fixes $`b_2 = 0`$ and the bias slot that `"xi"` leaves unset enters only with $`b_2 \ne 0`$ (read from the code); with `sup` keyed on another redshift grid, it stops with a bare `KeyError: np.float64(0.0)` at line 1250. **Run (Dec 4, 2026), with the C:** With probes `"xi"`, the $`\gamma_t`$ calls return values and the vector's $`\gamma_t`$ and $`w(\theta)`$ entries are 0, with no error.
6. **The $`n(z)`$ reconstruction after the files** ([`init_cosmolike`](#init_cosmolike)). With `photoz_histogram_akima = 1`, compare the notebook's $`n(z)`$ (and data vector) with the likelihood's; they should agree to machine precision. **Run (Dec 4, 2026), with the C:** Switching on the Akima reconstruction before or after the files are read gives the same vector to the last bit, with either convention for the z column. The translation did the same on Nov 20, 2026, for the vector and the 16 $`n(z)`$, while the Akima vector differed from that of the midpoint reconstruction, the default, by $`\Delta\chi^2 = 11.8`$, so the switch takes effect in either order.

## Bugs, by priority

1. **(b)** **Suspected.** [`get_chi2`](#get_chi2) (and [`compute_probes`](#compute_probes)) do not reset the angular binning, while `xi`, `gamma_t`, `w_theta`, and the $`\xi`$ response functions change it with `init_binning` at every call. After a real-space wrapper called with the same `ntheta` but other angles, $`\chi^2`$ is silently computed at angles other than the data's. After one called with another `ntheta`, the theory vector no longer has the `like.Ndata` entries of the loaded data: `compute_data_vector_masked` then raises an `IndexError` (Armadillo's bounds check) before [`IP::get_chi2`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceipget_chi2), whose own check of the size would stop the process (`exit(1)`), is reached. This differs from the module docstring ("so no call depends on which wrapper ran before it"). **Run (Dec 3, 2026), with the C:** On DC1, the calls of `get_chi2` give $`\chi^2 = 1.82`$ at the data's binning and 86,446 after `init_binning` with the same `ntheta` and the angles halved, with no warning; with `ntheta` 20, the call fails with that `IndexError`. **A possible fix:** Pass `binning=(ntheta, theta_min_arcmin, theta_max_arcmin)` from the dataset (stored by `init_cosmolike`) in `get_chi2`, `get_dv`, and `compute_probes`.

### (module level)

Puts `cosmolike_notebook_utils` on the search path, imports it and the compiled module, and defines the fiducial constants and vectors, `_CONFIG`, `allsims` (filled by `init_cosmolike`), the Fisher vectors and priors, and `_FISHER_RNG`.

### configure

Sets `_CONFIG` entries by keyword; an unknown name raises `KeyError` with the valid names, and `photoz_histogram_akima` other than 0 or 1 raises `ValueError`.

### init_cosmolike

Once per notebook: reads the `.dataset` file, records `allsims` (the HDF5 file of the hydrodynamical simulations), then `initial_setup`, `init_ggl_exclude`, `init_probes` (when `CLprobe` is given), `init_binning` from the dataset, the nonlinear run mode, `init_IA`, the $`n(z)`$ files, with `with_data` also `init_data_real` (data, mask, covariance), `init_bias` unless the probe set is `"xi"` or absent, `init_ntable_lmax`, the $`n(z)`$ options, `init_fpt_internal_boost`, and `init_accuracy_boost(1, 1)`. Returns the `IniFile`. The order differs from the likelihood's in places (for instance the $`n(z)`$ options after the files are read here, before them in the likelihood); Tests to run, 1, concerns the cosmology only.

### _set_state

The body every wrapper shares: one CAMB run (`cnu.get_camb_cosmology`, with $`m_\nu`$ always the module constant), the accuracy rule (Explanation), optionally `init_binning` and `init_bias`, `set_cosmology` (Tests to run, 1), then each nuisance group that was passed (`M` and the shear photo-z shifts, the lens photo-z shifts, the bias vectors, the IA vectors, the point mass), and the baryons: `init_baryons_contamination` with a simulation name, or `reset_bary_struct` with `None`.

### _shear_defaults

Replaces `None` shear vectors with `M_FID`, `SHEAR_PHOTOZ_FID`, `A1_FID`, `A2_FID`, `BTA_FID`.

### _clustering_defaults

Replaces `None` clustering vectors with `LENS_PHOTOZ_FID`, `B1_FID`, and zeros for the others.

### C_ss_tomo_limber

$`C_{EE}`$ and $`C_{BB}`$ of every source pair at the given multipoles, arrays of shape $`(n_\ell, n_\mathrm{bin}, n_\mathrm{bin})`$, Limber.

### xi

$`\xi_\pm^{ij}(\theta)`$ on the binning given or configured, re-set at every call.

### C_gs_tomo_limber

Galaxy–galaxy lensing spectra, shape $`(n_\ell, n_\mathrm{lens}, n_\mathrm{source})`$; the pairs of `ggl_exclude` come back as zeros (the docstring).

### C_gg_tomo

Clustering spectra; `limber = 1` gives Limber, any other value the non-Limber computation, so the two can be compared on one state.

### gamma_t

$`\gamma_t^{ij}(\theta)`$ with the whole nuisance state and the point mass, on the given or configured binning.

### w_theta

$`w(\theta)`$, an array $`(n_\theta, n_\mathrm{lens}, n_\mathrm{lens})`$, of which the plots read the diagonal (the docstring).

### get_chi2

$`\chi^2`$ of the masked theory vector against the loaded data; needs `init_cosmolike(CLprobe=…, with_data=True)` first. Sets the whole nuisance state, but not the binning (suspected bug 1).

### dlnC_dlss_tomo_limber

$`d\ln C_{\kappa\kappa}/d\ln k`$ at the given $`k`$ ($`h/\mathrm{Mpc}`$) and $`\ell`$ (Explanation).

### dlnxi_dlnk_pm_tomo_limber

$`d\ln\xi_\pm/d\ln k`$ at the given $`k`$, with the binning re-set.

### rf_C_ss_tomo_limber

The cumulative response $`\mathrm{RF}(k_\mathrm{max})`$ of $`C_{\kappa\kappa}`$ at each $`k_\mathrm{max}`$ given.

### rf_xi_tomo_limber

The cumulative response of $`\xi_\pm`$, with the binning re-set.

### fisher_fiducial_point

A copy of `FISHER_PARAM_FID`, so that a notebook can shift entries without changing the module's vector.

### get_dv

The masked data vector at a 23-entry parameter vector: unpacks it into the cosmology ($`w = w_0 + w_a = -1`$, fixed), the NLA pair, the photo-z shifts, and the shear calibrations, runs `_set_state` (question 1; Tests to run, 3) and `compute_data_vector_masked`.

### get_ddv

$`\partial t/\partial p_\alpha`$ by `cnu.get_ddv`, a five-point finite-difference stencil with relative step `h` (2% by default), around `CV`.

### get_Fisher

The Fisher matrix by `cnu.get_Fisher`, from `get_ddv`, `FISHER_GAUSSIAN_PRIORS`, and `ci.get_inv_cov_masked()` (which needs `init_cosmolike` with data). Default boost 3.1 (Tests to run, 3).

### get_ddv_dkit

$`\partial t/\partial p_\alpha`$ by `cnu.get_ddv_dkit`, with the package `derivkit`: polynomial fits through adaptively chosen samples, differentiated, so that numerical noise averages out (the docstring).

### get_Fisher2

The Fisher matrix from the `derivkit` derivatives (`cnu.get_Fisher2`); default boost 3.0.

### plot_Fisher

The contour triangle through `cnu.plot_Fisher` and GetDist, with this module's names, labels, flat priors, and random generator.

### get_baryon_suppression

Builds a Cobaya model (CAMB with Takahashi halofit and the PPF dark energy, the `bfmt` block with `theory_options`, and the constant likelihood `one`) at the fiducial cosmology plus the feedback parameters in `point`, requests `baryon_suppression` on the given grid ($`k`$ in $`1/\mathrm{Mpc}`$), evaluates it once and returns `{z: S(k)}`. The cold dark matter density leaves out the neutrinos: $`\omega_c = (\Omega_m - \Omega_b)h^2 - m_\nu(3.046/3)^{0.75}/94.0708`$, so that $`\Omega_m`$ counts them, as in [`get_neutrino_inputs`](../likelihood/_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseget_neutrino_inputs). Only $`w`$ is passed to CAMB, not $`w_a`$.

### compute_probes

At the fiducial point: one CAMB run, the suppression `sup` added to $`\ln P_\mathrm{NL}`$ when given, the accuracy at boost 1, `set_cosmology` (Tests to run, 1), every fiducial nuisance vector, and no baryon contamination; returns $`C_{EE}`$, $`C_{\delta_\mathrm{g}\kappa}`$, $`\xi_\pm`$, $`\gamma_t`$, $`\theta`$, the masked vector, $`\chi^2`$, and the $`z`$ and $`\log_{10}k`$ grids to pass to `get_baryon_suppression` (with $`k`$ converted from $`h/\mathrm{Mpc}`$ to $`1/\mathrm{Mpc}`$, per the comment). Needs `init_cosmolike(CLprobe="3x2pt", with_data=True)` (Tests to run, 5; suspected bug 1).
