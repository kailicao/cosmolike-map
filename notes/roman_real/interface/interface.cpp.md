## Explanation

**Purpose.** This file builds the Python module `cosmolike_roman_real_interface`, the Roman real-space project's door into CosmoLike. It is one pybind11 module definition, `PYBIND11_MODULE`, that names 102 Python functions (`m.def`) besides those that `bind_covariance` adds, and binds each to a function of the core's C++ interface (`cosmolike_interface::…` in [[cosmolike/generic_interface.cpp]], [[cosmolike/generic_interface.hpp]], [[cosmolike/cosmo2D_wrapper.cpp]], [[cosmolike/cosmo2D_scuts_wrapper.cpp]], [[cosmolike/halo_wrapper.cpp]]), either directly or through a short lambda. It holds no physics; what is specific to Roman is the choice of data vector: real space and three probes, $\xi_\pm(\theta)$, $\gamma_t(\theta)$, $w(\theta)$, in the order shear, galaxy–galaxy lensing, clustering.

**How it fits.**
- **Built:** into the shared library `cosmolike_roman_real_interface.so` in `interface/`, by the project's `scripts/compile_roman_real.sh` (per the docstring of [[roman_real/interface/cosmolike_roman_real_interface.py]]). With `COSMOLIKE_NO_COVARIANCE` defined, the covariance bindings are left out and `has_covariance` is `False`.
- **Who calls it (from Python):** the likelihood base class [[roman_real/likelihood/_cosmolike_prototype_base.py|`likelihood/_cosmolike_prototype_base.py`]] (it is the parent of [[roman_real/likelihood/cosmic_shear.py]] and [[roman_real/likelihood/combo_3x2pt.py]]): `initialize` calls `initial_setup`, the `init_*` functions, and `init_data_real` once; at each sampled point, `set_cosmology` and the `set_nuisance_*` functions, then `compute_data_vector_masked` (or the emulator path `compute_add_fpm_3x2pt_real_any_order`) and `compute_chi2`. The notebook wrappers ([[roman_real/interface/cosmolike_roman_real_notebook_wrappers.py]]) call the theory and derivative functions; the covariance runners ([[roman_real/covariance/compute_covariance.py]], [[roman_real/covariance/roman_real_covariance.py]]) use the covariance bindings.
- **What it calls:** the functions in the tables below. The callgraph lists the bindings passed by address as "passes"; the overloaded bindings, written with `py::overload_cast`, and the lambdas' calls are listed as "calls" or not at all.
- **Output:** Python objects; the core's global state ([[cosmolike/structs.h]]) is changed by every `init_*` and `set_*` binding.

**The probe layout.** Every data-vector binding instantiates the core's templates with `N = 0` (real space) and `M = 3` (three probes) and the block order `{0, 1, 2}`: The data vector is the $\xi_+$ and $\xi_-$ block (`2*Ntheta` rows per source pair), then $\gamma_t$, then $w$, as `compute_data_vector_Mx2pt_N_sizes` describes ([[cosmolike/generic_interface.hpp]]). With the Roman yaml files' 8 source and 8 lens bins, 15 angular bins, and 3 excluded lens–source pairs, the blocks hold $15\times2\times36$, $15\times61$, and $15\times8$ rows, 2115 in all, the size the covariance README gives before cuts.

**The bindings,** in the file's order, except the covariance bindings, which come first in the file (`bind_covariance`, lines 52–58, right after `set_blas_single_threaded`) and are listed last here. Unless a column says otherwise, the Python name calls the core function with the same arguments.

*Initialization* (the sampling grids, accuracy, model choices; called once by the likelihood's `initialize`):

| Python name | Core function | What it sets |
| --- | --- | --- |
| `init_ntable_lmax` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_ntable_lmax]] | `Ntable.LMAX`, the highest $\ell$ of the Legendre sums (default 75000 here) |
| `init_ntable_ell_internal` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_ntable_ell_internal]] | coarse $\ell$ nodes of the $C_\ell$ tables |
| `init_ntable_dcx_dlnk_nlnk_internal` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_ntable_dcx_dlnk_nlnk_internal]] | coarse $\ln k$ nodes of the scale-cut tables |
| `init_ntable_nm_internal` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_ntable_nm_internal]] | `Ntable.N_M[NODES_COARSE]` (not used on the paths documented here) |
| `init_ntable_halo_ia_lmax` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_ntable_halo_ia_lmax]] | highest multipole of the halo-model IA profile |
| `sigma2` | [[cosmolike/generic_interface.cpp#cosmolike_interface::compute_sigma2]] | returns $\sigma^2(M,a)$ of total matter or of cold matter |
| `init_accuracy_boost` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_accuracy_boost]] | scales every grid of `Ntable` from its baseline |
| `init_photoz_histogram_akima` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_photoz_histogram_akima]] | the $n(z)$ reconstruction |
| `init_photoz_conventions` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_photoz_conventions]] | $n(z)$ interpolation type and $z$-column convention |
| `init_fpt_internal_boost` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_fpt_internal_boost]] | `Ntable.FPT_internal_accuracy_boost` (Tests to run, 1) |
| `init_nonlimber_accuracy_boost` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_nonlimber_accuracy_boost]] | the non-Limber $\chi$ grid |
| `init_adopt_limber_gs`, `init_adopt_limber_gg` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_adopt_limber_gs]], [[cosmolike/generic_interface.cpp#cosmolike_interface::init_adopt_limber_gg]] | `like.adopt_limber` (question 2) |
| `init_include_HOD_GX`, `init_include_halo_IA` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_include_HOD_GX]], [[cosmolike/generic_interface.cpp#cosmolike_interface::init_include_halo_IA]] | halo-model galaxy power; halo-model IA |
| `init_baryons_contamination` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_baryons_contamination (2)]] (the two-string overload) | baryonic contamination of $P(k)$ from a simulation |
| `init_bias` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_bias]] | `like.galaxy_bias_model` |
| `init_binning` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_binning_real_space]] | `Ntable.Ntheta`, `Ntable.vt` (arcmin in, radians stored) |
| `init_cosmo_runmode` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_cosmo_runmode]] | linear or nonlinear $P(k)$ |
| `init_data_real` | lambda: [[cosmolike/generic_interface.hpp#cosmolike_interface::init_data_Mx2pt_N]]`<0,3>` with order `{0,1,2}` | `like.Ndata`; reads the covariance, mask, and data files into the `IP` singleton |
| `init_ggl_exclude` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_ggl_exclude]] | `tomo.ggl_exclude` |
| `init_IA` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_IA_fastpt]] | `nuisance.IA_MODEL`, `nuisance.IA`, `nuisance.IA_code` |
| `init_probes` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_probes]] | `like.probe[]` from "xi", "3x2pt", … |
| `initial_setup` | [[cosmolike/generic_interface.cpp#cosmolike_interface::initial_setup]] | resets the global structures ([[cosmolike/structs.c]]) |
| `init_redshift_distributions_from_files` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_redshift_distributions_from_files]] | lens and source $n(z)$ from files |
| `init_survey_parameters` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_survey]] | `survey.name`, `survey.area`, `survey.sigma_e` |
| `read_redshift_distributions` | [[cosmolike/generic_interface.cpp#cosmolike_interface::read_redshift_distributions_from_files]] | returns the $n(z)$ files' contents |
| `set_IA_PS`, `set_bias_PS` | [[cosmolike/generic_interface.cpp#cosmolike_interface::set_IA_PS]], [[cosmolike/generic_interface.cpp#cosmolike_interface::set_bias_PS]] | `FPTIA`, `FPTbias` from Python FAST-PT |
| `init_lens_sample_size`, `init_source_sample_size` | [[cosmolike/generic_interface.cpp#cosmolike_interface::set_lens_sample_size]], [[cosmolike/generic_interface.cpp#cosmolike_interface::set_source_sample_size]] | `redshift.clustering_nbin`, `redshift.shear_nbin` |
| `init_ntomo_powerspectra` | [[cosmolike/generic_interface.cpp#cosmolike_interface::init_ntomo_powerspectra]] | the pair counts of `tomo` |

*Setters* (called at every sampled point):

| Python name | Core function | What it sets |
| --- | --- | --- |
| `set_omp_threads` | lambda: `omp_set_num_threads`, then [[cosmolike/generic_interface.cpp#cosmolike_interface::set_blas_single_threaded]] | the OpenMP thread count |
| `set_distances` | lambda: [[cosmolike/generic_interface.cpp#cosmolike_interface::set_distances]] | `cosmology.chi` |
| `set_cosmology` | lambda (below) | `cosmology`: parameters and all tables |
| `set_baryon_pcs` | lambda: `BaryonScenario::set_pcs` ([[cosmolike/generic_interface.hpp]]) | baryonic principal components |
| `set_nuisance_ia` | [[cosmolike/generic_interface.cpp#cosmolike_interface::set_nuisance_IA]] | `nuisance.ia` (A1, A2, B_TA) |
| `set_nuisance_bias` | [[cosmolike/generic_interface.cpp#cosmolike_interface::set_nuisance_bias_fastpt]] | `nuisance.gb` (B1, B2, B_MAG, B3nl, BK) |
| `set_nuisance_shear_calib` | [[cosmolike/generic_interface.cpp#cosmolike_interface::set_nuisance_shear_calib]] | `nuisance.shear_calibration_m` |
| `set_nuisance_shear_photoz`, `set_nuisance_clustering_photoz` | [[cosmolike/generic_interface.cpp#cosmolike_interface::set_nuisance_shear_photoz]], [[cosmolike/generic_interface.cpp#cosmolike_interface::set_nuisance_clustering_photoz]] | `nuisance.photoz[0][0][*]`, `nuisance.photoz[1][0][*]` |
| `set_point_mass` | lambda: `PointMass::set_pm_vector` | point-mass amplitudes of $\gamma_t$ |
| `set_log_level_debug`, `set_log_level_info` | lambdas: `spdlog::set_level` | the log level |
| `set_lens_sample`, `set_source_sample` | [[cosmolike/generic_interface.cpp#cosmolike_interface::set_lens_sample]], [[cosmolike/generic_interface.cpp#cosmolike_interface::set_source_sample]] | the $n(z)$ tables from NumPy arrays |
| `reset_bary_struct` | [[cosmolike/baryons.c#reset_bary_struct]] | no baryonic contamination |

*Data vector and $\chi^2$:*

| Python name | Core function | Returns |
| --- | --- | --- |
| `compute_add_fpm_3x2pt_real_any_order` | [[cosmolike/generic_interface.hpp#cosmolike_interface::compute_add_calib_and_set_mask_Mx2pt_N]]`<0,3,P>` | a theory vector computed elsewhere (an emulator's) with shear calibration and point mass applied and masked rows zeroed; `force_exclude_pm = 1` selects `P = 0`, no point mass |
| `compute_add_fpm_3x2pt_real_any_order_with_pcs` | the same, then [[cosmolike/generic_interface.cpp#cosmolike_interface::compute_add_baryons_pcs]] | the same plus the baryonic principal components with amplitudes `Q` |
| `compute_data_vector_3x2pt_real_sizes` | [[cosmolike/generic_interface.hpp#cosmolike_interface::compute_data_vector_Mx2pt_N_sizes]]`<0,3>` | the three block sizes |
| `compute_data_vector_masked` | [[cosmolike/generic_interface.hpp#cosmolike_interface::compute_Mx2pt_N_masked]]`<0,3>` | the full theory vector, zeros where the mask is 0 |
| `compute_data_vector_masked_with_baryon_pcs` | the same, then `compute_add_baryons_pcs` | the same plus baryonic principal components |
| `compute_chi2` | `IP::get_chi2` ([[cosmolike/generic_interface.cpp#cosmolike_interface::IP::get_chi2]]) | $\chi^2 = (d-t)^T C^{-1}(d-t)$ on the unmasked rows |
| `compute_baryon_pcas` | [[cosmolike/generic_interface.hpp#cosmolike_interface::compute_baryon_pcas_Mx2pt_N]]`<0,3>` | the baryonic principal components of the listed scenarios |

*Theory functions, for notebooks and tests:*

| Python name | Core function | Returns |
| --- | --- | --- |
| `get_binning_real_space` | [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::get_binning_real_space]] | the angular bins |
| `get_gs_redshift_bins` | [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::gs_bins]] | the lens–source pairs of $\gamma_t$ |
| `xi_pm_tomo`, `w_gammat_tomo`, `w_gg_tomo` | [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::xi_pm_tomo_cpp]], [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::w_gammat_tomo_cpp]], [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::w_gg_tomo_cpp]] | $\xi_\pm^{ij}(\theta)$, $\gamma_t^{ij}(\theta)$, $w^i(\theta)$ for all bins |
| `C_ss_tomo_limber` (scalar; vector) | [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::C_ss_tomo_limber_cpp (2)]]; [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::C_ss_tomo_limber_cpp]] | Limber $C^{ij}_{\kappa\kappa}(\ell)$ |
| `C_gs_tomo_limber` (scalar; vector) | [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::C_gs_tomo_limber_cpp (2)]]; [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::C_gs_tomo_limber_cpp]] | Limber $C^{ij}_{\delta_\mathrm{g}\kappa}(\ell)$ |
| `C_gg_tomo_limber` (vector) | [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::C_gg_tomo_limber_cpp]] | Limber $C^{ii}_{\delta_\mathrm{g}\delta_\mathrm{g}}(\ell)$ |
| `C_gg_tomo` (vector) | [[cosmolike/cosmo2D_wrapper.cpp#cosmolike_interface::C_gg_tomo_cpp]] | $C^{ii}_{\delta_\mathrm{g}\delta_\mathrm{g}}(\ell)$, non-Limber at low $\ell$ |

*Scale-cut derivatives* (each with a scalar and a vector overload):

| Python name | Core function (scalar; vector) | Returns |
| --- | --- | --- |
| `dlnC_ss_dlnk_tomo_limber` | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnC_ss_dlnk_tomo_limber_cpp]]; [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnC_ss_dlnk_tomo_limber_cpp (2)]] | $d\ln C_{\kappa\kappa}/d\ln k$ |
| `rf_C_ss_tomo_limber` | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_C_ss_tomo_limber_cpp]]; [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_C_ss_tomo_limber_cpp (2)]] | the response fraction $\mathrm{RF}(k)$ below (question 1) |
| `dlnxi_dlnk_pm_tomo_limber` | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnxi_dlnk_pm_tomo_limber_cpp]]; [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::dlnxi_dlnk_pm_tomo_limber_cpp (2)]] | $d\ln\xi_\pm/d\ln k$ |
| `rf_xi_tomo_limber` | [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_xi_tomo_limber_cpp]]; [[cosmolike/cosmo2D_scuts_wrapper.cpp#cosmolike_interface::RF_xi_tomo_limber_cpp (2)]] | $\mathrm{RF}(k)$ for $\xi_\pm$ (question 1) |

The response fraction (the core's comment cites arXiv:2011.06469, Eq. 17) is the share of a data point's total absolute logarithmic response that comes from wavenumbers below $k$:

$$\mathrm{RF}(k) = \frac{\int_{-\infty}^{\ln k}\lvert d\ln X/d\ln k'\rvert\,d\ln k'}{\int_{-\infty}^{+\infty}\lvert d\ln X/d\ln k'\rvert\,d\ln k'},$$

with $X$ the $C_{\kappa\kappa}(\ell)$ or $\xi_\pm(\theta)$ of the point. The engines (`RF_C_ss_tomo_limber_work`, `RF_xi_tomo_limber_work` in [[cosmolike/cosmo2D_scuts.c]]) integrate over the table's range `Ntable.dCX_dlnk_k` ($10^{-5}$ to $10^{2}\,h/\mathrm{Mpc}$) and divide by the integral over the whole range, so $\mathrm{RF}$ runs from 0 to 1.

*Halo model* ([[cosmolike/halo_wrapper.cpp]]; $k$ in $(c/H_0)^{-1}$, $P$ in $(c/H_0)^3$, $M$ in $M_\odot/h$): `hb1nu` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::hb1nu_cpp|hb1nu_cpp]], Tinker et al. 2010 halo bias), `fnu` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::fnu_cpp|fnu_cpp]], multiplicity function), `conc` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::conc_cpp|conc_cpp]]), `dlognudlogm` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::dlognudlogm_cpp|dlognudlogm_cpp]]), `bias_norm` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::bias_norm_cpp|bias_norm_cpp]]), `u_nfw_c` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::u_nfw_c_cpp|u_nfw_c_cpp]]), `ngal`, `bgal` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::ngal_cpp|ngal_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::bgal_cpp|bgal_cpp]]), `p_gm`, `p_gg` (scalar: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::p_gm_cpp|p_gm_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::p_gg_cpp|p_gg_cpp]]; vector: their `(2)`), `ia_f_red_central` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_f_red_central_cpp|ia_f_red_central_cpp]]), `ia_window_2h`, `ia_p1h_dI`, `ia_p1h_II` (scalar: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_window_2h_cpp|ia_window_2h_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_p1h_dI_cpp|ia_p1h_dI_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_p1h_II_cpp|ia_p1h_II_cpp]]; vector: their `(2)`), `growfac`, `p_lin`, `Pdelta` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::growfac_cpp|growfac_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::p_lin_cpp|p_lin_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::Pdelta_cpp|Pdelta_cpp]]), and the setters `set_HOD`, `set_nuisance_hod`, `set_nuisance_ia_halo` ([[cosmolike/halo_wrapper.cpp#cosmolike_interface::set_HOD_cpp|set_HOD_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::set_nuisance_hod_cpp|set_nuisance_hod_cpp]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::set_nuisance_ia_halo_cpp|set_nuisance_ia_halo_cpp]]). Each binding's docstring gives the quantity and units.

*Miscellaneous:* `get_mask`, `get_dv_masked`, `get_cov_masked`, `get_inv_cov_masked` return the mask, data vector, covariance, and inverse covariance held by the `IP` singleton ([[cosmolike/generic_interface.hpp]]), with masked rows zeroed.

*Covariance:* `bind_covariance` ([[cosmolike/covariances/generic_interface_cov.cpp#cosmolike_interface::bind_covariance|bind_covariance]]) adds the covariance bindings, the same for every project; their pages are under `cosmolike/covariances/`.

**`set_cosmology`.** The one binding with logic of its own. From the arrays the likelihood computes with CAMB (or an emulator), it calls in this order: [[cosmolike/generic_interface.cpp#cosmolike_interface::set_cosmological_parameters|set_cosmological_parameters]] ($\Omega_m$, $\Omega_b$, $H_0$, $\Omega_\nu h^2$), [[cosmolike/generic_interface.cpp#cosmolike_interface::set_linear_power_spectrum|set_linear_power_spectrum]] ($\ln P_\mathrm{lin}$ on the $(\log_{10}k, z)$ grid), the linear spectrum of cold dark matter and baryons on the same grid ([[cosmolike/generic_interface.cpp#cosmolike_interface::set_linear_power_spectrum_cb|set_linear_power_spectrum_cb]], or [[cosmolike/generic_interface.cpp#cosmolike_interface::clear_linear_power_spectrum_cb|clear_linear_power_spectrum_cb]] when the list is empty, "so a stale P_cb is never read"), [[cosmolike/generic_interface.cpp#cosmolike_interface::set_non_linear_power_spectrum|set_non_linear_power_spectrum]], [[cosmolike/generic_interface.cpp#cosmolike_interface::set_growth|set_growth]] ($G(z)$ on its own dense grid `z_G` when given, because "growfac reads G linearly in z" and the halo model, the IA amplitudes, and $f$ inherit the error of a coarse grid; otherwise on the power spectra's grid), and [[cosmolike/generic_interface.cpp#cosmolike_interface::set_distances|set_distances]]. Each setter changes `cosmology.random` only if its input changed, which triggers the recomputation of the dependent caches.

**Design.** The module's first statement makes BLAS single-threaded (`set_blas_single_threaded`), so that numerical libraries do not compete with CosmoLike's OpenMP threads. Lambdas convert Armadillo vectors to `std::vector` before returning, because "arma::Col is cast to 2D np array with 1 column" (the code's comment). Most arguments are declared `.none(false)` (Python's `None` is refused), and integers that index bins `.noconvert()` (a float is refused). The `main` function at the end only prints "GOODBYE" and exits with status 1.

## Not called on the paths documented here

- The binding `init_ntable_nm_internal`: It sets `Ntable.N_M[NODES_COARSE]`, which no table reads ([[cosmolike/structs.h]]).
- `main` (line 1066): never run by an import of the extension module.
- The halo-model and scale-cut bindings: The likelihood calls none of them (the notebooks and tests may).

## Questions for the experts

1. **Copied docstrings.** Several docstrings describe another function: `init_ntable_lmax` says "Init accuracy and sampling Boost" (it sets $\ell_\mathrm{max}$), `get_inv_cov_masked` says "Get Mask Covariance Matrix", `compute_add_fpm_3x2pt_real_any_order` speaks only of "shear calibration parameters" (it also adds the point mass and zeroes masked rows), `set_omp_threads` has an unfinished sentence ("if you've set because …"), `bgal` says "HOD bias-weighted integral" where [[cosmolike/halo_wrapper.cpp#cosmolike_interface::bgal_cpp|bgal_cpp]] returns the number-weighted mean galaxy bias (divided by `ngal`), and `rf_C_ss_tomo_limber` and `rf_xi_tomo_limber` say "int from -infty to k of |dlnX_dlnk|", without the division by the full integral that the engines apply (the response fraction above), `rf_xi_tomo_limber`'s also "(fourier - limber)" for a real-space quantity. Should they be corrected? **Our reading (Nov 6, 2026, from the papers and code):** Yes: The functions they describe settle each one (for `bgal`, [[cosmolike/halo_wrapper.cpp#cosmolike_interface::bgal_cpp|bgal_cpp]] returns the number-weighted mean bias), so the corrections are editorial, `interface.cpp`, the bindings named.
2. **Limber defaults.** `init_adopt_limber_gs` says "0 = non-Limber … (default)", but [[cosmolike/generic_interface.cpp#cosmolike_interface::initial_setup|initial_setup]] sets galaxy–galaxy lensing to Limber (1); the "(default)" is only the Python argument's. Likewise `init_include_HOD_GX` says it "needs adopt_limber_gg = 1", while the yaml files say both gg and gs must be 1. Which is right? **Our reading (Nov 6, 2026, from the papers and code):** The core's: `initial_setup` leaves galaxy–galaxy lensing Limber (1), as `reset_like_struct` sets it, the "(default)" being only the Python argument's; and `include_HOD_GX` needs both `adopt_limber_gg` and `adopt_limber_gs` at 1, the batched engines aborting otherwise, as the yaml files say, [[cosmolike/generic_interface.cpp]], the comment above `init_include_HOD_GX` (line 1041).

## Tests to run

1. **Default of `init_fpt_internal_boost`.** Compute the Roman data vector with the boost at 0.5 (the core's default) and 1.0 (the binding's and the yaml files'); a change of $\chi^2$ below 0.1 would make 0.5 safe as the one default.

### PYBIND11_MODULE

The definition of the module `cosmolike_roman_real_interface`: every binding listed above, in that order, after `set_blas_single_threaded` and `bind_covariance`.

### main

Prints "GOODBYE" and exits with status 1 (not called on the paths documented here).
