## Explanation

**Purpose.** This header is the C++ face of CosmoLike's likelihood interface, in the namespace `cosmolike_interface`. It does three things: It declares the setters and helpers defined in [cosmolike/generic_interface.cpp](generic_interface.cpp.md); it defines five small classes, four of them singletons, that hold what the C global structures do not (the data vector, mask, and covariance in [`IP`](#cosmolike_interfaceip); the CMB-lensing settings in [`IPCMB`](#cosmolike_interfaceipcmb); the point-mass amplitudes in [`PointMass`](#cosmolike_interfacepointmass); the baryonic scenarios and principal components in [`BaryonScenario`](#cosmolike_interfacebaryonscenario); the cache-key generator [`RandomNumber`](#cosmolike_interfacerandomnumber)); and it holds, as templates, the code that assembles the theory data vector of a "Mx2pt" analysis, masks it, applies the shear calibration and the point mass, and builds the baryonic principal components. The templates are here rather than in the source file because each project instantiates them with its own space and probe count.

**How it fits, across files.**
- **Included by** [cosmolike/generic_interface.cpp](generic_interface.cpp.md) (which defines what is declared here), [cosmolike/generic_interface_cluster.hpp](generic_interface_cluster.hpp.md) (which uses `RandomNumber`, `read_table`, and the data-vector sizes), [cosmolike/halo_wrapper.cpp](halo_wrapper.cpp.md) (for `RandomNumber`), and a project's pybind11 module, here [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md).
- **Who calls the templates:** The Roman module instantiates them all with `N = 0` (real space), `M = 3`, and the order `{0, 1, 2}`: `init_data_real` calls [`init_data_Mx2pt_N`](#cosmolike_interfaceinit_data_mx2pt_n), `compute_data_vector_masked` calls [`compute_Mx2pt_N_masked`](#cosmolike_interfacecompute_mx2pt_n_masked), the emulator path `compute_add_fpm_3x2pt_real_any_order` calls [`compute_add_calib_and_set_mask_Mx2pt_N`](#cosmolike_interfacecompute_add_calib_and_set_mask_mx2pt_n), `compute_baryon_pcas` calls [`compute_baryon_pcas_Mx2pt_N`](#cosmolike_interfacecompute_baryon_pcas_mx2pt_n), and `compute_data_vector_3x2pt_real_sizes` calls [`compute_data_vector_Mx2pt_N_sizes`](#cosmolike_interfacecompute_data_vector_mx2pt_n_sizes) (the table on that page).
- **What the templates call:** the real-space correlation functions of [cosmolike/cosmo2D.c](cosmo2D.c.md) ([`xi_pm_tomo`](cosmo2D.c.md#xi_pm_tomo), [`w_gammat_tomo`](cosmo2D.c.md#w_gammat_tomo), [`w_gg_tomo`](cosmo2D.c.md#w_gg_tomo), [`w_gk_tomo`](cosmo2D.c.md#w_gk_tomo), [`w_ks_tomo`](cosmo2D.c.md#w_ks_tomo)) and their Fourier-space counterparts ([`C_ss_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_ss_tomo_limber_nointerp_ells), [`C_gs_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_gs_tomo_limber_nointerp_ells), [`C_gs_tomo_ells`](cosmo2D.c.md#c_gs_tomo_ells), [`C_gg_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_gg_tomo_limber_nointerp_ells), [`C_gg_tomo_ells`](cosmo2D.c.md#c_gg_tomo_ells), [`C_kk_limber`](cosmo2D.c.md#c_kk_limber), [`C_kk_limber_nointerp`](cosmo2D.c.md#c_kk_limber_nointerp)); the bin-pair maps [`Z1`](redshift_spline.c.md#z1), [`Z2`](redshift_spline.c.md#z2), [`ZL`](redshift_spline.c.md#zl), [`ZS`](redshift_spline.c.md#zs); [`malloc2d`](basics.c.md#malloc2d); [`reset_bary_struct`](baryons.c.md#reset_bary_struct); and, in the source file, [`read_table`](generic_interface.cpp.md#cosmolike_interfaceread_table), [`compute_binning_real_space`](generic_interface.cpp.md#cosmolike_interfacecompute_binning_real_space), [`PointMass::get_pm`](generic_interface.cpp.md#cosmolike_interfacepointmassget_pm) and `init_baryons_contamination`.
- **Global state read:** `like.Ndata`, `like.Ncl`, `like.ell`, `like.lmax_shear`, `like.probe[]`, `like.adopt_limber[]`, `Ntable.Ntheta`, `tomo.shear_Npowerspectra`, `tomo.ggl_Npowerspectra`, `tomo.clustering_Npowerspectra`, `redshift.clustering_nbin`, `redshift.shear_nbin`, `nuisance.shear_calibration_m`, `limits.LMIN_tab`, and the CMB fields of `cmb` ([cosmolike/structs.h](structs.h.md)). **Set:** `like.Ndata` (by `init_data_Mx2pt_N`), `cosmology.random` (by the baryon PCA), and the fields of `cmb` that `IPCMB`'s setters write.

**Declared, defined in the source file**, grouped (each name links to its definition):
- the sampling grids and accuracy: [`init_ntable_lmax`](generic_interface.cpp.md#cosmolike_interfaceinit_ntable_lmax), [`init_ntable_ell_internal`](generic_interface.cpp.md#cosmolike_interfaceinit_ntable_ell_internal), [`init_ntable_dcx_dlnk_nlnk_internal`](generic_interface.cpp.md#cosmolike_interfaceinit_ntable_dcx_dlnk_nlnk_internal), [`init_ntable_nm_internal`](generic_interface.cpp.md#cosmolike_interfaceinit_ntable_nm_internal), [`init_ntable_halo_ia_lmax`](generic_interface.cpp.md#cosmolike_interfaceinit_ntable_halo_ia_lmax), [`init_accuracy_boost`](generic_interface.cpp.md#cosmolike_interfaceinit_accuracy_boost), [`init_fpt_internal_boost`](generic_interface.cpp.md#cosmolike_interfaceinit_fpt_internal_boost), [`init_nonlimber_accuracy_boost`](generic_interface.cpp.md#cosmolike_interfaceinit_nonlimber_accuracy_boost), and the diagnostic [`compute_sigma2`](generic_interface.cpp.md#cosmolike_interfacecompute_sigma2);
- the model choices: [`init_photoz_histogram_akima`](generic_interface.cpp.md#cosmolike_interfaceinit_photoz_histogram_akima) (`preparation_factor` defaults to 3), [`init_photoz_conventions`](generic_interface.cpp.md#cosmolike_interfaceinit_photoz_conventions), [`init_adopt_limber_gs`](generic_interface.cpp.md#cosmolike_interfaceinit_adopt_limber_gs), [`init_adopt_limber_gg`](generic_interface.cpp.md#cosmolike_interfaceinit_adopt_limber_gg), [`init_include_HOD_GX`](generic_interface.cpp.md#cosmolike_interfaceinit_include_hod_gx), [`init_include_halo_IA`](generic_interface.cpp.md#cosmolike_interfaceinit_include_halo_ia), [`init_baryons_contamination`](generic_interface.cpp.md#cosmolike_interfaceinit_baryons_contamination) (the "OLD API", one string) and [its two-string overload](generic_interface.cpp.md#cosmolike_interfaceinit_baryons_contamination-2) (the "NEW API"), [`init_bias`](generic_interface.cpp.md#cosmolike_interfaceinit_bias), [`init_cosmo_runmode`](generic_interface.cpp.md#cosmolike_interfaceinit_cosmo_runmode), [`init_IA_fastpt`](generic_interface.cpp.md#cosmolike_interfaceinit_ia_fastpt), [`init_IA`](generic_interface.cpp.md#cosmolike_interfaceinit_ia), [`init_probes`](generic_interface.cpp.md#cosmolike_interfaceinit_probes), [`initial_setup`](generic_interface.cpp.md#cosmolike_interfaceinitial_setup), [`set_blas_single_threaded`](generic_interface.cpp.md#cosmolike_interfaceset_blas_single_threaded);
- the binning and the survey: [`init_binning_fourier`](generic_interface.cpp.md#cosmolike_interfaceinit_binning_fourier), [`init_binning_real_space`](generic_interface.cpp.md#cosmolike_interfaceinit_binning_real_space) (angles in $`\mathrm{arcmin}`$), [`compute_binning_real_space`](generic_interface.cpp.md#cosmolike_interfacecompute_binning_real_space), [`init_cmb_auto_bandpower`](generic_interface.cpp.md#cosmolike_interfaceinit_cmb_auto_bandpower), [`init_cmb_cross_correlation`](generic_interface.cpp.md#cosmolike_interfaceinit_cmb_cross_correlation) (beam in $`\mathrm{arcmin}`$), [`init_survey`](generic_interface.cpp.md#cosmolike_interfaceinit_survey), [`init_ggl_exclude`](generic_interface.cpp.md#cosmolike_interfaceinit_ggl_exclude), [`init_ntomo_powerspectra`](generic_interface.cpp.md#cosmolike_interfaceinit_ntomo_powerspectra);
- the redshift distributions: [`read_redshift_distributions_from_files`](generic_interface.cpp.md#cosmolike_interfaceread_redshift_distributions_from_files), [`init_redshift_distributions_from_files`](generic_interface.cpp.md#cosmolike_interfaceinit_redshift_distributions_from_files), [`set_lens_sample_size`](generic_interface.cpp.md#cosmolike_interfaceset_lens_sample_size), [`set_lens_sample`](generic_interface.cpp.md#cosmolike_interfaceset_lens_sample), [`set_source_sample_size`](generic_interface.cpp.md#cosmolike_interfaceset_source_sample_size), [`set_source_sample`](generic_interface.cpp.md#cosmolike_interfaceset_source_sample);
- the cosmology, at every sampled point: [`set_cosmological_parameters`](generic_interface.cpp.md#cosmolike_interfaceset_cosmological_parameters) (`omega_nu_h2` defaults to 0, "CAMB's omnuh2"), [`set_distances`](generic_interface.cpp.md#cosmolike_interfaceset_distances), [`set_growth`](generic_interface.cpp.md#cosmolike_interfaceset_growth), [`set_linear_power_spectrum`](generic_interface.cpp.md#cosmolike_interfaceset_linear_power_spectrum), [`set_linear_power_spectrum_cb`](generic_interface.cpp.md#cosmolike_interfaceset_linear_power_spectrum_cb) (to be called after the total-matter one), [`clear_linear_power_spectrum_cb`](generic_interface.cpp.md#cosmolike_interfaceclear_linear_power_spectrum_cb), [`set_non_linear_power_spectrum`](generic_interface.cpp.md#cosmolike_interfaceset_non_linear_power_spectrum), [`set_IA_PS`](generic_interface.cpp.md#cosmolike_interfaceset_ia_ps), [`set_bias_PS`](generic_interface.cpp.md#cosmolike_interfaceset_bias_ps);
- the nuisance parameters: [`set_nuisance_bias_fastpt`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_bias_fastpt), [`set_nuisance_bias`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_bias), [`set_nuisance_clustering_photoz`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_clustering_photoz), [`set_nuisance_clustering_photoz_stretch`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_clustering_photoz_stretch), [`set_nuisance_IA`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_ia), [`set_nuisance_magnification_bias`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_magnification_bias), [`set_nuisance_nonlinear_bias`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_nonlinear_bias), [`set_nuisance_shear_calib`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_shear_calib), [`set_nuisance_shear_photoz`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_shear_photoz);
- the baryonic principal components: [`compute_add_baryons_pcs`](generic_interface.cpp.md#cosmolike_interfacecompute_add_baryons_pcs);
- the class methods not inline: [`IP::set_data`](generic_interface.cpp.md#cosmolike_interfaceipset_data), [`IP::set_inv_cov`](generic_interface.cpp.md#cosmolike_interfaceipset_inv_cov), [`IP::get_chi2`](generic_interface.cpp.md#cosmolike_interfaceipget_chi2), [`IP::sqzd_theory_data_vector`](generic_interface.cpp.md#cosmolike_interfaceipsqzd_theory_data_vector), [`IP::expand_theory_data_vector_from_sqzd`](generic_interface.cpp.md#cosmolike_interfaceipexpand_theory_data_vector_from_sqzd), [`IPCMB::set_wxk_healpix_window`](generic_interface.cpp.md#cosmolike_interfaceipcmbset_wxk_healpix_window), [`IPCMB::set_kk_binning_mat`](generic_interface.cpp.md#cosmolike_interfaceipcmbset_kk_binning_mat), [`IPCMB::set_kk_theory_offset`](generic_interface.cpp.md#cosmolike_interfaceipcmbset_kk_theory_offset), [`IPCMB::set_kk_binning_bandpower`](generic_interface.cpp.md#cosmolike_interfaceipcmbset_kk_binning_bandpower), [`PointMass::get_pm`](generic_interface.cpp.md#cosmolike_interfacepointmassget_pm), [`BaryonScenario::set_scenarios`](generic_interface.cpp.md#cosmolike_interfacebaryonscenarioset_scenarios) (two overloads), and [`read_table`](generic_interface.cpp.md#cosmolike_interfaceread_table). `BaryonScenario::select_baryons_sim` is declared but defined nowhere (not called on the paths documented here).

**The data vector.** The templates share two letters: `N` is the space (0 real, in $`\theta`$ bins; 1 Fourier, in $`\ell`$ bins) and `M` the number of two-point probes (3 for 3x2pt; 6 for 6x2pt, which adds the CMB-lensing crosses and auto spectrum). With $`N_\theta`$ = `Ntable.Ntheta`, $`N_\ell`$ = `like.Ncl`, and $`n_{ss}`$, $`n_{gs}`$, $`n_{gg}`$ the pair counts of `tomo`, the blocks, in the canonical order, are:

| Block | Probe | Real space (`N = 0`) | Fourier space (`N = 1`) |
| --- | --- | --- | --- |
| 0 | ss | $`\xi_+^{ij}(\theta)`$ for all pairs, then $`\xi_-^{ij}(\theta)`$: $`2N_\theta n_{ss}`$ rows | $`C^{ij}_{EE}(\ell)`$: $`N_\ell n_{ss}`$ |
| 1 | gs | $`\gamma_t^{ij}(\theta)`$: $`N_\theta n_{gs}`$ | $`C^{ij}_{\mathrm{g}e}(\ell)`$: $`N_\ell n_{gs}`$ |
| 2 | gg | $`w^{ii}(\theta)`$: $`N_\theta n_{gg}`$ | $`C^{ii}_{\mathrm{gg}}(\ell)`$: $`N_\ell n_{gg}`$ |
| 3 | gk | $`w_{\mathrm{g}\kappa}^i(\theta)`$: $`N_\theta`$ per lens bin | none computed; $`N_\ell`$ per lens bin left at 0 |
| 4 | ks | $`w_{\kappa s}^j(\theta)`$: $`N_\theta`$ per source bin | none computed; $`N_\ell`$ per source bin left at 0 |
| 5 | kk | $`C^{\kappa\kappa}`$ in band powers, or at the $`N_\ell`$ centers | the same |

Within a block, row `Nlen*nz + i` is pair `nz` and angular (or $`\ell`$) bin `i`. Disabled probes keep their slots, so the files' layout does not depend on `init_probes`; [`IP::set_mask`](#cosmolike_interfaceipset_mask) zeroes their mask.

**Nuisance terms on the theory vector** ([`add_calib_and_set_mask_X_N`](#cosmolike_interfaceadd_calib_and_set_mask_x_n)). The multiplicative shear bias $`m`$ (`nuisance.shear_calibration_m`) is applied to the theory, as in Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 5.10), and the point mass is added to $`\gamma_t`$ before the calibration:

```math
\xi_\pm^{ij}\to(1+m^i)(1+m^j)\,\xi_\pm^{ij},\qquad \gamma_t^{ij}\to(1+m^j)\left[\gamma_t^{ij}+\gamma_{t,\mathrm{PM}}^{ij}\right],\qquad w_{\kappa s}^{j}\to(1+m^j)\,w_{\kappa s}^{j},
```

with, from the comment of [`PointMass`](#cosmolike_interfacepointmass) and [`get_pm`](generic_interface.cpp.md#cosmolike_interfacepointmassget_pm),

```math
\gamma_{t,\mathrm{PM}}^{ij}(\theta)=\frac{4\pi\,(G/c^2)\,B_i\,10^{13}\,g_j(a_l)}{\theta^2\,\chi_l\,a_l^3},
```

where $`B_i`$ is the amplitude of lens bin $`i`$ (`pm_[zl]`), $`a_l = 1/(1+\bar z^i)`$, and $`\chi_l`$ the lens bin's mean scale factor and distance, $`g_j`$ the source bin's lensing efficiency (`g_tomo`), and $`G/c^2`$ = `1.6e-23` in the code's units.

**The CMB-lensing band powers** ([`compute_X_N_masked`](#cosmolike_interfacecompute_x_n_masked), `M = 5`): with $`B_{jL}`$ the binning matrix (`cmb.binning_matrix_kk`) and $`O_j`$ the theory offset (`cmb.theory_offset_kk`), band $`j`$ is

```math
\hat C^{\kappa\kappa}_j=\sum_{L=L_\mathrm{min}}^{L_\mathrm{max}}B_{j,\,L-L_\mathrm{min}}\,C^{\kappa\kappa}(L)-O_j,
```

over every integer $`L`$ in `cmb.lbp_kk`; the comment calls the offset the marginalization over the primary CMB.

**Design.** The classes are singletons (a function-local static, copy constructor deleted), so the interface has one data vector and one set of each per process. Every cached C table is keyed on a `random` field of a global structure, which [`RandomNumber`](#cosmolike_interfacerandomnumber) draws; the comment at [lines 95–118](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L95-L118) is the clearest statement of this mechanism in the code. The dense algebra (Cholesky, inverse, SVD) runs under [`ScopedSerialAlgebra`](#cosmolike_interfacescopedserialalgebra), because a threaded OpenMP OpenBLAS has produced wrong inverses (the comment gives one case, $`\max|RR^{-1}-I| = 1.7\times10^{-4}`$).

## Not called on the paths documented here

- `BaryonScenario::select_baryons_sim`: declared ([line 565](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L565)), defined nowhere, and called by nothing.

## Questions for the experts

1. **The point mass on the full theory path.** [`compute_X_N_masked`](#cosmolike_interfacecompute_x_n_masked) calls `add_calib_and_set_mask_X_N<N,M>` with the default `P = 1`, so the theory vector always includes the point mass in real space, while the emulator path lets Python exclude it (`force_exclude_pm`). Is there a case where the full theory should run without it (for example a project without point-mass parameters, which would then read `pm_` unset: suspected bug 1)?
2. **Fourier-space 6x2pt.** In Fourier space the gk and ks blocks are sized ($`N_\ell`$ per bin) but never computed: They stay 0 while their mask can be 1. Is Fourier 6x2pt unsupported, and should `set_mask` or the template refuse it?
3. **The baryonic principal components.** [`compute_baryon_pcas_Mx2pt_N`](#cosmolike_interfacecompute_baryon_pcas_mx2pt_n) takes a full SVD of $`L^{-1}D`$ ($`n_\mathrm{sqzd}\times n_\mathrm{scen}`$), whose $`U`$ is $`n_\mathrm{sqzd}\times n_\mathrm{sqzd}`$, then uses only its first $`n_\mathrm{scen}`$ columns; an economy SVD would give the same columns at a fraction of the cost. The PCs are also not scaled by the singular values, so the sampled $`Q_i`$ are amplitudes in whitened, unit-norm directions. Does that normalization follow the paper? And the function ends with `reset_bary_struct`, so a contamination the user had set before the call is dropped. **Our partial reading (Nov 6, 2026, from the papers and code):** Unit-norm PCs, with the $`Q_n`$ as plain amplitudes, are the paper's normalization, as is the SVD of the whitened difference matrix $`L^{-1}\Delta`$ (Huang et al. [2019](https://ui.adsabs.harvard.edu/abs/2019MNRAS.488.1652H), arXiv:1809.01146, Section 4.1, Eqs. 9–10, and Section 4.2); an economy SVD gives the same first columns. What remains: Whether `reset_bary_struct` should drop a contamination set before the call, a choice of the code that no paper settles.

## Tests to run

1. **Low multipoles of $`C^{\kappa\kappa}`$** (the kk branches). Evaluate `C_kk_limber_nointerp` and `C_kk_limber` on both sides of `limits.LMIN_tab`; the switch is harmless if the two agree to 0.1% there. **Run (Nov 20, 2026), with the C and an added binding, DC1's maximum-likelihood cosmology:** [`C_kk_limber`](cosmo2D.c.md#c_kk_limber) agrees with [`C_kk_limber_nointerp`](cosmo2D.c.md#c_kk_limber_nointerp) to $`2\times10^{-5}`$ from $`\ell = 20`$ (`limits.LMIN_tab`, where the two are equal) up to 100, and to $`7\times10^{-5}`$ at $`\ell = 1000`$, so the value the vector uses is continuous at the switch. Below 20 the table is held at its first value, 1% high at $`\ell = 19`$ and a factor 2.9 at $`\ell = 2`$, which the switch to the direct integral avoids.
2. **The $`\theta`$ grid in the point-mass loop** (`add_calib_and_set_mask_X_N`). It calls `compute_binning_real_space` for every unmasked $`\gamma_t`$ entry at every likelihood call; time the real-space data vector with the grid built once per block, and if the saving is more than a few percent, keep it. Either way, the Python version builds the grid once, when the binning is set. **Run (Dec 3, 2026):** In DC1, the mask keeps 769 of the 915 $`\gamma_t`$ entries, so the grid is rebuilt 769 times a vector. The grid's operations, timed in C with GCC 13.2.0 at `-O3`, cost 0.57 ms a vector rebuilt per entry against 3.0 µs built once, 0.17% of the C's 0.336 s a vector (pycosmolike's `docs/speed.md`, on its `main` branch), below "a few percent." Not timed: the module's own allocation and its `debug()` calls. In the translation, on Nov 20, 2026, on one thread, rebuilding the grid per entry cost 7.0 ms a vector, 0.94% of a vector after a change of cosmology (742 ms) and 2.8% after a change of a nuisance parameter (253 ms).

## Bugs, by priority

1. **(d)** **Suspected.** `PointMass::get_pm` (source file) reads `pm_[zl]` with Armadillo's unchecked `[]`; if `set_pm_vector` was never called, or with fewer amplitudes than lens bins, the real-space gs block reads out of bounds. The Roman likelihood always sets it, so this matters for notebooks and other projects (question 1). **A possible fix:** Check `pm_.n_elem >= redshift.clustering_nbin` in `add_calib_and_set_mask_X_N` (or treat an empty `pm_` as zeros).

## Known limitations, documented by the developers

1. **The shear cut in Fourier space.** `compute_X_N_masked<1,0>`, [line 1326](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L1326): Shear entries with $`\ell \ge`$ `like.lmax_shear` keep theory 0 even where the mask is 1, while the data and inverse covariance keep them, so the mask file must also exclude them, as the comment above the function states. **A possible change:** Zero those entries of the mask in `IP::set_mask` for `N = 1`, so that the cut cannot disagree with the mask.
2. **`like.Ndata` added to, not set.** `init_data_Mx2pt_N`, [lines 991–993](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L991-L993): `like.Ndata += …` assumes `like.Ndata` is 0 on entry, so a second call doubles it, as the comment above the function states. **A possible change:** Assign the sum.
3. **The block order must be its own inverse.** `compute_data_vector_Mx2pt_N_starts`, [lines 1038–1044](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L1038-L1044): valid only when `ord` is its own inverse (the identity or disjoint swaps), the invariant its comment states; every project interface passes the identity. **A possible change:** Compute `start(i)` as the sum of `sizes(j)` over the `j` with `ord(j) < ord(i)`, or check the invariant.

### cosmolike_interface::ScopedSerialAlgebra

A guard: Its constructor sets `omp_set_num_threads(1)` and its destructor restores the team size it found, so a factorization in its scope runs on one thread, while CosmoLike's own parallel loops after the scope keep their width. Without OpenMP it is empty. It is used in `compute_baryon_pcas_Mx2pt_N`, in `IP::set_inv_cov`, and in the cluster interface.

### cosmolike_interface::RandomNumber

The source of the cache keys. A 64-bit Mersenne Twister seeded from `std::random_device`, drawing uniformly on $`[1, 2^{64})`$, so that a key is never 0, the value of a cache that was never filled. The setters of [cosmolike/generic_interface.cpp](generic_interface.cpp.md) write a new draw into a structure's `random` field (`cosmology.random`, `Ntable.random`, `nuisance.random_*`, `redshift.random_*`, `tomo.random_ggl`, `cmb.random`) when an input changed; each cached C function compares the key it was built with against the current one (`fdiff2`) and rebuilds on a difference. The seed differs between runs, so the keys do too; only their equality matters.

### cosmolike_interface::IP

The measurement side of the likelihood: the mask, the data vector, and the covariance, read from the project's files and kept in two layouts. The full layout has length `like.Ndata` and keeps masked entries as zeros; the squeezed layout ("sqzd") keeps only the entries with mask 1, in order, and is where $`\chi^2`$ and the baryon PCA work. `index_sqzd_(i)` maps a full index to its squeezed one ($`-1`$ if masked). The setters must run in the order `set_mask`, `set_data`, `set_inv_cov`, which [`init_data_Mx2pt_N`](#cosmolike_interfaceinit_data_mx2pt_n) does. The comment adds that the masked covariance keeps its diagonal so that it stays invertible, while the inverse zeroes it. [`get_chi2`](generic_interface.cpp.md#cosmolike_interfaceipget_chi2) (source file) squeezes the theory vector and contracts it with the squeezed inverse covariance, $`\chi^2=(d-t)^\mathsf{T}C^{-1}(d-t)`$ over the unmasked entries.

### cosmolike_interface::IP::get_mask

Entry `ci` of the mask, 0 or 1; stops the program on an index out of range. (The test is `ci > n` rather than `ci >= n`, so index `n` passes; the callers loop over valid ranges, so it is not reached today.) The other indexed getters (`get_dv_masked`, `get_inv_cov_masked`, `get_index_sqzd`, and the squeezed ones) do the same for their arrays; `get_inv_cov_masked_sqzd` reports its errors under the name `IP::get_dv_masked_sqzd`.

### cosmolike_interface::IP::get_mask (2)

The whole mask, as a copy; the other unindexed getters (`get_dv_masked (2)`, `get_cov_masked`, `get_inv_cov_masked (2)`, and the squeezed ones) also return copies, so each call copies a matrix of up to `like.Ndata` squared entries.

### cosmolike_interface::IPCMB

The front end of the global `cmb` (`CMBparams`, [cosmolike/structs.h](structs.h.md)): `get_instance` points `params_` at `&cmb`, so its setters write the structure that the CMB-lensing kernels of [cosmolike/cosmo2D.c](cosmo2D.c.md) read. It holds the beam of the $`\kappa`$ map (`cmb.fwhm`, radians), the multipole range of the real-space crosses (`cmb.lk_wxk`), the HEALPix pixel window, and the auto spectrum's representation: either band powers, with `cmb.nbp_kk` bands over `cmb.lbp_kk`, the binning matrix, the theory offset, and the factor `cmb.alpha_Hartlap_cov_kkkk` that [`IP::set_inv_cov`](generic_interface.cpp.md#cosmolike_interfaceipset_inv_cov) applies to the kkkk covariance block; or $`C^{\kappa\kappa}`$ at the $`\ell`$ centers. `update_cache` writes `cmb.random`. The comment warns that several functions here name a local `IPCMB& cmb`, which hides the global `cmb` inside them.

### cosmolike_interface::IPCMB::get_kk_binning_matrix

$`B_{ij}`$ = `cmb.binning_matrix_kk[ci][cj]`, after checking that the matrix was read and the indices are in range (with the same `ci > n` test as `IP::get_mask`).

### cosmolike_interface::PointMass

Holds the point-mass amplitudes $`B_i`$, one per lens bin, set from Python at every sampled point (`set_point_mass` in [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md)); `get_pm`, in the source file, evaluates $`\gamma_{t,\mathrm{PM}}`$ (equation above). The comment explains the term: Mass near the lens that the model does not follow acts on $`\gamma_t`$ like an extra point mass at the lens center, a $`1/\theta^2`$ template, and sampling $`B_i`$ marginalizes over it.

### cosmolike_interface::BaryonScenario

The list of hydrodynamical scenarios (an index-to-name map, filled by `set_scenarios` in the source file from a string of names, with or without the file of all simulations) and the baryonic principal components (`set_pcs`, from Python's `set_baryon_pcs`, which loads them from a file). Its getters stop the program when the item was not set; `get_scenario` uses `std::map::at`, which throws for a missing index. Its flags (`is_allsims_file_set_`, `is_pcs_set_`, `is_scenarios_set_`, `nscenarios_`, [line 603](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L603)) have no initializers and start false because the singleton is a static object, which is zero-initialized; `= false` and `= 0`, as in `IP` and `IPCMB`, would make that explicit.

### cosmolike_interface::almost_equal

Floating-point equality to `ulp` units in the last place (default 100), from the cppreference example: $`|x-y| \le \epsilon\,|x+y|\,\mathrm{ulp}`$, or $`|x-y|`$ below the smallest normal number. Used once, in `set_nuisance_nonlinear_bias`, to test $`b_2 = 0`$.

### cosmolike_interface::compute_data_vector_Mx2pt_N_sizes

The length of each probe block (table above). Sizes count every block whether or not the probe is enabled. For `M = 6`, the kk block has `nbp_kk` rows in the band-power mode and `like.Ncl` otherwise.

### cosmolike_interface::init_data_Mx2pt_N

The one-call setup of the measurement side: adds the block sizes into `like.Ndata`, then calls `IP::set_mask`, `IP::set_data`, and `IP::set_inv_cov` with the three file names (Known limitations, 2).

### cosmolike_interface::compute_data_vector_Mx2pt_N_starts

The offset of each block in the stored vector: `ord(i)` is the slot of block `i`, and the start is the summed sizes of the blocks in earlier slots. Right only for an `ord` that is its own inverse, as its comment states (Known limitations, 3); every project passes the identity.

### cosmolike_interface::add_calib_and_set_mask_X_N

Applies, to one block of a theory vector, the shear calibration and (real-space gs with `P = 1`) the point mass, and sets masked entries to 0 (equations above). The gg, gk, and kk blocks are only masked. A block whose probe is off is left untouched. Its log messages carry the name of the whole-vector wrapper.

### cosmolike_interface::compute_add_calib_and_set_mask_Mx2pt_N

Runs `add_calib_and_set_mask_X_N` on every block of a vector passed in and returns the modified copy. The emulator path uses it: The emulator predicts the uncalibrated vector, and this adds the fast nuisance terms (`P = 0` drops the point mass).

### cosmolike_interface::compute_X_N_masked

Fills one block of the theory vector, at the entries with mask 1 only, from its engine (the real-space correlation functions, or the Fourier-space $`C_\ell`$ batches, Limber or not by `like.adopt_limber`), then calls `add_calib_and_set_mask_X_N`. Fourier gk and ks have no engine (question 2); Fourier ss skips $`\ell \ge`$ `like.lmax_shear` (Known limitations, 1); kk builds the band powers (equation above). The real-space gk and ks loops keep a dead `else` branch that would report "not implemented".

### cosmolike_interface::compute_Mx2pt_N_masked

The theory vector for the likelihood: a zero vector of length `like.Ndata`, filled block by block by `compute_X_N_masked`; it matches the masked data vector entry by entry.

### cosmolike_interface::compute_baryon_pcas_Mx2pt_N

The baryonic principal components. With $`C = LL^\mathsf{T}`$ the Cholesky factorization of the squeezed covariance, $`t_\mathrm{DM}`$ the theory without baryons, and $`t_s`$ the theory with scenario $`s`$:

```math
D=\left[t_1-t_\mathrm{DM},\,\dots,\,t_{n}-t_\mathrm{DM}\right],\qquad L^{-1}D=U\Sigma V^\mathsf{T},\qquad \mathrm{PC}=L\,U,
```

and column $`i`$ of the result is $`\mathrm{PC}_i`$ expanded to the full layout. Whitening by $`L^{-1}`$ orders the modes by their effect on $`\chi^2`$ rather than by amplitude. The likelihood then adds $`\sum_i Q_i\,\mathrm{PC}_i`$ to the theory ([`compute_add_baryons_pcs`](generic_interface.cpp.md#cosmolike_interfacecompute_add_baryons_pcs)). Each theory evaluation draws a new `cosmology.random`, so the cached tables are rebuilt for every scenario; the function ends with the baryons reset (question 3).

### cosmolike_interface::IP::set_mask

Reads column 1 of the mask file (it must have `like.Ndata` rows and only 0s and 1s, after adding $`10^{-13}`$ before the conversion to integers), zeroes the blocks of disabled probes, counts the 1s into `ndata_sqzd_` (it stops on none), and builds `index_sqzd_`.
