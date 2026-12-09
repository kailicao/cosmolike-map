## Explanation

**Purpose.** This file is the C++ layer between Python and CosmoLike's C core, the namespace `cosmolike_interface`. Its functions do no physics of their own beyond a few small formulas: They take what the likelihood sends (yaml options, file names, NumPy arrays of $`P(k,z)`$, $`\chi(z)`$, $`G(z)`$, nuisance parameters), check them, write them into the global structures of [cosmolike/structs.h](structs.h.md), and redraw the cache keys that tell the core's tables to rebuild. It also defines the members of the singleton classes declared in [cosmolike/generic_interface.hpp](generic_interface.hpp.md): `IP` (the mask, the data vector, the inverse covariance, and $`\chi^2`$), `IPCMB` (the CMB-lensing settings), `PointMass`, and `BaryonScenario`. The templates that assemble the data vector (`init_data_Mx2pt_N`, `compute_Mx2pt_N_masked`, …) are in the header, not here.

**How it fits.**
- **Who calls it:** each project's pybind11 module, which binds most of these functions under Python names; for the Roman real-space project, [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md) (its page lists every binding and the Python name of each). The likelihood base class [roman_real/likelihood/_cosmolike_prototype_base.py](../roman_real/likelihood/_cosmolike_prototype_base.py.md) calls them: the `init_*` functions once, in `initialize`, and the `set_*` functions at every sampled point. Inside the core, the templates of [cosmolike/generic_interface.hpp](generic_interface.hpp.md) call `IP`'s members, [`compute_binning_real_space`](#cosmolike_interfacecompute_binning_real_space), [`compute_add_baryons_pcs`](#cosmolike_interfacecompute_add_baryons_pcs), and `BaryonScenario::set_scenarios`; [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md) reuses the `IP` squeeze functions, `compute_binning_real_space`, and the galaxy setters.
- **Inputs:** the arguments, and text files read by [`read_table`](#cosmolike_interfaceread_table): the lens and source $`n(z)`$ files, the data vector, the covariance, and for CMB lensing the HealPix window, the band-power binning matrix, and the theory offsets. The mask file is read by `IP::set_mask` in the header.
- **What it calls:** the `reset_*_struct` functions of [cosmolike/structs.c](structs.c.md); the switches `set_include_HOD_GX` and `set_include_halo_IA` of [cosmolike/cosmo2D.c](cosmo2D.c.md); `init_baryons` and `init_baryons_from_hdf5_file` of [cosmolike/baryons.c](baryons.c.md); `sigma2_field`, `chi`, `set_chi_bucket_index` of [cosmolike/cosmo3D.c](cosmo3D.c.md); `detect_uniform_segments`, `malloc2d`, and `fdiff` of [cosmolike/basics.c](basics.c.md) and [cosmolike/basics.h](basics.h.md); the pair maps (`test_zoverlap`, `ZL`, `ZS`, `N_ggl`), `nz_lens_photoz`, `nz_source_photoz`, `zmean`, `zmean_all`, `zmean_source`, and `g_tomo` of [cosmolike/redshift_spline.c](redshift_spline.c.md); and `PkRatio_baryons`.
- **Output:** the global structures `like`, `cosmology`, `tomo`, `redshift`, `survey`, `pdeltaparams`, `nuisance`, `cmb`, `Ntable`, `FPTbias`, and `FPTIA`; the singletons' members; and, to Python, $`\chi^2`$, $`\sigma^2(M,a)`$, and the $`n(z)`$ tables.

**The order of the calls.** [`initial_setup`](#cosmolike_interfaceinitial_setup) first: It resets seven of the global structures (below) and sets the defaults `like.adopt_limber[LIMBER_GG] = 0` (non-Limber clustering), `like.adopt_limber[LIMBER_GS] = 1` (Limber galaxy–galaxy lensing), and `pdeltaparams.runmode = "Halofit"`. Then the options in any order, except that the binning, the probes, and the $`n(z)`$ must come before the data files, whose sizes depend on them: The code's own comment above `initial_setup` maps each yaml option to its `init_*` function, its field, and its reader. At each sampled point: `set_cosmological_parameters`, `set_linear_power_spectrum`, `set_linear_power_spectrum_cb` (or `clear_linear_power_spectrum_cb`), `set_non_linear_power_spectrum`, `set_growth`, `set_distances`, the nuisance setters, then the header's data-vector template and [`IP::get_chi2`](#cosmolike_interfaceipget_chi2).

**Cache keys.** The core's tables are rebuilt lazily when a key they remember differs from the current one (the pattern is described on [cosmolike/structs.h](structs.h.md)). Every setter compares the new values with the stored ones by `fdiff` and draws a new key (`RandomNumber::get`) only when one changed:

| Key | Redrawn by |
| --- | --- |
| `Ntable.random` | the `init_ntable_*` functions, `init_accuracy_boost`, `init_fpt_internal_boost`, `init_nonlimber_accuracy_boost`, `init_photoz_histogram_akima`, `init_photoz_conventions`, and `init_binning_real_space` when the binning changed |
| `cosmology.random` | `set_cosmological_parameters`, `set_distances`, `set_growth`, the three power-spectrum setters, `clear_linear_power_spectrum_cb` |
| `nuisance.random_photoz_shear`, `nuisance.random_photoz_clustering` | the photo-z setters |
| `nuisance.random_galaxy_bias` | the bias setters, `set_bias_PS`, a flip of `init_include_HOD_GX` |
| `nuisance.random_ia` | `set_nuisance_IA`, `set_IA_PS`, a flip of `init_include_halo_IA` |
| `redshift.random_shear`, `redshift.random_clustering` | `set_source_sample`, `set_lens_sample` |
| `tomo.random_ggl` | `init_ggl_exclude`, `init_ntomo_powerspectra` |
| `cmb.random` (through `IPCMB::update_cache`) | `init_cmb_cross_correlation`, `init_cmb_auto_bandpower` |

Loading a baryonic scenario ([`init_baryons_contamination`](#cosmolike_interfaceinit_baryons_contamination)) redraws no key: Tables cached before it stay in use unless the caller redraws `cosmology.random`, as the header's `compute_baryon_pcas_Mx2pt_N` does around each scenario ([cosmolike/baryons.c](baryons.c.md), Tests to run, 1).

Three settings have no key and need none: The shear calibration $`m^i`$ is applied when the data vector is assembled, the Fourier bands `like.ell` are passed to the $`C_\ell`$ functions at every call, and the Limber switches are read by their consumers directly. The file-level constant `force_cache_update_test` (0) would force every update when set to 1, for tests. A comment block before nearly every function gives its stages, validation, and cache invalidation; the notes below add what those comments leave out.

**The tables from Python.** The cosmology arrives as tables on grids chosen by the likelihood:
- $`\ln P_\mathrm{lin}`$, $`\ln P_\mathrm{cb}`$, and $`\ln P_\mathrm{NL}`$ on a $`(\log_{10}k, z)`$ grid, flattened with `io_lnP(i*nz + j)` $`=\ln P(k_i,z_j)`$, $`k`$ in $`h/\mathrm{Mpc}`$ and $`P`$ in $`(\mathrm{Mpc}/h)^3`$. The $`\log_{10}k`$ axis must be uniform; the $`z`$ axis may be uniform in pieces (`detect_uniform_segments`), so that the readers of [cosmolike/cosmo3D.c](cosmo3D.c.md) index it directly instead of searching.
- $`\chi(z)`$ in $`\mathrm{Mpc}/h`$ (the readers return it in units of $`c/H_0`$) and $`G(z)`$, with $`D = G\,a`$. This file does not choose the wavenumber at which $`G`$ is sampled: The Roman likelihood takes it at `growth_k`, $`0.05/\mathrm{Mpc}`$ by default ([roman_real/likelihood/_cosmolike_prototype_base.py](../roman_real/likelihood/_cosmolike_prototype_base.py.md), [lines 698–706](https://github.com/CosmoLike/cocoa_roman_real/blob/0559522/likelihood/_cosmolike_prototype_base.py#L698-L706), whose comment gives the reason), and the comment of `set_growth` measures its growth rate against CAMB at the same $`k`$ ([line 2713](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L2713)). The developers' working notes, `SKILL.md` ([lines 38–44](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/.claude/skills/cosmolike-dev/SKILL.md#L38-L44)), still speak of a sampling $`k`$ of $`5\times10^{-4}/\mathrm{Mpc}`$ (Tests to run, 5).
- The growth rate is computed here, once per growth table, as row 2 of `cosmology.G`. With $`a = 1/(1+z)`$,
```math
f(z) = \frac{d\ln D}{d\ln a} = 1 - (1+z)\,\frac{1}{G}\frac{dG}{dz},
```
with $`dG/dz`$ at node $`z_i`$ from the derivative of the Lagrange polynomial through five neighboring nodes (a window slid inward at the two ends of the table):
```math
\frac{dG}{dz}\Big|_{z_i} = \sum_{n} G_n \sum_{s\ne n}\frac{1}{z_n - z_s}\prod_{o\ne n,s}\frac{z_i - z_o}{z_n - z_o}.
```
The comment explains the choice (fourth order, also across a change of spacing) and gives its measured error; the developers' working notes, `references/fable_review_growth_factor.md`, "2. Code audit", follow the growth table from the likelihood through [`set_growth`](#cosmolike_interfaceset_growth) to every reader of $`D`$ and $`f`$.
- The Python FAST-PT tables ([`set_IA_PS`](#cosmolike_interfaceset_ia_ps), [`set_bias_PS`](#cosmolike_interfaceset_bias_ps)) are converted from $`h/\mathrm{Mpc}`$ and $`(\mathrm{Mpc}/h)^3`$ to the code's units, $`k\to k\,c/H_0`$ and $`P\to P/(c/H_0)^3`$, with $`c/H_0`$ = `cosmology.coverH0`.

**The binning.** Real space ([`init_binning_real_space`](#cosmolike_interfaceinit_binning_real_space)): `Ntable.Ntheta` bins uniform in $`\ln\theta`$ between `Ntable.vt[RANGE_MIN]` and `Ntable.vt[RANGE_MAX]`, given in arcminutes and stored in radians ($`1' = 2.909\times10^{-4}`$ rad). Their area-weighted centers ([`compute_binning_real_space`](#cosmolike_interfacecompute_binning_real_space)) are
```math
\bar\theta_i = \frac{\int_{\theta_i}^{\theta_{i+1}}\theta^2\,d\theta}{\int_{\theta_i}^{\theta_{i+1}}\theta\,d\theta} = \frac23\,\frac{\theta_{i+1}^3-\theta_i^3}{\theta_{i+1}^2-\theta_i^2}.
```
Fourier space ([`init_binning_fourier`](#cosmolike_interfaceinit_binning_fourier)): `like.Ncl` bands with log-spaced centers $`\ell_i = \exp[\ln\ell_\mathrm{min} + (i+\frac12)\,\Delta]`$, $`\Delta = \ln(\ell_\mathrm{max}/\ell_\mathrm{min})/N_\mathrm{cl}`$.

**The likelihood** ([`IP::set_inv_cov`](#cosmolike_interfaceipset_inv_cov), [`IP::get_chi2`](#cosmolike_interfaceipget_chi2)). The covariance file is a list of entries $`(i, j, C_{ij})`$ (3 columns), $`(i, j, C^\mathrm{G}_{ij}, C^\mathrm{NG}_{ij})`$ summed (4 columns), or CosmoCov's 10 columns, columns 8 and 9 summed. Off-diagonal entries at a masked index are set to 0, which makes the masked rows independent of the rest; the matrix is inverted through its correlation matrix,
```math
R_{ij} = \frac{C_{ij}}{\sigma_i\sigma_j},\qquad \left(C^{-1}\right)_{ij} = \frac{\left(R^{-1}\right)_{ij}}{\sigma_i\sigma_j},\qquad \sigma_i = \sqrt{C_{ii}},
```
after checking that every variance and every eigenvalue of $`R`$ is positive, and the inverse is accepted only if $`\max|R R^{-1} - I| \lt{} 10^{-8}`$ (the comment gives the measured failure of inverting $`C`$ directly). The masked rows and columns of $`C^{-1}`$ are then zeroed, and both matrices are "squeezed" to the unmasked entries. With $`d`$ the data and $`t`$ the theory, both squeezed,
```math
\chi^2 = (t-d)^\mathsf{T}\,C^{-1}\,(t-d),
```
the quadratic form of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K)), Eq. 20. For CMB-lensing band powers, the trailing $`N_{\kappa\kappa}`$ rows and columns of $`C`$ are first divided by the Hartlap factor $`\alpha = (N_\mathrm{sim} - N_\mathrm{data} - 2)/(N_\mathrm{sim} - 1)`$ that the caller passes (Hartlap et al. [2007](https://ui.adsabs.harvard.edu/abs/2007A%26A...464..399H), as the comment names it), so that the $`\kappa\kappa`$ block of $`C^{-1}`$ is multiplied by $`\alpha`$ when it has no cross-covariance with the other probes.

**Small formulas.**
- The tidal bias follows the coevolution relation $`b_{s^2} = -\frac47\,(b_1 - 1)`$, set to 0 when $`b_2 = 0`$ ([`set_nuisance_nonlinear_bias`](#cosmolike_interfaceset_nuisance_nonlinear_bias)); it is never sampled.
- The point-mass term of $`\gamma_t`$ ([`PointMass::get_pm`](#cosmolike_interfacepointmassget_pm)), with $`a_l = 1/(1+\bar z^i)`$ at the lens bin's fiducial mean and $`\chi_l = \chi(a_l)`$:
```math
\gamma_t^{\mathrm{PM},ij}(\theta) = 4\pi\,\frac{G}{c^2}\,B^i\,10^{13}\,\frac{g^j(a_l)}{\theta^2\,\chi_l\,a_l^3},
```
with $`B^i`$ the sampled amplitude in units of $`10^{13}\,M_\odot/h`$, $`g^j`$ the lens efficiency `g_tomo` of source bin $`j`$ ([cosmolike/redshift_spline.c](redshift_spline.c.md)), and $`G/c^2 = 1.6\times10^{-23}`$ in units of $`c/H_0`$ per $`M_\odot/h`$; the comment says the $`a_l^3`$ follows the DES Y3 convention (question 2).
- The baryonic principal components ([`compute_add_baryons_pcs`](#cosmolike_interfacecompute_add_baryons_pcs)): $`t_j \to t_j + \sum_k Q_k\,\mathrm{PC}_{jk}`$ on the unmasked rows.

**Accuracy.** [`init_accuracy_boost`](#cosmolike_interfaceinit_accuracy_boost) is the one call that scales every grid of `Ntable` by a boost $`b`$, always from the values it found at its first call, so that calls do not compound; its comment lists the fields, and the developers' working notes require every new grid to be added to it (`SKILL.md`, "Accuracy knobs"). Most grids become $`\lceil N_0\,b\rceil`$; `Ntable.N_a` instead is refined with nested nodes, $`N_a - 1 = (N_{a,0} - 1)\,m`$ with $`m = 2^{\lceil\log_2 b\rceil}\le16`$ for $`b \gt{} 1`$, because the comment found that re-phased nodes made $`\chi^2`$ jump between boosts. The dedicated setters (`init_ntable_ell_internal`, `init_ntable_dcx_dlnk_nlnk_internal`, `init_ntable_nm_internal`, `init_fpt_internal_boost`) override single grids; the non-Limber $`\chi`$ grid has its own factor, $`N_\chi = \lceil N_{\chi,0}\,b\,b_\mathrm{NL}\rceil`$ ([`init_nonlimber_accuracy_boost`](#cosmolike_interfaceinit_nonlimber_accuracy_boost)).

**The $`n(z)`$.** [`set_lens_sample`](#cosmolike_interfaceset_lens_sample) and [`set_source_sample`](#cosmolike_interfaceset_source_sample) store each file's table transposed, one row per bin and the $`z`$ column last, find each bin's support (where $`n^i(z)`$ exceeds $`0.999\times10^{-8}`$ of its maximum), and for the lenses store the fiducial means $`\bar z^i`$ with no photo-z shift or stretch. A change of the reconstruction (`init_photoz_histogram_akima`; `cosmolike/README.md`, [lines 134–149](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L134-L149)) or of the file conventions (`init_photoz_conventions`) reloads the stored tables at once ([`reload_loaded_redshift_samples`](#cosmolike_interfacereload_loaded_redshift_samples)), because the supports and means depend on them.

**Design.** Every error stops the process: `spdlog::critical`, then `exit(1)`, also when called from Python: the uniform error style that commit 2c82961 (Oct 8, 2026) extended to the covariance layer, whose message states this consequence. The singletons hold state that the global structures do not (`IP`, `IPCMB`, `PointMass`, `BaryonScenario`), and several functions keep file-level statics (the baselines of `init_accuracy_boost`, `nl_nchi_base`, the reconstruction settings last seen by the $`n(z)`$ setters) that [`initial_setup`](#cosmolike_interfaceinitial_setup) does not reset (Tests to run, 2). Threading: BLAS is made single-threaded ([`set_blas_single_threaded`](#cosmolike_interfaceset_blas_single_threaded), plus the header's `ScopedSerialAlgebra` around the inversion), because, per the comment, threaded OpenBLAS has produced wrong inverses; tables read inside OpenMP loops are warmed here, single-threaded (the pair maps, the $`n(z)`$ interpolants), as the core's README asks of shared readers, which "must be prepared before parallel work that relies on them" (`cosmolike/README.md`, [lines 484–487](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L484-L487)). A block comment keeps an old point-mass marginalization, `ima::RealData::set_PMmarg` ([lines 4808–4927](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L4808-L4927)), out of the build; it names a namespace and fields that no longer exist.

**Not called in the two checkouts:** [`get_baryon_power_spectrum_ratio`](#cosmolike_interfaceget_baryon_power_spectrum_ratio), [`compute_pm`](#cosmolike_interfacecompute_pm), and [`set_nuisance_clustering_photoz_stretch`](#cosmolike_interfaceset_nuisance_clustering_photoz_stretch) have no caller and no binding in the Roman module; the Fourier-space and CMB functions (`init_binning_fourier`, `init_cmb_cross_correlation`, `init_cmb_auto_bandpower`, and the `IPCMB` members) serve other projects; the two-argument `init_IA` and the three-argument `set_nuisance_bias` are the C++ aliases of `init_IA_fastpt` and `set_nuisance_bias_fastpt`, which the Roman module binds under those Python names.

## Questions for the experts

1. **The tidal bias.** `set_nuisance_nonlinear_bias` always derives $`b_{s^2} = -\frac47(b_1-1)`$ (and 0 when $`b_2 = 0`$); no setter lets $`b_{s^2}`$ be sampled. Which paper is the relation taken from, and should a run with $`b_2 = 0`$ but nonzero $`b_1 - 1`$ really have no tidal term? **Our partial reading (Nov 6, 2026, from the papers and code):** The relation is the local-Lagrangian (coevolution) value $`b_{s^2} = -\frac47(b_1-1)`$ (Saito et al. [2014](https://ui.adsabs.harvard.edu/abs/2014PhRvD..90l3522S), arXiv:1405.1447, Eq. 39, which the code cites; Baldauf et al. [2012](https://ui.adsabs.harvard.edu/abs/2012PhRvD..86h3540B), arXiv:1201.4827, finds the Lagrangian picture the better description of the tidal bias). It does not depend on $`b_2`$, so $`b_{s^2} = 0`$ when $`b_2 = 0`$ is the code's own switch, apparently for linear bias only. A run shows what the rule costs: see test 6.
2. **The point-mass amplitude.** `PointMass::get_pm` divides by $`\chi_l\,a_l^3`$, "the DES y3_production convention" per the comment, and uses $`G/c^2 = 1.6\times10^{-23}`$ (the comment's own value, $`4.79\times10^{-20}/2997.92`$, is $`1.598\times10^{-23}`$). Which definition of $`B^i`$ do the priors on the point-mass parameters assume? **Our reading (Nov 6, 2026, from the papers and code):** MacCrann et al. add $`B/R^2`$ to $`\Delta\Sigma`$, with $`B = \delta M/\pi`$, which gives $`\gamma_t \supset B_i\beta_{ij}/\theta^2`$ with $`\Sigma^{-1}_\mathrm{crit}`$ carrying the factor $`(1+z_l)`$ (MacCrann et al. [2020](https://ui.adsabs.harvard.edu/abs/2020MNRAS.491.5498M), arXiv:1903.07101, Eqs. 5, 7–8, and 24–25); with $`D_A = a\chi`$ and a narrow lens bin this is the code's form, $`a^3`$ included. The priors therefore refer to $`B_i = \delta M/\pi`$ in units of $`10^{13}\,M_\odot/h`$, and the rounded $`G/c^2`$ (0.1%) changes only the meaning of $`B_i`$, not the fit.
3. **A boost of zero or less.** [`init_accuracy_boost`](#cosmolike_interfaceinit_accuracy_boost) ([line 1169](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L1169)) multiplies each table size by the boost and takes the ceiling (for a boost of 1 or less), with no check of its sign, so a boost of 0 sets `Ntable.N_a`, `Ntable.N_ell`, and the other sizes to 0. Is a boost of zero or less meant to be refused with a message, as other setters refuse their inputs? Not run with the C; pycosmolike's translation, which follows the function line by line, stops at setup with an index error.

## Tests to run

1. **Row order of the data file** (`IP::set_data`). Compare column 0 of the Roman data file with the row index; if every row matches, reading by position is safe, and a shuffled copy of the file should then change $`\chi^2`$, showing what a check of column 0 would catch. **Run (Nov 20, 2026):** Column 0 equals the row index on every row of DC1's data file and of the Roman project's example (`data/example1.modelvector`), 2,115 rows each; swapping rows 0 and 1 of DC1's vector, the first two $`\xi_+`$ rows, both kept by the mask, changes $`\chi^2`$ by 0.38 under DC1's covariance. **Run (Dec 3, 2026):** The mask's column 0 equals the row index too, so reading by position is safe for this file. With two rows swapped, $`\Delta\chi^2`$ under DC1's covariance is 11 for two other neighboring $`\xi_+`$ rows (100 and 101), 196 for a $`\xi_+`$ and a $`\xi_-`$ row, and $`2\times10^5`$ for a $`\gamma_t`$ and a $`w(\theta)`$ row.
2. **Statics that outlive `initial_setup`** (`init_accuracy_boost`, the non-Limber grid). Build two models with different boosts in one process, then the second alone in a fresh process; the data vectors should agree to machine precision. Repeat with a grid disabled by 0 and a dedicated setter called between two boost calls. **Run (Nov 20, 2026), with the translation, DC1's real-space vector:** A coarse $`\ell`$ grid disabled by 0 ([`init_ntable_ell_internal`](#cosmolike_interfaceinit_ntable_ell_internal)) between two boost calls is restored to 192 nodes by the second call, which gives the default model bit for bit ($`\Delta\chi^2 = 9\times10^{-6}`$ under DC1's covariance from the model with the exact grid). Set to 100 after `initial_setup` but before the first boost call, the grid stays the baseline of the next model built in the process, which calls no setter: Its vector equals that of a fresh model with the grid at 100, $`\Delta\chi^2 = 2.2\times10^{-5}`$ from a fresh default model. **Run (Dec 3, 2026):** Two models with different accuracy boosts, built one after the other in one process, each setup starting with `initial_setup`: The second's vector equals that of the same boost alone in a fresh process, byte for byte, in the C (boost 1 then 2, and 2 then 1) and in the translation (1 then 1.5, and 1.5 then 1), while the two models differ from each other by $`3\times10^{-5}`$ (the C) and $`2.6\times10^{-5}`$ (the translation) of the vector's largest value.
3. **The steps of the boost** (`init_accuracy_boost`). Compute the Roman data vector at $`b = 1`$, $`1.1`$, $`1.5`$, $`2`$, $`4`$, and $`16`$, and see whether the jumps of `Ntable.N_a` (doubling as soon as $`b \gt{} 1`$) and of `Ntable.FPTboost` ($`\lfloor b - 1\rfloor`$) change $`\chi^2`$ by more than 0.1 at the fiducial cosmology. **Run (Dec 3, 2026), with the C, each boost in a fresh process:** Against boost 1, $`\Delta\chi^2`$ under DC1's covariance is $`1.0\times10^{-3}`$ at 1.1 (where `Ntable.N_a` goes from 256 to 511), $`1.6\times10^{-3}`$ at 1.5, $`2.1\times10^{-3}`$ at 2 (where `Ntable.FPTboost` becomes 1), $`3.3\times10^{-3}`$ at 4, and $`3.8\times10^{-3}`$ at 16, mostly from $`\gamma_t`$ and $`w(\theta)`$; no step comes near 0.1. `Ntable.FPTboost` does not enter this vector, which calls no FAST-PT code (NLA intrinsic alignments and $`b_2 = 0`$). The translation agrees with the C to $`\Delta\chi^2 = 7\times10^{-10}`$ at boosts 1, 1.1, 1.5, 2, and 4, and so does its vector at 16 from a run of Nov 20, 2026; on Dec 8, 2026, the package's vector at boost 2 differed from the C's as at boost 1 (by at most $`2.6\times10^{-10}`$ of the largest entry; pycosmolike's `docs/checks/real-space.md`, on its `main` branch).
4. **Lenses and sources treated differently** (`set_lens_sample`, `set_source_sample`). Load a lens $`n(z)`$ whose first node is below $`10^{-5}`$, and one on a nonuniform grid; check whether the lens path gives finite, correctly normalized kernels without the source path's floor and range check. **Run (Nov 20, 2026), with the translation:** A table made from DC1's with $`\Delta z = 0.01`$ below $`z = 1`$ and 0.03 above is loaded with no message and read as uniform on both paths, so the lens bins' mean redshifts come out as 0.63 to 3.15 (bins 1 to 8), against the file's 0.31 to 2.73; for DC1's own uniform table the two agree to $`4\times10^{-4}`$. **Run (Dec 3, 2026), with the translation:** For DC1's table with a positive $`n(z)`$ at its first node, $`z = 0`$, and for the table with every other row dropped above $`z = 2`$, neither setter stops, and the lens and source paths give the same kernels: finite, each bin integrating to 1 within $`7\times10^{-4}`$ (bin 8, the last, counted from 1, on both paths). The lens support of the first bin starts at 0 and the source support at $`1.001\times10^{-5}`$. On the nonuniform grid, both paths end the range one mean spacing (0.0133) beyond the last node.
5. **The growth table's wavenumber** (`growth_k`). Compute the Roman data vector with $`G(z)`$ sampled at $`0.05/\mathrm{Mpc}`$ and at $`5\times10^{-4}/\mathrm{Mpc}`$, at $`w = -1`$ and $`w = -0.9`$, with massive neutrinos; a change of $`\chi^2`$ above 0.1 would make the choice matter. **Run (Dec 3, 2026), with the C:** $`\Delta\chi^2`$ is $`1.0\times10^{-3}`$ for $`w = -1`$ and 0.038 for $`w = -0.9`$, below 0.1 (the translation, on Nov 20, 2026, gave the same two figures, and $`3.0\times10^{-3}`$ at $`w = -1`$ with $`\sum m_\nu = 0.3\,\mathrm{eV}`$ in place of DC1's 0.06); see [cosmolike/cosmo3D.c](cosmo3D.c.md), test 7, for the growth itself and the relative changes.
6. **The tidal bias switched off with $`b_2`$** (`set_nuisance_nonlinear_bias`). For a bin with $`b_1 = 2`$ and $`b_2 = 0`$, compare $`\gamma_t`$ and $`w`$ with $`b_{s^2} = 0`$ and with $`b_{s^2} = -\frac47`$; a difference below a tenth of the error bars over the scales kept means the switch does not matter. **Run (Nov 20, 2026), with the translation:** With lens bin 6 at $`b_1 = 2`$ and $`b_2 = 0`$, and the other bins given $`b_2`$ from $`b_1`$ by the fit of Lazeyras et al. (2016) that [cosmolike/bias.c](bias.c.md) offers, so that the one-loop terms run, $`b_{s^2} = -\frac47`$ in place of 0 in bin 6 shifts that bin's $`w`$ by up to 0.52 of an error bar and its $`\gamma_t`$ by up to 0.41 ($`\Delta\chi^2 = 8.7`$ under DC1's covariance); no other bin changes. **Run (Dec 3, 2026), with the translation:** In DC1, $`b_2 = 0`$ in every bin, so the one-loop terms do not run and $`b_{s^2}`$ does not enter. With $`b_2 = 0.1`$ in lens bin 8 and 0 in bins 1 to 7 ($`b_1`$ from 1.18 to 2.52), setting $`b_{s^2} = -\frac47(b_1-1)`$ in bins 1 to 7 in place of 0 changes the vector by $`\Delta\chi^2 = 76`$ under DC1's covariance ($`w(\theta)`$ alone 65, up to 0.68 of an error bar; $`\gamma_t`$ alone 1.3, up to 0.58). So the switch matters whenever another bin has $`b_2 \ne 0`$.
7. **The Hartlap factor on the $`\kappa\kappa`$ block only** (`IP::set_inv_cov`). Build the 6x2pt covariance with and without the cross-blocks between $`\kappa\kappa`$ and the other probes, apply the code's block rescaling to both, and compare the parameter errors with each other and with those from rescaling the whole inverse; differences below 5% of the errors mean the approximation is acceptable. Hartlap et al. treat only the whole matrix (Hartlap et al. 2007, arXiv:astro-ph/0608064).

## Bugs, by priority

1. **(b)** **Suspected.** [`set_lens_sample`](#cosmolike_interfaceset_lens_sample), [lines 3914–3935](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L3914-L3935), and [`set_source_sample`](#cosmolike_interfaceset_source_sample), [lines 4117–4137](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L4117-L4137), with [`reload_loaded_redshift_samples`](#cosmolike_interfacereload_loaded_redshift_samples), [lines 706–738](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L706-L738): The stored table has one row per bin of the sample that was loaded, but the comparison takes the $`z`$ row as `table[Ntomo]` with the current `redshift.*_nbin`. When `set_*_sample_size` raises the bin count and the new file has as many redshift rows as the old one, `table[Ntomo]` lies past the row pointers (in the allocator's padding or the data), and the comparison or the reload may read through an invalid pointer. Separately, neither [`read_nz_sample`](#cosmolike_interfaceread_nz_sample) nor the setters check that the file has `Ntomo + 1` columns: With fewer, `input_table(i, k+1)` is out of range (an Armadillo exception inside the setter, or an out-of-bounds read if bounds checks are compiled out). **Run (Dec 3, 2026):** After DC1's 8 bins, a 10-bin table with as many redshift rows ends the C with a segmentation fault before any spectrum is computed; the translation, which checks its indices, stops at the comparison's `table[Ntomo]`. **A possible fix:** Store the bin count with the table and rebuild when it differs; check `input_table.n_cols == Ntomo + 1` in `read_nz_sample` and in both setters.
2. **(c)** **Suspected.** [`init_binning_fourier`](#cosmolike_interfaceinit_binning_fourier), [lines 1438–1445](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L1438-L1445): Only `nells > 0` is checked. With `lmin = 0` the logarithm is $`-\infty`$, the step $`+\infty`$, and every center $`\exp(-\infty+\infty)`$ a NaN (a negative `lmin` gives NaN too); with `lmax < lmin` the bands run backwards. `like.ell` then silently holds NaNs or a reversed grid, which every Fourier-space data vector then uses. **Run (Dec 3, 2026):** On the C, in the Roman Fourier module, `init_binning` with `lmin` 0 or −1 gives 20 band centers, all NaN, with no message; with `lmax` below `lmin`, the centers run backwards (the translation stops at `lmin` ≤ 0 with a `ValueError`). **A possible fix:** Require `0 < lmin < lmax` and `lmax_shear <= lmax`.
3. **(d)** **Suspected.** [`read_table`](#cosmolike_interfaceread_table), [lines 229–262](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L229-L262): A file holding only comment lines leaves `lines` empty, and `lines[0]` is read anyway (undefined behavior instead of the "empty file" message); and a comment line indented by a space is not recognized as a comment, and fails to parse. **A possible fix:** Trim each line before the `#` test, and check `lines.empty()`.
4. **(d)** **Suspected.** [`init_ggl_exclude`](#cosmolike_interfaceinit_ggl_exclude), [lines 2156–2176](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L2156-L2176): The old list is freed and the new one allocated before the input is checked; for an empty list, `malloc(0)` may return `NULL` on some systems, which is reported as an allocation failure; the bin indices are never checked against `redshift.clustering_nbin` and `shear_nbin`; and `std::isnan` on an integer is always false. **A possible fix:** Validate first (even length, indices in range), skip the allocation for an empty list, and drop the NaN test.
5. **(d)** **Suspected.** [`set_nuisance_IA`](#cosmolike_interfaceset_nuisance_ia), lines [3753–3761](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L3753-L3761) and [3802–3812](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L3802-L3812): Under `IA_REDSHIFT_EVOLUTION` it reads `A1(1)` and `A2(1)`, but the size check only requires `redshift.shear_nbin` entries; with one source bin and one-element vectors the read is out of range. Armadillo's `()` checks its index unless `ARMA_NO_DEBUG` is defined, which neither checkout does, so the likely outcome is a thrown `std::logic_error`, not a silent read. That branch also skips the NaN test of the binned branch ([lines 3782–3798](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L3782-L3798)). **A possible fix:** Check the sizes the mode reads (2, 2, and 1 under `IA_REDSHIFT_EVOLUTION`, `shear_nbin` under `IA_REDSHIFT_BINNING`), and test for NaN in both branches.
6. **(d)** **Suspected.** [`IPCMB::set_kk_binning_mat`](#cosmolike_interfaceipcmbset_kk_binning_mat), [lines 5008–5013](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L5008-L5013), and [`IPCMB::set_kk_theory_offset`](#cosmolike_interfaceipcmbset_kk_theory_offset), [lines 5052–5054](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L5052-L5054): The files' sizes are never compared with $`N_\mathrm{bp}\times(\ell_\mathrm{max}-\ell_\mathrm{min}+1)`$ and $`N_\mathrm{bp}`$; a smaller file is read out of range, inside an OpenMP loop for the matrix. As for suspected bug 5, Armadillo's checked `()` would likely throw rather than read silently, unless the build defines `ARMA_NO_DEBUG`; inside the OpenMP loop, an uncaught exception ends the process. **A possible fix:** Compare `table.n_rows` and `table.n_cols` with the expected sizes and stop with a message.
7. **(d)** **Suspected.** Matters only if the file's disabled `ima::RealData::set_PMmarg` ([lines 4808–4927](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.cpp#L4808-L4927)) is revived: Its second positive-definiteness check loops over `eigvals` (the central block's) instead of `eigvals_corr`, and over `tomo.clustering_Nbin` entries instead of all of them, so it appears never to test the corrected inverse covariance. **A possible fix:** Test `eigvals_corr` over its full length, and port the function to `IP`'s squeezed members.

## Known limitations, documented by the developers

1. **Parse errors after the first row.** [`read_table`](#cosmolike_interfaceread_table): A parse error in any row after the first is thrown inside the OpenMP loop, where an uncaught throw ends the process, as the comment above the function states. **A possible change:** Collect the parse errors in the loop and report them after it.

### cosmolike_interface

The namespace of the file and of [cosmolike/generic_interface.hpp](generic_interface.hpp.md), [lines 42](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L42)–5296.

### cosmolike_interface::set_blas_single_threaded

Finds `openblas_set_num_threads` at run time (`dlsym`) and calls it with 1; does nothing under another BLAS. Called by `initial_setup`, before the covariance inversion, and by the Python binding `set_omp_threads`. The long comment explains why an OpenMP build of OpenBLAS can still grow its team after this call, hence the header's `ScopedSerialAlgebra` guard.

### cosmolike_interface::parse_double_or_throw

Parses one token with `strtod`: Values that underflow are accepted (as subnormal numbers or 0), overflow and text without digits throw. `nan` and `inf` pass.

### cosmolike_interface::read_table

Reads a whitespace-separated table into an Armadillo matrix: the whole file at once, lines starting with `#` dropped, the first line fixing the column count, the other lines parsed in parallel (suspected bug 3). Used for every text input of the file.

### cosmolike_interface::get_baryon_sim_name_and_tag

Normalizes a baryon-scenario label: trimmed, lowercased, the family names restored (`owls_AGN`, `BAHAMAS`, `HzAGN`, `TNG`), the old temperature suffixes turned into tags (`owls_agn_t80`, `_t85`, `_t87` become tags 1, 2, 3; `bahamas_t78`, `_t76`, `_t80` become 1, 2, 3), then split at the last `-` into name and tag (tag 1 without a dash). More than one dash stops the program; the dash count is taken before the suffixes are translated.

### cosmolike_interface::initial_setup

Resets `redshift`, `nuisance`, `cosmology`, `tomo`, `Ntable`, `like`, and `cmb` through the `reset_*_struct` functions of [cosmolike/structs.c](structs.c.md); `survey`, `limits`, `FPTbias`, `FPTIA`, and `pdeltaparams` (apart from its run mode) are left as they are, although `structs.c` has `reset_survey_struct` and `reset_pdeltaparams_struct`. `reset_cosmology_struct` drops the tables `cosmology.lnP`, `lnPL`, `chi`, and `G` without freeing them, so a second call leaks them ([cosmolike/structs.c](structs.c.md), suspected bug 1). It also turns every probe off, and sets the Limber and run-mode defaults (above). Also reads the log level from the environment (`SPDLOG_LEVEL`). The cluster flags are reset by [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md), not here.

### cosmolike_interface::init_ntable_lmax

Sets `Ntable.LMAX`, the highest $`\ell`$ of the Legendre sums of the real-space functions, and redraws `Ntable.random`.

### cosmolike_interface::init_ntable_ell_internal

Sets `Ntable.N_ell[NODES_COARSE]`: the number of $`\ell`$ nodes at which the Limber $`C^{ss}_\ell`$, $`C^{gs}_\ell`$, $`C^{g\kappa}_\ell`$, $`C^{\kappa s}_\ell`$ are computed exactly before a cubic spline in $`\ln\ell`$ fills the dense table (0 = exact everywhere; between 4 and `N_ell[NODES_DENSE]` otherwise). Clustering never uses it, because of the BAO wiggles (the comment).

### cosmolike_interface::init_ntable_dcx_dlnk_nlnk_internal

The same for the $`\ln k`$ axis of the scale-cut tables $`dC/d\ln k`$ of [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md) (`Ntable.dCX_dlnk_nlnk[NODES_COARSE]`, by default 128 of 256 nodes, with the measured error in the comment).

### cosmolike_interface::init_ntable_nm_internal

Stores `Ntable.N_M[NODES_COARSE]`, which, as its own comment says, no code reads (see [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md), Not called on the paths documented here); it still redraws `Ntable.random`.

### cosmolike_interface::init_ntable_halo_ia_lmax

Sets the highest multipole (2, 4, or 6) of the satellite-alignment profile of the halo-model intrinsic alignments in [cosmolike/halo.c](halo.c.md) (Fortuna et al. [2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.501.2983F), per the comment, use $`\ell\le6`$).

### cosmolike_interface::compute_sigma2

Returns $`\sigma^2(M,a)`$ of total matter (`field` 0) or of cold dark matter and baryons (1), for diagnostics (the Python name `sigma2`); [cosmolike/cosmo3D.c](cosmo3D.c.md) computes it.

### cosmolike_interface::reload_loaded_redshift_samples

Rebuilds the file layout (one row per redshift, $`z`$ first) from each stored $`n(z)`$ table and passes it again through `set_source_sample` and `set_lens_sample`, so that a new reconstruction or convention updates the supports and means at once. Copies the table first, because the setter frees the stored one. Skips a sample not yet loaded.

### cosmolike_interface::init_photoz_histogram_akima

Selects the $`n(z)`$ reconstruction: 0 the midpoint interpolation (the default), 1 each histogram cell split into 3, 5, or 7 constant sub-cells and then an Akima interpolant (`cosmolike/README.md`, [lines 134–149](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L134-L149)). A change redraws `Ntable.random` and reloads the loaded samples; an unchanged call returns at once.

### cosmolike_interface::init_photoz_conventions

Selects the interpolant of the midpoint path (`Ntable.photoz_interpolation_type`: 0 cubic spline, 1 linear, 2 or more Steffen) and the meaning of the file's $`z`$ column (`Ntable.photoz_zmid_convention`: 0 lower bin edges, 1 bin centers). A change reloads the samples, as above.

### cosmolike_interface::init_fpt_internal_boost

Sets `Ntable.FPT_internal_accuracy_boost`, the size of FAST-PT's internal convolution grid relative to its output grid ([cosmolike/pt_cfastpt.c](pt_cfastpt.c.md)); 1 makes them equal. Its comment calls 1.0 "the exact reference path"; the default is 0.5 (see [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md), Tests to run, 1).

### cosmolike_interface::init_nonlimber_accuracy_boost

Sets `Ntable.NL_Nchi_boost` and recomputes the non-Limber $`\chi`$ grid, $`N_\chi = \lceil 512\,b\,b_\mathrm{NL}\rceil`$, sharing its baseline and the last global boost $`b`$ with `init_accuracy_boost` through the statics `nl_nchi_base` and `nl_accuracy_boost`. The comment gives the reason: Roman's narrow lens bins (`roman_kl`) need a finer grid than the other tables, measured as $`\Delta\chi^2`$ of 8.4, 0.09, and $`10^{-5}`$ from 512 to 1024, 2048, and 4096 points.

### cosmolike_interface::init_adopt_limber_gs

Writes `like.adopt_limber[LIMBER_GS]`: 1 Limber at every $`\ell`$, 0 the non-Limber $`C^{gs}_\ell`$ below `limits.LMAX_NOLIMBER` (Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F)). No key: The consumers key on the flag (see [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md), question 2, on the documented default).

### cosmolike_interface::init_adopt_limber_gg

The same for clustering, `like.adopt_limber[LIMBER_GG]`; non-Limber (0) is the default.

### cosmolike_interface::init_include_HOD_GX

Switches the galaxy spectra of $`C^{gg}_\ell`$ and $`C^{gs}_\ell`$ to the halo model's HOD ([`set_include_HOD_GX`](cosmo2D.c.md#set_include_hod_gx)); redraws `nuisance.random_galaxy_bias` only on a change. Requires both Limber switches at 1, checked by the engines, not here.

### cosmolike_interface::init_include_halo_IA

Switches cosmic shear and galaxy–galaxy lensing to the halo-model intrinsic alignments ([`set_include_halo_IA`](cosmo2D.c.md#set_include_halo_ia)); redraws `nuisance.random_ia` only on a change.

### cosmolike_interface::init_accuracy_boost

Scales every sampling grid of `Ntable` from its first-call baseline (above; Tests to run, 2 and 3), sets `Ntable.FPTboost` $`=\lfloor b-1\rfloor`$ for $`b \gt{} 1`$ and `Ntable.high_def_integration` to `integration_accuracy`, and redraws `Ntable.random`. Slot 3 of the static `cache[]` is unused (the non-Limber grid moved to `nl_nchi_base`); a commented-out block once scaled `N_k_lin`, `N_k_nlin`, and `N_M[NODES_DENSE]` too.

### cosmolike_interface::init_baryons_contamination

Contaminates $`P(k)`$ with a baryonic scenario of the library compiled into [cosmolike/baryons.c](baryons.c.md): normalizes the label and calls [`init_baryons`](baryons.c.md#init_baryons) with `"name-tag"`. Neither overload redraws a key (above).

### cosmolike_interface::init_baryons_contamination (2)

The overload with an HDF5 library file, passed to [`init_baryons_from_hdf5_file`](baryons.c.md#init_baryons_from_hdf5_file); the one the Roman module binds.

### cosmolike_interface::init_bias

Copies the evolution-model code of each bias slot ($`b_1`$, $`b_2`$, $`b_{s^2}`$, $`b_3`$, $`b_\mathrm{mag}`$, $`b_K`$) into `like.galaxy_bias_model`, codes defined in [cosmolike/bias.h](bias.h.md); the input is a vector of doubles (see [cosmolike/bias.c](bias.c.md)).

### cosmolike_interface::init_binning_fourier

Sets `like.Ncl`, `like.lrange`, `like.lmax_shear` and allocates `like.ell` with the log-spaced band centers (above; suspected bug 2).

### cosmolike_interface::init_binning_real_space

Sets `Ntable.Ntheta` and `Ntable.vt` (arcminutes in, radians stored) and redraws `Ntable.random` only when they changed. The comment records the bug this fixed: The bin-averaged Legendre kernels are keyed on `Ntable.random`, not on the range, so a new range once returned the old values.

### cosmolike_interface::init_cmb_cross_correlation

Configures the real-space cross-correlations with CMB lensing through `IPCMB`: the beam's FWHM (arcminutes in, radians stored in `cmb.fwhm`), the multipole range `cmb.lk_wxk`, and the HealPix window; redraws `cmb.random`.

### cosmolike_interface::init_cmb_auto_bandpower

Configures the CMB-lensing band powers through `IPCMB`: their number and $`\ell`$ range, the binning matrix, the theory offsets, and the Hartlap factor applied in `IP::set_inv_cov`; redraws `cmb.random`.

### cosmolike_interface::init_cosmo_runmode

Writes `"linear"` or `"Halofit"` into `pdeltaparams.runmode`, read by [cosmolike/cosmo3D.c](cosmo3D.c.md). No key is redrawn.

### cosmolike_interface::init_IA_fastpt

Checks and stores the intrinsic-alignment choice: `nuisance.IA_MODEL` (0 NLA, 1 TATT), `nuisance.IA` (the redshift model of [cosmolike/IA.h](IA.h.md)), and `nuisance.IA_code` (0 the C FAST-PT, 1 the Python FAST-PT tables of `set_IA_PS`). No key is redrawn: A change of model between two data vectors keeps the cached spectra until another key changes. It accepts `IA_NLA_LF`, which cannot run: Nothing in the library sets that model's luminosity-function tables or parameters, and the first IA evaluation stops ([cosmolike/IA.c](IA.c.md), suspected bug 1).

### cosmolike_interface::init_IA

`init_IA_fastpt` with the C FAST-PT; the C++ alias kept for old callers.

### cosmolike_interface::init_probes

Turns on the probes of a named combination (`"xi"`, `"3x2pt"`, `"6x2pt"`, … sixteen names, case-insensitive) in `like.probe[]`: ss, gs, gg, gk, ks, kk. The mask and the data-vector templates of the header read these flags.

### cosmolike_interface::read_nz_sample

Reads an $`n(z)`$ file (column 0 $`z`$, then one column per bin) and checks that $`z`$ increases; does not check the column count (suspected bug 1).

### cosmolike_interface::init_lens_sample

`set_lens_sample_size`, then `set_lens_sample` on the file's table.

### cosmolike_interface::init_source_sample

The same for the sources.

### cosmolike_interface::init_ntomo_powerspectra

Counts the pairs of the data vector: `tomo.shear_Npowerspectra` $`= N_s(N_s+1)/2`$, `tomo.ggl_Npowerspectra` = the lens–source pairs not excluded (`test_zoverlap`), and `tomo.clustering_Npowerspectra` $`= N_l`$ (auto-correlations only). Redraws `tomo.random_ggl` and builds the pair maps of [cosmolike/redshift_spline.c](redshift_spline.c.md) here, single-threaded, so that no OpenMP thread writes them later. Logs each excluded pair.

### cosmolike_interface::read_redshift_distributions_from_files

Returns both $`n(z)`$ files to Python as NumPy arrays, without touching the global state.

### cosmolike_interface::init_redshift_distributions_from_files

The one-call setup: the lens sample, the source sample, then `init_ntomo_powerspectra`.

### cosmolike_interface::init_survey

Stores `survey.name` (trimmed, lowercased), `survey.area` (square degrees, $`\Omega_\mathrm{s}`$), and `survey.sigma_e` ($`\sigma_\epsilon`$, Krause & Eifler 2017, Table 3). No key is redrawn; these enter the covariance, not the theory vector.

### cosmolike_interface::init_ggl_exclude

Stores the excluded lens–source pairs as a flat list in `tomo.ggl_exclude` and their number in `tomo.N_ggl_exclude`; redraws `tomo.random_ggl`. The counts are updated only by the next `init_ntomo_powerspectra`. Suspected bug 4.

### cosmolike_interface::set_cosmological_parameters

Stores $`\Omega_m`$ (massive neutrinos included), $`\Omega_v = 1 - \Omega_m`$ (a flat universe), $`\Omega_b`$, $`\Omega_\nu = \omega_\nu/h^2`$ from CAMB's `omnuh2`, and $`h = H_0/100`$ in `cosmology`, sets the modified-gravity parameters `MGSigma` and `MGmu` to 0, and redraws `cosmology.random` when any input changed. Requires $`H_0 \gt{} 0`$, $`\omega_\nu\ge0`$, and $`\Omega_\nu \lt{} \Omega_m`$. Other parameters (dark energy, $`A_s`$, $`n_s`$) never reach CosmoLike: It receives $`P(k,z)`$, $`\chi(z)`$, and $`G(z)`$ instead.

### cosmolike_interface::set_IA_PS

Installs the 12-row intrinsic-alignment table of the Python FAST-PT in `FPTIA` (ten spectra, the $`k`$ row at index 10, $`P_\mathrm{lin}`$), converted to the code's units; the comparison with the stored table avoids a rebuild when nothing changed. Refuses a vector whose size is not $`12N`$. Frees an internal table only if it is not the same as the output table, to avoid the double free its comment describes, and redraws `nuisance.random_ia`. The readers of the table space its samples by $`(\ln k_\mathrm{max} - \ln k_\mathrm{min})/N`$, so `kmax` is taken as one step beyond the last sample (the comment in [cosmolike/covariances/ia_cov.c](covariances/ia_cov.c.md), above its reading of `FPTIA.krange`); cocoa_roman_real passes the last sample, and whether that matches the Python FAST-PT tables' grid is asked on [roman_real/likelihood/_cosmolike_prototype_base.py](../roman_real/likelihood/_cosmolike_prototype_base.py.md), question 4.

### cosmolike_interface::set_bias_PS

The same for the 8-row galaxy-bias table in `FPTbias` (the $`k`$ row at index 6), with $`\sigma^4`$ divided by $`(c/H_0)^3`$; redraws `nuisance.random_galaxy_bias`. The comment records the bug it fixed: A row count of 12, copied from `set_IA_PS`, read past the input and aborted at random.

### cosmolike_interface::set_distances

Installs $`\chi(z)`$ in `cosmology.chi` (row 0 $`z`$, row 1 $`\chi`$ in $`\mathrm{Mpc}/h`$), at least 5 points, with the segment data for direct indexing and the bucket index of `a_chi` ([cosmolike/cosmo3D.c](cosmo3D.c.md)); redraws `cosmology.random` when any value changed. Its size-mismatch message names `G.size`, copied from `set_growth`.

### cosmolike_interface::set_growth

Installs $`G(z)`$ in `cosmology.G` and fills row 2 with the growth rate $`f`$ from the five-point Lagrange derivative (above), at least 5 nodes; redraws `cosmology.random` when $`z`$ or $`G`$ changed. The rate is computed here, not by the readers, because the readers run inside OpenMP loops (the comment).

### cosmolike_interface::set_linear_power_spectrum

Installs $`\ln P_\mathrm{lin}`$ in `cosmology.lnPL`, an $`(N_k+1)\times(N_z+1)`$ table with the $`\log_{10}k`$ axis in the last column and $`z`$ in the last row. Checks the $`\log_{10}k`$ axis is one uniform segment. On a change, also frees `cosmology.lnPL_cb`, which belongs to the old spectrum, and redraws `cosmology.random`.

### cosmolike_interface::set_linear_power_spectrum_cb

Installs $`\ln P_\mathrm{cb}`$ (CAMB's `delta_nonu`), the linear spectrum of cold dark matter and baryons that the halo model uses, in `cosmology.lnPL_cb`, on exactly the grid of `lnPL`: It must follow `set_linear_power_spectrum`, and stops the program if either axis differs.

### cosmolike_interface::clear_linear_power_spectrum_cb

Frees `cosmology.lnPL_cb` and redraws `cosmology.random`, for a caller with no $`P_\mathrm{cb}`$; a halo-model calculation then stops the program.

### cosmolike_interface::set_non_linear_power_spectrum

The same as `set_linear_power_spectrum` for $`\ln P_\mathrm{NL}`$ in `cosmology.lnP`.

### cosmolike_interface::set_nuisance_shear_calib

Stores $`m^i`$ (Krause & Eifler 2017, Eq. 18) in `nuisance.shear_calibration_m`; the factors $`(1+m^i)(1+m^j)`$ and $`(1+m^j)`$ are applied in the header's data-vector templates, so no key is needed.

### cosmolike_interface::set_nuisance_shear_photoz

Stores the source photo-z shifts $`\Delta_z^i`$ in `nuisance.photoz[0][0][i]`, used as $`n^i(z - \Delta_z^i)`$ ([cosmolike/redshift_spline.c](redshift_spline.c.md)), and redraws `nuisance.random_photoz_shear` on a change.

### cosmolike_interface::set_nuisance_clustering_photoz

The lens shifts, `nuisance.photoz[1][0][i]`; redraws `nuisance.random_photoz_clustering`.

### cosmolike_interface::set_nuisance_clustering_photoz_stretch

The lens stretches, `nuisance.photoz[1][1][i]`, applied around the fiducial mean $`\bar z^i`$; not bound in the Roman module.

### cosmolike_interface::set_nuisance_linear_bias

Stores $`b_1^i`$ in `nuisance.gb[0][i]` (Krause & Eifler 2017, Eq. 9, $`b^i_\mathrm{g}`$).

### cosmolike_interface::set_nuisance_nonlinear_bias

Stores $`b_2^i`$ in `nuisance.gb[1][i]` and the derived $`b_{s^2}^i`$ in `nuisance.gb[2][i]` (above; question 1). Compares both, so a change of $`b_1`$ alone updates $`b_{s^2}`$.

### cosmolike_interface::set_nuisance_magnification_bias

Stores $`b_\mathrm{mag}^i`$ in `nuisance.gb[4][i]` (Fang et al. 2020a, Eq. 2.6).

### cosmolike_interface::set_nuisance_nonlocal_bias

Stores $`b_3^i`$ in `nuisance.gb[3][i]` and $`b_K^i`$ in `nuisance.gb[5][i]`.

### cosmolike_interface::set_nuisance_bias_fastpt

All four bias setters in turn; the Python name `set_nuisance_bias`. Each redraws `nuisance.random_galaxy_bias` only on a change.

### cosmolike_interface::set_nuisance_bias

The same without $`b_3`$ and $`b_K`$; the C++ alias kept for old callers.

### cosmolike_interface::set_nuisance_IA

Stores the intrinsic-alignment amplitudes for the mode chosen by `init_IA_fastpt`. Under `IA_REDSHIFT_BINNING`, per source bin: $`A_1^i`$, $`A_2^i`$, $`b_\mathrm{TA}^i`$ in `nuisance.ia[0..2][i]`. Under `IA_REDSHIFT_EVOLUTION`, the power laws of [cosmolike/IA.c](IA.c.md): $`(a_\mathrm{IA}, \eta)`$ in `ia[0][0..1]`, $`(A_2, \eta_2)`$ in `ia[1][0..1]`, $`b_\mathrm{TA}`$ in `ia[2][0]`, with the pivot $`1+z_0 = 1.62`$ (Fang et al. 2020a, Eq. 4.9, write $`z_0 = 0.62`$). Redraws `nuisance.random_ia` on a change. Suspected bug 5.

### cosmolike_interface::set_lens_sample_size

Sets `redshift.clustering_nbin` (1 to `MAX_SIZE_ARRAYS`) and `redshift.clustering_photoz` = 4, a flag no code reads (its comment). Redraws no key, so the tables sized by bin count and keyed on `Ntable.random` keep their old size ([cosmolike/redshift_spline.c](redshift_spline.c.md), suspected bug 1; [cosmolike/cosmo2D.c](cosmo2D.c.md), suspected bug 1).

### cosmolike_interface::set_lens_sample

Installs the lens $`n(z)`$ (above): the table, the whole range `redshift.clustering_zdist_zall` (lower end at least $`10^{-5}`$), each bin's support, then redraws `redshift.random_clustering`, warms the interpolant (`nz_lens_photoz`), and stores the fiducial means $`\bar z^i`$ (`redshift.clustering_zdist_z[ZDIST_MEAN]`) computed with the shifts set to 0 and the stretches to 1, then restored. Rebuilds also when the reconstruction or the conventions changed since its last call (its static copies). Suspected bug 1; Tests to run, 4.

### cosmolike_interface::set_source_sample_size

Sets `redshift.shear_nbin` and `redshift.shear_photoz` = 4 (unread); redraws no key, as `set_lens_sample_size`.

### cosmolike_interface::set_source_sample

The source twin of `set_lens_sample`, with the lower limits of the bins raised to at least $`1.001\times10^{-5}`$ and a check that the bins lie inside the table's range; redraws `redshift.random_shear` and warms `nz_source_photoz`. No fiducial means are stored for the sources.

### cosmolike_interface::get_baryon_power_spectrum_ratio

Returns $`P_\mathrm{hydro}/P_\mathrm{DMO}`$ of the loaded baryonic scenario at $`(\log_{10}k, a)`$, $`k`$ in $`h/\mathrm{Mpc}`$, through `PkRatio_baryons` of [cosmolike/baryons.c](baryons.c.md) (1 without a scenario). No caller in the checkouts.

### cosmolike_interface::compute_pm

`PointMass::get_pm` for one pair and angle. No caller in the checkouts.

### cosmolike_interface::compute_binning_real_space

The area-weighted centers $`\bar\theta_i`$ of the angular bins, in radians (above).

### cosmolike_interface::compute_add_baryons_pcs

Adds $`\sum_k Q_k\,\mathrm{PC}_{jk}`$ to each unmasked entry of a theory vector; the components come from `BaryonScenario::set_pcs` (computed by the header's `compute_baryon_pcas_Mx2pt_N`). Requires at least as many components as amplitudes and one row per entry.

### cosmolike_interface::IP::set_data

Reads the data file (column 1, one row per entry), zeroes the masked entries, and fills the squeezed copy. Must follow `IP::set_mask`. See Tests to run, 1.

### cosmolike_interface::IP::set_inv_cov

Reads, masks, checks, and inverts the covariance (above), applies the Hartlap factor to the $`\kappa\kappa`$ block when band powers are configured, and fills the squeezed covariance and inverse. The 3- and 4-column loops write $`C_{jk}`$ and $`C_{kj}`$ from parallel threads; a file listing both triangles writes the same cells twice, with equal values.

### cosmolike_interface::IP::get_chi2

$`\chi^2 = (t-d)^\mathsf{T}C^{-1}(t-d)`$ on the squeezed vectors; stops the program if data, mask, or inverse is missing, if the theory vector's length is not `like.Ndata`, or if $`\chi^2 \lt{} 0`$. A commented-out loop computes the same sum over the full vectors.

### cosmolike_interface::IP::expand_theory_data_vector_from_sqzd

Puts a squeezed vector back at full length, zeros at the masked entries.

### cosmolike_interface::IP::sqzd_theory_data_vector

Keeps the unmasked entries of a full-length vector, in the squeezed order.

### cosmolike_interface::IPCMB::set_wxk_healpix_window

Reads the HealPix pixel window (column 1, one row per $`\ell`$) into `cmb.healpixwin`.

### cosmolike_interface::IPCMB::set_kk_binning_mat

Reads the $`N_\mathrm{bp}\times(\ell_\mathrm{max}-\ell_\mathrm{min}+1)`$ band-power binning matrix into `cmb.binning_matrix_kk`; requires `set_kk_binning_bandpower` first. Suspected bug 6.

### cosmolike_interface::IPCMB::set_kk_theory_offset

Reads the band powers' theory offsets (column 0) into `cmb.theory_offset_kk`, or zeros for an empty file name. Suspected bug 6.

### cosmolike_interface::IPCMB::set_kk_binning_bandpower

Sets the number of band powers and their $`\ell`$ range (`cmb.nbp_kk`, `cmb.lbp_kk`) and the flag that turns on the band-power path, here and in the header.

### cosmolike_interface::PointMass::get_pm

The point-mass term of $`\gamma_t`$ for lens bin `zl`, source bin `zs`, and angle $`\theta`$ in radians (equation above; question 2). Logs at debug level at every call, though it runs once per angle and pair.

### cosmolike_interface::BaryonScenario::set_scenarios

Registers the baryonic scenarios of the principal-component analysis from one string separated by `/`, spaces, or tabs, each label normalized by `get_baryon_sim_name_and_tag`.

### cosmolike_interface::BaryonScenario::set_scenarios (2)

The same, after recording the HDF5 library file, with ranges: A label `root-a-b` registers the tags $`\min(a,b)`$ to $`\max(a,b)-1`$, the upper end excluded. A non-numeric part after a dash makes `boost::lexical_cast` throw.
