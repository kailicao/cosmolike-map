## Explanation

**Purpose.** This header declares CosmoLike's global state: eleven `typedef struct` types and the twelve global variables of those types ([lines 570–592](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.h#L570-L592)) through which every C file of the core reads its configuration, its cosmology tables, and its nuisance parameters. There is no other channel: A function such as [`W_kappa`](radial_weights.c.md#w_kappa) takes only $`a`$, $`f_K`$, and a bin index, and reads $`\Omega_m`$ from `cosmology.Omega_m` and the number of source bins from `redshift.shear_nbin`. The header also defines the slot names used to index the fixed-size arrays (`RANGE_MIN`, `NODES_DENSE`, `PROBE_SS`, …) and declares the reset functions of [cosmolike/structs.c](structs.c.md).

**How it fits.**
- **Defined in:** [cosmolike/structs.c](structs.c.md), which holds the twelve variables, the initializers of `pdeltaparams`, `cmb`, and `limits`, and the reset functions.
- **Who writes the fields:** almost only the C++ interface, [cosmolike/generic_interface.cpp](generic_interface.cpp.md), whose `init_*` and `set_*` functions are what Python calls (through each project's pybind11 module, e.g. [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md)). [`initial_setup`](generic_interface.cpp.md#cosmolike_interfaceinitial_setup) first calls the reset functions; the setters then fill the fields once per run (binning, tomography, probes) or once per sampled point (cosmology tables, nuisance parameters). The per-struct notes below name the setter of each field that a 3x2pt data vector needs.
- **Who reads them:** every computing file of the core (`cosmo3D.c`, `cosmo2D.c`, `redshift_spline.c`, `radial_weights.c`, `IA.c`, `bias.c`, `halo.c`, `pt_cfastpt.c`, the covariance files) through `#include "structs.h"`.
- **Not here:** the cluster structures (`structs_cluster.h`, the `cluster.probe[]` flags) and the baryon state ([cosmolike/baryons.c](baryons.c.md)).

**The global variables** (declared `extern` at [lines 570–592](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.h#L570-L592)):

| Variable | Type | Holds |
| --- | --- | --- |
| `like` | [likepara](#likepara) | the data vector's layout: probes, Fourier binning, Limber choices, model choices |
| `cosmology` | [cosmopara](#cosmopara) | $`\Omega_m`$, $`\Omega_b`$, $`h`$, and the tables handed over by the theory code: $`P_\mathrm{lin}`$, $`P_\mathrm{NL}`$, $`\chi(z)`$, $`G(z)`$ |
| `tomo` | [tomopara](#tomopara) | the numbers of tomographic bin pairs per probe, and the excluded lens–source pairs |
| `redshift` | [redshiftparams](#redshiftparams) | the source and lens $`n(z)`$ tables and the number of bins |
| `survey` | [sur](#sur) | survey name, area, shape noise |
| `pdeltaparams` | [pdeltapara](#pdeltapara) | the power-spectrum run mode (`"Halofit"` or linear) |
| `nuisance` | [nuisanceparams](#nuisanceparams) | photo-z, shear calibration, galaxy bias, IA, HOD parameters |
| `cmb` | [CMBparams](#cmbparams) | CMB lensing beam and band-power settings |
| `limits` | [lim](#lim) | fixed ranges: $`a_\mathrm{min}`$, $`k`$ range, halo-mass range, the non-Limber multipole limit |
| `Ntable` | [Ntab](#ntab) | grid sizes and accuracy settings of every internal table |
| `FPTbias`, `FPTIA` | [FPT](#fpt) | the FAST-PT one-loop tables for galaxy bias and for TATT intrinsic alignments |

**Cache keys.** Several structures carry `uint64_t` fields named `random…` (`cosmology.random`, `Ntable.random`, `nuisance.random_ia`, `redshift.random_shear`, `tomo.random_ggl`, …). A setter in [cosmolike/generic_interface.cpp](generic_interface.cpp.md) draws a new random number into the key whenever the values it guards change (it compares old and new values with [`fdiff`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L393-L396)); every static table in the computing files stores the keys it was built with and rebuilds when [`fdiff2`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L388-L391) finds one different (the idiom is described at the top of `redshift_spline.c`). So "who sets the key" is "who triggers the recomputation" of every cache that depends on that structure.

**Units.** Distances in the computing code are in units of the Hubble distance $`c/H_0`$, with $c/H_0 = $ `cosmology.coverH0` $`= 2997.92458\,\mathrm{Mpc}/h`$ ([`reset_cosmology_struct`](structs.c.md#reset_cosmology_struct)); wavenumbers are then in $`(c/H_0)^{-1}`$ and power spectra in $`(c/H_0)^3`$. The tables installed from Python are in $`h/\mathrm{Mpc}`$ and $`(\mathrm{Mpc}/h)^3`$ (the comments at [lines 194–235](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.h#L194-L235)) and are converted when read (`cosmo3D.c`). Masses are in $`M_\odot/h`$.

**Slot macros.** Fixed-size arrays are indexed by named slots instead of bare numbers: `RANGE_MIN`/`RANGE_MAX` (0/1) for every $`[\min,\max]`$ pair, `ZDIST_MEAN` (2) for the third row of `redshift.clustering_zdist_z`, `NODES_DENSE`/`NODES_COARSE` (0/1) for the node-count pairs of `Ntable` (a table computed exactly on coarse nodes and spline-upsampled to dense ones), `PROBE_SS` … `PROBE_YY` (0–9) for `like.probe[]`, `LIMBER_GG`/`LIMBER_GS` for `like.adopt_limber[]`, and `UKS_N_*`, `UKS_M_*` for the $`u_\mathrm{KS}`$ table sizes. `MAX_SIZE_ARRAYS` (20) bounds every per-bin array, hence at most 20 tomographic bins per sample; `CHAR_MAX_SIZE` (1024) bounds the strings.

**Design.** All state is global and mutable, shared by every thread. The reset functions set defaults; nothing prevents a computing function from running before a field is set (for example `nuisance.oneplusz0_ia` is 0 until [`set_nuisance_IA`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_ia) sets it, and [cosmolike/IA.c](IA.c.md) divides by it). Several fields are declared and reset, but never set by the interface or never read (not used on the paths documented here). The fields of the tSZ gas model and the $`u_\mathrm{KS}`$ tables serve only `future_port_unfinished/halo_tsz.c`, which is not compiled (the comments say so).

## Not called on the paths documented here

- `like.Ncos`, `like.cosmax`, `like.Rmin_bias`, `like.Rmin_shear`, `like.bias`, `cosmology.sigma_8`, `survey.n_gal`, `survey.n_lens`, `survey.m_lim`: never set by the interface (they keep the reset's 0); `like.Rmin_bias` is read only by the uncalled `test_kmax`, `survey.m_lim` by the luminosity-function IA model of [cosmolike/IA.c](IA.c.md).
- `like.use_ggl_efficiency_zoverlap`, `redshift.shear_photoz`, `redshift.clustering_photoz`, `like.Ncos`, `like.cosmax`, the `random_gas` key: set but never read by computing code.
- `Ntable.N_M[NODES_COARSE]`: No table reads it (the comment, [lines 90–95](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.h#L90-L95)); `init_ntable_nm_internal` and the accuracy boost still set it.

## Questions for the experts

1. **`like.galaxy_bias_model`.** The comment lists five slots (b1, b2, bs2, b3, bmag), while `nuisance.gb` has six rows (with bK at `gb[5]`), the Roman yaml files give six entries (`bias_model: [b1,b2,bs2,b3,bmag,bK]`), and `bias.c` reads slot 5 ([line 195](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/bias.c#L195)). Should the comment list bK? **Our reading (Nov 6, 2026, from the papers and code):** Yes: The slot exists and is used; `bias.c` reads `like.galaxy_bias_model[5]` and `nuisance.gb[5]` for bK ([lines 195–199](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/bias.c#L195-L199)), so the comment should list six slots.
2. **`ia[MAX_SIZE_ARRAYS][MAX_SIZE_ARRAYS]` comment.** [Lines 323–337](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.h#L323-L337) say `ia[0][0]` and `ia[0][1]` are used "if (IA_NLA_LF || IA_REDSHIFT_EVOLUTION)", but under `IA_REDSHIFT_BINNING` the row `ia[0][n]` holds one $`A_1`$ per bin (as the layout comment of [cosmolike/IA.c](IA.c.md) says). Should this comment add the per-bin layout? **Our reading (Nov 6, 2026, from the papers and code):** Yes: Under `IA_REDSHIFT_BINNING` the row `ia[0][n]` holds one $`A_1`$ per source bin, as the layout comment of [cosmolike/IA.c](IA.c.md) says (lines [36](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/IA.c#L36) and [271](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/IA.c#L271)), so the comment should add it.

### lim

Fixed ranges, set once by the initializer in [cosmolike/structs.c](structs.c.md) (no reset function): `a_min` (the smallest scale factor, $`z = 40`$, "needed for CMB lensing"), `k_cH0` (the $`k`$ range in units of $`H_0/c`$), `LMIN_tab` (20; below it some $`C_\ell`$ are computed without the table), `LMAX_NOLIMBER` (150: the multipole below which galaxy clustering and galaxy–galaxy lensing are computed without Limber when `like.adopt_limber` is 0), and the halo-model ranges `halo_m` ($`10^4`$ to $`10^{17}\,M_\odot/h`$), `halo_sigma_min`, and `halo_uks_c`. `a_min_hm` is declared but not initialized.

### Ntab

The sizes of CosmoLike's internal grids and its accuracy switches, reset by [`reset_Ntable_struct`](structs.c.md#reset_ntable_struct) and scaled together by `init_accuracy_boost` in [cosmolike/generic_interface.cpp](generic_interface.cpp.md) (its comment lists which fields it scales). The fields a 3x2pt run depends on most:
- `Ntheta` and `vt[RANGE_MIN]`, `vt[RANGE_MAX]`: the number of angular bins and the angular range in radians, set by `init_binning_real_space` (input in $`\mathrm{arcmin}`$); they define the real-space data vector.
- `LMAX`: the highest multipole of the Legendre sums that turn $`C_\ell`$ into $`\xi_\pm(\theta)`$, $`\gamma_t(\theta)`$, $`w(\theta)`$ (100000 by default; `init_ntable_lmax` sets it).
- `N_a`, `N_ell[NODES_DENSE]`, `N_ell[NODES_COARSE]`, `N_k_lin`, `N_k_nlin`: table sizes in $`a`$, $`\ell`$, and $`k`$.
- `high_def_integration`: the quadrature-order ladder of the integrals (0, 1, 2, …).
- `random`: the cache key of every table whose size or range this structure sets.

The rest concern the non-Limber path (`NL_Nchi`, `NL_Nell_block`, `NL_Nchi_boost`), the scale-cut tables (`dCX_dlnk_*`), FAST-PT (`FPTboost`, `FPT_internal_accuracy_boost`), the $`n(z)`$ reconstruction (`nz_fine_sampling_factor`, `photoz_*`), and the halo model (`halo_*`), each commented in place.

### cosmopara

The cosmology, type of the global `cosmology`. Parameters: `Omega_m` (total matter, massive neutrinos included), `Omega_b`, `Omega_nu`, `Omega_v` (set to $`1-\Omega_m`$: a flat universe), `h0` ($`H_0/100`$, dimensionless), all set by `set_cosmological_parameters`; `coverH0` and `rho_crit` are constants set by [`reset_cosmology_struct`](structs.c.md#reset_cosmology_struct); `MGSigma` and `MGmu` are set to 0; `sigma_8` is never set.

Tables, installed by the setters of [cosmolike/generic_interface.cpp](generic_interface.cpp.md) from the arrays that the likelihood passes through `set_cosmology` ([roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md)):
- `lnP` (`lnP_nk`+1 by `lnP_nz`+1): $`\ln P_\mathrm{NL}(k,z)`$, the nonlinear matter power spectrum, with $`\log_{10} k`$ in the last column and $`z`$ in the last row; `lnPL` the same for the linear spectrum $`P_\mathrm{lin}`$; `lnPL_cb` the linear spectrum of cold dark matter and baryons on the grid of `lnPL` (NULL when none is installed), which the halo model uses.
- `chi` (2 by `chi_nz`): row 0 the redshifts, row 1 the comoving distance $`\chi(z)`$, as installed by `set_distances`.
- `G` (3 by `G_nz`): row 0 $`z`$, row 1 $`G(z)`$ with the linear growth factor $`D = G\,a`$, row 2 the growth rate $`f = d\ln D/d\ln a`$ from a five-point stencil (`set_growth`).

Each table carries metadata for direct indexing (`*_log10k_min`, `*_inv_dx`, and up to `MAX_GRID_SEGMENTS` uniform segments in $`z`$), so that readers in `cosmo3D.c` find an interval without a search. Every setter changes `cosmology.random` when its input changed, which triggers the recomputation of every cosmology-dependent cache.

### FPT

The FAST-PT tables, types of the globals `FPTbias` (one-loop galaxy-bias spectra) and `FPTIA` (one-loop TATT intrinsic-alignment spectra): `N` output points over `krange` (in units of $`H_0/c`$), an internal convolution grid of `N_int` points (`tab_int`, an alias of `tab` when `N_int == N`), and the output tables `tab`. They are filled either by `pt_cfastpt.c` (C FAST-PT) or from Python through `set_bias_PS` and `set_IA_PS` (when `nuisance.IA_code` is 1).

### nuisanceparams

The nuisance parameters, type of the global `nuisance`, reset by [`reset_nuisance_struct`](structs.c.md#reset_nuisance_struct) and set per sample by the `set_nuisance_*` functions of [cosmolike/generic_interface.cpp](generic_interface.cpp.md):
- `photoz[sample][param][bin]`: sample 0 = sources, 1 = lenses; param 0 = the shift $`\Delta_z^i`$, 1 = the stretch (reset to 1). The shift enters as $`n^i(z) = \hat n^i(z - \Delta_z^i)`$ (Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), §5.1.3, and 2020b, §4.1.3), in `redshift_spline.c`.
- `shear_calibration_m[bin]`: $`m^i`$ of Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K)), Eq. 18; the theory vector is multiplied by $`(1+m^i)(1+m^j)`$ for $`\xi_\pm`$ and by $`(1+m^j)`$ for $`\gamma_t`$ (in `add_calib_and_set_mask_X_N`, [cosmolike/generic_interface.hpp](generic_interface.hpp.md)).
- `gb[param][bin]`: galaxy bias per lens bin, row 0 the linear bias $`b_\mathrm{g}^i`$ (Krause & Eifler 2017, Eq. 9), then $`b_2`$, $`b_{s^2}`$, $`b_3`$, the magnification bias $`b_\mathrm{mag}^i`$ (Fang et al. 2020a, Eq. 2.6), and $`b_K`$.
- `IA`, `IA_MODEL`, `IA_code`: the IA redshift model (`NO_IA`, `IA_NLA_LF`, `IA_REDSHIFT_BINNING`, `IA_REDSHIFT_EVOLUTION`: [cosmolike/IA.h](IA.h.md)), NLA or TATT, and C or Python FAST-PT, set by `init_IA_fastpt`.
- `ia[row][column]`, `oneplusz0_ia`, `c1rhocrit_ia`: the IA amplitudes, the pivot $`1+z_0`$, and $`C_1\rho_\mathrm{cr}`$ of the NLA amplitude (Fang et al. 2020a, Eq. 4.9); the layout of `ia` is at the top of [cosmolike/IA.c](IA.c.md).
- `hod`, `gc`, `ia_halo`, `ia_red`, `ia_hod`: the halo-model galaxy and IA parameters (`halo.c`); `gas`: the tSZ gas model (not compiled).
- `random_*`: one cache key per group (photo-z of each sample, IA, galaxy bias, halo IA).

### likepara

The data vector's configuration, type of the global `like`, reset by [`reset_like_struct`](structs.c.md#reset_like_struct):
- `probe[PROBE_*]`: 1 for each two-point function in the data vector, set by `init_probes` from a name ("xi", "2x2pt", "3x2pt", …); `PROBE_SS` is cosmic shear $`\xi_\pm`$, `PROBE_GS` galaxy–galaxy lensing $`\gamma_t`$, `PROBE_GG` galaxy clustering $`w`$.
- `Ndata`: the full data-vector length, summed from the block sizes by `init_data_Mx2pt_N` ([cosmolike/generic_interface.hpp](generic_interface.hpp.md)).
- `Ncl`, `lrange`, `ell`, `lmax_shear`: the Fourier-space binning (`init_binning_fourier`): `Ncl` log-spaced band centers `ell` over `lrange`.
- `adopt_limber[LIMBER_GG]`, `adopt_limber[LIMBER_GS]`: 1 = Limber at every multipole, 0 = non-Limber below `limits.LMAX_NOLIMBER` (`init_adopt_limber_gg`, `init_adopt_limber_gs`).
- `galaxy_bias_model[]`: the redshift evolution of each bias parameter, slots 0 to 5 for $`b_1`$, $`b_2`$, $`b_{s^2}`$, $`b_3`$, $`b_\mathrm{mag}`$, $`b_K`$ (`init_bias`, read by `bias.c`); `halo_model[]`: the mass function, halo bias, concentration, and profile of `halo.c`.

### sur

The survey, type of the global `survey`: `name`, `area` (in square degrees), and `sigma_e` (the shape noise) are set by `init_survey`. `area_conversion_factor` and `n_gal_conversion_factor` are set only by [`reset_survey_struct`](structs.c.md#reset_survey_struct), which nothing calls, so they stay 0 (as a comment in `cosmo2D_cluster.c` notes). `n_gal`, `n_lens`, and `m_lim` are never set (not used on the paths documented here).

### pdeltapara

One string, `runmode`: `"Halofit"` by default (the nonlinear spectrum from the table `cosmology.lnP`), changed by `init_cosmo_runmode` when the likelihood asks for a linear matter power spectrum.

### CMBparams

The CMB-lensing settings of the 6x2pt probes: the Gaussian beam `fwhm` (radians) and the HEALPix window applied to $`w_{\kappa x}`$, the multipole range `lk_wxk`, and the $`\kappa\kappa`$ band powers (`nbp_kk`, `lbp_kk`, `binning_matrix_kk`, `theory_offset_kk`, `alpha_Hartlap_cov_kkkk`). Unused by a 3x2pt data vector.

### tomopara

The tomographic bin pairs, type of the global `tomo`, set by `init_ntomo_powerspectra` after the bin counts are known: `shear_Npowerspectra` $`= N_s(N_s+1)/2`$ (auto and cross source pairs), `ggl_Npowerspectra` (lens–source pairs kept by `test_zoverlap`, that is all pairs minus the excluded ones), `clustering_Npowerspectra` $`= N_l`$ (auto pairs only). `ggl_exclude` and `N_ggl_exclude` hold the excluded pairs as a flat list (`init_ggl_exclude`); `random_ggl` is the key of the pair maps of `redshift_spline.c`.

### redshiftparams

The redshift distributions, type of the global `redshift`. `shear_nbin` and `clustering_nbin` are the numbers of source and lens bins (`set_source_sample_size`, `set_lens_sample_size`). `shear_zdist_table` and `clustering_zdist_table` (filled by `set_source_sample` and `set_lens_sample` from the $`n(z)`$ file) hold one row per bin, $`n^i(z_k)`$ at `shear_nzbins` (or `clustering_nzbins`) redshifts, and the redshifts themselves in the last row. `*_zdist_zall` is the range of the whole table (the lower end at least $`10^{-5}`$, the upper end one spacing beyond the last $`z`$); `*_zdist_z[RANGE_MIN|RANGE_MAX][bin]` is each bin's support, where $`n^i(z)`$ exceeds $`0.999\times10^{-8}`$ of its maximum; `clustering_zdist_z[ZDIST_MEAN][bin]` holds each lens bin's fiducial mean. `random_shear` and `random_clustering` are the keys of every table built from the $`n(z)`$.
