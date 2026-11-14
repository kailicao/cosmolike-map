# Glossary

The global structures' fields the pages name, by structure (declared in [[cosmolike/structs.h]], the cluster ones in [[cosmolike/structs_cluster.h]]), each with what it holds, its symbol where the papers give one, who sets it, and where it is declared. Gathered from the pages' explanations; each entry's source is the code at the line it names.

## like

- **like.probe**: flags, slot `PROBE_SS` = cosmic shear $\xi_\pm$, `PROBE_GS` = galaxy–galaxy lensing $\gamma_t$, `PROBE_GG` = clustering $w$ (1 = in the data vector); set by `init_probes` from "xi", "3x2pt", … (structs.h:443)
- **like.Ndata**: length of the full data vector, the sum of the probe blocks, masked rows included; set by `init_data_Mx2pt_N` (structs.h:434)
- **like.Ncl, like.ell, like.lrange**: number, centers, and range of the Fourier-space $\ell$ bands, log-spaced; set by `init_binning_fourier` (structs.h:432–437)
- **like.adopt_limber**: slots `LIMBER_GG`, `LIMBER_GS`; 1 = Limber at every $\ell$, 0 = non-Limber below `limits.LMAX_NOLIMBER` (150); defaults gg 0, gs 1 (`initial_setup`); set by `init_adopt_limber_gg/gs` (structs.h:445)
- **like.galaxy_bias_model**: per bias parameter ($b_1$, $b_2$, $b_{s^2}$, $b_3$, $b_\mathrm{mag}$), the redshift-evolution model read by `bias.c`; set by `init_bias` (structs.h:453)
- **like.halo_model**: the halo-model menu, `[0]` mass function (`HMF_TINKER_2010`, `HMF_TINKER_2008`), `[1]` halo bias (`HALO_BIAS_TINKER_2010`, `HALO_BIAS_SHETH_MO_TORMEN_2001`), `[2]` concentration (`CONCENTRATION_BHATTACHARYA_2013`, `CONCENTRATION_DUFFY_2008`), `[3]` profile (`HALO_PROFILE_NFW`); codes in `halo.h`, all 0 by default (structs.c:87–90); no Python setter yet (developers' working notes, `references/halo_model_options.md`)
- **like.lmax_shear**: in Fourier space, shear $C_\ell$ at $\ell \ge$ `lmax_shear` are left at 0 by `compute_X_N_masked` (structs.h:441)

## cosmology

- **cosmology.Omega_m**: total matter density $\Omega_m$, massive neutrinos included; set by `set_cosmological_parameters` (structs.h:182)
- **cosmology.Omega_b, cosmology.Omega_nu**: $\Omega_b$; massive-neutrino density $\omega_\nu/h^2$ (structs.h:181, 185)
- **cosmology.Omega_v**: dark energy density, set to $1-\Omega_m$ (flat) by `set_cosmological_parameters` (structs.h:183)
- **cosmology.h0**: $h = H_0/(100\ \mathrm{km\,s^{-1}\,Mpc^{-1}})$, dimensionless (structs.h:184)
- **cosmology.coverH0**: $c/H_0 = 2997.92458\ \mathrm{Mpc}/h$, the code's unit of distance (structs.h:187; structs.c:95)
- **cosmology.rho_crit**: critical density $\rho_\mathrm{cr} = 3H_0^2/8\pi G = 7.4775\times10^{21}\,(M_\odot/h)/(c/H_0)^3$ (structs.h:188; structs.c:96)
- **cosmology.lnP, cosmology.lnPL**: $\ln P_\mathrm{NL}(k,z)$ and $\ln P_\mathrm{lin}(k,z)$ tables, $k$ in $h/\mathrm{Mpc}$, $P$ in $(\mathrm{Mpc}/h)^3$; $\log_{10}k$ in the last column, $z$ in the last row; $P_\mathrm{NL}$ is $P_\mathrm{mm}$ of Krause & Eifler (2017) and $P_\delta$ of Fang et al.; set by `set_non_linear_power_spectrum`, `set_linear_power_spectrum` (structs.h:195–235)
- **cosmology.lnPL_cb**: $\ln P_\mathrm{cb}$, linear spectrum of cold dark matter and baryons on the grid of `lnPL`, for the halo model; NULL if not installed (structs.h:237–248)
- **cosmology.chi**: row 0 $z$, row 1 comoving distance $\chi(z)$ (installed in $\mathrm{Mpc}/h$; `chi(a)` returns $c/H_0$ units); set by `set_distances` (structs.h:254–257)
- **cosmology.G**: row 0 $z$, row 1 $G(z)$ with the linear growth factor $D = G\,a$, row 2 the growth rate $f = d\ln D/d\ln a$; set by `set_growth` (structs.h:278–283)
- **cosmology.random**: cache key of every cosmology-dependent table, redrawn by each cosmology setter when its input changed (structs.h:175)
- **cosmology.chi_bucket, chi_nbucket, chi_bucket_min, chi_bucket_inv_dx**: the bucket index of `a_chi`, $2n$ equal buckets of $[\chi_0,\chi_{n-1}]$ (in $\mathrm{Mpc}/h$) each holding the table bracket of its lower edge; set by `set_chi_bucket_index`, called by `set_distances` (structs.h:259–265)
- **cosmology.lnPL_nk, cosmology.lnPL_nz, cosmology.lnPL_log10k_min, cosmology.lnPL_log10k_inv_dx, cosmology.lnPL_z_nseg, cosmology.lnPL_z_seg_***: the size of the `lnPL` table ($k$ rows, $z$ columns), its uniform $\log_{10}k$ axis, and the piecewise-uniform $z$ segments used by `piecewise_index`; read directly by `linear_power_logk_rows_cov` (spectra_cov.c) (structs.h:217–233)

## tomo

- **tomo.shear_Npowerspectra**: number of source-bin pairs, $N_s(N_s+1)/2$; set by `init_ntomo_powerspectra` (structs.h:515)
- **tomo.ggl_Npowerspectra**: number of lens–source pairs in $\gamma_t$, all pairs minus `ggl_exclude`; set by `init_ntomo_powerspectra` (structs.h:516)
- **tomo.clustering_Npowerspectra**: number of lens pairs in $w$, auto pairs only, $N_l$ (structs.h:517)
- **tomo.ggl_exclude, tomo.N_ggl_exclude**: excluded lens–source pairs, flat list (lens, source, …), and their number; set by `init_ggl_exclude` (structs.h:518–519)
- **tomo.random_ggl**: cache key of the list of lens–source pairs and of the pair maps built from it; redrawn by `init_ntomo_powerspectra` and `init_ggl_exclude` (structs.h:520; generic_interface.cpp:1993, 2169)

## redshift

- **redshift.shear_nbin, redshift.clustering_nbin**: number of source and lens tomographic bins (at most 20); set by `set_source_sample_size`, `set_lens_sample_size` (structs.h:539, 551)
- **redshift.shear_zdist_table, redshift.clustering_zdist_table**: $n^i(z_k)$ of the $n(z)$ file, one row per bin, the $z$ values in row `nbin`; $n_\mathrm{source}^i$, $n_\mathrm{lens}^i$ of Krause & Eifler (2017, Eq. 15); set by `set_source_sample`, `set_lens_sample` (structs.h:542, 554)
- **redshift.shear_zdist_z, redshift.clustering_zdist_z**: `[RANGE_MIN|RANGE_MAX][bin]` each bin's support (where $n^i > 0.999\times10^{-8}\max n^i$); lens row `ZDIST_MEAN` the fiducial mean $\bar z^i$ (structs.h:544, 556)
- **redshift.shear_zdist_zall, redshift.clustering_zdist_zall**: range of the whole $n(z)$ table, lower end at least $10^{-5}$, upper end one spacing past the last $z$ (structs.h:543, 555)
- **redshift.random_shear, redshift.random_clustering**: cache keys of the tables built from the source and lens $n(z)$ (structs.h:532–533)
- **redshift.clustering_zdist_z[ZDIST_MEAN]**: the fiducial mean redshift $\bar z^i$ of each lens bin, with no photo-z shift or stretch, stored by `set_lens_sample` from `zmean_all`; the center of the lens stretch and the pivot of several models (redshift_spline.c, `zmean`)

## survey

- **survey.area, survey.sigma_e**: survey area in square degrees ($\Omega_\mathrm{s}$) and shape noise $\sigma_\epsilon$; set by `init_survey` (structs.h:466, 468)

## pdeltaparams

- **pdeltaparams.runmode**: the run mode string; `"linear"` makes `Pdelta` return $P_\mathrm{lin}$ for the rest of the process, anything else $P_\mathrm{NL}$ (structs.h:478; cosmo3D.c:976–988)

## nuisance

- **nuisance.photoz**: `[sample][param][bin]`, sample 0 sources, 1 lenses; param 0 the shift $\Delta_z^i$ (Krause & Eifler 2017, Eq. 17; Fang et al. 2020b, §4.1.3), 1 the stretch (default 1); set by `set_nuisance_shear_photoz`, `set_nuisance_clustering_photoz` (structs.h:351)
- **nuisance.shear_calibration_m**: multiplicative shear bias $m^i$ per source bin (Krause & Eifler 2017, Eq. 18); set by `set_nuisance_shear_calib` (structs.h:357)
- **nuisance.gb**: `[param][lens bin]`: 0 linear bias $b_\mathrm{g}^i$ (Krause & Eifler 2017, Eq. 9), 1 $b_2$, 2 $b_{s^2}$, 3 $b_3$, 4 magnification bias $b_\mathrm{mag}^i$ (Fang et al. 2020a, Eq. 2.6), 5 $b_K$; set by `set_nuisance_bias_fastpt` (structs.h:363–369)
- **nuisance.IA, nuisance.IA_MODEL, nuisance.IA_code**: IA redshift model (`NO_IA`, `IA_NLA_LF`, `IA_REDSHIFT_BINNING`, `IA_REDSHIFT_EVOLUTION`), NLA or TATT, C or Python FAST-PT; set by `init_IA_fastpt` (structs.h:338–340)
- **nuisance.ia**: IA amplitudes; under `IA_REDSHIFT_EVOLUTION` `ia[0][0..1]` = $a_\mathrm{IA}$, $\eta$ (Fang et al. 2020a, Eq. 4.9), `ia[1][0..1]` = $A_2$, $\eta_2$, `ia[2][0]` = $b_\mathrm{TA}$; under `IA_REDSHIFT_BINNING` one column per source bin; set by `set_nuisance_IA` (structs.h:341; layout at IA.c:12–38)
- **nuisance.oneplusz0_ia**: pivot $1+z_0$ of the IA power law (1.62, set by `set_nuisance_IA`; 0 after reset) (structs.h:342)
- **nuisance.c1rhocrit_ia**: $C_1\rho_\mathrm{cr}$ of the NLA amplitude, 0.01389 (Fang et al. 2020a, Eq. 4.9, give 0.0134) (structs.h:343)
- **nuisance.random_galaxy_bias, nuisance.random_ia_halo**: cache tags of the galaxy-bias parameters (redrawn also on an `include_HOD_GX` flip) and of the halo-model IA parameters (structs.h:317)
- **nuisance.hod**: per lens bin, the HOD $\{\log_{10}M_\mathrm{min},\sigma_{\lg M},\log_{10}M_1,\log_{10}M_0,\alpha,f_c\}$, masses in $M_\odot/h$ at $\Delta=200\bar\rho$, $\sigma_{\lg M}$ a width in $\log_{10}M$ (Krause & Eifler 2017, Eqs. 22–23); $f_c=0$ read as 1; set by `set_nuisance_hod_cpp` or `set_HOD` (halo.c:1907–1930)
- **nuisance.gc**: per lens bin, the satellite concentration factor, $c_\mathrm{g}=$ `gc` $\times\,c(M)$; must be $>0$ (halo.c, `p_gm`)
- **nuisance.ia_halo, nuisance.ia_red, nuisance.ia_hod**: the halo-model IA (Fortuna et al. 2021): $\{a_\mathrm{1h},\eta_\mathrm{1h},z_\mathrm{pivot}\}$; red-fraction centers and widths in $\log_{10}M$ for centrals and satellites; the IA population's HOD (layout of `nuisance.hod`); set by `set_nuisance_ia_halo_cpp`, which bumps `nuisance.random_ia_halo` (halo.c:3720–3745, 4960–4990)
- **nuisance.random_photoz_shear, nuisance.random_photoz_clustering**: cache stamps of the source and lens photo-z nuisance (structs.h:312–313)
- **nuisance.random_ia**: cache key of the intrinsic-alignment parameters and tables (redrawn by `set_nuisance_IA`, `set_IA_PS`, a flip of `init_include_halo_IA`) (generic_interface.cpp:1106, 2386, 3817)

## cmb

- **cmb.fwhm, cmb.lk_wxk, cmb.healpixwin**: CMB beam FWHM in radians; multipole range of the $w_{g\kappa}$, $w_{\kappa s}$ sums (the beam is 0 outside it); HEALPix pixel window by $\ell$, `healpixwin_ncls` entries (structs.h:497–500)
- **cmb.nbp_kk, cmb.lbp_kk, cmb.binning_matrix_kk, cmb.theory_offset_kk**: number and $\ell$ range of the CMB-lensing band powers, their $N_\mathrm{bp}\times(\ell_\mathrm{max}-\ell_\mathrm{min}+1)$ binning matrix and per-band theory offsets; set through `IPCMB` by `init_cmb_auto_bandpower` (generic_interface.cpp:4989-5113)
- **cmb.alpha_Hartlap_cov_kkkk**: factor applied to the kkkk covariance block in `IP::set_inv_cov`; set by `IPCMB::set_alpha_Hartlap_cov_kkkk` (structs.h:508)

## limits

- **limits.LMAX_NOLIMBER**: 150, the multipole below which clustering and galaxy–galaxy lensing are non-Limber when `like.adopt_limber` is 0 (structs.h:38; structs.c:42)
- **limits.halo_sigma_min**: lowest mass of the $\sigma^2(M,a)$ tables, $10^{-40}\,M_\odot/h$, below the halo-model range `limits.halo_m` (structs.h:46; structs.c:44)
- **limits.LMIN_tab**: 20; below it the real-space functions take exact Limber $C_\ell$ at each integer $\ell$, above it the interpolated tables (structs.h:37; structs.c:41)
- **limits.a_min**: smallest scale factor of the distance and growth tables, $1/41$ ($z = 40$, for CMB lensing) (structs.h:33; structs.c:39)
- **limits.halo_m**: the halo-model mass range, $10^4$ to $10^{17}\,M_\odot/h$ (structs.c:43)

## Ntable

- **Ntable.Ntheta, Ntable.vt**: number of angular bins and their range $[\theta_\mathrm{min},\theta_\mathrm{max}]$ in radians; set by `init_binning_real_space` (arcmin in) (structs.h:89, 105)
- **Ntable.LMAX**: highest $\ell$ of the Legendre sums for $\xi_\pm$, $\gamma_t$, $w$ (100000 by default); set by `init_ntable_lmax` (structs.h:80)
- **Ntable.random**: cache key of every table whose size or range `Ntable` sets (structs.h:74)
- **Ntable.dCX_dlnk_k, Ntable.dCX_dlnk_nlnk**: $k$ range ($10^{-5}$ to $10^{2}\,h/\mathrm{Mpc}$) and $\ln k$ nodes (256 dense, 128 coarse) of the scale-cut response tables of `cosmo2D_scuts.c` (structs.h:117–122; structs.c:291–294)
- **Ntable.N_ell**: `[NODES_DENSE]` multipoles of the $C_\ell$ tables (512), `[NODES_COARSE]` exact points of the ss/gs/gk/ks tables before cubic upsampling (192; 0 = off) (structs.h:84; structs.c:259–260)
- **Ntable.high_def_integration**: accuracy level (only its absolute value is read) choosing the Gauss–Legendre order of the Limber integrals, 64 to 8192 nodes depending on probe; set from the yaml `integration_accuracy` by `init_accuracy_boost` (structs.h:111; structs.c:289)
- **Ntable.NL_Nchi**: number of points of the FFTLog $\chi$ grid of the non-Limber gg and gs (512) (structs.h:97; structs.c:287)
- **Ntable.halo_nm, halo_nk_step, halo_na_lens, halo_ia_na, halo_ia_lmax, halo_nfw_n, halo_spline_pad**: the halo tables' sizes: spectra mass nodes at `high_def_integration` 0 (64), coarse $\ln k$ step (4), $a$ nodes per lens bin (51), IA $a$ nodes (51), IA multipoles (6), NFW $\ln t$ nodes (131072), spline padding (6) (structs.c:272–286)
- **Ntable.photoz_histogram_akima, photoz_histogram_akima_factor**: the $n(z)$ reconstruction, 0 the midpoint path (default), 1 the histogram remapped onto 3, 5, or 7 times as many cells, then Akima; the factor is a model choice, not an accuracy setting; set by `init_photoz_histogram_akima` (structs.h:161–162; `cosmolike/README.md`, lines 134–143)
- **Ntable.photoz_interpolation_type, photoz_zmid_convention, nz_fine_sampling_factor**: the midpoint path's interpolant (0 cubic spline, 1 linear, 2+ Steffen); whether the $n(z)$ file's $z$ column holds left edges (0, `Z_LOW`) or sample points (1, `Z_MID`); fine-grid nodes per histogram cell (structs.h:160–164)
- **Ntable.N_a**: coarse nodes in $a$ of the lensing-efficiency tables `g_tomo`, `g_lens` (256) (structs.h:81; structs.c:256)
- **Ntable.NL_Nchi_boost**: the non-Limber refinement factor $b_\mathrm{NL}$, so that `Ntable.NL_Nchi` $=\lceil 512\,b\,b_\mathrm{NL}\rceil$ with $b$ the global accuracy boost; set by `init_nonlimber_accuracy_boost` (generic_interface.cpp:957)
- **Ntable.FPTboost, Ntable.FPT_internal_accuracy_boost**: $\lfloor b-1\rfloor$ for an accuracy boost $b>1$ (enlarges the FAST-PT grids), and the internal convolution grid as a fraction of the output grid (default 0.5, 1 = equal); set by `init_accuracy_boost` and `init_fpt_internal_boost` (generic_interface.cpp:1245-1252, 894)

## FPTbias

- **FPTbias.N, FPTIA.N, N_int**: output and internal (convolution) grid points of the FAST-PT tables, $1100 + 200\,$`Ntable.FPTboost` and that times `Ntable.FPT_internal_accuracy_boost` (default 0.5), rounded up to even (pt_cfastpt.c, `get_FPT_bias`); **`krange`**: 0.05 to $10^6$ in units of $H_0/c$; **`sigma4`**: $P_{d2d2}(k_\mathrm{min})/2$, subtracted by cosmo2D.c; **`k_cutoff`**: $10^4$, unread by the C consumers (structs.h:294–303)

## FPTIA

- **FPTIA.tab**: the ten C-FAST-PT TATT one-loop rows at $z = 0$, in $(c/H_0)^3$: 0/1 $(ss)$ auto E/B, 2+3 $\delta\times(\delta s)$ E, 4/5 $(\delta s)$ auto E/B, 6+7 $\delta\times(ss)$ E, 8/9 $(\delta s)\times(ss)$ E/B (the comment of `covariances/ia_cov.c`; structs.h:301); filled by `get_FPT_IA`, sampled uniformly in $\ln k$ over `FPTIA.krange` with `FPTIA.N` samples.

## cluster

- **cluster.magnification**: the cluster magnification coefficient $C_c$ multiplying $W_{\mathrm{mag},c}$ in every cluster leg (eq. 28 of arXiv:2503.13631 in the comment, $C_c = -2$); 0 drops the foreground panel (`structs_cluster.h` line 105; `cosmo2D_cluster.c` line 1021).
- **cluster.kernel_mode**: radial kernel of the cluster 2pt functions, `CLUSTER_KERNEL_VOLUME` (0, $dV/dz\,\langle\phi_i|z\rangle$, the same for every richness bin) or `CLUSTER_KERNEL_ABUNDANCE` (1, weighted by $n_\alpha(z)$) (`structs_cluster.h` lines 32–34, 98).
- **cluster.cs_npowerspectra, cg_npowerspectra, cc_npowerspectra**: number of (cluster, source) pairs, (cluster, lens) pairs, and cluster bins in $w_{cc}$ (auto only); written by the pair-map builders of `redshift_spline_cluster.c` (`structs_cluster.h` lines 166–172).
- **cluster.area_nz, cluster.area_table**: survey area as a function of $z$ in deg² (`[2][area_nz]`, row 0 = $z$), integrated by the counts instead of the constant `survey.area` when `area_nz` > 0 (`structs_cluster.h` lines 153–160; `cosmo2D_cluster.c`, `cluster_area_deg2`).
- **cluster.mor**: the mass–richness parameters $\{\ln\lambda_0, A_\lambda, \sigma_\mathrm{int}, B_\lambda\}$ of $\langle\ln\lambda\mid M,z\rangle$ (arXiv:2503.13631, Eqs. 18–19; Krause & Eifler 2017 write the inverse relation, $C_\lambda$, $\alpha_\lambda$, $\beta_\lambda$, $\sigma_{\ln M\mid\lambda}$); set by `set_nuisance_cluster_mor` (generic_interface_cluster.cpp:856; read in halo_cluster.c:215–249).
- **cluster.selection**: the four selection-bias parameters, $\{b_{s1}, b_{s2}, r_0\,[\mathrm{Mpc}/h], s_3\}$ under Y6 (data-vector factor) or $\{b_{s0}, b_{s1}, b_{s2}, -\}$ under Y1 (inside the halo bias); set by `set_nuisance_cluster_selection` (generic_interface_cluster.cpp:895).
- **cluster.m**: the mass range of the cluster integrals, $[10^{12}, 10^{16}]\,M_\odot/h$ ($M_\mathrm{200m}$), set only by the defaults (structs_cluster.c:79–80; read in halo_cluster.c `cluster_mass_tables`).
- **cluster.zdist_table, cluster.zdist_nbin, cluster.zdist_nz**: the selection kernels $\langle\phi_i\mid z\rangle$, the probability that a cluster at true $z$ has $z_\lambda$ in bin $i$ (Y1 eq. 6 in the comment), `[zdist_nbin+1][zdist_nz]` with the $z$ row last; set by `set_cluster_zdist` (structs_cluster.h:135–137)
- **cluster.zdist_z, cluster.zbin**: per cluster bin, the support of $\langle\phi_i\mid z\rangle$ (the zero nodes bracketing its nonzero values; the integration range) and the nominal $z_\lambda$ edges (for $\bar z$ of the selection bias and the scale cuts); set by `set_cluster_zdist` (structs_cluster.h:141–144)
- **cluster.richness, cluster.richness_nbin**: the observed-richness bin edges $[\lambda_\mathrm{min}, \lambda_\mathrm{max})$ (Krause & Eifler 2017: $\lambda_\alpha$); set by `init_cluster_richness_bins` (structs_cluster.h:118–119)
- **cluster.cg_lens_bin**: the lens bin paired with each cluster bin in $w_{cg}$, $-1$ for none; set by `init_cluster_pairs`, cleared by `set_cluster_zdist` when the bins change (structs_cluster.h:168)
- **cluster.hmf_alpha_mode**: amplitude of the Tinker et al. (2010) multiplicity, 0 = fixed 0.368 (DES), 1 = normalized by $\int b f\,d\nu = 1$; set by `init_cluster_hmf_alpha_mode` (structs_cluster.h:51–59)

## Other names

- **bary.is_Pk_bary**: 1 when a baryonic scenario $S = P_\mathrm{hydro}/P_\mathrm{DMO}$ multiplies the nonlinear $P(k)$, 0 otherwise (`baryons.h:34`).
