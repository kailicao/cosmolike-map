## Explanation

Declares, with C linkage, the public functions of [[cosmolike/covariances/spectra_cov.c]], each with its contract: the snapshot builders [[cosmolike/covariances/spectra_cov.c#radial_inputs_cov|`radial_inputs_cov`]] (Gauss–Legendre nodes for Limber), [[cosmolike/covariances/spectra_cov.c#radial_logchi_cov|`radial_logchi_cov`]] (uniform $\ln\chi$ for FFTLog), and [[cosmolike/covariances/spectra_cov.c#free_radial_cov|`free_radial_cov`]]; the power readers [[cosmolike/covariances/spectra_cov.c#power_rows_cov|`power_rows_cov`]] and [[cosmolike/covariances/spectra_cov.c#linear_power_logk_rows_cov|`linear_power_logk_rows_cov`]]; the blocked driver [[cosmolike/covariances/spectra_cov.c#tree_averages_logk_cov|`tree_averages_logk_cov`]]; and [[cosmolike/covariances/spectra_cov.c#limber_spectra_cov|`limber_spectra_cov`]] (triangular pair order, the core's harmonic convention, no noise; `linear` 0, 1, or 2 selects $P_\delta$, $P_\mathrm{lin}(k,a)$, or $D^2P_\mathrm{lin}(k,1)$). All are to be called outside an OpenMP region.

The one definition here is the struct [[#radial_cov|`radial_cov`]].

### radial_cov

The radial snapshot shared by the Limber and FFTLog paths, in $c/H_0$ units: `nnode` common samples, `nlens` and `nsource` fields (lenses first), `geometry[4][node]` ($a$, $\chi$, $f_K$, and the positive weight $\Delta\chi$, zero for FFTLog samples), and `window[3][field][node]` in $(c/H_0)^{-1}$ (role 0 density, role 1 lensing or magnification, role 2 the signed NLA term; roles a field does not use stay zero). No data-vector cut is applied. Built from the current core state, it must be rebuilt after that state changes.
