## Explanation

Declares, with C linkage, the public functions of [cosmolike/covariances/spectra_cov.c](spectra_cov.c.md), each with its contract: the snapshot builders [`radial_inputs_cov`](spectra_cov.c.md#radial_inputs_cov) (Gauss–Legendre nodes for Limber), [`radial_logchi_cov`](spectra_cov.c.md#radial_logchi_cov) (uniform $`\ln\chi`$ for FFTLog), and [`free_radial_cov`](spectra_cov.c.md#free_radial_cov); the power readers [`power_rows_cov`](spectra_cov.c.md#power_rows_cov) and [`linear_power_logk_rows_cov`](spectra_cov.c.md#linear_power_logk_rows_cov); the blocked driver [`tree_averages_logk_cov`](spectra_cov.c.md#tree_averages_logk_cov); and [`limber_spectra_cov`](spectra_cov.c.md#limber_spectra_cov) (triangular pair order, the core's harmonic convention, no noise; `linear` 0, 1, or 2 selects $`P_\delta`$, $`P_\mathrm{lin}(k,a)`$, or $`D^2P_\mathrm{lin}(k,1)`$). All are to be called outside an OpenMP region.

The one definition here is the struct [`radial_cov`](#radial_cov).

### radial_cov

The radial snapshot shared by the Limber and FFTLog paths, in $`c/H_0`$ units: `nnode` common samples, `nlens` and `nsource` fields (lenses first), `geometry[4][node]` ($`a`$, $`\chi`$, $`f_K`$, and the positive weight $`\Delta\chi`$, zero for FFTLog samples), and `window[3][field][node]` in $`(c/H_0)^{-1}`$ (role 0 density, role 1 lensing or magnification, role 2 the signed NLA term; roles a field does not use stay zero). No data-vector cut is applied. Built from the current core state, it must be rebuilt after that state changes.
