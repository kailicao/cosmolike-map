## Explanation

Declares the two FFTLog entry points defined in [[cfastpt/cfastpt.c]], [[cfastpt/cfastpt.c#J_abJ1J2Jk|`J_abJ1J2Jk`]] (the tensor terms of the TATT spectra) and [[cfastpt/cfastpt.c#J_abl|`J_abl`]] (the scalar terms of the galaxy-bias spectra), with C linkage and each argument commented, and the configuration struct they share, [[#fastpt_config|`fastpt_config`]]. Included by [[cosmolike/pt_cfastpt.c]], the only caller; [[cosmolike/cosmo2D.c]] and [[cosmolike/cosmo2D_scuts.c]] also include it but use nothing from it.

### fastpt_config

The FFTLog setup: `nu`, the bias exponent $\nu$ of `J_abl` (unused by `J_abJ1J2Jk`, whose exponents come from each term's $\alpha$, $\beta$); `c_window_width`, the fraction of the modes below the Nyquist frequency that the window tapers; `N_pad`, the zeros added on each side; `N_extrap_low` and `N_extrap_high`, the points of power-law extrapolation below and above the data. [[cosmolike/pt_cfastpt.c]] sets `c_window_width = 0.65`, `N_pad` = 1500, and `N_extrap_*` = 500 points per 1100 output points, scaled with the internal grid, and `nu = -2` for the bias spectra.
