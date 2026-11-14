## Explanation

Declares the baryonic-feedback scenario structure and its three loaders, defined in [[cosmolike/baryons.c]]: [[cosmolike/baryons.c#reset_bary_struct|`reset_bary_struct`]] (unload), [[cosmolike/baryons.c#init_baryons|`init_baryons`]] (a compiled-in scenario by label, e.g. `"TNG100-1"`), and [[cosmolike/baryons.c#init_baryons_from_hdf5_file|`init_baryons_from_hdf5_file`]] (a scenario of an HDF5 library), with C linkage. The global instance `bary` is declared here and defined, empty, in `baryons.c`.

### barypara

The loaded scenario, the ratio $S(k,a) = P_\mathrm{hydro}/P_\mathrm{DMO}$ on a $(\log_{10}k,\ a)$ grid, read by [[cosmolike/cosmo3D.c#PkRatio_baryons|`PkRatio_baryons`]]:

| Field | Holds |
| --- | --- |
| `bary.is_Pk_bary` | 1 once a scenario is loaded; 0 after `reset_bary_struct`, when `PkRatio_baryons` returns 1 |
| `bary.Na_bins`, `bary.Nk_bins` | the numbers of scale-factor (snapshot) and wavenumber nodes |
| `bary.a_bins` | $a = 1/(1+z)$ of the snapshots, increasing |
| `bary.logk_bins` | $\log_{10}(k/(h/\mathrm{Mpc}))$, increasing |
| `bary.log_PkR` | $\log_{10}S$ in GSL's layout, `log_PkR[ia*Nk_bins + ik]`, $k$ fastest |
| `bary.T`, `bary.interp2d` | the GSL bilinear type (a static object, never freed) and the interpolator over the three arrays |

All fields are set by the loaders in `baryons.c`; nothing else writes them.
