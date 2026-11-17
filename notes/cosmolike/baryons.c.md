## Explanation

**Purpose.** This file holds the baryonic-feedback scenarios and loads one of them into the global structure `bary` ([`barypara`](baryons.h.md#barypara)). A scenario is the ratio of the matter power spectrum of a hydrodynamical simulation to that of its dark-matter-only (DMO) twin, run from the same initial conditions,

```math
S(k,a) = \frac{P_\mathrm{hydro}(k,a)}{P_\mathrm{DMO}(k,a)},
```

tabulated as $`\log_{10}S`$ on a grid of $`\log_{10}k`$ (in $`h/\mathrm{Mpc}`$) and redshift. Once a scenario is loaded, the nonlinear matter power spectrum of [cosmolike/cosmo3D.c](cosmo3D.c.md) is multiplied by $`S`$, which contaminates a data vector with baryonic effects. Almost all of the file's 10,097 lines are the eleven compiled-in tables; the code is four functions at the end.

**How it fits.**
- **Inputs:** the tables compiled into the file (below), or an HDF5 library file named by the caller (`baryons_logPkR.h5`, in a project's `data` folder according to the code's comment; [`init_baryons_from_hdf5_file`](#init_baryons_from_hdf5_file)).
- **Who calls it:** `init_baryons_contamination`, two overloads in [cosmolike/generic_interface.cpp](generic_interface.cpp.md), which turn the user's label (case-insensitive, e.g. `"owls_agn_t85"`) into a name and a tag and call [`init_baryons`](#init_baryons) (the old interface, the compiled-in tables) or [`init_baryons_from_hdf5_file`](#init_baryons_from_hdf5_file) (the new one). The PCA of baryonic scenarios in [cosmolike/generic_interface.hpp](generic_interface.hpp.md) loads each scenario in turn, computes a data vector, and calls [`reset_bary_struct`](#reset_bary_struct) to go back to the DMO case.
- **Readers of `bary`:** [`PkRatio_baryons`](cosmo3D.c.md#pkratio_baryons) evaluates the interpolator, $`S = 10^{\mathrm{interp}(\log_{10}k,\,a)}`$, after converting $`k`$ from code units to $`h/\mathrm{Mpc}`$ ($`k/`$`cosmology.coverH0`), and returns 1 when `bary.is_Pk_bary` is 0; [`p_nonlin`](cosmo3D.c.md#p_nonlin) and [`p_nonlin_at_a`](cosmo3D.c.md#p_nonlin_at_a) multiply by it when `bary.is_Pk_bary == 1`.
- **Caches:** Loading or unloading a scenario changes no cache key. The caller must bump `cosmology.random` itself for cached spectra to be recomputed, as the PCA code does before each scenario (suspected bug 3).

**The compiled-in tables** (the comment at [lines 70–124](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/baryons.c#L70-L124)). For each scenario `X`: `zBins_X[Na]`, the snapshot redshifts, decreasing to $`z=0`$; `logkBins_X[Nk]`, $`\log_{10}(k/(h/\mathrm{Mpc}))`$, increasing from $`k = 5\times10^{-4}`$ to $`1500\,h/\mathrm{Mpc}`$; and `logPkR_X[Nk][Na]`, $`\log_{10}S`$, a row per wavenumber.

| Label (argument of `init_baryons`) | Simulation | Tables `X` | $`N_k \times N_a`$ |
| --- | --- | --- | --- |
| `TNG100-1` | IllustrisTNG (TNG100) | `TNG100` | $`325 \times 13`$ |
| `HzAGN-1` | Horizon-AGN | `HzAGN` | $`675 \times 11`$ |
| `mb2-1` | MassiveBlack-II | `mb2` | $`350 \times 21`$ |
| `illustris-1` | Illustris | `illustris` | $`323 \times 23`$ |
| `eagle-1` | EAGLE | `eagle` | $`309 \times 13`$ |
| `owls_AGN-1`, `-2`, `-3` | cosmo-OWLS AGN, $`\Delta T_\mathrm{heat} = 10^{8.0}`$, $`10^{8.5}`$, $`10^{8.7}\,\mathrm{K}`$ | `cowls_AGN_T80`, `_T85`, `_T87` | $`326 \times 15`$ |
| `BAHAMAS-1`, `-2`, `-3` | BAHAMAS, $`\Delta T_\mathrm{heat} = 10^{7.8}`$, $`10^{7.6}`$, $`10^{8.0}\,\mathrm{K}`$ | `BAHAMAS_T78`, `_T76`, `_T80` | $`380 \times 15`$ |

$`\Delta T_\mathrm{heat}`$, the temperature increase given to gas heated by AGN feedback, sets the feedback strength. The variants of a suite share one redshift array (`zBins_cowls_AGN`, `zBins_BAHAMAS`). Following the comment, the rows of each table cover three ranges of $`k`$: below the smallest $`k`$ of the simulation box ($`0.016`$ to $`0.22\,h/\mathrm{Mpc}`$), padding that takes $`S`$ to 1 at $`k = 5\times10^{-4}\,h/\mathrm{Mpc}`$; up to $`31\,h/\mathrm{Mpc}`$ ($`32`$ for Horizon-AGN), the measured ratio; above that, up to $`1500\,h/\mathrm{Mpc}`$, not simulation data but the continuation of a quadratic in $`\log_{10}k`$ fitted to $`\log_{10}S`$ at $`10 \lt{} k \lt{} 30\,h/\mathrm{Mpc}`$ (the comment cites Huang et al. [2019](https://ui.adsabs.harvard.edu/abs/2019MNRAS.488.1652H), arXiv:1809.01146, App. B), where $`S`$ rises, at $`z=0`$ up to 220 for `BAHAMAS_T76`.

**The HDF5 library** holds, after the comment above [`init_baryons_from_hdf5_file`](#init_baryons_from_hdf5_file), the same eleven scenarios and the 400 ANTILLES runs of Salcido et al. ([2023](https://ui.adsabs.harvard.edu/abs/2023MNRAS.523.2247S), arXiv:2305.09710), in groups `/<sim>/zBins` and `/<sim>/logkBins` (each with its length as an attribute, `Na_bins`, `Nk_bins`) and `/<sim>/logPkR/sim<tag>`, stored as `float`.

**The interpolation.** Both loaders store $`a_i = 1/(1+z_i)`$, increasing, as GSL requires, and the table transposed into GSL's layout, `log_PkR[i*Nk_bins + j]` $`= \log_{10}S(k_j, a_i)`$, then build a bilinear `gsl_interp2d` in $`(\log_{10}k,\ a)`$. `PkRatio_baryons` evaluates it with `gsl_interp2d_eval_extrap_e`, so outside the grid (redshifts above the first snapshot, $`k`$ outside $`5\times10^{-4}`$ to $`1500\,h/\mathrm{Mpc}`$) the bilinear form of the edge cell is extended.

**Design.** One scenario at a time, held in the global `bary`; the comment notes that $`S`$ is applied at the same $`k`$ in $`h/\mathrm{Mpc}`$ whatever the sampled cosmology, although each simulation has its own $`h`$ (it cites Huang et al. [2021](https://ui.adsabs.harvard.edu/abs/2021MNRAS.502.6010H), arXiv:2007.15026, sec. 2.1). Every failure stops the program with `log_fatal` and `exit(1)`.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **No cache invalidation on loading a scenario.** Compute the nonlinear spectra and $`C_\ell`$ tables, load a baryonic scenario without bumping `cosmology.random`, and recompute; the result should equal a fresh run with the scenario loaded first. A difference shows that loading must bump the cache key. **Run (Nov 18, 2026):** The recomputed vector is the cached one, unchanged; see suspected bug 3.
2. **Extrapolation in redshift** (above $`z = 3.71`$ for TNG100, $`z = 3`$ for OWLS and BAHAMAS). Compare the lensing spectra with the ratio extrapolated linearly in $`a`$, held at its last snapshot, and set to 1 beyond it; differences above 0.1% of the baryonic effect itself show that the choice matters.
3. **The extrapolated large-$`k`$ rows** (above about $`30\,h/\mathrm{Mpc}`$). Cap the ratio at its value at $`30\,h/\mathrm{Mpc}`$ and recompute $`\xi_\pm`$ and $`C_\ell`$ at the smallest scales used; a change above 0.1% shows that these rows are reached and matter.
4. **Bilinear interpolation in $`a`$.** Interpolate the ratio in $`\ln a`$ (or $`z`$) instead of $`a`$ between the unevenly spaced snapshots (Horizon-AGN, say) and compare the shear spectra; differences below 0.1% of the baryonic effect make the choice immaterial.
5. **HDF5 sizes not checked** (`init_baryons_from_hdf5_file`, suspected bug 1). Load a file whose datasets are shorter than its `Na_bins` and `Nk_bins` attributes; the loader should stop, not read past the buffers.

## Bugs, by priority

1. **(d)** **Suspected.** **A dataset larger than its attribute overflows the buffer.** In `init_baryons_from_hdf5_file`, `tmp` is allocated with `Na_bins`, `Nk_bins`, or `Nk_bins*Na_bins` floats taken from the attributes, then `H5Dread(…, H5S_ALL, H5S_ALL, …)` writes the whole dataset into it. A library file whose attribute disagrees with its dataset writes past the buffer. **A possible fix:** Read the dataset's dataspace (`H5Dget_space`, `H5Sget_simple_extent_dims`) and stop unless its size equals the attribute's value (and $`N_k N_a`$ for `logPkR`).
2. **(d)** **Suspected.** **Error paths leak the open file and leave `bary` half filled.** Several error branches of `init_baryons_from_hdf5_file` exit without closing `fid` or `dtset` (the `logkBins` and `logPkR` dataset-open failures), and `log_fatal(gsl_strerror(status))` passes a message as a format string. Harmless today, since every branch calls `exit(1)`, but fragile if the errors are ever made recoverable. **A possible fix:** one cleanup path (close handles, `reset_bary_struct`) before returning an error, and `log_fatal("%s", gsl_strerror(status))`.
3. **(c)** **Suspected.** **Loading or unloading a scenario leaves the cached data vector in place.** [`reset_bary_struct`](#reset_bary_struct) ([lines 39–65](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/baryons.c#L39-L65)), [`init_baryons`](#init_baryons), and [`init_baryons_from_hdf5_file`](#init_baryons_from_hdf5_file) change what [`p_nonlin`](cosmo3D.c.md#p_nonlin) returns ([cosmolike/cosmo3D.c](cosmo3D.c.md), [line 856](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L856)) but redraw no cache key. The real-space functions of [cosmolike/cosmo2D.c](cosmo2D.c.md) keep their tables until `cosmology.random`, a nuisance key, or `Ntable.random` changes (for [`xi_pm_tomo`](cosmo2D.c.md#xi_pm_tomo), [lines 1034–1038](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D.c#L1034-L1038)), and `set_cosmology` redraws `cosmology.random` only when its inputs change. The Roman module exposes `reset_bary_struct` and `init_baryons_contamination` directly ([roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md)). So a data vector computed after either call, at the same cosmology and nuisance parameters, is the cached one: at the DC1 maximum-likelihood point (the Roman real-space build), `compute_data_vector_masked` after `init_baryons_contamination("TNG100-1", …)` returned the uncontaminated vector bit for bit, and after `reset_bary_struct()` the TNG100-1 vector bit for bit (up to 14% from the uncontaminated one); after the cosmology was changed and set back, each call took effect. The code's own callers avoid this: [`compute_baryon_pcas_Mx2pt_N`](generic_interface.hpp.md#cosmolike_interfacecompute_baryon_pcas_mx2pt_n) redraws `cosmology.random` by hand around each scenario, the likelihood loads its scenario once, before any vector, and the notebook helpers' [`_set_state`](../roman_real/interface/cosmolike_roman_real_notebook_wrappers.py.md#_set_state) calls `init_ntable_lmax`, which redraws `Ntable.random`, at every evaluation. **A possible fix:** Redraw `cosmology.random` in `reset_bary_struct` and at the end of both loaders (or in the two `init_baryons_contamination` overloads and the binding of `reset_bary_struct`).

### reset_bary_struct

Unloads the scenario: frees `bary.a_bins`, `bary.logk_bins`, `bary.log_PkR`, and the GSL interpolator, zeroes the sizes, and sets `bary.is_Pk_bary = 0`, after which `PkRatio_baryons` returns 1. Called first by both loaders, and by the PCA code to return to the DMO spectrum. It redraws no cache key, so cached spectra keep the scenario they were computed with (suspected bug 3).

### set_baryon_arrays_generic

Copies one compiled-in scenario into `bary`: $`a_i = 1/(1+z_i)`$, the $`\log_{10}k`$ nodes, and $`\log_{10}S`$ transposed from `logPkR[j][i]` into GSL's layout with `gsl_interp2d_set`; then builds the bilinear interpolator. `logPkR` is a C99 variable-length-array parameter, so its row length `nzbins` comes before it in the argument list. The caller must have set `bary.Nk_bins` and `bary.Na_bins` to the table's dimensions; nothing checks them against the arrays.

### init_baryons

Loads a compiled-in scenario by its label (`"TNG100-1"`, `"owls_AGN-2"`, …, case-sensitive; table above): `reset_bary_struct`, the hard-coded dimensions, [`set_baryon_arrays_generic`](#set_baryon_arrays_generic), then `bary.is_Pk_bary = 1`. An unknown label stops the program.

### init_baryons_from_hdf5_file

Loads scenario `tag` of group `sim` from the HDF5 library `allsims`: the redshifts (converted to $`a`$) and the $`\log_{10}k`$ nodes with their lengths from the attributes, then the table `/<sim>/logPkR/sim<tag>`, read as `float`, row-major $`[N_k][N_a]`$, and set into the GSL layout in an OpenMP loop. Builds the bilinear interpolator and sets `bary.is_Pk_bary = 1`. The only way to reach the ANTILLES runs.
