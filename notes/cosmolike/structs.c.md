## Explanation

**Purpose.** This file defines the twelve global structures declared in [cosmolike/structs.h](structs.h.md) and their default values. Three of them get static initializers (`pdeltaparams`, `cmb`, `limits`); the others start as zeroed C globals and receive their defaults from the reset functions here.

**How it fits.**
- **Who calls it:** [`initial_setup`](generic_interface.cpp.md#cosmolike_interfaceinitial_setup) calls seven of the reset functions (redshift, nuisance, cosmology, tomo, Ntable, like, cmb) at the start of every likelihood's setup; Python reaches it as `ci.initial_setup()` ([roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md)). After that, `initial_setup` sets `like.adopt_limber` and `pdeltaparams.runmode` again itself.
- **Never called:** [`reset_survey_struct`](#reset_survey_struct) and [`reset_pdeltaparams_struct`](#reset_pdeltaparams_struct) (neither is declared in [cosmolike/structs.h](structs.h.md)). `reset_bary_struct`, declared in `structs.h`, is defined in [cosmolike/baryons.c](baryons.c.md).
- **What it calls:** only `free` and `sprintf`.

**Defaults that set the physics.** The values a reader of the other files needs:
- `cosmology.coverH0 = 2997.92458`: the Hubble distance $`c/H_0`$ in $`\mathrm{Mpc}/h`$ ($`c = 299792.458\,\mathrm{km\,s^{-1}}`$ divided by $`100\,\mathrm{km\,s^{-1}\,Mpc^{-1}}`$), the unit of every distance in the computing code.
- `cosmology.rho_crit = 7.4775e+21`: the critical density $`\rho_\mathrm{cr} = 3H_0^2/(8\pi G)`$ in $`(M_\odot/h)/(c/H_0)^3`$; divided by `coverH0`$`^3`$ it is $`2.7752\times10^{11}\,(M_\odot/h)/(\mathrm{Mpc}/h)^3`$ ([cosmolike/structs.h](structs.h.md), [line 188](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.h#L188), gives the formula; $`c/H_0 = 2997.92458\,\mathrm{Mpc}/h`$, `cosmolike/README.md`, [line 563](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L563)).
- `nuisance.c1rhocrit_ia = 0.01389`: the product $`C_1\rho_\mathrm{cr}`$ of the NLA amplitude (Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), Eq. 4.9, write $`C_1\rho_\mathrm{cr}\simeq0.0134`$; question 1). [`set_nuisance_IA`](generic_interface.cpp.md#cosmolike_interfaceset_nuisance_ia) writes the same value again at every call.
- `nuisance.photoz[*][1][*] = 1`: The photo-z stretch parameters default to no stretch; all shifts to 0.
- `limits`: $`a_\mathrm{min} = 1/41`$ ($`z = 40`$, "needed for CMB lensing"), $`k`$ from $`0.02`$ to $`3\times10^6`$ in units of $`H_0/c`$, `LMIN_tab = 20`, `LMAX_NOLIMBER = 150` (the multipole below which the non-Limber path runs, as the Roman yaml files say: "non-Limber below l = 150"), and the halo-mass range $`10^4`$ to $`10^{17}\,M_\odot/h`$.
- `like.adopt_limber`: galaxy clustering non-Limber (0), galaxy–galaxy lensing Limber (1).
- `Ntable`: the grid sizes, "Multiples of 8 (cache line; OpenMP Core usually set to 4/8; AVX2)", as the function's first comment says: `LMAX = 100000`, `N_a = 256`, `N_k_lin = N_k_nlin = 512`, `N_ell = 512` dense and 192 coarse, `Ntheta = 256` (until `init_binning_real_space` sets the real number of angular bins), `NL_Nchi = 512`, `FPT_internal_accuracy_boost = 0.5`, and others commented in place.

**Design.** Reset means "back to defaults", not "free everything": The functions free some arrays (`like.ell`, `tomo.ggl_exclude`, the $`n(z)`$ tables, the CMB arrays, `cosmology.lnPL_cb`, and `cosmology.chi_bucket`) but only set others to NULL (suspected bug 1). A reset also sets the cache keys to 0, so that every table keyed on them is rebuilt at the next use.

## Not called on the paths documented here

- [`reset_survey_struct`](#reset_survey_struct): no caller (the only place that sets `survey.area_conversion_factor` and `survey.n_gal_conversion_factor`); [`reset_pdeltaparams_struct`](#reset_pdeltaparams_struct): no caller.

## Questions for the experts

1. **$`C_1\rho_\mathrm{cr}`$.** The default 0.01389 differs from the $`C_1\rho_\mathrm{cr}\simeq0.0134`$ of Fang et al. (2020a, Eq. 4.9). The comment of [`IA_A1_Z1Z2`](IA.c.md#ia_a1_z1z2) attributes the product to "the SuperCOSMOS normalization (Bridle & King [2007](https://ui.adsabs.harvard.edu/abs/2007NJPh....9..444B))". Is 0.01389 a different normalization ($`\rho_\mathrm{cr}`$ with another $`h`$, or another $`C_1`$), and which value applies? **Our partial reading (Nov 6, 2026, from the papers and code):** The code's 0.01389 is Bridle & King's $`C_1 = 5\times10^{-14}\ (h^2 M_\odot\mathrm{Mpc}^{-3})^{-1}`$ times today's critical density, $`2.775\times10^{11}\ h^2 M_\odot\mathrm{Mpc}^{-3}`$ (Bridle & King 2007, arXiv:0705.0166, Section 2), while Joachimi et al. ([2011](https://ui.adsabs.harvard.edu/abs/2011A%26A...527A..26J), Eq. 6), Krause et al. ([2016](https://ui.adsabs.harvard.edu/abs/2016MNRAS.456..207K), Eq. 7), and Fang et al. (2020a, Eq. 4.9) write 0.0134, 3.5% lower; none of them states how the value is obtained. The difference is degenerate with the sampled $`A_1`$, so it matters only when $`A_1`$ is compared with published values or priors. What remains: Which value applies.

## Tests to run

1. **Keys not reset** (`reset_nuisance_struct`, `reset_Ntable_struct`). Run `initial_setup` twice in one process with different galaxy-bias and gas settings, and compare with a fresh process; the data vectors should agree to machine precision. **Run (Nov 20, 2026), with the translation:** Two models of DC1 in one process, each with the whole setup, with b1 as `B1_PER_BIN_EVOLV` and as DC1's `B1_PER_BIN` (their vectors differ by $`\Delta\chi^2 = 624`$), in either order: Each model built second equals the same model built first, bit for bit. The bias setters redraw `nuisance.random_galaxy_bias` whenever a value differs from the stored one, and the reset zeroes the stored values, so any model with a nonzero bias redraws the key; by the code, a model with every galaxy-bias value 0 would not. No binding of the Roman project sets the gas parameters. **Run (Dec 3, 2026), with the translation:** The whole setup run twice in one process, first with other settings (TATT, the first-order biases times 1.1, magnification biases of 0.3, a vector computed in between), then with DC1's own, gives the fresh process's vector byte for byte. Not varied: the gas settings.

## Bugs, by priority

1. **(d)** **Suspected.** [`reset_cosmology_struct`](#reset_cosmology_struct) sets `cosmology.lnP`, `cosmology.lnPL`, `cosmology.chi`, and `cosmology.G` to NULL without freeing them, while it frees `lnPL_cb` and `chi_bucket` just beside them. A second `initial_setup` in the same process (a notebook that re-initializes, or a test suite) leaks the four tables. **A possible fix:** `free()` each of the four before setting it to NULL, as for `lnPL_cb` (each is one `malloc2d` block, released by a single `free`, [cosmolike/basics.h](basics.h.md)).

### reset_like_struct

Sets `like` to "no data vector": zero bins, no probes (`like.probe[*] = 0`), `like.ell` freed, galaxy clustering non-Limber and galaxy–galaxy lensing Limber, and the four `like.halo_model` choices to 0 (Tinker [2010](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T) mass function and bias, Bhattacharya [2013](https://ui.adsabs.harvard.edu/abs/2013ApJ...766...32B) concentration, NFW profile, as its comment names them). `like.Ndata` is set to 0 here, which `init_data_Mx2pt_N` needs ([cosmolike/generic_interface.hpp](generic_interface.hpp.md): It adds the block sizes to `like.Ndata`).

### reset_cosmology_struct

Sets the constants `coverH0` and `rho_crit` (above), zeroes the parameters, and drops the tables (suspected bug 1). Every distance and density in the core depends on the two constants it sets.

### reset_tomo_struct

Zeroes the pair counts, frees `tomo.ggl_exclude`, and resets `tomo.random_ggl`.

### reset_redshift_struct

Frees the source and lens $`n(z)`$ tables and zeroes the bin counts, ranges, and keys.

### reset_survey_struct

Would set the unit conversions from square degrees to steradians, `area_conversion_factor` $`= 3600\times(2.909\times10^{-4})^2 = (\pi/180)^2`$ (the number $`2.90888\times10^{-4}`$ is one arcminute in radians), and from per square arcminute to per steradian, `n_gal_conversion_factor` $`= 1/(2.909\times10^{-4})^2`$. Nothing calls it (not called on the paths documented here).

### reset_pdeltaparams_struct

Sets the run mode to `"Halofit"`. Nothing calls it.

### reset_nuisance_struct

Zeroes every nuisance array, sets the photo-z stretches to 1, `c1rhocrit_ia` to 0.01389, and the IA model to `NO_IA`, NLA, C FAST-PT. `oneplusz0_ia` is left at 0, so the IA amplitudes of [cosmolike/IA.c](IA.c.md) divide by zero until `set_nuisance_IA` sets the pivot.

### reset_cmb_struct

Frees the CMB-lensing arrays and zeroes the beam and band-power settings.

### reset_Ntable_struct

Sets every grid size and accuracy setting to its baseline (above). `init_accuracy_boost` later scales these baselines; the comments in place record why some values were chosen (for example `FPT_internal_accuracy_boost = 0.5`: "an lsst_y1 scan measured $`\delta^T C^{-1}\delta \le 10^{-9}`$ vs the single-grid path").
