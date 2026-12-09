## Explanation

**Purpose.** The Cobaya likelihood class behind every Roman real-space likelihood. It turns a sampled point of CoCoA's parameters into a CosmoLike theory vector and returns the Gaussian log-likelihood

```math
\ln\mathcal{L} = -\tfrac12\chi^2, \qquad \chi^2 = (t-d)^T\,C^{-1}\,(t-d),
```

with $`t`$ the theory vector, $`d`$ the data vector, and $`C`$ the covariance, all restricted to the entries the mask keeps (Krause & Eifler [2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 20). The data vector is the real-space 3x2pt layout, $`[\xi_+^{ij},\xi_-^{ij} \mid \gamma_t^{ij} \mid w^i]`$ (the module docstring; the block sizes and the order are those of [roman_real/interface/interface.cpp](../interface/interface.cpp.md)).

**How it fits.**
- **Who uses it:** the five likelihoods of `likelihood/`, which only pass their probe set to [`initialize`](#_cosmolike_prototype_baseinitialize): [roman_real/likelihood/cosmic_shear.py](cosmic_shear.py.md) (`"xi"`), [roman_real/likelihood/combo_xi_ggl.py](combo_xi_ggl.py.md) (`"xi_ggl"`), [roman_real/likelihood/combo_xi_gg.py](combo_xi_gg.py.md) (`"xi_gg"`), [roman_real/likelihood/combo_2x2pt.py](combo_2x2pt.py.md) (`"2x2pt"`), and [roman_real/likelihood/combo_3x2pt.py](combo_3x2pt.py.md) (`"3x2pt"`). Cobaya, the sampler framework, calls `initialize` once, [`get_requirements`](#_cosmolike_prototype_baseget_requirements) to learn what its theory blocks must provide, and [`logp`](#_cosmolike_prototype_baselogp) at every sampled point. The developers' working notes, `references/python.md` ("Notebooks and notebook wrappers"), name this file's init chain as the reference that the notebook wrappers ([roman_real/interface/cosmolike_roman_real_notebook_wrappers.py](../interface/cosmolike_roman_real_notebook_wrappers.py.md)) must follow.
- **Inputs:** the options of the likelihood's yaml block (Cobaya copies each into an attribute of the same name: `self.accuracyboost`, `self.use_emulator`, …; the class docstring lists the main ones), and the `.dataset` file named by `data_file` in the folder `path`, read with GetDist's `IniFile`: the data-vector, covariance, mask, and $`n(z)`$ file names, `lens_ntomo`, `source_ntomo`, `n_theta`, `theta_min_arcmin`, `theta_max_arcmin`, and for the baryon options `all_sims_hdf5_file` and `baryon_pca_file`. These data files are not in the checkout (`external_modules/data/roman_real` in CoCoA).
- **From Cobaya's theory blocks** (`self.provider`): CAMB's `Pk_interpolator` of total matter (`delta_tot`) and of cold dark matter plus baryons (`delta_nonu`), linear and nonlinear; `comoving_radial_distance`; the parameters `H0`, `omegam`, `omegab`, `As`, `omnuh2` (or `mnu`); optionally the Python FAST-PT tables (`IA_PS`, `bias_PS`), the baryonic suppression `baryon_suppression`, or the data-vector emulators (`cosmic_shear`, `ggl`, `wtheta`).
- **What it calls:** only the compiled module `cosmolike_roman_real_interface` (imported as `ci`), built from [roman_real/interface/interface.cpp](../interface/interface.cpp.md); the page of that file gives, for each Python name, the core function it reaches. Also EuclidEmulator2 (`euclidemu2`) when `non_linear_emul = 1`.
- **Output:** $`\ln\mathcal{L}`$ to Cobaya. Optional files: every theory vector to `print_datavector_file` (two columns, index and value), and with `create_baryon_pca` the principal components to `filename_baryon_pca`.

**Units at the boundary** (the module docstring): CosmoLike takes $`k`$ in $`h/\mathrm{Mpc}`$, $`P(k)`$ in $`(\mathrm{Mpc}/h)^3`$, and $`\chi`$ in $`\mathrm{Mpc}/h`$; CAMB works in $`1/\mathrm{Mpc}`$ and $`\mathrm{Mpc}`$. [`set_cosmo_related`](#_cosmolike_prototype_baseset_cosmo_related) converts: $`\log_{10}k_{[h/\mathrm{Mpc}]} = \log_{10}k_{[1/\mathrm{Mpc}]} - \log_{10}h`$, $`\ln P_{[(\mathrm{Mpc}/h)^3]} = \ln P_{[\mathrm{Mpc}^3]} + 3\ln h`$, $`\chi_{[\mathrm{Mpc}/h]} = h\,\chi_{[\mathrm{Mpc}]}`$.

**The grids** (built once in `initialize`; $`b`$ = `accuracyboost`):
- `z_interp_1D`, for $`\chi(z)`$ and the growth table: three uniform blocks with $`n = 1000 + 250b`$: $`0 \le z \lt{} 3`$ with $`\max(100, 0.8n)`$ nodes, $`3 \le z \lt{} 50.1`$ with $`\max(100, 0.4n)`$, and $`1070 \le z \le 1100`$ with $`\max(50, 0.1n)`$ (the last only for CMB-lensing probes, per the comment).
- `z_interp_2D`, the $`z`$ nodes of the $`P(k,z)`$ tables: $`105m`$ nodes on $`[0,3)`$ and $`34m+1`$ on $`[3, 49.99]`$, with $`m = \min(2^{\lceil\log_2\max(1,b)\rceil}, 16)`$ times `pk_z_refinement`. The long comment explains the choice: CosmoLike interpolates linearly in $`z`$ between exactly these nodes, and nested grids (each finer grid contains the coarser one's nodes) make a larger boost a true refinement, with a residual falling as $`1/m^2`$. CAMB itself always receives the fixed 140-node grid `z_interp_2D_camb` (the $`m = 1`$ grid), because its transfer module accepts at most 256 redshifts; the denser nodes re-evaluate CAMB's $`z`$ spline.
- `log10k_interp_2D`: $`\log_{10}k`$ from $`-4.99`$ to $`2`$ ($`k`$ in $`1/\mathrm{Mpc}`$), $`1250 + 250b`$ nodes.

**The three theory paths** (`use_emulator`, the module docstring):
- `0` (CAMB): CAMB supplies $`P(k,z)`$, growth, and distances; CosmoLike computes every two-point function ([`internal_get_datavector`](#_cosmolike_prototype_baseinternal_get_datavector)).
- `1`: Neural-network emulators return the two-point functions without shear calibration and point mass; CosmoLike only adds those and applies the mask ([`internal_get_datavector_emulator`](#_cosmolike_prototype_baseinternal_get_datavector_emulator)).
- `2` (hybrid): Emulators replace CAMB for distances and $`P(k)`$; CosmoLike computes the projections as for 0.

**One evaluation** (path 0 or 2): `logp` → `get_datavector` → `internal_get_datavector`, which calls
1. `set_cosmo_related`: $`\ln P_\mathrm{lin}`$, $`\ln P_\mathrm{NL}`$, and $`\ln P_{\mathrm{lin},cb}`$ on the (`z_interp_2D`, `log10k_interp_2D`) grid, flattened with the $`z`$ index fastest; the growth $`G(z)`$; $`\chi(z)`$; all handed over with `ci.set_cosmology`, which reaches [`set_cosmological_parameters`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_cosmological_parameters), the power-spectrum setters, [`set_distances`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_distances) and the growth setter (see [roman_real/interface/interface.cpp](../interface/interface.cpp.md), `set_cosmology`), which change `cosmology.random` when their input changes and so trigger the recomputation of CosmoLike's caches;
2. `set_lens_related` (unless the probe set is `"xi"`) and `set_source_related`: the nuisance parameters, by their yaml names;
3. `ci.compute_data_vector_masked` (or its baryon-PC variant): the full-length vector, zeros where the mask is 0;
4. `compute_logp`: $`-\tfrac12`$ `ci.compute_chi2`.

**Nuisance parameters** (prefix `roman`, the module variable `survey`), one per tomographic bin $`i = 1\ldots N`$:

| Yaml name | Default when absent | Binding | Paper's symbol |
| --- | --- | --- | --- |
| `roman_M<i>` | 0 | `set_nuisance_shear_calib` | $`m^i`$ (Krause & Eifler 2017, Eq. 18) |
| `roman_DZ_S<i>`, `roman_DZ_L<i>` | 0 | `set_nuisance_shear_photoz`, `set_nuisance_clustering_photoz` | $`\Delta^i_{z,\mathrm{source}}`$, $`\Delta^i_{z,\mathrm{lens}}`$ (Fang et al. [2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F), §5.1.3) |
| `roman_A1_<i>`, `roman_A2_<i>`, `roman_BTA_<i>` | 0 | `set_nuisance_ia` | IA amplitudes (question 2) |
| `roman_B1_<i>` | 1 | `set_nuisance_bias` | $`b^i_\mathrm{g}`$ (Krause & Eifler 2017, Eq. 9) |
| `roman_B2_<i>`, `roman_BMAG_<i>`, `roman_B3NL_<i>`, `roman_BK_<i>` | 0 | `set_nuisance_bias` | $`b_2`$, $`b^i_\mathrm{mag}`$, $`b_{3\mathrm{nl}}`$, $`b_K`$ |
| `roman_PM<i>` | 0 | `set_point_mass` | point mass, in $`10^{13}\,M_\odot/h`$ |
| `roman_BARYON_Q<i>`, $`i \le 4`$ | 0 | `compute_data_vector_masked_with_baryon_pcs` | amplitudes $`Q_i`$ of the baryonic PCs |

With `use_baryon_pca`, the theory vector becomes $`t + \sum_{i=1}^{4} Q_i\,\mathrm{PC}_i`$, with the four principal components read from `baryon_pca_file` (`npcs = 4`, fixed).

**Design.** CosmoLike keeps its state in C globals ([cosmolike/structs.h](../../cosmolike/structs.h.md)): The `ci.init_*` calls of `initialize` fix it for the run, and every evaluation overwrites the cosmology and nuisance parts with the `ci.set_*` calls. The decorator [`with_omp_threads`](#with_omp_threads) resets OpenMP's thread count before each `set_*` method and `get_datavector`. The code follows the developers' Python contract (the developers' working notes, `references/python.md`): long docstrings with shapes and units. Options missing from a yaml file are read with `getattr(self, name, default)`; those read as plain attributes (`ggl_exclude`, `IA_model`, `bias_model`, `non_linear_emul`, the baryon flags, …) must be in every yaml.

## Not called on the paths documented here

- The imports `scipy`, `sys`, and `math`: never used; [`timer`](#timer): no caller.

## Questions for the experts

1. **No cosmology on the emulator path.** With `use_emulator = 1`, [`internal_get_datavector_emulator`](#_cosmolike_prototype_baseinternal_get_datavector_emulator) calls `set_cosmo_related` before adding the point mass ("The point-mass term needs the lens parameters and the cosmology"), but `set_cosmo_related` sets nothing when `use_emulator == 1`; `H0` and `comoving_radial_distance`, which `get_requirements` asks for exactly on this path, are never handed to CosmoLike, although the module has a `set_distances` binding ([roman_real/interface/interface.cpp](../interface/interface.cpp.md)). See suspected bug 1. Does this path need a call of `ci.set_distances`?
2. **The IA parameters are not per bin.** `set_source_related`'s docstring speaks of "the intrinsic-alignment amplitudes `roman_A1_<i>`" for "each source bin i". With `IA_redshift_evolution: 3` (`IA_REDSHIFT_EVOLUTION`, the Roman yaml files' choice), [`set_nuisance_IA`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_nuisance_ia) reads the first vector as $`(a_1, \eta_1)`$ = (`roman_A1_1`, `roman_A1_2`), and the other entries are not used ([cosmolike/IA.c](../../cosmolike/IA.c.md), the table of `nuisance.IA`; the notebook wrappers' comments say "NLA amplitude", "NLA redshift power-law index"). Should the docstring say so? **Our reading (Nov 6, 2026, from the papers and code):** No, they are not per bin: Under `IA_REDSHIFT_EVOLUTION` [`set_nuisance_IA`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_nuisance_ia) reads (`roman_A1_1`, `roman_A1_2`) as $`(a_1, \eta_1)`$ and ignores the others, so the docstring should say so.
3. **`create_baryon_pca` at every evaluation.** With `create_baryon_pca`, `internal_get_datavector` recomputes the principal components and rewrites `filename_baryon_pca` at every call. Is this mode for single evaluations only (`evaluate` sampler)? The `filename_baryon_pca` of three yaml files, `cosmic_shear.yaml`, `combo_xi_ggl.yaml`, and `combo_3x2pt.yaml`, points to another project, `./projects/desy1xplanck/chains/pca.txt`; only `combo_2x2pt.yaml` and `combo_xi_gg.yaml` point to `./projects/roman_real/chains/pca.txt`. Should all five point to `roman_real`?
4. **The $`k`$ grid of the Python FAST-PT tables.** With `IA_code = 1`, [`set_cosmo_related`](#_cosmolike_prototype_baseset_cosmo_related) passes the first and last samples of the table's $`k`$ row as `kmin` and `kmax` (`FPT_kmin, FPT_kmax = FPTIA[-2,0], FPTIA[-2,-1]`) to [`set_IA_PS`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_ia_ps) and [`set_bias_PS`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_bias_ps), while the C's readers of these tables take `kmax` as one step beyond the last sample (the comment in [cosmolike/covariances/ia_cov.c](../../cosmolike/covariances/ia_cov.c.md), above its reading of `FPTIA.krange`), as the C's own tables are built. Which $`k`$ grid does the Python FAST-PT theory block use, and is its last node meant as $`k_\mathrm{max}`$? The block is in neither checkout. If its $`k`$ row is logarithmically uniform, as FAST-PT's grids are, its $`N`$ nodes span $`N-1`$ steps while the readers divide the span from `kmin` to `kmax` by $`N`$, so every sample is read up to one step off. **Run (Nov 20, 2026), with the C, TATT, a table made with Python FAST-PT 4.1.1 on the C's grid:** Passing the last sample as `kmax`, as here, against `kmax` one step beyond it changes DC1's real-space vector by $`\Delta\chi^2 = 0.09`$ under DC1's covariance (up to 0.10 of an error bar). **Run (Dec 3, 2026), with the C:** With the translation's own tables installed, `IA_code` 1 and 0 differ by up to 0.12 error bars, and by $`4\times10^{-13}`$ (the bias table) with `kmax` one step beyond the last sample ([cosmolike/covariances/ia_cov.c](../../cosmolike/covariances/ia_cov.c.md), test 1).

## Tests to run

1. **`ns` is read but not requested** (`set_cosmo_related`). Run with `non_linear_emul = 1` and `ns` fixed rather than sampled, and with no other component requesting it; `get_param("ns")` should either return the value or fail, which shows whether `get_requirements` must list it.
2. **Failures of the baryonic suppression** (`set_cosmo_related`). Run one evaluation on the hybrid path (`use_emulator = 2`) with `external_baryon_suppression: True`, and check the log and the data vector; if the suppression is missing, the chain runs without baryons.
3. **The redshift keys of the suppression** (`set_cosmo_related`). Run an evaluation with the theory block and check that every requested redshift is found in the suppression dictionary; a miss shows that exact float keys are not guaranteed.
4. **The emulator path's fixed accuracy** (`initialize`, `init_accuracy_boost(0.35, -1)`). Compute the point-mass term at boost 0.35 and at 1; the data vector should change by less than 0.1%. **Run (Nov 20, 2026), with the translation, the point mass at $`10^{13}\,M_\odot/h`$ in every lens bin:** The term at boost 0.35 differs from that at boost 1 by 0.3% to 1.5% in the pairs whose source bin is the lens bin, and by at most $`3\times10^{-4}`$ where the source bin lies behind it; replacing only the term by its value at 0.35, as the emulator path computes it, shifts those $`\gamma_t`$ entries by up to 1.6 error bars ($`\Delta\chi^2 = 8.5`$ under DC1's covariance). The term is linear in the amplitude, so at boost 0.35 it is not accurate to 0.1% for a point mass of that size. **Run (Dec 4, 2026), with the C:** The point-mass term at boost 0.35 differs from that at boost 1 by a median $`1.2\times10^{-4}`$ of itself and by more than 0.1% in 186 of 530 entries; at PM values that move $`\gamma_t`$ by about one error bar, a few thousandths of one (scaled).

## Bugs, by priority

1. **(b)** **Suspected.** With `use_emulator = 1` and a nonzero point mass (`roman_PM<i>`) for a probe set containing $`\gamma_t`$, the point-mass term is computed by [`PointMass::get_pm`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfacepointmassget_pm), which first reads $`\chi(a)`$ of the lens bin's mean redshift ([`chi`](../../cosmolike/cosmo3D.c.md#chi)), then the lensing efficiency `g_tomo`, itself built from $`\chi`$. No distance table was ever handed to CosmoLike on this path (question 1): `cosmology.chi` is still `NULL` and `cosmology.chi_nz` 0, as `initial_setup` left them ([cosmolike/structs.c](../../cosmolike/structs.c.md), `reset_cosmology_struct`). [`chi_all`](../../cosmolike/cosmo3D.c.md#chi_all) then reads `cosmology.chi[0][-3]`, a null pointer: The run stops with a segmentation fault at the first such sample, rather than giving silently altered values. **Run (Dec 3, 2026):** On the C's bindings, the emulator path's setup with a nonzero point mass and no distance table ends the process with a segmentation fault in `chi_all`, called from `PointMass::get_pm` (the emulators themselves were not run). **A possible fix:** On the emulator path, when the point mass is used, call `ci.set_distances(z=self.z_interp_1D, chi=h*chi)`, with $`\chi`$ from `comoving_radial_distance` (in $`\mathrm{Mpc}`$, hence the factor $`h`$), which `get_requirements` already requests; or stop with an error when a nonzero point mass is used with `use_emulator = 1`.
2. **(c)** **Suspected.** With `external_baryon_suppression` on the hybrid path, or whenever the theory block fails, the evaluation continues without (or with part of) the suppression, and only a log line tells (Tests to run, 2). **A possible fix:** Add `baryon_suppression` to the hybrid path's requirements, and raise a `LoggedError` instead of logging, both for a failed retrieval and for a missing redshift.

### (module level)

Imports, the compiled module `ci` (on `PYTHONPATH` through `scripts/start_roman_real.sh`, per the comment), `COSMOLIKE_OMP_THREADS` (the user's `OMP_NUM_THREADS`, read once at import, 1 if unset) and `survey = "roman"`, the prefix of every nuisance-parameter name.

### timer

A context manager that prints the wall-clock time of a `with timer(label):` block. Not called anywhere; a tool for manual timing.

### with_omp_threads

A decorator: The wrapped method first calls `ci.set_omp_threads(COSMOLIKE_OMP_THREADS)`. The docstring gives the reason: Some Python libraries call `omp_set_num_threads(1)` silently, and the setting is process-wide, so CosmoLike's OpenMP loops would otherwise run on one core. The binding also keeps OpenBLAS at one thread (see [roman_real/interface/interface.cpp](../interface/interface.cpp.md), `set_omp_threads`).

### with_omp_threads.wrapper

The replacement function: resets the thread count, then calls the wrapped method unchanged.

### _cosmolike_prototype_base

The likelihood class, a Cobaya `DataSetLikelihood`. Its leading underscore marks it as internal: Yaml files name its five children. The class docstring lists the main yaml options.

### _cosmolike_prototype_base.initialize

Called once, with the probe set. In order:
1. reads the `.dataset` file;
2. builds `z_interp_1D`, `z_interp_2D`, `z_interp_2D_camb`, and `log10k_interp_2D` (Explanation); a `pk_z_refinement` that is not a positive integer raises `LoggedError`;
3. `ci.initial_setup` (resets the globals, [`initial_setup`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinitial_setup)), `init_probes`, `init_binning` (`Ntable.Ntheta`, `Ntable.vt`), `init_ggl_exclude` (`tomo.ggl_exclude`, the pairs flattened to `l0, s0, l1, s1, …`), the log level;
4. the $`n(z)`$ options (`photoz_histogram_akima` 0 or 1, its factor 3, 5, or 7, both checked; `photoz_interpolation_type`, `photoz_zmid_convention`), the C FAST-PT and non-Limber boosts, the Limber switches (`adopt_limber_gs`, `adopt_limber_gg`; 0 = non-Limber below $`\ell = 150`$, per the comment), `include_HOD_GX`, `include_halo_IA`;
5. path 1: the $`n(z)`$ files, `init_data_real`, and a low accuracy (Tests to run, 4), and nothing else;
6. paths 0 and 2: `init_ntable_lmax(lmax)`, `init_accuracy_boost(accuracyboost, integration_accuracy)`, the nonlinear run mode, the $`n(z)`$ (from files, or with `external_nz_modeling` kept in Python as `self.lens_nz`, `self.source_nz` and re-sent at every sample), `init_data_real` (data, mask, covariance; `like.Ndata`), `init_IA` (with `IA_code` forced to 0 for NLA, so that the Python FAST-PT block is not requested), `init_bias` unless the probe set is `"xi"`, the EuclidEmulator2 object, and the baryon options;
7. with `use_baryon_pca`, loads the PC file into `ci.set_baryon_pcs`.

The baryon options exclude each other in the order the comment gives (`create_baryon_pca`, then `external_baryon_suppression`, then `add_baryons_on_dv`): The code switches off the flags a higher option excludes. `add_baryons_on_dv` contaminates $`P(k)`$ with the simulation `which_bsims_add_on_dv` through `init_baryons_contamination`.

### _cosmolike_prototype_base.get_requirements

Returns the dictionary of products the theory blocks must compute. Path 1: the emulators of the probe set, plus `H0` and $`\chi(z)`$ on `z_interp_1D` when $`\gamma_t`$ is in the set (never used: question 1). Path 2: `As`, `H0`, `omegam`, `omegab`, `mnu`, $`P(k,z)`$ of `delta_tot` on `z_interp_2D_camb` up to $`k_\mathrm{max}`$ = `kmax_boltzmann` $`\times`$ `accuracyboost` (in $`1/\mathrm{Mpc}`$), and $`\chi(z)`$. Path 0: the same, without `mnu` (unless `non_linear_emul = 1`), plus `omnuh2`, the `delta_nonu` spectrum, CAMB's `Cl` (`tt`; the comment: "DONT REMOVE THIS - SOME WEIRD BEHAVIOR IN CAMB WITHOUT WANTS_CL") and, with `external_baryon_suppression`, $`S(k,z)`$ on `z_interp_2D` and $`k`$ = `10**log10k_interp_2D` in $`1/\mathrm{Mpc}`$. Both paths add the Python FAST-PT tables when `IA_code = 1` and the EuclidEmulator2 inputs when `non_linear_emul = 1`.

### _cosmolike_prototype_base.set_cosmo_related

Hands the sample's cosmology to CosmoLike (paths 0 and 2; nothing on path 1).

- **Linear spectrum:** $`\ln P_\mathrm{lin}`$ of `delta_tot` from Cobaya's interpolator (extrapolated between $`k = 10^{-6}`$ and $`250\,b`$ $`1/\mathrm{Mpc}`$), on (`z_interp_2D`, $`k`$), flattened in Fortran order ($`z`$ fastest), plus $`3\ln h`$.
- **Nonlinear spectrum:** `non_linear_emul = 2` takes the theory code's nonlinear $`P`$; `non_linear_emul = 1` takes, for $`z \lt{} 10`$, $`\ln P_\mathrm{NL} = \ln P_\mathrm{lin} + \ln B(k,z)`$ with the EuclidEmulator2 boost $`B`$, interpolated linearly in $`\log_{10}k`$, extrapolated above $`9.4\,h/\mathrm{Mpc}`$ and set to $`B = 1`$ below $`8.73\times10^{-3}\,h/\mathrm{Mpc}`$; above $`z = 10`$ the theory code's nonlinear $`P`$. Any other value raises `LoggedError`.
- **Growth** on `z_growth`, the part of `z_interp_1D` up to `z_interp_2D[-1]`, at the single wavenumber $`k_g`$ = `growth_k` (default $`0.05/\mathrm{Mpc}`$):
  
  $$\displaystyle G(z) = \frac{\sqrt{P\_\mathrm{lin}(k\_g,z)/P\_\mathrm{lin}(k\_g,0)}\\,(1+z)}{\sqrt{P\_\mathrm{lin}(k\_g,z\_n)/P\_\mathrm{lin}(k\_g,0)}\\,(1+z\_n)}, \qquad z\_n = 49.99,$$
  
  that is $`D(z)/a`$ normalized at $`z_n`$; the comment says CosmoLike's `growfac` divides by $`G(0)`$, so that $`D(0) = 1`$. The comment explains `growth_k` (sub-horizon, away from dark-energy perturbations) and the dense grid, citing the developers' working notes, `references/growth_factor_measurements.md`.
- **Baryons:** With `external_baryon_suppression`, $`\ln S(k,z_i)`$ is added to the row of $`\ln P_\mathrm{NL}`$ at each $`z_i`$ (the slice `[i::n_z2D]`) (Tests to run, 2 and 3).
- **Neutrinos:** [`get_neutrino_inputs`](#_cosmolike_prototype_baseget_neutrino_inputs) gives $`\Omega_\nu h^2`$ and $`\ln P_{\mathrm{lin},cb}`$.
- Then `ci.set_cosmology` with $`\Omega_m`$, $`\Omega_b`$, $`\Omega_\nu h^2`$, $`H_0`$, the $`k`$ grid in $`h/\mathrm{Mpc}`$, the three spectra, $`G`$ on `z_growth`, and $`\chi`$ on `z_interp_1D` in $`\mathrm{Mpc}/h`$; with `IA_code = 1`, also the Python FAST-PT tables through `set_IA_PS` and `set_bias_PS` (row `-2` of the IA table holds $`k`$, whose ends give `kmin`, `kmax`).

### _cosmolike_prototype_base.get_neutrino_inputs

Returns $`(\Omega_\nu h^2, \ln P_{\mathrm{lin},cb})`$. On the CAMB path, CAMB's `omnuh2` and its `delta_nonu` linear spectrum, converted as $`P_\mathrm{lin}`$. On the hybrid path, whose emulators were trained at $`m_\nu = 0.06\,\mathrm{eV}`$ and have no cb spectrum (the docstring), $`\Omega_\nu h^2 = m_\nu\,(3.046/3)^{0.75}/94.0708`$ and
```math
P_{\mathrm{lin},cb} = \frac{P_\mathrm{lin}}{(1-f_\nu)^2}, \qquad f_\nu = \frac{\Omega_\nu h^2}{\Omega_m h^2},
```
the ratio far above the free-streaming scale, an approximation on cluster scales (the docstring, which points to `projects/des_cluster/README.md` for its size).

### _cosmolike_prototype_base.set_source_related

Sets the shear calibration $`m^i`$ always; on paths 0 and 2 also the source photo-z shifts and the IA parameters (question 2), re-sending a copy of the source $`n(z)`$ first with `external_nz_modeling` (the comment marks where a user function would modify it). Missing names count as 0.

### _cosmolike_prototype_base.set_lens_related

Sets the point mass always; on paths 0 and 2 also the five galaxy-bias vectors (`roman_B1_<i>` defaults to 1, the others to 0) and the lens photo-z shifts, re-sending a copy of the lens $`n(z)`$ first with `external_nz_modeling`.

### _cosmolike_prototype_base.compute_logp

$`\ln\mathcal{L} = -\tfrac12\chi^2`$, with $`\chi^2`$ from `ci.compute_chi2` ([`IP::get_chi2`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceipget_chi2)), on the unmasked entries and with the masked inverse covariance that `init_data_real` loaded. The constant normalization is left out.

### _cosmolike_prototype_base.logp

The method Cobaya calls at every point: `compute_logp(get_datavector(**params))`.

### _cosmolike_prototype_base.get_datavector

Chooses the path (emulator or not) and returns the full-length theory vector as a float64 array, masked entries 0.

### _cosmolike_prototype_base.internal_get_datavector_emulator

Path 1. Reads the point-mass amplitudes; when the probe set has $`\gamma_t`$ and one of them is nonzero, calls `set_lens_related` and `set_cosmo_related` (which sets nothing here: question 1 and suspected bug 1); always `set_source_related`. Places the emulators' blocks at their offsets in a zero vector of length $`n_\xi + n_{\gamma_t} + n_w`$ (sizes from `ci.compute_data_vector_3x2pt_real_sizes`), checking each block's length. Then `ci.compute_add_fpm_3x2pt_real_any_order` (or its `_with_pcs` variant) multiplies by the shear-calibration factors, adds the point mass when a PM is nonzero (`force_exclude_pm = 0`), and zeroes the masked entries ([`compute_add_calib_and_set_mask_Mx2pt_N`](../../cosmolike/generic_interface.hpp.md#cosmolike_interfacecompute_add_calib_and_set_mask_mx2pt_n)). Optionally writes the vector to `print_datavector_file`.

### _cosmolike_prototype_base.internal_get_datavector

Paths 0 and 2: `set_cosmo_related`, then `set_lens_related` (not for `"xi"`), and `set_source_related`, then the masked theory vector (`ci.compute_data_vector_masked`, or `compute_data_vector_masked_with_baryon_pcs` with $`Q_i`$ = `roman_BARYON_Q<i>`). With `create_baryon_pca`, first computes and saves the PCs of the simulations `baryon_pca_select_sims` (question 3). Returns a list; `get_datavector` converts it.
