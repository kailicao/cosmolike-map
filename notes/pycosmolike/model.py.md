## Explanation

**Purpose.** `Model` is the package's top: one point of the parameter space, holding the run's families and calling them in order. A run builds it once from a configuration ([Config](config.py.md#config)) with [Model.from_config](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L108-L112), moves it to each point with [Model.update](#modelupdate), and asks it for the theory vector with [Model.compute_data_vector](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L166-L168):

```python
cfg = Config.from_dataset("path/to/dc1_real", "dc1.dataset")
model = Model.from_config(cfg)
like = Likelihood.from_config(cfg, model.layout)
model.update(params, likelihood_tables(params))
chi2 = like.chi2(model.compute_data_vector(like.mask))
```

(pycosmolike's README, One run). The package is layered by dependency, and `model.py` sits above every family it builds; only [pycosmolike/forecast.py](forecast.py.md) (which builds a `Model` for a forecast's covariance) and the Cobaya adapter, [pycosmolike/cobaya.py](cobaya.py.md), sit above it. [Likelihood](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L29-L322) stands beside it: It is built from the same configuration and the model's layout, and takes the vector the model computes.

**What it holds.** Each family is built from the configuration in `__init__`, and each keeps its own state:

| Attribute | Class | What it holds |
| --- | --- | --- |
| `layout` | [Layout](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/layout.py#L27-L215) | the probes, the angular bins or bands, the pairs, and the blocks' order |
| `survey` | [Survey](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/survey/survey.py#L207-L261) | the footprint and the two samples' $`n(z)`$, fixed for a run |
| `cosmology` | [Cosmology](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/cosmology/cosmology.py#L58-L421) | the parameters and the provider's tables at the current point |
| `halo` | [HaloModel](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L20-L93) | the halo model's choices (not read by DC1's data vectors) |
| `sources` | [Shear](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/shear.py#L17-L330) | the source sample's shear: photo-z, shear calibration, intrinsic alignments |
| `lenses` | [GalaxyDensity](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L21-L327) | the lens sample's density: photo-z, bias, magnification, point mass |
| `two_point` | [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) | the two-point functions and their caches |

`GalaxyDensity` is given the source sample as well as the lens sample: A lens bin with magnification has its Limber range extended to the source sample's near edge ([GalaxyDensity.limber_range](tracers/galaxy_density.py.md#galaxydensitylimber_range)). The model itself keeps only its claim on CosmoLike's global structures and the last point (below).

**The setup** ([Model._setup](#model_setup)). The families write their fixed part into the translation's global structures (the copy that the code in `_translated/` reads), each step doing the work of the interface calls of [cosmolike/generic_interface.cpp](../cosmolike/generic_interface.cpp.md) named in its docstring:

| Step | What it writes | The C it does the work of |
| --- | --- | --- |
| `ownership.claim()`, the version | the model's claim; `accuracy.cosmolike_version` into `pycosmolike.support.settings` | (none) |
| `initial_setup` (the translation's) | every global structure reset | [initial_setup](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinitial_setup) |
| `halo.apply()` | `like.halo_model` | (the defaults of `structs.c`) |
| `layout.apply()` | `like.probe`; in real space `Ntable.Ntheta` and `Ntable.vt`, in Fourier space `like.Ncl`, `like.lrange`, `like.lmax_shear`, and `like.ell`; `tomo.ggl_exclude` | `init_probes`, `init_binning_real_space` (or `init_binning_fourier`), `init_ggl_exclude` |
| `survey.apply_reconstruction()` | the $`n(z)`$ reconstruction settings in `Ntable` | `init_photoz_histogram_akima`, `init_photoz_conventions` |
| `two_point.apply_switches()`, `lenses.apply_switches()`, `sources.apply_switches()` | `like.adopt_limber`, `limits.LMIN_tab`, `limits.LMAX_NOLIMBER`; the HOD and halo-model alignment switches | `init_adopt_limber_gs`, `init_adopt_limber_gg`, `init_include_HOD_GX`, `init_include_halo_IA` |
| `cfg.apply_accuracy()` | `Ntable` | `init_fpt_internal_boost`, `init_nonlimber_accuracy_boost`, `init_ntable_lmax`, `init_accuracy_boost` |
| `cosmology.apply_runmode()` | `pdeltaparams.runmode` | `init_cosmo_runmode` |
| `survey.apply()` | both samples into `redshift`, the lenses first | `init_redshift_distributions_from_files` |
| `layout.set_pairs(survey)`, `layout.apply_pairs()` | the pairs of each probe; the counts in `tomo` | `init_ntomo_powerspectra` and the pair maps of [cosmolike/redshift_spline.c](../cosmolike/redshift_spline.c.md) |
| `tracer.apply_models()` | the alignment model; the bias model | `init_IA_fastpt`, `init_bias` |
| `two_point.setup(...)` | nothing global: the real-space operators and the Limber grids, once per run | the geometry tiers of [xi_pm_tomo](../cosmolike/cosmo2D.c.md#xi_pm_tomo), [w_gammat_tomo](../cosmolike/cosmo2D.c.md#w_gammat_tomo), [w_gg_tomo](../cosmolike/cosmo2D.c.md#w_gg_tomo) |

The module's docstring gives the order as that of the likelihood's [initialize](../roman_real/likelihood/_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize) in cocoa_roman_real, on which the translation's caches depend; the accuracy controls that `initialize` sets before the Limber and HOD switches are set after them here, in one step. The data, mask, and covariance (`init_data_real` there) are not the model's: They are [Likelihood](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L29-L322)'s.

**A point** ([Model.update](#modelupdate)) does the work of `set_cosmo_related`, `set_lens_related`, and `set_source_related` of the same likelihood (each calling the interface's setters, such as [set_cosmological_parameters](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_cosmological_parameters) and [set_nuisance_shear_calib](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_nuisance_shear_calib)): The cosmology takes the provider's tables, then the sources and the lenses take their nuisance parameters by name (`<prefix><name><bin>`). Each family installs only what changed (every part with `force`) and raises its `version` when something did; [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) keeps its tables and sums with the versions of the families they read, so a point that moves only the lens bias recomputes $`\gamma_t`$ and $`w`$ and leaves $`\xi_\pm`$ as it was.

**The data vector** ([Model.compute_data_vector](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L166-L168)) is a new [DataVector](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/datavector.py#L24-L161) at each call; it keeps nothing, the caches being `TwoPoint`'s.

**One model per process.** While the families run on the translation's code, they share CosmoLike's global structures, so one `Model` is active in a process at a time (pycosmolike's `docs/status.md`, The classes). [pycosmolike/support/ownership.py](support/ownership.py.md) keeps which model set the structures up last: `_setup` claims them first, and every later setup (another `Model`, a forecast's covariance, or a covariance made without a model) takes them. `update` and `compute_data_vector` of a model that no longer holds them raise `RuntimeError`, and [Model.activate](#modelactivate) sets the model up again and replays its last point. The code version (`accuracy.cosmolike_version`, "3ab49b0" or "dc1") is written into `pycosmolike.support.settings` at the setup, where the translation reads it, and a model raises if that setting is changed after its setup, since its caches are not keyed on it.

**Checked.** DC1's data vectors in real and Fourier space, computed through `Model`, are frozen references of pycosmolike's `tests/test_references.py`, which the classes give bit for bit (`docs/checks/real-space.md`, `docs/checks/fourier-space.md`).

### Model._check_options

The combinations that CosmoLike's two-point engines stop on, refused at construction with the C's reason, so that a configuration fails before any setup: the HOD galaxy spectra (`tracers.include_HOD_GX` 1) with galaxy-galaxy lensing or clustering outside Limber, and the HOD with TATT alignments in galaxy-galaxy lensing (the checks in [C_gs_tomo_limber_work](../cosmolike/cosmo2D.c.md#c_gs_tomo_limber_work) and [C_gg_tomo_limber_work](../cosmolike/cosmo2D.c.md#c_gg_tomo_limber_work)). `TwoPoint`'s constructor refuses the halo model's alignments outside the combination the C accepts (Limber galaxy-galaxy lensing, no HOD).

### Model._setup

Claims the global structures before anything is written, so that an earlier model's state counts as gone from the first write on. It is called once by `from_config` and again by every `activate` that finds the structures taken.

### Model.update

The lenses' parameters are checked before anything is computed (`GalaxyDensity.check_params`: with the HOD, every HOD parameter present and the galaxy concentration factor positive), so that a bad point changes no state. A dictionary of tables is wrapped in a [TablesProvider](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/cosmology/provider.py#L25-L43). With `tracers.IA_code` 1, the one-loop tables of Python's FAST-PT (`IA_PS`, `bias_PS`) are read from the same tables after the cosmology is installed, and installed in `cosmology.one_loop`; a point without them raises. The point is kept (`_last`) for `activate`.

### Model.require_active

The check every entry point that computes makes first: The model is set up, it still holds the global structures, and the package's code version is the one it was set up with.

### Model.activate

Nothing when the model still holds the global structures. Otherwise it runs the setup again and replays the last `update` with `force`, so that every product is recomputed from the model's own state rather than from what another model left in the global structures or in the translation's caches.
