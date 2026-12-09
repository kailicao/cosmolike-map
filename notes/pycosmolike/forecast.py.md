## Explanation

**Purpose.** A forecast's covariance with its survey built as a [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197). [covariance_from_forecast](#covariance_from_forecast) takes the resolved settings of a forecast (the survey, the cosmology, the accuracy, and the Gaussian part's model), builds and moves the model, and returns a [Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890) ready to [compute](covariance/covariance.py.md#covariancecompute). Two functions give the settings of the Roman real-space project: [roman_real_configuration](#roman_real_configuration), the project's own forecast, and [roman_dc1_settings](#roman_dc1_settings), the same with the survey of the Roman data challenge DC1. pycosmolike's `examples/roman_covariance.py` runs the two in turn:

```python
settings = roman_dc1_settings(params)
cov = covariance_from_forecast(settings, folder)
parts = cov.compute()        # gaussian, ssc, cng, total
```

**Why a module of its own.** The package is layered by dependency, and a lower module never imports a higher one. `forecast.py` sits above both `model.py` and `covariance/`, so that `Covariance` takes a model without importing `Model` (the module's docstring).

**What it does the work of.** Outside the C, the core's Python for the covariance (`cosmolike_notebook_utils/covariance/` of cocoa-cosmolike-core, not mapped on this site): its `initialize_forecast`, which installs a forecast's survey in CosmoLike's global structures. Here, the forecast's survey is the families': [Covariance.config_from_forecast](covariance/covariance.py.md#covarianceconfig_from_forecast) turns the settings into a [Config](config.py.md#config) (the $`n(z)`$ files and conventions, the angular bins, the accuracy, NLA or TATT alignments with constant amplitudes, a constant linear bias per lens bin, and Limber galaxy-galaxy lensing), and the model's setup and update write it into the global structures as for a data vector. The Roman settings correspond to `configuration` of cocoa_roman_real's [roman_real_covariance.py](../roman_real/covariance/roman_real_covariance.py.md#configuration), whose base accuracy is in its `covariance/default.yaml`.

**The forecast's point.** The cosmology is one CAMB run of the settings' cosmology with massless neutrinos ([pycosmolike/cosmology/camb_run.py](cosmology/camb_run.py.md)), its power tables refined in $`\log_{10}k`$ by a natural cubic spline ([refine_power_tables](covariance/covariance.py.md#refine_power_tables), the refinement `power_accuracyboost` times the boost); the nuisance parameters are the linear biases, named `forecast_B1_<i>`, and the Gaussian model's alignment amplitudes, `forecast_A1_<i>`, `forecast_A2_<i>`, and `forecast_BTA_<i>`.

**The Roman settings.**

| | `roman_real_configuration` | `roman_dc1_settings` |
| --- | --- | --- |
| Cosmology | $`\Omega_m = 0.3`$, $`\Omega_b = 0.04`$, $`H_0 = 67.32`$, $`n_s = 0.96605`$, $`10^9A_s = 2.1`$, $`w = -1`$, massless neutrinos, Takahashi's Halofit | the point's $`\Omega_m`$, $`\Omega_b`$, $`H_0`$, $`n_s`$, $`10^9A_s`$, massless neutrinos |
| $`n(z)`$ | `data/example1.nz`, lenses and sources | `dc1_real/challenge1.nz`, lenses and sources |
| Survey | 2415 square degrees; 41.3 galaxies per $`\mathrm{arcmin}^2`$ in each catalog, split equally over 8 bins; shape noise 0.30 per component | the same area; the same densities; shape noise 0.26 |
| Linear biases | 1.18, 1.40, 1.55, 1.71, 1.90, 2.15, 2.52, and 2.44 | the point's `roman_B1_1` to `roman_B1_8` |
| Angular bins | 15, logarithmic from 2.5 to 250 arcmin | the same |
| Fourier bands | 15, from 16 rounded logarithmic edges between $`\ell = 30`$ and 4001 | the same |
| Excluded $`\gamma_t`$ pairs | (lens, source) = (6, 0), (7, 0), (7, 1) | the same |
| Radial panels | edges at $`z = 4`$, 2, 1.5, 1, 0.7, 0.4, 0.2, and $`10^{-5}`$ | the same |

**Accuracy.** The base controls (`ROMAN_REAL_ACCURACY`, the project's `covariance/default.yaml`) are resolved by [covariance_accuracy](covariance/accuracy.py.md#covariance_accuracy) with an overall boost of 1, 2, 4, or 8; `low=True` takes the coarse controls of `LOW_ACCURACY` instead ($`\ell_\mathrm{max} = 4096`$, the footprint's spectrum to 4096, 31 intervals of the non-Gaussian table, no power refinement, the non-Limber correction to $`\ell = 100`$).

**Checked.** pycosmolike's `tests/roman_configuration.py` checks that `roman_real_configuration` gives cocoa_roman_real's settings bit for bit (the docstring). DC1's covariance at low and full accuracy, computed from these settings, is a frozen reference of `tests/test_references.py`, and its differences from the C are within the spread of the C's own builds at full accuracy in every block (`docs/checks/covariance.md`).

### covariance_from_forecast

The redshift files are checked to exist before CAMB runs. The forecast's model is set up in CosmoLike's global structures, so it takes them from the process's active `Model`, whose next `update` or `compute_data_vector` raises until its `activate`; `Covariance.compute` sets the forecast's model up again in the same way if another took the structures meanwhile. The CAMB tables are kept on the returned object (`cov.tables`).

### roman_dc1_settings

The challenge's survey set over the project's configuration: the cosmology of the point, with `mnu` set to 0 (the forecast requires massless neutrinos; `Covariance.config_from_forecast` refuses any other value), the challenge's $`n(z)`$ file, densities, and shape noise, and the point's biases. The file name is relative to the folder later given to `covariance_from_forecast`.

### roman_real_configuration

`accuracy_boost` and keyword overrides of the base controls are passed to `covariance_accuracy`; the Gaussian part's model (`gaussian`) goes through [gaussian_model](covariance/covariance.py.md#gaussian_model). Band $`i`$ holds the integers from `band_first[i]` to `band_last[i]`, the edges being `np.rint(np.geomspace(30, 4001, 16))`.
