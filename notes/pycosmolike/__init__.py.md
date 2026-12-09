## Explanation

**Purpose.** The package's top: It names the six objects a user imports from `pycosmolike` and imports nothing else. `from pycosmolike import Config, Model, Likelihood` gives a data vector and its $`\chi^2`$ ([Config](config.py.md#config), [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197), [Likelihood](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L29-L322)); `Covariance`, `covariance_from_forecast`, and `roman_dc1_settings` give a forecast's covariance ([Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890), [pycosmolike/forecast.py](forecast.py.md)).

**Imported when first asked for.** The six names are resolved by the module's [__getattr__](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/__init__.py#L28-L33), which imports the defining module the first time a name is read and keeps the object in the package's namespace, so that the next read is an ordinary attribute. `import pycosmolike` alone therefore imports none of the package's modules, and the three settings read from the environment take effect when the module that reads them is first imported, not when the package is. They are the code version reproduced (`PYCOSMOLIKE_VERSION`, [pycosmolike/support/settings.py](support/settings.py.md)), the number of threads of the parallel kernels (`PYCOSMOLIKE_THREADS`, [pycosmolike/support/accel.py](support/accel.py.md)), and the tables' I/O mode (`PYCOSMOLIKE_IO`, [pycosmolike/support/npyio.py](support/npyio.py.md)).

**The parts, in their order of dependency** (each family's `__init__.py` names the file of each class):

| Module or family | Classes and functions | Role in a run |
| --- | --- | --- |
| [pycosmolike/config.py](config.py.md) | `Config`, `Section` | every setting, by family |
| [pycosmolike/survey/survey.py](survey/survey.py.md) | `Survey`, `Sample`, `Footprint` | the samples' fiducial $`n(z)`$, fixed for a run |
| [pycosmolike/cosmology/cosmology.py](cosmology/cosmology.py.md), [pycosmolike/cosmology/provider.py](cosmology/provider.py.md), [pycosmolike/cosmology/one_loop.py](cosmology/one_loop.py.md), [pycosmolike/cosmology/camb_run.py](cosmology/camb_run.py.md) | `Cosmology`, `Baryons`, `Provider`, `TablesProvider`, `OneLoop`, `camb_tables` | the background, growth, and power-spectrum tables of a point |
| [pycosmolike/halo/halo_model.py](halo/halo_model.py.md) | `HaloModel` | the halo model's choices |
| [pycosmolike/layout.py](layout.py.md) | `Layout` | probes, bins or bands, pairs, and blocks of the vector |
| [pycosmolike/tracers/tracer.py](tracers/tracer.py.md), [pycosmolike/tracers/shear.py](tracers/shear.py.md), [pycosmolike/tracers/galaxy_density.py](tracers/galaxy_density.py.md) | `Tracer`, `Shear`, `GalaxyDensity` | the fields: windows, $`n(z)`$ with photo-z, nuisance |
| [pycosmolike/twopoint/two_point.py](twopoint/two_point.py.md) | `TwoPoint` | the angular spectra and their real-space projections |
| [pycosmolike/datavector.py](datavector.py.md) | `DataVector` | the vector's assembly |
| [pycosmolike/likelihood.py](likelihood.py.md) | `Likelihood` | mask, data, inverse covariance, $`\chi^2`$ |
| [pycosmolike/covariance/covariance.py](covariance/covariance.py.md) | `Covariance` | the covariance's assembly |
| [pycosmolike/model.py](model.py.md) | `Model` | one point: builds the families and calls them in order |
| [pycosmolike/forecast.py](forecast.py.md) | `covariance_from_forecast`, `roman_dc1_settings` | a forecast's covariance |
| [pycosmolike/cobaya.py](cobaya.py.md) | `CosmolikeLikelihood`, `CobayaTables` | the Cobaya adapter (Cobaya optional) |

Beside them, `kernels/` holds the families' numerics (array-in, array-out Numba functions), `support/` the package's own support code (the binary tables, the version setting, the ownership of the global structures, and the threads), and `_translated/` the parts of the translation of the C that the families still run, which the site does not map.

A reader starts with [pycosmolike/model.py](model.py.md), whose setup calls the families in the order of the Roman likelihood's `initialize`.
