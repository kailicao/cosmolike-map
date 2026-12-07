## Explanation

**Purpose.** The survey adapter of the Roman covariance: the project's choices of survey, cosmology, and accuracy, in a form the shared covariance code takes. The covariance notebook (`EXAMPLE_EVALUATE_COVARIANCE.ipynb`) and the command-line runner [roman_real/covariance/compute_covariance.py](compute_covariance.py.md) share it. [`configuration`](#configuration) returns every choice, [`initialize`](#initialize) installs them in the compiled interface, and [`compute`](#compute) returns the matrices. The numerical algorithms are in `cosmolike_notebook_utils.covariance` (the core's shared Python package, not mapped on this site), which calls the C covariance code under `cosmolike/covariances/` through the bindings of [roman_real/interface/interface.cpp](../interface/interface.cpp.md).

**How it fits.**
- **Inputs:** `covariance/default.yaml` (the accuracy baseline), the redshift file `data/example1.nz` (a $`z`$ column, then one column per bin, used for lenses and sources alike), and the overrides passed by the caller.
- **Who calls it:** `run_covariance` (through `compute_covariance.py`) and the notebook.
- **What it calls:** `load_covariance_accuracy`, `halo_mass_edges`, `gaussian_model`, `initialize_forecast`, and `compute_forecast` of `cosmolike_notebook_utils.covariance`.
- **Output:** the dictionaries of settings and of results; `initialize` replaces the interface's global cosmology and nuisance state ([cosmolike/structs.h](../../cosmolike/structs.h.md)) and loads no likelihood data, mask, or covariance.

**The forecast it describes** (`configuration`; the module docstring says it "does not reproduce the project's frozen likelihood"):
- **Cosmology:** $`\Omega_m = 0.3`$, $`\Omega_b = 0.04`$, $`H_0 = 67.32`$, $`n_s = 0.96605`$, $`10^9A_s = 2.1`$, $`w = -1`$, massless neutrinos; CAMB with the Takahashi Halofit, run once and shared by G, SSC, and cNG.
- **Survey:** 2415 square degrees; 41.3 galaxies per square arcminute in each catalog, split equally over 8 lens and 8 source bins; shape noise $`\sigma_\mathrm{comp} = 0.30`$ per ellipticity component (the per-component convention of [`gaussian_noise_pair_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/gaussian_cov.c#L564-L622)); linear galaxy bias 1.18, 1.40, 1.55, 1.71, 1.90, 2.15, 2.52, 2.44 for the 8 lens bins. The covariance README ("Which survey does the example use?") says these are explicit forecast assumptions.
- **Layout:** the lens–source pairs (6,0), (7,0), (7,1) absent from $`\gamma_t`$; 15 angular bins, log-spaced edges from $`2.5`$ to $`250\,\mathrm{arcmin}`$; for the Fourier-space alternative, 15 bands of integer multipoles from 30 to 4000 (16 rounded log-spaced edges, band $`i`$ covering `band_first[i]` to `band_last[i]` inclusive, so each integer $`\ell`$ counts once). The real-space matrix has 2115 rows and the Fourier one 1575 (`compute`'s docstring): 15 bins times 141 or 105 two-point functions.
- **Numerics:** the halo-mass panels `halo_mass_edges()`, and the radial quadrature panels in $`a`$ at $`z = 4, 2, 1.5, 1, 0.7, 0.4, 0.2, 10^{-5}`$.
- **Gaussian model:** `gaussian_model(gaussian=…, nsource=8)` resolves the optional non-Limber and IA choices of the Gaussian term (the README: non-Limber clustering and galaxy–shear spectra, NLA or TATT, while SSC and cNG keep a zero-IA Limber model).

## Questions for the experts

1. **Lens and source distributions.** Both catalogs read the same file `data/example1.nz`, so lens bin $`i`$ and source bin $`i`$ have the same $`n(z)`$ shape; the likelihood's `data/example1.dataset` names the same file for both (`nz_lens_file`, `nz_source_file`). Is this a placeholder for the example, and which files would a Roman forecast use?
2. **Bias values.** The linear bias of the 8 lens bins is called "the project's linear galaxy bias of each lens bin". Where are these values from (the likelihood's fiducial parameters, `params_lens.yaml`)? The last bin's 2.44 is lower than the seventh's 2.52.

## Tests to run

1. **Real-space bins against the dataset.** Compare the angular edges written in this script ($`2.5\text{–}250\,\mathrm{arcmin}`$, 15 bins) with those of `data/example1.dataset`; they must agree for the covariance to fit the data vector. **Run (Dec 3, 2026):** The script's 16 edges (`np.geomspace(2.5, 250, 16)` arcmin) equal those the core forms from the dataset's bins (15 bins from 2.5 to 250 arcmin, the same in `data/example1.dataset`, `data/ones.dataset`, and DC1's file) to $`9\times10^{-16}`$, a rounding step.

### (module level)

Imports `numpy` and the shared covariance package.

### configuration

Returns the resolved settings: the accuracy options of `default.yaml` (with `accuracy_boost` 1, 2, 4, or 8, or named overrides), the cosmology, survey, and layout above, and the Gaussian model.

### initialize

Runs CAMB once and installs the forecast's cosmology, redshift distributions, and nuisance state in the interface (`initialize_forecast`), without any likelihood data; returns the CAMB input tables.

### compute

Returns the forecast dictionary with the G, SSC, cNG, and total matrices in `"real"` or `"fourier"` space, optionally for a subset of rows, through `compute_forecast`; `backend` is `None` for the notebook wrappers and `interface.covariance` for the command-line runner.
