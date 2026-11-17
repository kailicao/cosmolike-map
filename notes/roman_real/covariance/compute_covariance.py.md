## Explanation

**Purpose.** The command-line runner of the Roman real-space 3x2pt covariance. It computes the matrix as its Gaussian (G), super-sample (SSC), and connected non-Gaussian (cNG) parts and their sum, and saves them in an `.npz` archive. It is the command-line route of the covariance notebook `EXAMPLE_EVALUATE_COVARIANCE.ipynb`; both share the numerical model and the survey settings (the docstring and `covariance/README.md`, "Running from the command line"). Usage, from an activated Cocoa installation:

```bash
python projects/roman_real/covariance/compute_covariance.py \
    projects/roman_real/EXAMPLE_EVALUATE_COVARIANCE.yaml
```

**How it fits.**
- **Inputs:** a Cobaya-style yaml file (`EXAMPLE_EVALUATE_COVARIANCE.yaml`: the cosmology as fixed parameter values, and a `covariance` block for space and accuracy options), read by the shared runner; the project's survey choices in [roman_real/covariance/roman_real_covariance.py](roman_real_covariance.py.md); and `covariance/default.yaml`, the accuracy baseline.
- **What it calls:** `run_covariance` of `cosmolike_notebook_utils.covariance.command_line` (the core's shared Python package, which this site does not map), with four arguments: the compiled module [roman_real/interface/interface.cpp](../interface/interface.cpp.md) (`interface=ci`; its covariance bindings come from [`bind_covariance`](../../cosmolike/covariances/generic_interface_cov.cpp.md#cosmolike_interfacebind_covariance)), the survey module (`survey=`), `default_space="real"`, and `joint=False` (the galaxy–shear covariance; `True` would select the cluster 6x2pt+N adapter).
- **Output:** the `.npz` archive: the full matrix before likelihood scale cuts, its components, the measurement ordering, the resolved settings, and stage timings; existing files need `--overwrite` (README).
- **Who calls it:** the user, from the shell. The likelihood never computes a covariance; it reads a precomputed one.

**What the file does,** in order:
1. Sets `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, and `VECLIB_MAXIMUM_THREADS` to 1 before any numerical library is imported, so that only CosmoLike's OpenMP team (controlled by `OMP_NUM_THREADS`) uses several cores, and sets `COBAYA_NOMPI=1` (one process, no sampler).
2. Puts the core's Python package (`external_modules/code/cosmolike_core`, found two folders above the project) and the project's `interface/` folder (the compiled module) first on `sys.path`.
3. Imports the compiled module, the survey module, and `run_covariance`; only when the file is run as a script (not when it is imported) does it call `run_covariance`.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### (module level)

The whole runner (the steps above).
