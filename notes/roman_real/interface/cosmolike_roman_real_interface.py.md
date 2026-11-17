## Explanation

**Purpose.** A loader stub with the name of the compiled module. The real module, `cosmolike_roman_real_interface`, is the shared library `cosmolike_roman_real_interface.so` built in the same folder from [roman_real/interface/interface.cpp](interface.cpp.md) by `scripts/compile_roman_real.sh`. Python's import system tries extension modules (`.so`) before source files (`.py`) in a folder, so `import cosmolike_roman_real_interface` loads the library directly and never runs this file while the library exists (the file's docstring).

**How it fits.** If the `.so` is missing, this file runs instead: [`__bootstrap__`](#bootstrap) looks for the `.so` next to itself through `pkg_resources` and loads it with `imp.load_dynamic`, then deletes its own helper names. It follows the pattern setuptools writes for eggs. Who imports the module: [roman_real/likelihood/cosmic_shear.py](../likelihood/cosmic_shear.py.md), [roman_real/likelihood/combo_3x2pt.py](../likelihood/combo_3x2pt.py.md), and the other likelihoods, [roman_real/covariance/compute_covariance.py](../covariance/compute_covariance.py.md), the notebook wrappers ([roman_real/interface/cosmolike_roman_real_notebook_wrappers.py](cosmolike_roman_real_notebook_wrappers.py.md)), and the tests, all as `import cosmolike_roman_real_interface as ci`.

**Design.** The stub cannot succeed where it would be needed: Without the `.so` the loader has nothing to load, and on Python 3.12 and later the `imp` module no longer exists (the docstring says so), so the import ends in an `ImportError` about `imp` rather than about the missing library.

## Not called on the paths documented here

- The Python stub (the whole file): The compiled `.so` always shadows it on import, and on Python 3.12 it cannot run.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### (module level)

Runs `__bootstrap__()` when the file is imported (only when no `.so` shadows it).

### __bootstrap__

Loads `cosmolike_roman_real_interface.so` from this file's folder under this module's name, after deleting `__bootstrap__` and `__loader__` from the module.
