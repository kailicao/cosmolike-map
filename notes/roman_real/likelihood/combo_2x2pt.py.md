## Explanation

**Purpose.** The Cobaya likelihood of the Roman real-space 2x2pt data vector: galaxy–galaxy lensing $`\gamma_t^{ij}(\theta)`$ and galaxy clustering $`w^i(\theta)`$, without cosmic shear. Input yaml files select it as `roman_real.combo_2x2pt`.

**How it fits.** Like [roman_real/likelihood/combo_3x2pt.py](combo_3x2pt.py.md), it only names the probe set: [`initialize`](#combo_2x2ptinitialize) calls the parent class [`_cosmolike_prototype_base`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_base) with `probe="2x2pt"`, which turns on `like.probe[PROBE_GS]` and `like.probe[PROBE_GG]` through [`init_probes`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_probes). The $`\xi_\pm`$ block keeps its slots in the data vector and is zeroed by the mask. Its options, in `combo_2x2pt.yaml`, are those of `combo_3x2pt.yaml` except `use_emulator: 0` (for `False`) and `filename_baryon_pca`, which here points to the `roman_real` project (see [roman_real/likelihood/_cosmolike_prototype_base.py](_cosmolike_prototype_base.py.md), question 3).

## Not called on the paths documented here

- The imports of `ci` and `np`: never used (as in [roman_real/likelihood/cosmic_shear.py](cosmic_shear.py.md)).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### combo_2x2pt

The likelihood class: `_cosmolike_prototype_base` with the probe set "2x2pt".

### combo_2x2pt.initialize

Calls [`_cosmolike_prototype_base.initialize`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize)`(probe="2x2pt")`.
