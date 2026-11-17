## Explanation

**Purpose.** The Cobaya likelihood of Roman real-space cosmic shear $`\xi_\pm^{ij}(\theta)`$ plus galaxy clustering $`w^i(\theta)`$, without galaxy–galaxy lensing. Input yaml files select it as `roman_real.combo_xi_gg`.

**How it fits.** Like [roman_real/likelihood/combo_3x2pt.py](combo_3x2pt.py.md), it only names the probe set: [`initialize`](#combo_xi_gginitialize) calls the parent class [`_cosmolike_prototype_base`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_base) with `probe="xi_gg"`, which turns on `like.probe[PROBE_SS]` and `like.probe[PROBE_GG]` through [`init_probes`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_probes). The $`\gamma_t`$ block keeps its slots in the data vector and is zeroed by the mask. Its options, in `combo_xi_gg.yaml`, differ from `combo_3x2pt.yaml` in leaving out `adopt_limber_gs` (the code's default, 0, applies), in `IA_code: 1` (which [`initialize`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize) turns back to 0 for NLA) and in `filename_baryon_pca`, which here points to the `roman_real` project (see [roman_real/likelihood/_cosmolike_prototype_base.py](_cosmolike_prototype_base.py.md), question 3).

## Not called on the paths documented here

- The imports of `ci` and `np`: never used (as in [roman_real/likelihood/cosmic_shear.py](cosmic_shear.py.md)).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### combo_xi_gg

The likelihood class: `_cosmolike_prototype_base` with the probe set "xi_gg".

### combo_xi_gg.initialize

Calls [`_cosmolike_prototype_base.initialize`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize)`(probe="xi_gg")`.
