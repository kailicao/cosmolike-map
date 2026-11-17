## Explanation

**Purpose.** The Cobaya likelihood of Roman real-space cosmic shear $`\xi_\pm^{ij}(\theta)`$ plus galaxy–galaxy lensing $`\gamma_t^{ij}(\theta)`$, without galaxy clustering. Input yaml files select it as `roman_real.combo_xi_ggl`.

**How it fits.** Like [roman_real/likelihood/combo_3x2pt.py](combo_3x2pt.py.md), it only names the probe set: [`initialize`](#combo_xi_gglinitialize) calls the parent class [`_cosmolike_prototype_base`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_base) with `probe="xi_ggl"`, which turns on `like.probe[PROBE_SS]` and `like.probe[PROBE_GS]` through [`init_probes`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_probes). The $`w`$ block keeps its slots in the data vector and is zeroed by the mask. Its options, in `combo_xi_ggl.yaml`, differ from `combo_3x2pt.yaml` in `lmax: 70000` (as in `cosmic_shear.yaml`), in leaving out `adopt_limber_gg`, `include_HOD_GX`, and `include_halo_IA` (the code's defaults, 0, apply), and in `IA_code: 1` (turned back to 0 for NLA by [`initialize`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize)). Like `combo_3x2pt.yaml` and `cosmic_shear.yaml`, its `filename_baryon_pca` points to another project, `./projects/desy1xplanck/chains/pca.txt` (see [roman_real/likelihood/_cosmolike_prototype_base.py](_cosmolike_prototype_base.py.md), question 3).

## Not called on the paths documented here

- The imports of `ci` and `np`: never used (as in [roman_real/likelihood/cosmic_shear.py](cosmic_shear.py.md)).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### combo_xi_ggl

The likelihood class: `_cosmolike_prototype_base` with the probe set "xi_ggl".

### combo_xi_ggl.initialize

Calls [`_cosmolike_prototype_base.initialize`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize)`(probe="xi_ggl")`.
