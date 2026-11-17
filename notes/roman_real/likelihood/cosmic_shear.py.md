## Explanation

**Purpose.** The Cobaya likelihood of Roman real-space cosmic shear, the two-point functions $`\xi_+^{ij}(\theta)`$ and $`\xi_-^{ij}(\theta)`$ for all source-bin pairs. Input yaml files select it as `roman_real.cosmic_shear`.

**How it fits.** All the work is in the parent class [`_cosmolike_prototype_base`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_base): reading the `.dataset` file, building the grids on which $`P(k,z)`$, growth, and distances are handed to CosmoLike, the `ci.init_*` calls, and at each sampled point the theory vector and $`\chi^2`$ through [roman_real/interface/interface.cpp](../interface/interface.cpp.md). This class only passes the probe set: Its [`initialize`](#cosmic_shearinitialize) calls the parent's with `probe="xi"`, which reaches [`init_probes`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_probes) and sets `like.probe[PROBE_SS]` only. The default options are in `cosmic_shear.yaml` beside it, which differs from `combo_3x2pt.yaml` mainly in using only the source nuisance parameters (`params_source`), `lmax: 70000` instead of 100000, `speed: 3` instead of 1, and in leaving out the options of galaxy probes (`adopt_limber_gs`, `adopt_limber_gg`, `include_HOD_GX`, `include_halo_IA`, `bias_model`). Like `combo_3x2pt.yaml`, it points the baryonic principal components' output `filename_baryon_pca` to another project's folder, `./projects/desy1xplanck/chains/pca.txt` (question 1). Cocoa links the `likelihood/` folder into Cobaya as the package `cobaya.likelihoods.roman_real`, hence the import path (the docstring).

The data vector has the same three-block layout as the 3x2pt one ([roman_real/interface/interface.cpp](../interface/interface.cpp.md)): The $`\gamma_t`$ and $`w`$ blocks keep their slots and are zeroed by the mask, because `init_probes` turns those probes off (the comment on block sizes in [cosmolike/generic_interface.hpp](../../cosmolike/generic_interface.hpp.md): "Sizes are counted whether or not a probe is enabled").

## Not called on the paths documented here

- The imports of `ci` (`cosmolike_roman_real_interface`) and `np`: never used, though importing `ci` loads the compiled module early.

## Questions for the experts

1. **`filename_baryon_pca`.** `cosmic_shear.yaml`, `combo_3x2pt.yaml`, and `combo_xi_ggl.yaml` set it to `./projects/desy1xplanck/chains/pca.txt`, `combo_2x2pt.yaml` and `combo_xi_gg.yaml` to `./projects/roman_real/chains/pca.txt`. It matters only with `create_baryon_pca`, which writes the file ([roman_real/likelihood/_cosmolike_prototype_base.py](_cosmolike_prototype_base.py.md), question 3). Should all five point to `roman_real`?

### cosmic_shear

The likelihood class: `_cosmolike_prototype_base` with the probe set "xi".

### cosmic_shear.initialize

Calls [`_cosmolike_prototype_base.initialize`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize)`(probe="xi")`.
