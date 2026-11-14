## Explanation

**Purpose.** The Cobaya likelihood of Roman real-space cosmic shear $\xi_\pm^{ij}(\theta)$ plus galaxy clustering $w^i(\theta)$, without galaxy–galaxy lensing. Input yaml files select it as `roman_real.combo_xi_gg`.

**How it fits.** Like [[roman_real/likelihood/combo_3x2pt.py]], it only names the probe set: [[#combo_xi_gg.initialize|`initialize`]] calls the parent class [[roman_real/likelihood/_cosmolike_prototype_base.py#_cosmolike_prototype_base|`_cosmolike_prototype_base`]] with `probe="xi_gg"`, which turns on `like.probe[PROBE_SS]` and `like.probe[PROBE_GG]` through [[cosmolike/generic_interface.cpp#cosmolike_interface::init_probes|`init_probes`]]. The $\gamma_t$ block keeps its slots in the data vector and is zeroed by the mask. Its options, in `combo_xi_gg.yaml`, differ from `combo_3x2pt.yaml` in leaving out `adopt_limber_gs` (the code's default, 0, applies), in `IA_code: 1` (which [[roman_real/likelihood/_cosmolike_prototype_base.py#_cosmolike_prototype_base.initialize|`initialize`]] turns back to 0 for NLA) and in `filename_baryon_pca`, which here points to the `roman_real` project (see [[roman_real/likelihood/_cosmolike_prototype_base.py]], question 3).

## Not called on the paths documented here

- The imports of `ci` and `np`: never used (as in [[roman_real/likelihood/cosmic_shear.py]]).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### combo_xi_gg

The likelihood class: `_cosmolike_prototype_base` with the probe set "xi_gg".

### combo_xi_gg.initialize

Calls [[roman_real/likelihood/_cosmolike_prototype_base.py#_cosmolike_prototype_base.initialize|`_cosmolike_prototype_base.initialize`]]`(probe="xi_gg")`.
