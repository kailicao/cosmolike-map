## Explanation

**Purpose.** The Cobaya likelihood of Roman real-space cosmic shear $\xi_\pm^{ij}(\theta)$ plus galaxy–galaxy lensing $\gamma_t^{ij}(\theta)$, without galaxy clustering. Input yaml files select it as `roman_real.combo_xi_ggl`.

**How it fits.** Like [[roman_real/likelihood/combo_3x2pt.py]], it only names the probe set: [[#combo_xi_ggl.initialize|`initialize`]] calls the parent class [[roman_real/likelihood/_cosmolike_prototype_base.py#_cosmolike_prototype_base|`_cosmolike_prototype_base`]] with `probe="xi_ggl"`, which turns on `like.probe[PROBE_SS]` and `like.probe[PROBE_GS]` through [[cosmolike/generic_interface.cpp#cosmolike_interface::init_probes|`init_probes`]]. The $w$ block keeps its slots in the data vector and is zeroed by the mask. Its options, in `combo_xi_ggl.yaml`, differ from `combo_3x2pt.yaml` in `lmax: 70000` (as in `cosmic_shear.yaml`), in leaving out `adopt_limber_gg`, `include_HOD_GX`, and `include_halo_IA` (the code's defaults, 0, apply), and in `IA_code: 1` (turned back to 0 for NLA by [[roman_real/likelihood/_cosmolike_prototype_base.py#_cosmolike_prototype_base.initialize|`initialize`]]). Like `combo_3x2pt.yaml` and `cosmic_shear.yaml`, its `filename_baryon_pca` points to another project, `./projects/desy1xplanck/chains/pca.txt` (see [[roman_real/likelihood/_cosmolike_prototype_base.py]], question 3).

## Not called on the paths documented here

- The imports of `ci` and `np`: never used (as in [[roman_real/likelihood/cosmic_shear.py]]).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### combo_xi_ggl

The likelihood class: `_cosmolike_prototype_base` with the probe set "xi_ggl".

### combo_xi_ggl.initialize

Calls [[roman_real/likelihood/_cosmolike_prototype_base.py#_cosmolike_prototype_base.initialize|`_cosmolike_prototype_base.initialize`]]`(probe="xi_ggl")`.
