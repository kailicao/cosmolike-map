## Explanation

**Purpose.** The Cobaya likelihood of the Roman real-space 3x2pt data vector: cosmic shear $`\xi_\pm^{ij}(\theta)`$, galaxy–galaxy lensing $`\gamma_t^{ij}(\theta)`$, and galaxy clustering $`w^i(\theta)`$. Input yaml files select it as `roman_real.combo_3x2pt`; it is the likelihood of the developers' benchmark of 1000 evaluations (the developers' working notes, `SKILL.md` and `references/patterns.md`).

**How it fits.** Like [roman_real/likelihood/cosmic_shear.py](cosmic_shear.py.md), it only names the probe set: [`initialize`](#combo_3x2ptinitialize) calls the parent class [`_cosmolike_prototype_base`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_base) with `probe="3x2pt"`, which turns on `like.probe[PROBE_SS]`, `like.probe[PROBE_GS]`, and `like.probe[PROBE_GG]` through [`init_probes`](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_probes). The parent class does everything else through [roman_real/interface/interface.cpp](../interface/interface.cpp.md). The default options are in `combo_3x2pt.yaml`: the dataset `roman_real_M1_GGL0.05.dataset`, NLA intrinsic alignments with `IA_REDSHIFT_EVOLUTION`, non-Limber galaxy clustering and galaxy–galaxy lensing below $`\ell = 150`$, the excluded lens–source pairs `[[6,0],[7,0],[7,1]]`, the bias model `[0,0,0,1,0,0]`, and both source and lens nuisance parameters. Its `filename_baryon_pca` points to another project's folder (see [roman_real/likelihood/cosmic_shear.py](cosmic_shear.py.md), question 1).

## Not called on the paths documented here

- The imports of `ci` and `np`: never used (as in [roman_real/likelihood/cosmic_shear.py](cosmic_shear.py.md)).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### combo_3x2pt

The likelihood class: `_cosmolike_prototype_base` with the probe set "3x2pt".

### combo_3x2pt.initialize

Calls [`_cosmolike_prototype_base.initialize`](_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinitialize)`(probe="3x2pt")`.
