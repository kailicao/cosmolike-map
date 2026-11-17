## Explanation

Declares the two public functions of [cosmolike/tinker_emulator.c](tinker_emulator.c.md), [`tinker_emulator_massfunc`](tinker_emulator.c.md#tinker_emulator_massfunc) (its comment: "Neff hardcoded") and [`tinker_emulator_B1`](tinker_emulator.c.md#tinker_emulator_b1), and the structure of the emulator's sizes and cuts, with its one global instance `tinkerEmuParam` (defined in the source file). The core's README calls the emulator legacy code, excluded from the current builds; nothing outside the source file includes this header.

### TinkerEmuParameters

The emulator's dimensions, set once in `tinker_emulator.c`: for the bias and the mass-function emulator each, the number of cosmological parameters (`*_ncosmo` = 7), of emulated parameters (`*_nparam`: 4 for the bias, 6 for the mass function), of training cosmologies (`*_nsamp` = 40), of redshift-dependent parameters (`*_nparam_redshift`: 6 for the bias, Eq. 7 of arXiv:1907.13167; 4 for the mass function, Eq. 2 of arXiv:1804.05866, by the source file's comments), and the two $`\chi^2`$ cuts, `*_extrapolation_cut_in` = 40 and `*_extrapolation_cut_out` = 45, between which the emulator is blended with the fit it replaces. The `*_nparam_redshift` fields are read nowhere.
