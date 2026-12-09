## Explanation

**Purpose.** The covariance's numerical accuracy: [covariance_accuracy](#covariance_accuracy) turns a project's base controls and one overall boost into the resolved settings that [Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890) reads (multipole cutoffs, table grids, and quadrature rules), and [halo_mass_edges](#halo_mass_edges) gives the default panels in $`\ln M`$ of the halo-model integrals. [roman_real_configuration](../forecast.py.md#roman_real_configuration) calls both. They do the work of `covariance_accuracy` and `halo_mass_edges` of the core's Python for the covariance (`cosmolike_notebook_utils/covariance/accuracy.py` and `halo.py` of cocoa-cosmolike-core, not mapped on this site), whose docstrings give each control's meaning; the operations are the same, so the settings are the same bit for bit (pycosmolike's `tests/roman_configuration.py`, the module's docstring).

**The boost.** One overall `accuracy_boost`, 1, 2, 4, or 8, refines the tables and the multipole cutoffs, never the measured bins or the quadrature rules. Each table has its own integer factor on top of it:

| Resolved setting | Value |
| --- | --- |
| `ell_max`, `mask_ell_max`, `nonlimber_lmax` | the base value times the boost |
| `ng_ell` | the non-Gaussian parts' multipoles, uniform in $`\ln(\ell+\frac12)`$ from $`\ell = 2`$ (below) |
| `nwindow` | $`16384 \times`$ `window_accuracyboost` $`\times`$ boost $`+ 1`$ |
| `nonlimber_nchi` | $`4096 \times`$ `nonlimber_accuracyboost` $`\times`$ boost $`+ 1`$ |
| `core_accuracyboost`, `power_refinement` | the factor times the boost (`power_refinement` from `power_accuracyboost`) |
| `response_step` | the base half-width in $`\ln k`$ divided by the boost |
| `tree_npanel` | $`20 +`$ `integration_accuracy` |
| `radial_nquad`, `angle_nquad`, `halo_mass_nquad`, `tree_nquad` | 96, 128, 256, …, 8192 nodes per panel, by `integration_accuracy` (0 to 7) |

The result also keeps the unboosted inputs (`accuracy_parameters`).

**The non-Gaussian multipoles.** One grid uniform in $`\ln(\ell+\frac12)`$, anchored at $`\ell = 2`$ and at the base $`\ell_\mathrm{max}`$, both set exactly: `ng_ell_intervals` times `non_gaussian_accuracyboost` intervals between them, each cut into `boost` parts, and whole cells appended past the base $`\ell_\mathrm{max}`$ until the boosted cutoff is covered. A doubled boost thus inserts midpoints and keeps every node of the coarser grid.

### covariance_accuracy

Every control is checked before anything is computed: the boost and `nonlimber_accuracyboost` among 1, 2, 4, and 8; the other factors positive integers; `integration_accuracy` an integer from 0 to 7; `nonlimber_lmax` an integer of at least 2; the cutoffs positive integers with `ell_max` above 2; `response_step` finite and positive. A boolean is refused where a number is expected.

### halo_mass_edges

22 edges in $`\ln(M/[M_\odot/h])`$ for 21 panels, from $`10^{-40}`$ to $`10^{17}`$: eleven panels of four decades below $`10^{4}`$ (for the Wynn extrapolation of the halo-model integral $`I_{11}`$), two one-decade panels to $`10^{6}`$, and eight equal panels in $`\ln M`$ to $`10^{17}`$. The lowest edge is set to $`\ln 10^{-40}`$ exactly, the C reader's lower boundary.
