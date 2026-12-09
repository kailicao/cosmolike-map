## Explanation

**Purpose.** The compiled loops of the analytic covariance: the Limber spectra and windows on the radial nodes, the tree-level angular averages, the Gaussian Wick terms and their projections, the real-space operators, the non-Limber pair sums and their FFTLog steps, the mask variance of the super-sample part, and the assembly and checks of the matrices. No class calls them directly: The translation's covariance modules (`_translated/cosmolike/covariances/`) call them, and [Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890) reaches them through those modules' bindings. Each stands for a loop of the C covariance code of `cosmolike/covariances/` as the translation writes it.

**The kernels,** by the C file whose loop each stands for:

| C file | Kernels | What they compute |
| --- | --- | --- |
| [cosmolike/covariances/spectra_cov.c](../../cosmolike/covariances/spectra_cov.c.md) | [_linear_power_logk_rows_cov_nb](#_linear_power_logk_rows_cov_nb), `_tree_averages_logk_cov_nb` (parallel), `_limber_spectra_cov_power_nb` (parallel), `_limber_spectra_cov_windows_nb` (parallel), `_limber_spectra_cov_sum_nb` (parallel), `_fill_radial_cov_nb`, `_lensing_efficiency_cov_density_nb`, `_lensing_efficiency_cov_nb` | the linear power at shifted wavenumbers, the tree-level averages block by block, the Limber spectra of every field pair (the power at the nodes, each field's complete window, the radial sums), the radial snapshot's distances, measure, and windows (flat cosmology, without the NLA window), and the lensing efficiencies by cumulative trapezoid sums |
| [cosmolike/covariances/perturbation_cov.c](../../cosmolike/covariances/perturbation_cov.c.md) | `_paired_f3_cov_nb`, `_tree_averages_cov_nb` | the angular averages $`\langle P\rangle`$, $`\langle B_\mathrm{tree}\rangle`$, and $`\langle T_\mathrm{tree}\rangle`$ of each pair, with the symmetrized $`F_3`$ kernel |
| [cosmolike/covariances/gaussian_cov.c](../../cosmolike/covariances/gaussian_cov.c.md) | [_gaussian_wick_cov_nb](#_gaussian_wick_cov_nb), `_gaussian_project_cov_nb` and its two work forms, `_gaussian_noise_pair_cov_nb` | the Gaussian term at each multipole, its projection on two operators, and the pure-noise term of a pair of the same angular bin |
| [cosmolike/covariances/assembly_cov.c](../../cosmolike/covariances/assembly_cov.c.md) | `_gaussian_matrix_cov_nb` (parallel), `_connected_matrix_cov_nb` (parallel) | the Gaussian matrix of the measured rows, and the connected matrix from the projected trispectrum |
| [cosmolike/covariances/operators_cov.c](../../cosmolike/covariances/operators_cov.c.md) | `_realspace_operator_cov_coefficients_nb`, `_realspace_operator_cov_nb` | the bin-averaged real-space operators by the Jacobi recurrence (DLMF 18.9.2) |
| [cosmolike/covariances/nonlimber_cov.c](../../cosmolike/covariances/nonlimber_cov.c.md) | `_nonlimber_pairs_cov_transfer_nb`, `_nonlimber_pairs_cov_sum_nb` | the non-Limber correction's transfers and its sums over wavenumber |
| [cosmolike/covariances/fftlog_cov.c](../../cosmolike/covariances/fftlog_cov.c.md) | `_fftlog_execute_cov_mellin_nb`, `_fftlog_execute_cov_waves_nb`, `_fftlog_execute_cov_factors_nb`, `_fftlog_execute_cov_coeffs_nb`, `_fftlog_execute_cov_scale_nb` | the steps of the covariance's own FFTLog: the Mellin kernels by their recurrence in $`\ell`$, the wavenumber grids, the coefficients, and the normalization |
| [cosmolike/covariances/ssc_cov.c](../../cosmolike/covariances/ssc_cov.c.md) | [_ssc_mask_variance_cov_nb](#_ssc_mask_variance_cov_nb) | $`\sigma_b^2(\chi)`$ at each radial node |
| [cosmolike/covariances/production_interface_cov.cpp](../../cosmolike/covariances/production_interface_cov.cpp.md) | `_spectra_matrix_cov_nb` | the pairs' spectra copied into the symmetric `[ell][field][field]` layout |
| [cosmolike/covariances/components_interface_cov.cpp](../../cosmolike/covariances/components_interface_cov.cpp.md) | `_finite_cov_nb`, `_finite_cov_chunks_nb` (parallel) | the check that an array holds no NaN or infinity |

**Bits.** The C computes most of these loops on SIMD registers with fused multiply-adds, often tiled. Each kernel computes one lane's arithmetic, in the C's order, with [fma](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/_accel.py#L54-L63) where the C fuses: A projection's sum, for example, is $`\sum_\ell K_{i\ell}G_\ell K_{j\ell}`$ formed as the left operator weighted once by $`G`$, then one fused multiply-add per multipole in increasing $`\ell`$, each $`(i, j)`$ its own chain. The parallel kernels split their tasks (blocks of pairs, observable pairs, or probe and bin pairs) into contiguous chunks spread over the threads, each chunk with its own work arrays, and each task computed serially and written only to its own entries and their mirrors, so the matrices are the serial loop's on any number of threads. pycosmolike's `docs/speed.md` gives the full covariance as 209.5 s on one thread of a cluster node and 71.6 s on four, against the C's 279.1 s and 88.6 s.

### _linear_power_logk_rows_cov_nb

The linear power at $`k = 10^{\log_{10}k + s}`$ for rows of wavenumbers in one redshift slice, each row in two passes: the interpolated $`\ln P`$, then its exponential by [exp_row](_accel.py.md#exp_row) with the unit factor. The exponential is the one step whose values differ from the translation's (by up to one unit in the last place); it made the covariance at full accuracy 14% faster on one thread (`docs/status.md`).

### _gaussian_wick_cov_nb

At each multipole $`\ell`$, with the spectra $`C`$ and noises $`N`$ of the four fields,

```math
G(\ell) = \frac{C_{AC}C_{BD} + C_{AD}C_{BC} + C_{AC}N_{BD} + N_{AC}C_{BD} + C_{AD}N_{BC} + N_{AD}C_{BC} + N_\mathrm{pure}}{(2\ell+1)\,f_\mathrm{sky}},
```

the Gaussian term of Krause & Eifler (2017), Eq. A2, per multipole, with $`f_\mathrm{sky} = \Omega_\mathrm{s}/4\pi`$ and the pure-noise term passed in (in real space it is taken out and added per angular bin by `_gaussian_noise_pair_cov_nb`, $`N_AN_B/A_\mathrm{pair}`$ times the pairings the probe allows).

### _ssc_mask_variance_cov_nb

At each radial node,

```math
\sigma_b^2(\chi) = \frac{1}{f_K(\chi)^2}\sum_L \frac{(2L+1)\,C_L}{\Omega_\mathrm{s}^2}\,P_\mathrm{lin}\!\left(\frac{L+\frac12}{f_K(\chi)}\right),
```

$`C_L`$ the footprint's angular power ([cap_mask](../covariance/covariance.py.md#cap_mask)), one fused multiply-add per multipole in increasing $`L`$.
