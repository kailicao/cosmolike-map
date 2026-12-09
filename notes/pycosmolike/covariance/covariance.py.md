## Explanation

**Purpose.** [Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890) computes the analytic covariance of a forecast survey's 3x2pt data vector, in real space (the angular bins of $`\xi_+`$, $`\xi_-`$, $`\gamma_t`$, and $`w`$) or in Fourier space (the E-mode bands), with its three parts kept apart (Krause & Eifler 2017, Eq. A1):

```math
\mathrm{Cov} = \mathrm{Cov^G} + \mathrm{Cov^{SSC}} + \mathrm{Cov^{cNG}},
```

the Gaussian part, the super-sample part, and the connected non-Gaussian part. The functions above the class compute its inputs from the survey's settings.

**How it fits.** The covariance's survey is a [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197): [covariance_from_forecast](../forecast.py.md#covariance_from_forecast) builds it from the forecast's settings ([config_from_forecast](#covarianceconfig_from_forecast), [camb_tables](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L448-L454)), moves it to the forecast's point, and returns a `Covariance` that holds it. [compute](#covariancecompute) then runs the assembly, which is the class's own: a port of the Python of the core's covariance layer (`cosmolike_notebook_utils.covariance` of cocoa-cosmolike-core: `forecast.compute_forecast` and `survey._survey_covariance` with their helpers, not mapped on this site; each function's docstring names its counterpart there). For the spectra, the windows, the halo-model integrals, the operators, and the projections, the assembly calls the C covariance code of `cosmolike/covariances/` as the translation gives it (`_translated/cosmolike/covariances/`), through the translation's bindings, under the names of the production layer of [bind_covariance](../../cosmolike/covariances/generic_interface_cov.cpp.md#cosmolike_interfacebind_covariance); that code reads the model's state from CosmoLike's global structures and runs on the kernels of [pycosmolike/kernels/covariance.py](../kernels/covariance.py.md) and [pycosmolike/kernels/halo.py](../kernels/halo.py.md). The result goes to [Likelihood](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L29-L322) (its `total()`) or to a file. The forecast's survey is its own, set by the forecast's settings, not the data vector's configuration.

**The stages** ([_survey](#covariance_survey), each timed in `stages_s`):

1. **The spectra** of every pair of fields at every integer $`2 \le \ell \le \ell_\mathrm{max}`$ (the highest band's last multipole in Fourier space): Limber, on the radial panels `a_edges`, in batches of 512 multipoles ([_limber_spectra](#covariance_limber_spectra); `covariance_limber_spectra`, [cosmolike/covariances/production_interface_cov.cpp](../../cosmolike/covariances/production_interface_cov.cpp.md), with the equations on [cosmolike/covariances/spectra_cov.c](../../cosmolike/covariances/spectra_cov.c.md)). Without alignments they are the mean signal of the super-sample part; with the Gaussian model's alignments (NLA or TATT) they are computed again with them; with its non-Limber choice, the multipoles up to `nonlimber_lmax` are replaced by the corrected ones (`covariance_spectra` with `nonlimber_lmax`). In real space each source leg is put in the shear convention of the spin operators ([observed_spectra](#observed_spectra)).
2. **The footprint and the operators:** a spherical cap of the survey's area ([cap_mask](#cap_mask)); in real space, the bin-averaged operators of the four probes and of the footprint, and the pair areas of the angular bins (`covariance_realspace_operator`, `covariance_mask_pair_area`); in Fourier space, the band operator (`covariance_bandpower_operator`) for every probe.
3. **The Gaussian part,** from the spectra and the white noise of each field ([noise_powers](#noise_powers)), on the rows measured (`covariance_gaussian_real` or `covariance_gaussian_fourier`, [cosmolike/covariances/matrix_interface_cov.cpp](../../cosmolike/covariances/matrix_interface_cov.cpp.md), the Wick terms and projections of [cosmolike/covariances/gaussian_cov.c](../../cosmolike/covariances/gaussian_cov.c.md)).
4. **The mean signals** of the measured rows, the spectra projected on the operators: with the Gaussian part's spectra (`signal`) and with the alignment-free Limber ones (`ssc_normalization_signal`, which the super-sample part subtracts).
5. **The matter tables,** shared by the two non-Gaussian parts ([_matter_tables](#covariance_matter_tables)): at each radial node, the halo-model trispectrum and the response of the matter power to a long-wavelength mode, projected on the compressed operators ([compress_operators](#compress_operators)) before the tracers' windows enter.
6. **The super-sample and connected parts,** the matter tables weighted by the tracers' windows on the radial nodes and integrated over distance.

**The equations,** in the code's variables, with $`\alpha = (A B, \theta_a)`$ a row and bin, $`W_A`$ the window of field $`A`$ (the density window for a lens bin, the lensing window for a source bin), $`\chi_n`$ the radial nodes with weights $`\Delta\chi_n`$, and $`\Omega_\mathrm{s}`$ the area:

```math
\mathrm{Cov}^\mathrm{SSC}_{\alpha\beta} = \sum_n \Delta\chi_n\,\sigma_b^2(\chi_n)\,S_\alpha(\chi_n)\,S_\beta(\chi_n),\qquad S_\alpha(\chi) = \frac{W_A(\chi)\,W_B(\chi)}{f_K(\chi)^2}\,R_\alpha(\chi) - \left[\bar W_A(\chi) + \bar W_B(\chi)\right]\bar s_\alpha,
```

```math
\mathrm{Cov}^\mathrm{cNG}_{\alpha\beta} = \sum_n \frac{\Delta\chi_n}{\Omega_\mathrm{s}\,f_K(\chi_n)^6}\,W_A W_B W_C W_D(\chi_n)\;\widehat T_{\alpha\beta}(\chi_n),
```

where $`R_\alpha`$ is the projected response, $`\bar W`$ the density window for a lens field and 0 for a source field, $`\bar s_\alpha`$ the alignment-free mean signal of stage 4, $`\sigma_b^2(\chi)`$ the variance of the long mode in the footprint at distance $`\chi`$ (`covariance_ssc_mask_variance`, [ssc_mask_variance_cov](../../cosmolike/covariances/ssc_cov.c.md#ssc_mask_variance_cov)), and $`\widehat T_{\alpha\beta}`$ the trispectrum projected on both sides. The super-sample response follows, by the code's comment, Takada & Hu (2013), corrected Eq. 44, with the tree-level coefficients $`47/21`$ (growth) and $`1/3`$ (dilation), as the core's layer passes them ([cosmolike/covariances/non_gaussian_cov.c](../../cosmolike/covariances/non_gaussian_cov.c.md), `halo_response_cov`); the footprint's variance $`\sigma_b^2`$ is, by its comment, the spherical-mask version of their Appendix A, Eq. 54 ([cosmolike/covariances/ssc_cov.c](../../cosmolike/covariances/ssc_cov.c.md)). The connected part's sum is `covariance_project_connected` ([cosmolike/covariances/matrix_interface_cov.cpp](../../cosmolike/covariances/matrix_interface_cov.cpp.md)); the super-sample matrix is symmetrized from its upper triangle.

**The two spaces.** Real space measures every source pair once in $`\xi_+`$ and in $`\xi_-`$, every lens-source pair not excluded in $`\gamma_t`$, and every lens bin's auto-correlation in $`w`$, in CoCoA's order ([observable_rows](#observable_rows)). Fourier space leaves out the $`\xi_-`$ rows (each E-mode spectrum once), uses the band operator for every probe, keeps the spectra as they are, and gives the source legs the spin factor $`\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}/(\ell+\frac12)^2`$ in the compression.

**What it keeps.** The settings, the folder, the model, and the last result (`result`: the three parts, `total`, the rows, the radial geometry, the coarse multipoles, the pair areas, the mean signals, the stages' times, the coordinate, and the resolved settings), read back by [gaussian](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L880-L881), `ssc`, `cng`, and `total`. The bindings are made once per object. The class keeps no global state of its own: Each `compute` sets the model up again if another took CosmoLike's global structures ([Model.activate](../model.py.md#modelactivate)) and writes the core accuracy and the Gaussian model's alignments again, as the core's layer does.

**A covariance without a model.** `Covariance(settings, folder)` alone runs the core's own forecast setup, `cosmolike_notebook_utils.covariance.forecast.initialize_forecast`, borrowed from a checkout of cocoa-cosmolike-core on Python's path ([borrowed](#borrowed)), with the translation's Roman bindings as its interface; it takes CosmoLike's global structures from the active `Model`. The forecast's covariance (`covariance_from_forecast`) needs no checkout.

**Checked.** DC1's covariance at low and full accuracy, and in Fourier space at low accuracy, are frozen references of pycosmolike's `tests/test_references.py` (the SHA-256 of each array's bytes), given bit for bit. Against the C, the differences are within the spread of the C's own builds at full accuracy in every block of the real-space covariance, up to about three times the spread at the coarse setting, and in Fourier space at full accuracy up to six to seven times it on the non-Gaussian diagonal, from one radial shell where the C's extrapolation of $`I_{11}`$ depends on rounding (`docs/checks/covariance.md`). pycosmolike's `docs/speed.md` gives the full covariance on one thread of a cluster node as 209.5 s, against the C's 279.1 s.

### observable_rows

The rows as (probe, field $`A`$, field $`B`$), with the probes 0 to 3 ($`\xi_+`$, $`\xi_-`$, $`\gamma_t`$, $`w`$) and the fields numbered lenses first, then sources. An excluded $`\gamma_t`$ pair outside the bins is refused.

### noise_powers

$`N_\mathrm{g} = 1/n_\mathrm{g}`$ for a lens bin and $`N_\mathrm{s} = \sigma_e^2/n_\mathrm{s}`$ for a source bin ($`\sigma_e`$ per component), the densities converted from $`\mathrm{arcmin}^{-2}`$ to $`\mathrm{sr}^{-1}`$.

### cap_mask

The footprint's angular power of a spherical cap of area $`A`$:

```math
C_L = \pi\left[\frac{P_{L-1}(x_c) - P_{L+1}(x_c)}{2L+1}\right]^2,\qquad x_c = 1 - \frac{A}{2\pi},
```

with $`C_0 = \pi\,(A/2\pi)^2`$, the Legendre polynomials by their recurrence.

### angular_rule

The rule in $`\theta`$ of the tree-level angular averages: panels with edges at $`\pi - \pi/2^j`$ and $`\pi`$, closer near $`\theta = \pi`$, each with a Gauss–Legendre rule; $`1 + \cos\theta`$ is returned as $`2\sin^2((\pi-\theta)/2)`$, so that it keeps its digits near $`\pi`$, and a node that rounds to $`\pi`$ is refused.

### non_gaussian_multipoles

The coarse multipoles of the non-Gaussian parts: the accuracy's grid (`ng_ell`, uniform in $`\ln(\ell+\frac12)`$ from 2), cut after the first node at or above $`\ell_\mathrm{max}`$.

### compress_operators

The operators $`K_\ell`$ (every integer multipole) projected on the linear-interpolation weights $`h_i`$ of the coarse multipoles, $`B_i = \sum_\ell K_\ell\,h_i(\ell)`$, each source leg with its transfer ($`(\ell-1)(\ell+2)/(\ell+\frac12)^2`$ in real space, two legs for $`\xi_\pm`$, one for $`\gamma_t`$). For a trispectrum interpolated linearly in $`\ln(\ell+\frac12)`$ between the coarse nodes, $`K T K^\mathrm{T} = B T B^\mathrm{T}`$, so the trispectrum is evaluated on the coarse nodes only.

### observed_spectra

Each source leg times $`\sqrt{(\ell-1)(\ell+2)/(\ell(\ell+1))}`$, the shear convention of the spin operators; lens legs unchanged.

### refine_power_tables

`refinement - 1` nodes inserted in each $`\log_{10}k`$ interval of the CAMB tables, by a natural cubic spline of $`\ln P`$ along $`\log_{10}k`$ at each redshift, for the linear, nonlinear, and linear cold-matter tables; the original nodes are kept exactly. The tables' flat layout has $`z`$ fastest.

### gaussian_model

The Gaussian part's choices: `nonlimber` (default true), `rsd` (default false, and only with `nonlimber`), `ia` ("none," "NLA," or "TATT"), and the amplitudes `A1`, `A2`, and `B_TA` per source bin (a scalar for every bin). Nonzero amplitudes need an alignment model, and NLA allows `A1` only. `Covariance` itself, when the settings give no choices, uses `GAUSSIAN_DEFAULT` (Limber, no alignments), and its assembly refuses `rsd`.

### borrowed

Imports a module of the core's Python from Python's path; when it is missing, the error names the folder to put there.

### Covariance.config_from_forecast

The forecast's `Config`: the $`n(z)`$ files relative to the folder, their conventions, the real-space layout with the forecast's angular bins and no excluded pairs, the core accuracy and integration accuracy, FAST-PT's baseline boost, NLA or TATT alignments with constant amplitudes per bin (`IA_redshift_evolution` 2, `IA_code` 0), a constant linear bias per lens bin (`bias_model` 0), Limber galaxy-galaxy lensing, and non-Limber clustering. Massive neutrinos are refused.

### Covariance.compute

The model is set up again first if another took the global structures (or, without a model, the core's forecast is installed); then the core accuracy and the Gaussian model's alignments are written through the setters the Roman module's bindings forward to (`init_accuracy_boost`, `init_IA_fastpt`, `set_nuisance_IA`), and the rows, noise, area, and bin edges are resolved. The coordinate of the result is the bins' geometric centers in arcmin, or the bands' $`\sqrt{\ell_\mathrm{first}\,\ell_\mathrm{last}}`$.

### Covariance._limber_spectra

The spectra are computed in batches of `LIMBER_BATCH` multipoles only to bound memory; each multipole is its own radial integral, so the batches give the same values as one call.

### Covariance._matter_tables

Radial nodes go in batches of 8 (`MATTER_BATCH`) through the halo moments (`covariance_halo_moments`, [cosmolike/covariances/halo_cov.c](../../cosmolike/covariances/halo_cov.c.md)), at $`k = (\ell+\frac12)/f_K`$ on the coarse multipoles. At each node: the linear power, the tree-level angular averages (`covariance_tree_averages_logk`, [tree_averages_logk_cov](../../cosmolike/covariances/spectra_cov.c.md#tree_averages_logk_cov)), the halo trispectrum's terms summed and symmetrized (`covariance_halo_trispectrum`, [cosmolike/covariances/non_gaussian_cov.c](../../cosmolike/covariances/non_gaussian_cov.c.md)), projected on the compressed operators on both sides; the response's slope, the centered derivative of $`\ln(I_{11}^2 P_\mathrm{lin})`$ in $`\ln k`$ with half-width `response_step`, then the fractional response (`covariance_halo_response`), projected on one side; the linear power at the footprint's modes $`k = (L+\frac12)/f_K`$ for $`\sigma_b^2`$. Massive neutrinos are refused.

### Covariance._survey

Refuses a survey with magnification (the separable assembly needs zero magnification windows) and the Gaussian model's RSD (implemented by the joint cluster forecast of the core only), and, in Fourier space, any $`\xi_-`$ row.

### Covariance._project_connected

The connected part's double sum over rows and radial nodes, in the C ([connected_matrix_cpp](../../cosmolike/covariances/matrix_interface_cov.cpp.md#cosmolike_interfaceconnected_matrix_cpp)), with the measure $`\Delta\chi/(f_K^6\,\Omega_\mathrm{s})`$.
