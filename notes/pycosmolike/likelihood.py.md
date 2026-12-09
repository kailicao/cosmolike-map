## Explanation

**Purpose.** [Likelihood](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L29-L322) holds a run's measured data vector, row mask, covariance, and inverse covariance, and gives the $`\chi^2`$ of a theory vector (Krause & Eifler 2017, Eq. 20):

```math
\chi^2 = \left(t - d\right)^\mathrm{T} C^{-1} \left(t - d\right),
```

summed over the rows the mask keeps. It does the work of the interface's data and likelihood class `IP` of [cosmolike/generic_interface.cpp](../cosmolike/generic_interface.cpp.md) ([IP::set_data](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceipset_data), [IP::set_inv_cov](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceipset_inv_cov), [IP::get_chi2](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceipget_chi2)), and of the baryonic principal components of [compute_add_baryons_pcs](../cosmolike/generic_interface.cpp.md#cosmolike_interfacecompute_add_baryons_pcs).

**How it fits.** It stands beside [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197), not inside it: It needs only the model's [Layout](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/layout.py#L27-L215) (the vector's length and blocks), and takes the vector that `Model.compute_data_vector(like.mask)` returns. It can be made two ways:

- `Likelihood(data, covariance, layout, mask)` from arrays, so that a covariance computed from a model ([Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890), whose `total()` it takes) can be passed in;
- [Likelihood.from_config](#likelihoodfrom_config) from the `likelihood` section of a configuration: the dataset's mask, data, and covariance files, read through [pycosmolike/support/npyio.py](support/npyio.py.md) (`npyio.read_table`, the text tables parsed as the C++ reads them, or their binary copies on the NPY path), and the baryonic principal components when `use_baryon_pca` is on.

The Cobaya adapter ([pycosmolike/cobaya.py](cobaya.py.md)) builds one beside its model, writes it into the translation's state with [apply](#likelihoodapply), and adds the principal components to each theory vector.

**The mask.** One integer per row, 1 kept and 0 left out; the blocks of the probes the layout does not run are set to 0 ([_probe_mask](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L199-L205)). From the mask follow `index_sqzd` (each kept row's position in the squeezed vectors, -1 for a masked one), the masked data (0 at the masked rows), and the squeezed data.

**The covariance and its inverse.** The off-diagonal entries of the masked rows and columns are set to 0 and the diagonal kept, so that the masked rows decouple. The inverse is computed through the correlation matrix ([_invert](#likelihood_invert)), as `IP::set_inv_cov` does:

```math
R_{ij} = \frac{C_{ij}}{\sigma_i\sigma_j},\qquad \sigma_i = \sqrt{C_{ii}},\qquad \left(C^{-1}\right)_{ij} = \frac{\left(R^{-1}\right)_{ij}}{\sigma_i\sigma_j},
```

with three checks: every variance positive, every eigenvalue of $`R`$ positive, and $`\max|RR^{-1} - I| \lt{} 10^{-8}`$ (`RESIDUAL_TOL`). The masked rows and columns of the inverse are then set to 0, and the squeezed covariance and inverse (kept rows only) are filled (`_set_inv_cov_masks_nb` of [pycosmolike/kernels/linalg.py](kernels/linalg.py.md)). The inverse leaves out the Hartlap factor of the CMB band powers, which are outside the package's layouts.

**What it keeps.** Its arrays, fixed after construction (`data`, `mask`, `cov`, `inv_cov`, and their squeezed copies), and the principal components when given. On the NPY path (`PYCOSMOLIKE_IO=npy`, read when the likelihood is made), an inverse computed and checked once is kept in the tables folder, keyed on the masked covariance's bytes and on the linear algebra that computed it, and a later setup with the same covariance and the same linear algebra loads it and skips the eigenvalues, the solve, and the residual check (pycosmolike's `docs/conventions.md`, The NPY path). The solve runs with BLAS and OpenMP on one thread, so that its last bits do not depend on the thread count.

**Checked.** pycosmolike's `tests/test_references.py` measures the data vectors' differences from the translation's with this class's squeezed inverse, under DC1's covariance and mask ($`\Delta\chi^2`$ at most $`10^{-18}`$).

### Likelihood.from_config

The mask file's second column has $`10^{-13}`$ added before it is truncated to an integer, as the C's `int()` reads it, and any value other than 0 or 1 is refused. The data file is read by position (its second column). The covariance file may have 3, 4, or 10 columns (`COV_COLUMNS`): The entry is the third column, the sum of the third and fourth, or the sum of the ninth and tenth, as in `IP::set_inv_cov`; each row's entry is masked off the diagonal and mirrored. The fill runs as the kernel `_set_inv_cov_fill_nb`, which hands a file with an index out of range back to `_fill_cov`, where a `ValueError` names the row. The principal components' file is read only when `use_baryon_pca` is on, as in cocoa_roman_real.

### Likelihood._invert

The order is that of `IP::set_inv_cov`: the variances checked first, then (unless a kept inverse is loaded) the correlation matrix, its eigenvalues, the solve against the identity, the residual, and the rescaling; the masks of the inverse come last, after the inverse is kept.

### Likelihood.chi2

Reads the theory vector at the kept rows only, so its masked entries may hold anything. A negative $`\chi^2`$ raises, as a sign that the inverse is not positive definite.

### Likelihood.add_baryon_pcs

$`t \to t + \sum_i Q_i\,\mathrm{PC}_i`$ at the kept rows, a new array. The loop runs over the components with the entries inside, where the C's runs over the entries; each entry still receives its terms in the C's order ($`Q_1\,\mathrm{PC}_1`$ first), so the sums are the C's bit for bit.

### Likelihood.baryon_amplitudes

The four amplitudes `<prefix>BARYON_Q1` to `Q4` (`BARYON_NPCS`), 0 where a point does not give one, as cocoa_roman_real's likelihood reads them ([internal_get_datavector](../roman_real/likelihood/_cosmolike_prototype_base.py.md#_cosmolike_prototype_baseinternal_get_datavector)).

### Likelihood.apply

Writes `like.Ndata` and the translation's `IP` singleton (sizes, file names, mask, data, covariance, and inverse, with their squeezed copies), for the translation's code that reads them. The likelihood's own methods do not need it.
