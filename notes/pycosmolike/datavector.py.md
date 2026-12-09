## Explanation

**Purpose.** [DataVector](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/datavector.py#L24-L161) assembles the theory vector of a [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197) at its current point: each probe's two-point functions from [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342), in the blocks and pair order of the [Layout](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/layout.py#L27-L215), with the shear calibration and the point mass applied, and zeros at the rows the likelihood's mask leaves out. It does the work of the 3x2pt data vector of [cosmolike/generic_interface.hpp](../cosmolike/generic_interface.hpp.md) ([compute_X_N_masked](../cosmolike/generic_interface.hpp.md#cosmolike_interfacecompute_x_n_masked) and [add_calib_and_set_mask_X_N](../cosmolike/generic_interface.hpp.md#cosmolike_interfaceadd_calib_and_set_mask_x_n)). It sits between the two-point family and the model: `Model.compute_data_vector(mask)` makes a new `DataVector` at each call and returns its [compute](#datavectorcompute), and the result goes to [Likelihood.chi2](likelihood.py.md#likelihoodchi2). It keeps no state of its own; the products it reads are cached in `TwoPoint`.

**The real-space vector** has three blocks, $`\{\xi_+, \xi_-\}`$, $`\gamma_t`$, and $`w`$, each pair's angular bins in a row. With $`m^i`$ the shear calibration of source bin $`i`$ ([Shear](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/shear.py#L17-L330)'s `m`), as Krause & Eifler (2017, Eq. 18) apply it to the spectra and Fang et al. (2020a, Eq. 5.10) to $`\xi_\pm`$ and $`\gamma_t`$:

```math
\xi_\pm^{ij} \to (1+m^i)(1+m^j)\,\xi_\pm^{ij},\qquad \gamma_t^{ij} \to (1+m^j)\left(\gamma_t^{ij} + \gamma_{t,\mathrm{PM}}^{ij}\right),\qquad w^{i} \to w^{i},
```

with $`i`$ the lens bin and $`j`$ the source bin in $`\gamma_t`$. A block's two-point functions are computed only if the mask keeps one of its entries, so a mask that drops a whole probe also skips its computation.

**The point mass** ([point_mass](#datavectorpoint_mass)) is the point-mass term of $`\gamma_t`$, at each lens bin's mean redshift, as [PointMass::get_pm](../cosmolike/generic_interface.cpp.md#cosmolike_interfacepointmassget_pm) computes it:

```math
\gamma_{t,\mathrm{PM}}^{ij}(\theta) = \frac{4\pi\,(G/c^2)\,B^i\,10^{13}\;g^j(a_i)}{\theta^2\,\chi(a_i)\,a_i^3},\qquad a_i = \frac{1}{1+\bar z^i},
```

with $`B^i`$ the lens bin's point-mass parameter (`GalaxyDensity.pm`), $`G/c^2 = 1.6\times10^{-23}`$ in CosmoLike's units (`GalaxyDensity.G_OVER_C2`), and $`g^j`$ the lensing efficiency of source bin $`j`$ ([g_tomo](../cosmolike/redshift_spline.c.md#g_tomo)), evaluated at the bins' centers $`\theta`$.

**The Fourier-space vector** ([_compute_fourier](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/datavector.py#L103-L134)) has the blocks $`C^{EE}_\ell`$, $`C^{gs}_\ell`$, and $`C^{gg}_\ell`$ at the bands' centers (`Layout.ell`), with the same calibration factors and no point mass. $`C^{EE}_\ell`$ is 0 at and above `layout.lmax_shear` even where the mask keeps the entry, as in CosmoLike ([cosmolike/generic_interface.hpp](../cosmolike/generic_interface.hpp.md), known limitation 1). Every block is computed whatever the mask.

**What is not here.** The baryonic principal components are added to the vector by [Likelihood.add_baryon_pcs](likelihood.py.md#likelihoodadd_baryon_pcs), which the Cobaya adapter calls. The response tables of the physical scale cuts ([cosmolike/cosmo2D_scuts.c](../cosmolike/cosmo2D_scuts.c.md)) are not in the package.

**Checked.** The vectors this class assembles are DC1's real-space and Fourier-space references (pycosmolike's `tests/test_references.py`; `docs/checks/real-space.md`, `docs/checks/fourier-space.md`).

### DataVector.compute

The real-space path reads each block's start from `layout.starts` and its pairs from `layout.shear_pairs`, `ggl_pairs`, and `clustering_pairs`; $`\xi_+`$ fills the first half of the shear block and $`\xi_-`$ the second, pair by pair. The masked entries are written as 0, not left out, so the vector always has `layout.ndata` entries.

### DataVector.point_mass

The factors that do not depend on the angle ($`a_i`$, $`\chi(a_i)`$, the numerator) are computed once per pair, in the same operations and order as `GalaxyDensity.point_mass`, so that every entry is the same double as that method's. A lens bin with $`B^i = 0`$ is skipped and keeps zeros. The lens bin's mean redshift and $`g^j`$ are read through the translation's functions (`redshift_spline.zmean`, `redshift_spline.g_tomo`, `cosmo3D.chi`), from the tables the families wrote.
