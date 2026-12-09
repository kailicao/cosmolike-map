## Explanation

The two loops of the inverse covariance's setup that run as kernels, each in the operations and order of [IP::set_inv_cov](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceipset_inv_cov) (through the translation's `generic_interface`). [Likelihood](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L29-L322) calls both:

- [_set_inv_cov_fill_nb](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/linalg.py#L39-L67) fills the covariance from the file's rows (3, 4, or 10 columns: the third column, the sum of the third and fourth, or the sum of the ninth and tenth), each entry $`(j, k)`$ masked off the diagonal and mirrored to $`(k, j)`$. It checks every index first and returns False, before writing anything, when one is out of range; the caller then runs its plain loop.
- [_set_inv_cov_masks_nb](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/linalg.py#L14-L34) applies the mask again to the inverse (the masked rows and columns 0, mirrored), then fills the squeezed covariance and inverse at the kept rows, by `index_sqzd`. It returns False on an inconsistent index.

The inversion itself (the correlation matrix, its eigenvalues, the solve, the residual) is not here: It runs in NumPy and LAPACK on one thread, in [Likelihood._invert](../likelihood.py.md#likelihood_invert).
