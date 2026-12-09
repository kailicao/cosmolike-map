## Explanation

**Purpose.** The cosmology's tables read inside compiled code: the comoving distance and its inverse, the growth factor and rate, the matter power spectrum at $`(k, a)`$, and the cosmology at the Limber quadrature nodes, each a twin of a function of the translation's `_translated/cosmolike/cosmo3D.py` (the C's [cosmolike/cosmo3D.c](../../cosmolike/cosmo3D.c.md)). [Cosmology](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/cosmology/cosmology.py#L58-L421) calls the loops ([_nodes_nb](#_nodes_nb), [_set_growth_rate_nb](#_set_growth_rate_nb)), the other kernels compile the twins in, and the translation's `cosmo3D` and `generic_interface` call the rest. Each twin takes the tables it reads as one tuple, gathered by the class's or the translation's `<function>_args()` (`Cosmology.chi_args`, `p_lin_args`, `f_growth_args`).

**The twins** (compiled into each caller, `njit_inline`, except `_sigma2_field_read_nb`, compiled once, `njit`):

| Twin | What it returns | The C |
| --- | --- | --- |
| `_chi_all_nb` | $`\chi(a)`$ and $`d\chi/da`$ from the distance table, in $`c/H_0`$ | [chi_all](../../cosmolike/cosmo3D.c.md#chi_all) |
| `_a_chi_nb` | $`a(\chi)`$, the table read the other way through the bucket index | [a_chi](../../cosmolike/cosmo3D.c.md#a_chi) |
| `_hoverh0_nb` | $`H(a)/H_0 = 1/(a^2\,d\chi/da)`$ | [hoverh0](../../cosmolike/cosmo3D.c.md#hoverh0) |
| `_norm_growfac_all_nb` | $`D(a)`$ and $`f(a)`$, $`D`$ normalized to 1 at $`z = 0`$ on request | [norm_growfac_all](../../cosmolike/cosmo3D.c.md#norm_growfac_all) |
| `_f_growth_nb` | $`f(z)`$ | [f_growth](../../cosmolike/cosmo3D.c.md#f_growth) |
| `_p_lin_nb`; `_p_zcell_nb` with `_p_read_nb` | $`P_\mathrm{lin}(k, a)`$; any table's $`P(k, a)`$, its redshift cell found once, in $`(c/H_0)^3`$ | [p_lin](../../cosmolike/cosmo3D.c.md#p_lin), [p_lin_at_a](../../cosmolike/cosmo3D.c.md#p_lin_at_a), [p_nonlin_at_a](../../cosmolike/cosmo3D.c.md#p_nonlin_at_a) |
| `_bisect_index_nb`, `_piecewise_index_nb` | the bracket of a value in a grid, by bisection or by the grid's uniform segments | [piecewise_index](../../cosmolike/cosmo3D.c.md#piecewise_index) |
| `_sigma2_field_read_nb` | the bilinear read of the $`\sigma^2(M, a)`$ tables, with their clamps | [sigma2_field_read](../../cosmolike/cosmo3D.c.md#sigma2_field_read) |

The power tables hold $`\ln P`$ on a grid of $`\log_{10}k`$ (rows) and $`z`$ (columns), with the grid itself in the last row and column; a read is bilinear in $`(\log_{10}k, z)`$, clamped to the first and last cells in $`k`$, then exponentiated.

**The loops** (each compiled once, `njit`):

- [_nodes_nb](#_nodes_nb): the cosmology at the Gauss–Legendre nodes of each panel in $`a`$, the columns of the translation's `cosmo2D.cosmo_nodes`: $`a`$, the weight, $`\chi`$, $`D`$, $`H/H_0`$, and $`d\chi/da`$. `Cosmology` fills its Limber nodes with it ([LimberTable](../twopoint/two_point.py.md#limbertable) reads them).
- [_set_growth_rate_nb](#_set_growth_rate_nb): the growth rate on the growth table's redshifts, from a Lagrange derivative of $`G`$ (below), as [set_growth](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_growth) fills it.
- `_p_at_a_nb`: the read of $`P(k, a)`$ for many wavenumbers in one redshift cell (`p_lin_at_a` and `p_nonlin_at_a` without baryons).
- `_set_chi_bucket_index_nb`: the check that $`\chi(z)`$ increases and the bucket index of $`a(\chi)`$ ([set_chi_bucket_index](../../cosmolike/cosmo3D.c.md#set_chi_bucket_index)); False where $`\chi(z)`$ does not increase, and the translation's plain function reports it.
- `sigma2_spline_coeffs`, `_sigma2_fields_input_nb`, `_sigma2_fields_product_nb`, and `_sigma2_fields_rows_nb`: the steps of [sigma2_fields_build](../../cosmolike/cosmo3D.c.md#sigma2_fields_build) at one scale factor (the zero-padded FFT input, its product with a Mellin kernel, and the normalized variance and mass slope resampled at the mass nodes by a natural cubic spline, [sigma2_spline_coeffs](../../cosmolike/cosmo3D.c.md#sigma2_spline_coeffs)), for the halo model's tables.

**Versions.** With the flag `dc1` in their argument tuples (true under the `cosmolike_version` of the data challenge), `_chi_all_nb` and `_a_chi_nb` find their bracket by bisection (`_bisect_index_nb`), where the default finds it from the uniform segments or the bucket index; the interpolation that follows is the same.

### _set_growth_rate_nb

At node $`i`$, with a stencil of `stencil_width` nodes starting at $`i - 2`$ (shifted to stay inside the table),

```math
f_i = 1 - (1+z_i)\,\frac{1}{G_i}\sum_{n} G_n\,\ell'_n(z_i),
```

where $`\ell_n`$ is the Lagrange basis polynomial of node $`n`$ on the stencil, its derivative written out as a sum of products in the plain loop's order.

### _nodes_nb

The rule's nodes come from the GSL table's non-negative half (`w.x`, `w.w`), mirrored to the negative half in GSL's order, so that the nodes and weights are those of `gsl_integration_glfixed_point` bit for bit.
