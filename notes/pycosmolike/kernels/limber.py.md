## Explanation

**Purpose.** The compiled steps of the Limber spectra: the tracers' weights at the quadrature nodes, the power spectrum at the nodes' Limber wavenumbers, the sums over the nodes for the three probes, the RSD kernel of clustering, and the tables' reads onto the multipoles. [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) calls them through [LimberTable](../twopoint/two_point.py.md#limbertable), and [Cosmology](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/cosmology/cosmology.py#L58-L421) calls the power read; the translation's `cosmo2D` calls them for its own functions. Each stands for a loop of the C's [cosmolike/cosmo2D.c](../../cosmolike/cosmo2D.c.md) as the translation writes it, in the same operations and order.

**The sums.** At a multipole $`\ell`$ and a node $`p`$ of the rule in $`a`$ (weight $`w_p`$, distance $`f_{K,p}`$), with $`k_p = (\ell+\frac12)/f_{K,p}`$, the Limber spectrum is

```math
C^{ij}(\ell) = \sum_p w_p\,\frac{d\chi}{da}\Big|_p\,\frac{q^i(\chi_p)\,q^j(\chi_p)}{f_{K,p}^2}\,P(k_p, a_p)
```

(Krause & Eifler 2017, Eq. 4, on the nodes), with the weights $`q`$ built from the radial weights of [pycosmolike/kernels/tracers.py](tracers.py.md), the alignment terms, the biases, and the multipole prefactors as the C's integrands combine them ([int_for_C_ss_tomo_limber_tatt_EE_core](../../cosmolike/cosmo2D.c.md#int_for_c_ss_tomo_limber_tatt_ee_core) and its BB twin, [int_for_C_gs_tomo_limber_tatt_core](../../cosmolike/cosmo2D.c.md#int_for_c_gs_tomo_limber_tatt_core), [int_for_C_gs_tomo_limber_bias_oneloop_core](../../cosmolike/cosmo2D.c.md#int_for_c_gs_tomo_limber_bias_oneloop_core); the module holds copies of these integrands, compiled into the sums). Each sum runs in two passes: the nodes' terms into a work row by the plain loop's operations, then the row added in increasing $`p`$, the plain loop's order, so that the first pass can be vectorized and the sum keeps its bits.

| Kernel | The C loop | What it fills |
| --- | --- | --- |
| [_limber_source_weights_nb](#_limber_source_weights_nb) | `C_ss_tomo_limber_work`, `C_gs_tomo_limber_work` | $`W_\kappa`$, $`W_\mathrm{source}`$, and the three alignment amplitudes of every source bin at the nodes |
| `_limber_lens_weights_nb` | `C_gs_tomo_limber_work`, `C_gg_tomo_limber_work` | $`W_\mathrm{gal}`$, $`W_\mathrm{mag}`$, $`b_1`$, and $`b_\mathrm{mag}`$ of every lens bin at the nodes |
| [_limber_p_nodes_nb](#_limber_p_nodes_nb) | the three `_work` functions | $`P(k_p, a_p)`$ at every node and multipole |
| `_C_ss_tomo_limber_sum_nb` | [C_ss_tomo_limber_work](../../cosmolike/cosmo2D.c.md#c_ss_tomo_limber_work) | EE and BB of every source pair, without halo-model alignments |
| `_C_gs_tomo_limber_sum_nb` | [C_gs_tomo_limber_work](../../cosmolike/cosmo2D.c.md#c_gs_tomo_limber_work) | $`C_{\delta_\mathrm{g}\kappa}`$ of every lens-source pair, and its linear-power term, without HOD or halo-model alignments |
| `_C_gg_tomo_limber_sum_nb` | [C_gg_tomo_limber_work](../../cosmolike/cosmo2D.c.md#c_gg_tomo_limber_work) | $`C_{\delta_\mathrm{g}\delta_\mathrm{g}}`$ of every lens bin, and its linear-power term, without HOD or one-loop bias |
| [_C_gg_tomo_limber_rsd_nb](#_c_gg_tomo_limber_rsd_nb) | `C_gg_tomo_limber_work` | the RSD kernel and its mask at every node and multipole |
| `_limber_coarse_to_dense_nb` | [C_ss_tomo_limber](../../cosmolike/cosmo2D.c.md#c_ss_tomo_limber), [C_gs_tomo_limber](../../cosmolike/cosmo2D.c.md#c_gs_tomo_limber) | the coarse tables in $`\ln\ell`$ read onto the dense grid by a natural cubic spline |
| `_limber_fill_interp_nb`, `_limber_fill_interp_rows_nb` | [limber_fill_interp](../../cosmolike/cosmo2D.c.md#limber_fill_interp) | the integer multipoles read from a table linear in $`\ln\ell`$, one or two tables, or every row of a probe |
| `_create_cosmo_nodes_nb` | [create_cosmo_nodes](../../cosmolike/cosmo2D.c.md#create_cosmo_nodes) | the cosmology at the nodes of one rule (the translation's; the classes use [_nodes_nb](background.py.md#_nodes_nb)) |

**The linear-power term.** With non-Limber galaxy-galaxy lensing or clustering, the sums also give the same spectrum on the linear power (`table_lin`), which the non-Limber split subtracts ([pycosmolike/twopoint/two_point.py](../twopoint/two_point.py.md)); there the one-loop bias and alignment inputs read zeros, as the plain loop's `ZERO`.

**What they do not cover.** The HOD and halo-model alignment branches of the `_work` functions, and clustering's one-loop bias branch, have no kernel. `TwoPoint` hands those to the translation's engines, and with them TATT in shear and galaxy-galaxy lensing, and the one-loop bias and RSD in galaxy-galaxy lensing, which the translation's engines compute with these same kernels (the comments above `_C_ss_tomo_limber_sum_nb` and `_C_gs_tomo_limber_sum_nb`; [pycosmolike/twopoint/two_point.py](../twopoint/two_point.py.md), "The translation's engines").

### _limber_source_weights_nb

The weights of one node set for every source bin at once (for galaxy-galaxy lensing, the lens bin's node set), through the twins of [pycosmolike/kernels/tracers.py](tracers.py.md), in the plain loop's operations.

### _limber_p_nodes_nb

For each node, its multipoles in passes: the logarithms of $`k`$, the cells and the table's entries into work rows, the bilinear reads as a plain loop, then the exponentials by [exp_row](_accel.py.md#exp_row), the one step whose values differ from the translation's by up to one unit in the last place. With `pivot`, it reads instead the separable linear term at the lens bin's pivot, $`D(a_p)^2\,P(k_p, a_\mathrm{piv})/D(a_\mathrm{piv})^2`$ (`invgf2` the pivot's $`1/D^2`$).

### _C_gg_tomo_limber_rsd_nb

The RSD kernel $`W_\mathrm{RSD}`$ at $`\chi_0 = \ell/k`$ and $`\chi_1 = (\ell+1)/k`$ ([W_RSD](../../cosmolike/radial_weights.c.md#w_rsd), with $`\ell + \frac12`$ passed as the C's callers pass it), and the mask that sets the node's whole term (not only its RSD part) to 0 where $`\chi_1`$ lies beyond $`\chi(a_\mathrm{min})`$. The first point's values depend on $`\chi_0`$ alone, which takes a few values per node, so they are kept per node in three slots (below, at, and above $`f_K`$) and reused only when $`\chi_0`$ is the same double; the second point's are formed in stages over the nodes of one multipole, so that the interpolation can be vectorized. It returns False when a scale factor or the bin is outside the kernel's range, and the caller runs the plain loop, which reports it.
