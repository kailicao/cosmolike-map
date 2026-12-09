## Explanation

**Purpose.** The compiled steps of the non-Limber galaxy-galaxy lensing and clustering at low multipoles: the radial kernels on the logarithmic $`\chi`$ grid that FFTLog transforms, and the sums over wavenumber that turn the transforms into spectra. [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) calls them in its non-Limber blocks ([TwoPoint._nonlimber_gs](../twopoint/two_point.py.md#twopoint_nonlimber_gs), [_gs_core](../twopoint/two_point.py.md#twopoint_gs_core), [_gg_core](../twopoint/two_point.py.md#twopoint_gg_core)), with the transforms of [pycosmolike/kernels/fftlog.py](fftlog.py.md) between them; the translation's `cosmo2D` calls them for [C_gs_tomo_core](../../cosmolike/cosmo2D.c.md#c_gs_tomo_core) and [C_cl_tomo_core](../../cosmolike/cosmo2D.c.md#c_cl_tomo_core), whose loops they stand for.

**The split.** The spectrum below the non-Limber limit is the exact projection of the linear power plus the Limber difference of the nonlinear and linear powers (Fang et al. 2020a, Eq. 2.10, written there for the density alone; the last line of Eq. 4.2 for clustering, Eq. 4.11 for galaxy-galaxy lensing):

```math
C^{ij}(\ell) = C^{ij}_\mathrm{exact}[P_\mathrm{lin}](\ell) + C^{ij}_\mathrm{Limber}[P_\delta](\ell) - C^{ij}_\mathrm{Limber}[P_\mathrm{lin}](\ell).
```

The Limber terms come from [pycosmolike/kernels/limber.py](limber.py.md); the sums here add them to the exact term.

**The radial kernels** ([_nonlimber_radial_rows_nb](#_nonlimber_radial_rows_nb)), at the nodes $`\chi_q = \chi_\mathrm{min}\,e^{q\,\Delta\ln\chi}`$, each with the growth $`D(a)`$ of the node, three rows per lens bin $`i`$ (zero outside the bin's Limber range in $`z`$),

```math
f^i_\mathrm{D} = \chi\,n^i(z)\,\frac{H}{H_0}\,D\,b_1^i,\qquad f^i_\mathrm{RSD} = -\chi\,n^i(z)\,\frac{H}{H_0}\,D\,f,\qquad f^i_\mathrm{M} = \frac{W^i_\mathrm{mag}\,D}{f_K\,(c/H_0)^2},
```

the RSD row only with RSD, and one row per source bin $`j`$, $`f^j_\kappa = (W^j_\kappa - W^j_\mathrm{source}\,C^j_1)\,D/(f_K\,(c/H_0)^2)`$, NLA alignments included. FFTLog transforms each row with the spherical Bessel function of its derivative order into $`F_\ell(k)`$ at the wavenumbers $`k_q = (\ell+1)/\chi_{N-1-q}`$.

**The sums,** over the wavenumbers $`k_q`$ of the transforms ($`\Delta\ln k`$ their step), with the linear power at the lens bin's pivot rescaled by the growth, $`\tilde P(k) = P_\mathrm{lin}(k, a_\mathrm{piv})/D(a_\mathrm{piv})^2`$:

```math
C^{ii}_{\delta_\mathrm{g}\delta_\mathrm{g},\mathrm{exact}}(\ell) = \frac{2}{\pi}\,\Delta\ln k\sum_q k_q^3\,\tilde P(k_q)\left[F^i_{\mathrm{D},\ell} + F^i_{\mathrm{RSD},\ell} + b^i_\mathrm{mag}\,\ell(\ell+1)\,\frac{F^i_{\mathrm{M},\ell}}{k_q^2}\right]^2,
```

```math
C^{ij}_{\delta_\mathrm{g}\kappa,\mathrm{exact}}(\ell) = \frac{2}{\pi}\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}\,\Delta\ln k\sum_q k_q^3\,\tilde P(k_q)\left[F^i_{\mathrm{D},\ell} + F^i_{\mathrm{RSD},\ell} + b^i_\mathrm{mag}\,\ell(\ell+1)\,\frac{F^i_{\mathrm{M},\ell}}{k_q^2}\right]\frac{F^j_{\kappa,\ell}}{k_q^2},
```

with $`k_q^3\,\tilde P(k_q)`$ formed in units of $`c/H_0`$, $`b_\mathrm{mag}`$ at $`z = 0`$, and the galaxy-galaxy lensing spectrum set to 0 below $`\ell = 2`$.

| Kernel | What it does |
| --- | --- |
| [_nonlimber_radial_rows_nb](#_nonlimber_radial_rows_nb) | the grid and the radial rows, lens rows only for clustering |
| `_nonlimber_lens_rows_nb` | the three lens rows at one node (compiled into the one above) |
| `_C_gs_tomo_core_pk_nb` | $`1/k_q^2`$ and $`k_q^3\,\tilde P(k_q)`$ for a block of multipoles, the wavenumber half of the read done once for every lens bin |
| `_C_gs_tomo_core_sum_nb` | the galaxy-galaxy lensing sums of a block, for the pairs not yet converged |
| [_C_cl_tomo_core_rows_nb](#_c_cl_tomo_core_rows_nb) | the clustering integrand and sums of a block for one lens bin |
| `_cfftlog_ells_p2_list_nb` | the translation's list of the rows to transform (the classes use `fftlog._rows_nb`) |

Each sum runs in two passes, the terms into a work row and then their sum in the plain loop's order; the clustering sum adds its row in the C's SIMD lanes ([_simd_array_sum_nb](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/kernels/splines.py#L60-L78)), as `C_cl_tomo_core` does.

### _nonlimber_radial_rows_nb

It returns False when a node's scale factor is outside $`(0, 1)`$, the radial weights' fatal error, and the caller runs the plain loop, which reports it.

### _C_cl_tomo_core_rows_nb

The redshift cell of the power read is that of the bin's pivot, found once for the call; each multipole's nodes then go in passes (the logarithms of $`k`$, the cells and the table's entries, the bilinear reads, the exponentials by [exp_row](_accel.py.md#exp_row), and the integrand's factors). The exponentials are the step whose values differ from the translation's by up to one unit in the last place; the galaxy-galaxy lensing kernels use the C library's exponential.
