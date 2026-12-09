## Explanation

**Purpose.** The real-space step of the data vector: the bin-averaged Legendre operators of the angular bins, and the sums of the angular spectra against them. [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) builds the operators once per layout and sums each probe with them; the translation's `cosmo2D` calls the same kernels for [xi_pm_tomo](../../cosmolike/cosmo2D.c.md#xi_pm_tomo), [w_gammat_tomo](../../cosmolike/cosmo2D.c.md#w_gammat_tomo), and [w_gg_tomo](../../cosmolike/cosmo2D.c.md#w_gg_tomo).

**The sums** (Fang et al. 2020a, Eqs. 5.3–5.5), at every integer multipole from the lowest the class sums up to $`\ell_\mathrm{max} - 1`$ (`Ntable.LMAX`), each angular bin $`\theta_i`$:

```math
w^i(\theta) = \sum_\ell \overline{G^{gg}_\ell}(\theta)\,C^{ii}_{gg}(\ell),\qquad \gamma_t^{ij}(\theta) = \sum_\ell \overline{G^{g\kappa}_\ell}(\theta)\,C^{ij}_{g\kappa}(\ell),\qquad \xi^{ij}_\pm(\theta) = \sum_\ell \overline{G^{\pm}_\ell}(\theta)\left[C^{ij}_{EE}(\ell) \pm C^{ij}_{BB}(\ell)\right],
```

with the operators averaged over the bin's edges $`x = \cos\theta`$ in closed forms of $`P_{\ell-1}`$, $`P_\ell`$, $`P_{\ell+1}`$, and their derivatives at the two edges (Fang et al. 2020a, Eqs. 5.6–5.8). For $`w`$,

```math
\overline{G^{gg}_\ell} = \frac{1}{4\pi}\,\frac{\left[P_{\ell+1}(x) - P_{\ell-1}(x)\right]_{x_\mathrm{max}}^{x_\mathrm{min}}}{x_\mathrm{min} - x_\mathrm{max}},
```

which is $`\frac{2\ell+1}{4\pi}\overline{P_\ell}`$; the forms for $`\gamma_t`$ and $`\xi_\pm`$ are written out on the C's page ([cosmolike/cosmo2D.c](../../cosmolike/cosmo2D.c.md), `xi_pm_tomo` and `w_gammat_tomo`), whose expressions the kernels keep term by term.

| Kernel | What it does |
| --- | --- |
| `_w_gg_tomo_kernel_nb`, `_w_gammat_tomo_kernel_nb`, `_xi_pm_tomo_kernels_nb` | the bin-averaged operators of $`w`$, $`\gamma_t`$, and $`\xi_\pm`$, from the Legendre polynomials and their derivatives at the bins' edges |
| [_legendre_sums_nb](#_legendre_sums_nb) | the sums $`\sum_\ell \overline{G_\ell}(\theta_i)\,C(\ell)`$ of every spectrum of a probe ([legendre_sums](../../cosmolike/cosmo2D.c.md#legendre_sums)) |
| `_legendre_sums_xipm_nb` | the same for $`\xi_\pm`$, with $`C_{EE} \pm C_{BB}`$ formed at each $`\ell`$ ([legendre_sums_xipm](../../cosmolike/cosmo2D.c.md#legendre_sums_xipm)) |
| [_legendre_Pl_deriv_array_nb](#_legendre_pl_deriv_array_nb) | $`P_\ell(x)`$ and $`P'_\ell(x)`$ for $`\ell = 0`$ to $`\ell_\mathrm{max}`$ |

The operators' integer factors are formed as Python integers, then made doubles where the plain loop's are, so the operators keep the translation's bits.

### _legendre_sums_nb

Every sum runs over $`\ell`$ in increasing order, as the plain loop adds it. The multipoles go in blocks of 2048 (`LEGENDRE_LBLOCK`), each block's operators transposed to $`[\ell][\theta]`$, so that the sums of all angular bins of one spectrum advance together in a contiguous innermost loop that the compiler can vectorize, each sum still adding its own products in the same order. The sums are kept in a number of lanes rounded up to a multiple of 8, the padded lanes dropped at the end.

### _legendre_Pl_deriv_array_nb

The upward recurrences, $`(\ell+1)P_{\ell+1} = (2\ell+1)\,x\,P_\ell - \ell P_{\ell-1}`$ and $`P'_{\ell+1} = x\,P'_\ell + (\ell+1)P_\ell`$ from $`P'_0 = 0`$. The translation's `gsl_sf_legendre_Pl_deriv_array` (`_translated/lib/gsl.py`) calls it for the bin averages' tables; its docstring notes that the derivative's recurrence needs no division by $`1 - x^2`$, so it stays accurate up to $`x = \pm1`$ (where it gives $`P'_\ell(1) = \ell(\ell+1)/2`$ exactly). There the package's $`\xi_\pm`$ at the smallest angles differs from the C's, which takes the derivatives from GSL, by up to $`2.6\times10^{-6}`$ in relative terms ($`\Delta\chi^2 = 7\times10^{-10}`$ under DC1's covariance), the package's being the more accurate (pycosmolike's `docs/status.md`; `docs/checks/real-space.md`).
