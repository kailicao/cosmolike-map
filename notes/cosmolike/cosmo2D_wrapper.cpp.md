## Explanation

**Purpose.** This file holds the C++ functions behind the theory bindings of the Python modules: the two-point functions of [cosmolike/cosmo2D.c](cosmo2D.c.md) for every tomographic bin at once, as Armadillo arrays (or NumPy arrays through CARMA). It computes no physics of its own: Each function sizes an array from the global structures, calls one batched engine of `cosmo2D.c`, and scatters the engine's rows (one per enumerated bin pair) into a (multipole or angle, bin, bin) array. The file's preamble calls them "batch evaluators": "the Python side asks for whole data products, not per-point C calls." They are the notebook layer the core's README describes (`cosmolike/README.md`, [lines 314–346](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L314-L346): Armadillo arrays "with physical axes," exposed by pybind11 and converted to NumPy by CARMA), not the likelihood's path, which goes through [cosmolike/generic_interface.hpp](generic_interface.hpp.md).

**How it fits.**
- **Inputs:** no files; the functions read the global structures ([cosmolike/structs.h](structs.h.md)): `Ntable.Ntheta` and `Ntable.vt` (the angular bins, set by `init_binning`), `like.Ncl` and `like.lrange` (the Fourier bins), `redshift.shear_nbin` and `redshift.clustering_nbin`, the pair counts `tomo.shear_Npowerspectra`, `tomo.ggl_Npowerspectra`, `tomo.clustering_Npowerspectra`, and `like.adopt_limber`; all are set by the `init_*` bindings of [cosmolike/generic_interface.cpp](generic_interface.cpp.md). The pair maps `Z1`, `Z2`, `ZL`, `ZS` come from [cosmolike/redshift_spline.c](redshift_spline.c.md).
- **Who calls it:** the bindings of [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md) (the table below gives the Python names); through them, [roman_real/interface/cosmolike_roman_real_notebook_wrappers.py](../roman_real/interface/cosmolike_roman_real_notebook_wrappers.py.md) and the Roman project's tests (`tests/data_vector/test_hod_cell.py`). The CMB-lensing functions (`w_ks_tomo_cpp`, `C_gk_tomo_limber_cpp`, `C_ks_tomo_limber_cpp`, `C_kk_limber_cpp`) and `get_binning_fourier_space` are bound by no module on this site. The helper `to_np4d` of [cosmolike/cosmo2D_wrapper.hpp](cosmo2D_wrapper.hpp.md) is used by [cosmolike/cosmo2D_scuts_wrapper.cpp](cosmo2D_scuts_wrapper.cpp.md) and [cosmolike/cosmo2D_wrapper_cluster.cpp](cosmo2D_wrapper_cluster.cpp.md), not here.
- **What it calls:** the engines of [cosmolike/cosmo2D.c](cosmo2D.c.md): [`xi_pm_tomo`](cosmo2D.c.md#xi_pm_tomo), [`w_gammat_tomo`](cosmo2D.c.md#w_gammat_tomo), [`w_gg_tomo`](cosmo2D.c.md#w_gg_tomo), [`w_ks_tomo`](cosmo2D.c.md#w_ks_tomo), the batched Limber spectra [`C_ss_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_ss_tomo_limber_nointerp_ells), [`C_gs_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_gs_tomo_limber_nointerp_ells), [`C_gg_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_gg_tomo_limber_nointerp_ells), [`C_gk_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_gk_tomo_limber_nointerp_ells), [`C_ks_tomo_limber_nointerp_ells`](cosmo2D.c.md#c_ks_tomo_limber_nointerp_ells), the point functions [`C_gk_tomo_limber_nointerp`](cosmo2D.c.md#c_gk_tomo_limber_nointerp) and [`C_kk_limber_nointerp`](cosmo2D.c.md#c_kk_limber_nointerp), and the non-Limber [`C_cl_tomo`](cosmo2D.c.md#c_cl_tomo); work arrays come from [`malloc2d`](basics.c.md#malloc2d) (one block, freed by one `free`).
- **Output:** the returned arrays only. The engines fill their own caches (the real-space tables on the first call: "the first engine call computes and caches the whole (pair, theta) table").

**The functions,** with the Python names of the Roman module. "Vector" overloads take an array of multipoles $`\ell`$ (not necessarily integers) and abort on an empty one; "scalar" overloads are what the comments call point diagnostics: They run the whole batch at one $`\ell`$ and read one entry, so a loop over them pays the full cost each time.

| Python name | Function | Returns |
| --- | --- | --- |
| `get_binning_real_space` | [get_binning_real_space](#cosmolike_interfaceget_binning_real_space) | the `Ntable.Ntheta` bin-center angles, in $`\mathrm{arcmin}`$ |
| (none) | [get_binning_fourier_space](#cosmolike_interfaceget_binning_fourier_space) | the `like.Ncl` bin-center multipoles |
| `xi_pm_tomo` | [xi_pm_tomo_cpp](#cosmolike_interfacexi_pm_tomo_cpp) | $`(\xi_+^{ij}(\theta), \xi_-^{ij}(\theta))`$, two arrays (Ntheta, shear_nbin, shear_nbin), both orderings of each pair filled |
| `w_gammat_tomo` | [w_gammat_tomo_cpp](#cosmolike_interfacew_gammat_tomo_cpp) | $`\gamma_t^{ij}(\theta)`$, (Ntheta, clustering_nbin, shear_nbin), the enumerated lens–source pairs only |
| `w_gg_tomo` | [w_gg_tomo_cpp](#cosmolike_interfacew_gg_tomo_cpp) | $`w^i(\theta)`$, (Ntheta, clustering_nbin, clustering_nbin), the diagonal only |
| (none) | [w_ks_tomo_cpp](#cosmolike_interfacew_ks_tomo_cpp) | CMB lensing $`\times`$ shear $`w_{\kappa s}^{i}(\theta)`$, (Ntheta, shear_nbin) |
| `C_ss_tomo_limber` (scalar; vector) | [C_ss_tomo_limber_cpp (2)](#cosmolike_interfacec_ss_tomo_limber_cpp-2); [C_ss_tomo_limber_cpp](#cosmolike_interfacec_ss_tomo_limber_cpp) | $`(C^{EE}_\ell, C^{BB}_\ell)`$ of a source pair; vector: two arrays (nell, shear_nbin, shear_nbin), $`i \le j`$ only |
| `get_gs_redshift_bins` | [gs_bins](#cosmolike_interfacegs_bins) | the (lens, source) bins of each $`\gamma_t`$ pair, (ggl_Npowerspectra, 2), as doubles |
| `C_gs_tomo_limber` (scalar; vector) | [C_gs_tomo_limber_cpp (2)](#cosmolike_interfacec_gs_tomo_limber_cpp-2); [C_gs_tomo_limber_cpp](#cosmolike_interfacec_gs_tomo_limber_cpp) | $`C^{ij}_{\delta_\mathrm{g}\kappa}(\ell)`$; vector: (nell, clustering_nbin, shear_nbin); 0 for an excluded pair |
| `C_gg_tomo_limber` (vector only) | [C_gg_tomo_limber_cpp](#cosmolike_interfacec_gg_tomo_limber_cpp); scalar [C_gg_tomo_limber_cpp (2)](#cosmolike_interfacec_gg_tomo_limber_cpp-2) not bound | $`C^{ii}_{\delta_\mathrm{g}\delta_\mathrm{g}}(\ell)`$, (nell, clustering_nbin, clustering_nbin), the diagonal only |
| `C_gg_tomo` | [C_gg_tomo_cpp](#cosmolike_interfacec_gg_tomo_cpp) | the same, with non-Limber values below `limits.LMAX_NOLIMBER` |
| (none) | [C_gk_tomo_limber_cpp](#cosmolike_interfacec_gk_tomo_limber_cpp) (scalar); [(2)](#cosmolike_interfacec_gk_tomo_limber_cpp-2) (vector) | galaxy $`\times`$ CMB lensing $`C^{i}_{g\kappa}(\ell)`$; vector: (nell, clustering_nbin) |
| (none) | [C_ks_tomo_limber_cpp](#cosmolike_interfacec_ks_tomo_limber_cpp) (scalar); [(2)](#cosmolike_interfacec_ks_tomo_limber_cpp-2) (vector) | CMB lensing $`\times`$ shear $`C^{i}_{\kappa s}(\ell)`$; vector: (nell, shear_nbin) |
| (none) | [C_kk_limber_cpp](#cosmolike_interfacec_kk_limber_cpp) (scalar); [(2)](#cosmolike_interfacec_kk_limber_cpp-2) (vector) | CMB lensing $`C_{\kappa\kappa}(\ell)`$; vector: length nell |

The numbering `(2)` follows the order in this file, which is not the header's: For $`C_{ss}`$, $`C_{gs}`$, and $`C_{gg}`$ the vector overload comes first, for $`C_{gk}`$, $`C_{ks}`$, and $`C_{kk}`$ the scalar one.

**Layout.** The first axis is the angular bin or the multipole, the trailing axes the tomographic bins. Only the pairs the likelihood enumerates are filled; everything else stays zero, so a reader of $`C_{ss}`$ must take the entry with $`i \le j`$ (the scalar overload does this itself), while `xi_pm_tomo_cpp` fills both orderings. The spectra are the engines' exact quadratures at the requested $`\ell`$ (the `_nointerp_ells` functions), not the interpolated tables the real-space sums use.

**Design.** No function keeps state; all depend on the order of setup (the bins and pair counts must be set before the first call). Bin indices are checked with `spdlog::critical` and `exit(1)`, which ends the Python process rather than raising an exception. The CMB-lensing functions mirror those of the other projects (the comments speak of "the last-scattering surface, so kappa carries no bin index").

## Not called on the paths documented here

- [get_binning_fourier_space](#cosmolike_interfaceget_binning_fourier_space), the scalar [C_gg_tomo_limber_cpp](#cosmolike_interfacec_gg_tomo_limber_cpp): bound by no module in the checkouts.
- [w_ks_tomo_cpp](#cosmolike_interfacew_ks_tomo_cpp), [C_gk_tomo_limber_cpp](#cosmolike_interfacec_gk_tomo_limber_cpp), [C_ks_tomo_limber_cpp](#cosmolike_interfacec_ks_tomo_limber_cpp), [C_kk_limber_cpp](#cosmolike_interfacec_kk_limber_cpp) (both overloads of each): the CMB-lensing functions, bound by no module in the checkouts.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **`C_gg_tomo_cpp` against the likelihood.** Compare `C_gg_tomo_cpp` with [`C_gg_tomo_ells`](cosmo2D.c.md#c_gg_tomo_ells) at the Fourier band centers below the non-Limber cutoff; a difference above 0.1% means that the notebook does not show what the likelihood computes. **Run (Nov 20, 2026), with the translation:** With DC1's cosmology and lens sample, at the midpoints of the bands of the Roman project's covariance script below $`\ell = 150`$ (35.5, 49.5, 68.5, 95, and 131.5, from its rounded band edges), `C_gg_tomo_cpp` differs from `C_gg_tomo_ells` by up to 1.5% (lens bin 1), 1.2% (bin 2), and 0.4% to 0.7% in bins 3 to 8, and by 2.0% at $`\ell = 20.5`$; at the integer $`\ell = 60`$, where the truncation changes nothing, bins 4 to 8 agree to $`10^{-14}`$ and bins 1 to 3 differ by up to 0.34%, from the tolerance alone. **Run (Dec 3, 2026), with the translation:** With DC1's cosmology and lens sample, at the logarithmic centers of the Roman Fourier project's bands below `LMAX_NOLIMBER` ($`\ell = 35.3`$, 48.9, 67.8, 94.0, and 130.2), `C_gg_tomo_cpp` differs from [`C_gg_tomo_ells`](cosmo2D.c.md#c_gg_tomo_ells) by up to 2.0%, and by more than 0.1% in 35 of the 40 values; at the integers from 2 to 148, by up to 0.89%. So, below $`\ell = 150`$, the notebook does not show what the likelihood computes. Most of the difference is the truncation to an integer $`\ell`$; the rest is a second difference read from the two functions, the tolerance (0.01 here, 0 in the likelihood's function), seen alone at $`\ell = 60`$ in the Nov 20 run. The two runs differ in their points: the midpoints of the covariance script's bands, against the logarithmic centers at which [`init_binning_fourier`](generic_interface.cpp.md#cosmolike_interfaceinit_binning_fourier) places the likelihood's multipoles.

## Bugs, by priority

1. **(d)** **Suspected.** [`C_gg_tomo_cpp`](#cosmolike_interfacec_gg_tomo_cpp), [line 639](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_wrapper.cpp#L639): The index `(int)(l + 1e-13)` is not checked against 0, so a negative multipole $`\ell \le -1`$ reads before the start of the row (and $`-1 \lt{} \ell \lt{} 0`$ silently gives $`C_0`$). **A possible fix:** Abort, as for an empty array, when any $`\ell \lt{} 0`$ (or $`\ell \lt{} 1`$, where no spectrum is meant).
2. **(c)** **Suspected.** [`C_gg_tomo_cpp`](#cosmolike_interfacec_gg_tomo_cpp), [lines 630–639](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_wrapper.cpp#L630-L639): The notebook's $`C_{gg}`$ is the non-Limber spectrum at the integer `(int)(l + 1e-13)`, so a band center that is not an integer is truncated, where the likelihood's [`C_gg_tomo_ells`](cosmo2D.c.md#c_gg_tomo_ells) adds to the Limber value at $`\ell`$ the non-Limber correction interpolated between the two integers; the binding also passes the tolerance 0.01 to `C_cl_tomo`, where the likelihood's function uses 0. Below $`\ell = 150`$, the two differ by up to 2.0% at the likelihood's band centers (test 1), mostly from the truncation. It reaches only the spectra the notebook shows, not the likelihood. **A possible fix:** Evaluate at the band centers as `C_gg_tomo_ells` does (or call it), with the same tolerance.

### cosmolike_interface::get_binning_real_space

The bin centers in $`\mathrm{arcmin}`$. The edges are logarithmic between `Ntable.vt[RANGE_MIN]` and `Ntable.vt[RANGE_MAX]` (radians), and each center is the area-weighted mean angle of its annulus in the flat-sky limit:

```math
\theta_i = \frac{2}{3}\,\frac{\theta_{\max,i}^3 - \theta_{\min,i}^3}{\theta_{\max,i}^2 - \theta_{\min,i}^2},
```

divided by $`\pi/10800 = 2.9089\times10^{-4}`$ (one $`\mathrm{arcmin}`$ in radians). The comment says these are the same edges as the bin averages of `cosmo2D.c`. The binding in [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md) returns it as a `std::vector` (a Python list), since an Armadillo column would become a 2D array with one column.

### cosmolike_interface::get_binning_fourier_space

The geometric centers of `like.Ncl` logarithmic bins between `like.lrange[RANGE_MIN]` and `like.lrange[RANGE_MAX]`: $`\ell_i = \exp[\ln\ell_\mathrm{min} + (i + 1/2)\,\Delta\ln\ell]`$.

### cosmolike_interface::xi_pm_tomo_cpp

Calls `xi_pm_tomo(pm, i, z1, z2, 1)` for every shear pair and angular bin, with `pm` = 1 for $`\xi_+`$ and $`-1`$ for $`\xi_-`$ (the engine tests `pm > 0`), always Limber (the comment: "the only supported option"); copies each value to both orderings.

### cosmolike_interface::w_gammat_tomo_cpp

$`\gamma_t`$ for the enumerated lens–source pairs, Limber or not as `like.adopt_limber[LIMBER_GS]` says, so it follows the likelihood's choice.

### cosmolike_interface::w_gg_tomo_cpp

$`w(\theta)`$ for the auto pairs, Limber or not as `like.adopt_limber[LIMBER_GG]` says.

### cosmolike_interface::w_ks_tomo_cpp

CMB lensing $`\times`$ shear in real space, Limber, one column per source bin.

### cosmolike_interface::C_ss_tomo_limber_cubes

The shared engine of the two `C_ss_tomo_limber_cpp` overloads: one `C_ss_tomo_limber_nointerp_ells` call for all pairs and multipoles, scattered into the $`(\ell, i, j)`$ cubes with $`i \le j`$; the reversed entries stay zero.

### cosmolike_interface::C_ss_tomo_limber_cpp

The vector overload: $`C^{EE}_\ell`$ and $`C^{BB}_\ell`$ ($`C^{ij}_{\kappa\kappa}`$ of Krause & Eifler [2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eq. 4, with the B mode the engine adds) at many $`\ell`$, as a tuple of two cubes.

### cosmolike_interface::C_ss_tomo_limber_cpp (2)

The scalar overload: one $`\ell`$, one pair in either order (it reads the $`i \le j`$ entry), a tuple of two doubles.

### cosmolike_interface::gs_bins

The lens and source bin of each enumerated $`\gamma_t`$ pair, so that Python can relate the data vector's rows to bins.

### cosmolike_interface::C_gs_tomo_limber_cpp

The vector overload: $`C^{ij}_{\delta_\mathrm{g}\kappa}(\ell)`$ (Krause & Eifler 2017, Eq. 4; what the engine includes is on its page) for the enumerated pairs.

### cosmolike_interface::C_gs_tomo_limber_cpp (2)

The scalar overload, through the vector one; 0 for a pair excluded by `tomo.ggl_exclude`.

### cosmolike_interface::C_gg_tomo_limber_cpp

The vector overload: $`C^{ii}_{\delta_\mathrm{g}\delta_\mathrm{g}}(\ell)`$ for every lens bin, on the diagonal.

### cosmolike_interface::C_gg_tomo_limber_cpp (2)

The scalar overload, through the vector one (not bound in the Roman module).

### cosmolike_interface::C_gg_tomo_cpp

Starts from the Limber cube and, if any requested $`\ell`$ is below `limits.LMAX_NOLIMBER`, runs [`C_cl_tomo`](cosmo2D.c.md#c_cl_tomo) for all integer $`\ell \lt{}`$ `LMAX_NOLIMBER` (tolerance 0.01) and overwrites those entries with the value at the truncated integer (Tests to run, 1; suspected bug 1). The non-Limber computation is the split of Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F)), Eq. 2.10 and its gg form: the nonlinear part in Limber, the linear part by FFTLog.

### cosmolike_interface::C_gk_tomo_limber_cpp

The scalar overload: a direct call of the core's point function, which validates the bin itself.

### cosmolike_interface::C_gk_tomo_limber_cpp (2)

The vector overload: one batched call, one column per lens bin. The result matrix is not zero-filled, but every entry is written.

### cosmolike_interface::C_ks_tomo_limber_cpp

The scalar overload: a one-multipole batch for all source bins, read at bin `ni`.

### cosmolike_interface::C_ks_tomo_limber_cpp (2)

The vector overload: one batched call, one column per source bin.

### cosmolike_interface::C_kk_limber_cpp

The scalar overload: `C_kk_limber_nointerp(l, 0)`.

### cosmolike_interface::C_kk_limber_cpp (2)

The vector overload: one serial call with `init = 1`, which the comment says fills the lazily built tables down the call chain, then an OpenMP loop of `init = 0` calls, which is race-free only because of that first call.
