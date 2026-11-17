## Explanation

**Purpose.** This file holds the C++ functions behind the scale-cut bindings of the Python modules. For an observable $`X`$ (cosmic shear $`\xi_\pm(\theta)`$ and CMB lensing $`\times`$ shear $`w_{\kappa s}(\theta)`$ in real space; $`C^{EE,BB}_\ell`$ and $`C^{\kappa s}_\ell`$ in Fourier space), it returns two tools, both attributed by the comments to arXiv:2011.06469, Eq. 17:

```math
\frac{d\ln X}{d\ln k} = \frac{dX/d\ln k}{X},\qquad \mathrm{RF}(k_\mathrm{max}) = \frac{\int_{-\infty}^{\ln k_\mathrm{max}} d\ln k\,\left|d\ln X/d\ln k\right|}{\int_{-\infty}^{+\infty} d\ln k\,\left|d\ln X/d\ln k\right|}.
```

The engines take both integrals over the table `Ntable.dCX_dlnk_k` only, the responses being zero outside it ([cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md), Tests to run, 1). The first says which wavenumbers a data point measures ("where the signal comes from"); the second, the response function, what fraction of its response comes from below $`k_\mathrm{max}`$. In the comments' words, the cut itself (solve $`\mathrm{RF}(k) = \alpha`$ and keep the point when that $`k \le k_\mathrm{max}`$) is made downstream of these exports; neither this file nor [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md) root-finds. All the computation, with the method and its caches, is in [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md) and [cosmolike/cosmo2D.c](cosmo2D.c.md); this file validates arguments, allocates, calls one batched engine, and scatters its rows into Armadillo or NumPy arrays, following the same conventions as [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md) (`cosmolike/README.md`, [lines 314–346](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L314-L346), "C++ wrappers for Python notebooks").

**How it fits.**
- **Inputs:** the arguments ($`k`$ or $`k_\mathrm{max}`$ in $`h/\mathrm{Mpc}`$, multipoles $`\ell`$, bin indices) and the global structures: `Ntable.Ntheta`, `redshift.shear_nbin`, `tomo.shear_Npowerspectra`, and through the engines everything the spectra depend on (`Ntable.dCX_dlnk_k` and the other grids: [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md)).
- **Who calls it:** the bindings of [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md) (table below); through them [roman_real/interface/cosmolike_roman_real_notebook_wrappers.py](../roman_real/interface/cosmolike_roman_real_notebook_wrappers.py.md) and the Roman project's `tests/data_vector/test_scale_cut_diagnostics.py`. The $`w_{\kappa s}`$ and $`C^{\kappa s}_\ell`$ functions are bound by no module on this site.
- **What it calls:** in [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md), [`dlnxi_dlnk_pm_tomo_nointerp`](cosmo2D_scuts.c.md#dlnxi_dlnk_pm_tomo_nointerp), [`dlnw_ks_dlnk_tomo_nointerp`](cosmo2D_scuts.c.md#dlnw_ks_dlnk_tomo_nointerp) and the four workers [`RF_xi_tomo_limber_work`](cosmo2D_scuts.c.md#rf_xi_tomo_limber_work), [`RF_w_ks_tomo_limber_work`](cosmo2D_scuts.c.md#rf_w_ks_tomo_limber_work), [`RF_C_ss_tomo_limber_work`](cosmo2D_scuts.c.md#rf_c_ss_tomo_limber_work), [`RF_C_ks_tomo_limber_work`](cosmo2D_scuts.c.md#rf_c_ks_tomo_limber_work); in [cosmolike/cosmo2D.c](cosmo2D.c.md), [`dC_ss_dlnk_tomo_limber_work`](cosmo2D.c.md#dc_ss_dlnk_tomo_limber_work) and [`dC_ks_dlnk_tomo_limber_work`](cosmo2D.c.md#dc_ks_dlnk_tomo_limber_work) in their normalized mode (`normalize = 1`, which divides by $`C_\ell`$ computed inside); [`N_shear`](redshift_spline.c.md#n_shear), `Z1`, `Z2`; the allocators of [cosmolike/basics.c](basics.c.md); and [`to_np4d`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_wrapper.hpp#L36-L70).
- **Output:** the returned arrays; the engines keep their own caches.

**The functions,** with the Python names of the Roman module. Each pair of overloads shares a static helper (`dlnxi_dlnk_cubes`, `dlnw_ks_dlnk_mat`, `dlnC_ss_dlnk_grid`, `dlnC_ks_dlnk_grid`, `RF_xi_grid`, `RF_w_ks_grid`, `RF_C_ss_grid`, `RF_C_ks_grid`) that makes the one engine call.

| Python name | Function (scalar; array) | Returns |
| --- | --- | --- |
| `dlnxi_dlnk_pm_tomo_limber` | [dlnxi_dlnk_pm_tomo_limber_cpp](#cosmolike_interfacedlnxi_dlnk_pm_tomo_limber_cpp); [(2)](#cosmolike_interfacedlnxi_dlnk_pm_tomo_limber_cpp-2) | $`d\ln\xi_\pm/d\ln k`$: a tuple of two arrays (Ntheta, shear_nbin, shear_nbin) at one $`k`$; with many $`k`$, a leading $`k`$ axis |
| (none) | [dlnw_ks_dlnk_tomo_cpp](#cosmolike_interfacedlnw_ks_dlnk_tomo_cpp); [(2)](#cosmolike_interfacedlnw_ks_dlnk_tomo_cpp-2) | $`d\ln w_{\kappa s}/d\ln k`$: (Ntheta, shear_nbin); with many $`k`$, (nk, Ntheta, shear_nbin) |
| `dlnC_ss_dlnk_tomo_limber` | [dlnC_ss_dlnk_tomo_limber_cpp](#cosmolike_interfacedlnc_ss_dlnk_tomo_limber_cpp); [(2)](#cosmolike_interfacedlnc_ss_dlnk_tomo_limber_cpp-2) | $`d\ln C^{EE}_\ell/d\ln k`$, $`d\ln C^{BB}_\ell/d\ln k`$: two doubles at one $`(k, \ell, i, j)`$; two arrays (nk, nl, shear_nbin, shear_nbin) on a grid |
| (none) | [dlnC_ks_dlnk_tomo_limber_cpp](#cosmolike_interfacedlnc_ks_dlnk_tomo_limber_cpp); [(2)](#cosmolike_interfacedlnc_ks_dlnk_tomo_limber_cpp-2) | $`d\ln C^{\kappa s}_\ell/d\ln k`$: a double; (nk, nl, shear_nbin) |
| `rf_xi_tomo_limber` | [RF_xi_tomo_limber_cpp](#cosmolike_interfacerf_xi_tomo_limber_cpp); [(2)](#cosmolike_interfacerf_xi_tomo_limber_cpp-2) | RF of $`\xi_+`$ and $`\xi_-`$: two doubles at one $`(k_\mathrm{max}, \theta_t, i, j)`$; two arrays (nk, Ntheta, shear_nbin, shear_nbin) |
| (none) | [RF_w_ks_tomo_cpp](#cosmolike_interfacerf_w_ks_tomo_cpp); [(2)](#cosmolike_interfacerf_w_ks_tomo_cpp-2) | RF of $`w_{\kappa s}`$: a double; (nk, Ntheta, shear_nbin) |
| `rf_C_ss_tomo_limber` | [RF_C_ss_tomo_limber_cpp](#cosmolike_interfacerf_c_ss_tomo_limber_cpp); [(2)](#cosmolike_interfacerf_c_ss_tomo_limber_cpp-2) | RF of $`C^{EE}_\ell`$ and $`C^{BB}_\ell`$: two doubles; two arrays (nk, nl, shear_nbin, shear_nbin) |
| (none) | [RF_C_ks_tomo_limber_cpp](#cosmolike_interfacerf_c_ks_tomo_limber_cpp); [(2)](#cosmolike_interfacerf_c_ks_tomo_limber_cpp-2) | RF of $`C^{\kappa s}_\ell`$: a double; (nk, nl, shear_nbin) |

**Layout.** The many-$`k`$ outputs put $`k`$ (or $`k_\mathrm{max}`$) first, then the angular bin or multipole, then the bins, and are Fortran-ordered NumPy arrays built by `to_np4d` or its 3D analog [`to_np3d`](#cosmolike_interfaceto_np3d). The real-space $`\xi_\pm`$ outputs fill both orderings of each source pair; the Fourier-space $`C^{EE,BB}`$ outputs only $`i \le j`$, the reversed entries staying zero, as in [cosmolike/cosmo2D_wrapper.cpp](cosmo2D_wrapper.cpp.md). The scalar overloads accept a pair in either order: They read the row `N_shear(ni, nj)`. The scalar real-space derivatives are not point diagnostics: One $`k`$ already gives every pair and angular bin. The RF overloads take $`k_\mathrm{max}`$ only, never $`\theta`$ or the pair, as arguments to the engine; the angular bin `nt` of the scalar `RF_xi_tomo_limber_cpp` only selects the entry read.

**Design.** Every scalar and array overload checks its arguments ($`k \gt{} 0`$, bin indices in range, non-empty arrays) and stops the process with `spdlog::critical` and `exit(1)`, except the four real-space derivative functions, $`d\ln\xi_\pm/d\ln k`$ and $`d\ln w_{\kappa s}/d\ln k`$, which pass $`k`$ unchecked (the engines return zeros for $`k`$ outside their table: [`dlnxi_dlnk_pm_tomo_nointerp`](cosmo2D_scuts.c.md#dlnxi_dlnk_pm_tomo_nointerp)). The loops over $`k`$ in the real-space derivatives are serial; the engine is parallel inside. The questions on the method itself (the range of the normalizing integral, the absolute value, the Limber denominators) are on [cosmolike/cosmo2D_scuts.c](cosmo2D_scuts.c.md), questions 1 and 2, and its Tests to run, 1–3.

## Not called on the paths documented here

- [dlnw_ks_dlnk_tomo_cpp](#cosmolike_interfacedlnw_ks_dlnk_tomo_cpp), [dlnC_ks_dlnk_tomo_limber_cpp](#cosmolike_interfacedlnc_ks_dlnk_tomo_limber_cpp), [RF_w_ks_tomo_cpp](#cosmolike_interfacerf_w_ks_tomo_cpp), [RF_C_ks_tomo_limber_cpp](#cosmolike_interfacerf_c_ks_tomo_limber_cpp): bound by no module in the checkouts.

## Questions for the experts

1. **The Python docstrings.** The bindings call RF "int from -infty to k of |dlnC_ss_dlnk|", without the normalization this file's comments and its engines apply, and `rf_xi_tomo_limber`'s says "(fourier - limber)" for a real-space quantity (see [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md)). Should they say "fraction of the response below $`k_\mathrm{max}`$"? **Our reading (Nov 6, 2026, from the papers and code):** Yes: RF is normalized by its value at $`k \to \infty`$, so it runs from 0 to 1 (`cosmo2D_scuts.c`, [line 1119](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L1119), and the denominators at lines [572](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L572) and [949](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts.c#L949)); the docstrings omit the normalization.

## Bugs, by priority

1. **(d)** **Suspected.** The array overload [`dlnC_ss_dlnk_tomo_limber_cpp (2)`](#cosmolike_interfacedlnc_ss_dlnk_tomo_limber_cpp-2) ([lines 470–476](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts_wrapper.cpp#L470-L476)) reports an empty `l` or `k` array under the name `dlnw_ks_dlnk_tomo_cpp`, and the array overload [`RF_C_ss_tomo_limber_cpp (2)`](#cosmolike_interfacerf_c_ss_tomo_limber_cpp-2) ([lines 1091–1097](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_scuts_wrapper.cpp#L1091-L1097)) under `RF_w_ks_tomo_cpp`: The error names a function the user did not call. **A possible fix:** Use the function's own name in both messages.

### cosmolike_interface::to_np3d

Stacks a field of equally shaped matrices into a Fortran-ordered NumPy array $`(n, \text{rows}, \text{cols})`$, as [`to_np4d`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_wrapper.hpp#L36-L70) does for cubes; a shape mismatch stops the process. Used by the $`w_{\kappa s}`$ and $`C^{\kappa s}_\ell`$ array overloads, whose outputs have one bin index instead of a pair.

### cosmolike_interface::dlnxi_dlnk_cubes

One `dlnxi_dlnk_pm_tomo_nointerp(k)` call, which returns rows `[0]` ($`\xi_+`$) and `[1]` ($`\xi_-`$), each indexed by pair $`\times`$ angular bin (`nz * Ntheta + i`); scatters both orderings and frees the engine's array.

### cosmolike_interface::dlnxi_dlnk_pm_tomo_limber_cpp

$`d\ln\xi_\pm/d\ln k`$ at one $`k`$ for every pair and angular bin.

### cosmolike_interface::dlnxi_dlnk_pm_tomo_limber_cpp (2)

The same at many $`k`$, one engine call per $`k`$, stacked by `to_np4d`.

### cosmolike_interface::dlnw_ks_dlnk_mat

One `dlnw_ks_dlnk_tomo_nointerp(k)` call (indexed source bin $`\times`$ angular bin), scattered into a (Ntheta, shear_nbin) matrix.

### cosmolike_interface::dlnw_ks_dlnk_tomo_cpp

$`d\ln w_{\kappa s}/d\ln k`$ at one $`k`$.

### cosmolike_interface::dlnw_ks_dlnk_tomo_cpp (2)

The same at many $`k`$, stacked by `to_np3d`.

### cosmolike_interface::dlnC_ss_dlnk_grid

Allocates $`[2][\text{pairs}][n_k][n_\ell]`$ and fills it with `dC_ss_dlnk_tomo_limber_work` in its normalized mode, so the entries are $`d\ln C/d\ln k`$ directly; in Limber each $`(k, \ell)`$ is one point on the line of sight, $`\chi = (\ell+1/2)/k`$, and the entry is 0 where that point lies outside the sources. The caller frees the array.

### cosmolike_interface::dlnC_ss_dlnk_tomo_limber_cpp

One $`(k, \ell)`$ and one pair: the whole batch on a $`1\times1`$ grid, read at `N_shear(ni, nj)`.

### cosmolike_interface::dlnC_ss_dlnk_tomo_limber_cpp (2)

The $`(k, \ell)`$ grid: one engine call, scattered into one $`(\ell, i, j)`$ cube per $`k`$ (suspected bug 1).

### cosmolike_interface::dlnC_ks_dlnk_grid

As `dlnC_ss_dlnk_grid`, for CMB lensing $`\times`$ shear with `dC_ks_dlnk_tomo_limber_work`; $`[\text{source bins}][n_k][n_\ell]`$.

### cosmolike_interface::dlnC_ks_dlnk_tomo_limber_cpp

One $`(k, \ell)`$ and one source bin.

### cosmolike_interface::dlnC_ks_dlnk_tomo_limber_cpp (2)

The $`(k, \ell)`$ grid, stacked by `to_np3d`.

### cosmolike_interface::RF_xi_grid

Allocates $`[2][\text{pairs}][n_k][N_\theta]`$ and fills it with `RF_xi_tomo_limber_work` on the given $`\ln k_\mathrm{max}`$ values.

### cosmolike_interface::RF_xi_tomo_limber_cpp

RF of $`\xi_+`$ and $`\xi_-`$ at one $`k_\mathrm{max}`$, one angular bin, and one pair: the full batch at one $`k_\mathrm{max}`$, read at one entry.

### cosmolike_interface::RF_xi_tomo_limber_cpp (2)

RF of $`\xi_\pm`$ on a list of $`k_\mathrm{max}`$, both orderings filled.

### cosmolike_interface::RF_w_ks_grid

As `RF_xi_grid`, for $`w_{\kappa s}`$ with `RF_w_ks_tomo_limber_work`.

### cosmolike_interface::RF_w_ks_tomo_cpp

RF of $`w_{\kappa s}`$ at one $`k_\mathrm{max}`$, angular bin, and source bin.

### cosmolike_interface::RF_w_ks_tomo_cpp (2)

The same on a list of $`k_\mathrm{max}`$, stacked by `to_np3d`.

### cosmolike_interface::RF_C_ss_grid

Allocates $`[2][\text{pairs}][n_k][n_\ell]`$ and fills it with `RF_C_ss_tomo_limber_work` on the $`(\ln k_\mathrm{max}, \ell)`$ grid.

### cosmolike_interface::RF_C_ss_tomo_limber_cpp

RF of $`C^{EE}_\ell`$ and $`C^{BB}_\ell`$ at one $`(k_\mathrm{max}, \ell)`$ and one pair.

### cosmolike_interface::RF_C_ss_tomo_limber_cpp (2)

The $`(k_\mathrm{max}, \ell)`$ grid, $`i \le j`$ only (suspected bug 1).

### cosmolike_interface::RF_C_ks_grid

As `RF_C_ss_grid`, for CMB lensing $`\times`$ shear with `RF_C_ks_tomo_limber_work`.

### cosmolike_interface::RF_C_ks_tomo_limber_cpp

RF of $`C^{\kappa s}_\ell`$ at one $`(k_\mathrm{max}, \ell)`$ and source bin.

### cosmolike_interface::RF_C_ks_tomo_limber_cpp (2)

The $`(k_\mathrm{max}, \ell)`$ grid, stacked by `to_np3d`.
