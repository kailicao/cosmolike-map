## Explanation

**Purpose.** This file holds the C++ functions that make the cluster halo model ([cosmolike/halo_cluster.c](halo_cluster.c.md)), the cluster redshift distributions ([cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md)), and the cluster radial weights ([cosmolike/radial_weights_cluster.c](radial_weights_cluster.c.md)) callable from Python, one number at a time (tests) or on whole arrays (notebooks): the cluster counterpart of [cosmolike/halo_wrapper.cpp](halo_wrapper.cpp.md). It holds no physics: Each wrapper checks its input, warms the cluster tables on the calling thread where they depend on the cosmology, and calls one C function, in a serial loop for the arrays.

**How it fits, across files.**
- **Who calls it:** Python, through a project's pybind11 module; the header [cosmolike/halo_wrapper_cluster.hpp](halo_wrapper_cluster.hpp.md) traces `ci.ncl_richness(a)` → `m.def("ncl_richness", …)` in the project's `interface.cpp` → `ncl_richness_cpp` → `ncl_richness`, and gives the rule that the Python name is the C name. No module on this site binds these functions (the Roman module, [roman_real/interface/interface.cpp](../roman_real/interface/interface.cpp.md), has no clusters); the DES cluster project's is outside the map. The core's README lists it among the notebook wrappers, whose Armadillo arrays have physical axes and are converted to NumPy by CARMA (`cosmolike/README.md`, [lines 314–346](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/README.md#L314-L346)); the developers' working notes (`SKILL.md`, "Notebook C++ wrappers") name it, with `cosmo2D_wrapper.cpp`, as the model for them.
- **What it calls:** the C functions in the table below; [`cluster_warmup`](halo_cluster.c.md#cluster_warmup); and, for the radial weights, [`hoverh0`](cosmo3D.c.md#hoverh0), [`chi`](cosmo3D.c.md#chi), and [`f_K`](cosmo3D.c.md#f_k), since the C weights take $`H/H_0`$ and $`f_K`$ from their caller.
- **Global state read:** `cluster.richness_nbin`, `cluster.zdist_nbin`, and `cluster.zdist_table`, to size the arrays and check that the bins were set (by [`init_cluster_richness_bins`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_cluster_richness_bins) and [`set_cluster_zdist`](generic_interface_cluster.cpp.md#cosmolike_interfaceset_cluster_zdist)). It sets nothing.

**The functions.** Each has a scalar overload (the C function's arguments, one value) and an array overload (the continuous arguments as arrays, every bin returned, axes in the C argument order; an `arma::Mat` or `arma::Cube` that carma hands to Python as a numpy array of that shape). The equations are on the pages of the core functions.

| Python name | C++ functions (scalar; array) | Core function | Warm-up | What it returns |
| --- | --- | --- | --- | --- |
| `prob_richness_bin_given_m` | [prob_richness_bin_given_m_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L234-L241), [prob_richness_bin_given_m_cpp (2)](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L259-L280) | [prob_richness_bin_given_m](halo_cluster.c.md#prob_richness_bin_given_m) | no | $`P(\alpha\mid M,z)`$: one value; or (nlnM, nz, richness bins) |
| `ncl_richness` | [ncl_richness_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L321-L328), [ncl_richness_cpp (2)](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L344-L359) | [ncl_richness](halo_cluster.c.md#ncl_richness) | yes | $`n_\alpha(a)`$ in $`(c/H_0)^{-3}`$: one value; or (na, richness bins) |
| `bcl_richness` | [bcl_richness_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L382-L389), [bcl_richness_cpp (2)](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L405-L420) | [bcl_richness](halo_cluster.c.md#bcl_richness) | yes | $`b_\alpha(a)`$: one value; or (na, richness bins) |
| `pcm_1h_richness` | [pcm_1h_richness_cpp](#cosmolike_interfacepcm_1h_richness_cpp), [pcm_1h_richness_cpp (2)](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L476-L501) | [pcm_1h_richness](halo_cluster.c.md#pcm_1h_richness) | yes | $`P^{1h}_\alpha(k,a)`$ in $`(c/H_0)^3`$: one value; or (nk, na, richness bins); the array overload aborts on $`k\le0`$ |
| `phi_cluster` | [phi_cluster_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L547-L553), [phi_cluster_cpp (2)](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L569-L583) | [phi_cluster](redshift_spline_cluster.c.md#phi_cluster) | no | $`\langle\phi_i\mid z\rangle`$: one value; or (nz, cluster bins) |
| `nz_cluster` | [nz_cluster_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L609-L617), [nz_cluster_cpp (2)](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L634-L655) | [nz_cluster](redshift_spline_cluster.c.md#nz_cluster) | yes | $`n_i(z)`$ per unit $`z`$: one value; or (nz, cluster bins, richness bins) |
| `g_cluster` | [g_cluster_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L680-L688), [g_cluster_cpp (2)](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L705-L726) | [g_cluster](redshift_spline_cluster.c.md#g_cluster) | yes | $`g_i(a)`$: one value; or (na, cluster bins, richness bins) |
| `W_cluster` | [W_cluster_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L752-L760), [W_cluster_cpp (2)](#cosmolike_interfacew_cluster_cpp-2) | [W_cluster](radial_weights_cluster.c.md#w_cluster) | yes | $`n_i(z)\,H/H_0`$, with $`H/H_0`$ from `hoverh0(a)`: one value; or (na, cluster bins, richness bins) |
| `W_mag_cluster` | [W_mag_cluster_cpp](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_wrapper_cluster.cpp#L829-L837), [W_mag_cluster_cpp (2)](#cosmolike_interfacew_mag_cluster_cpp-2) | [W_mag_cluster](radial_weights_cluster.c.md#w_mag_cluster) | yes | $`\tfrac32\Omega_m f_K g_i/a`$ without $`C_c`$, with $`f_K`$ from `f_K(chi(a))`: one value; or (na, cluster bins, richness bins) |

**Input checks.** The array overloads abort (`spdlog::critical`, `exit(1)`) on an empty array, on bins not yet set (they size the output before any C check runs), and, where the table read needs it, on $`k \le 0`$ ([`check_wavenumber`](#cosmolike_interfacecheck_wavenumber)) or $`a`$ outside $`(0, 1)`$ ([`check_scale_factor`](#cosmolike_interfacecheck_scale_factor)); the scalar overloads leave the checks to the C functions. The warm-up is skipped for `prob_richness_bin_given_m` and `phi_cluster`, which need no cosmology (the selection-kernel table is built by the first, serial, read).

**Design.** The arrays are filled serially, so the wrappers are safe whatever tables the C functions refill. The README lists the file as computing "halo profiles"; the one profile quantity here is the one-halo spectrum.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### cosmolike_interface::check_richness_bins

Aborts unless `cluster.richness_nbin > 0`.

### cosmolike_interface::check_cluster_redshift_bins

Aborts unless `cluster.zdist_nbin > 0` and `cluster.zdist_table` is set.

### cosmolike_interface::check_not_empty

Aborts on an empty input array.

### cosmolike_interface::check_wavenumber

Aborts unless $`k \gt{} 0`$ (the one-halo table is read at $`\ln k`$).

### cosmolike_interface::check_scale_factor

Aborts unless $`0 \lt{} a \lt{} 1`$, where the radial weights are defined.

### cosmolike_interface::pcm_1h_richness_cpp

The comment adds that `cluster_warmup` builds the one-halo table only when cluster lensing is in the data vector; otherwise the first read builds it, on the calling thread.

### cosmolike_interface::W_cluster_cpp (2)

Computes $`H/H_0`$ = `hoverh0(a)` once per $`a`$ and reuses it for every bin.

### cosmolike_interface::W_mag_cluster_cpp (2)

Computes $`f_K(\chi(a))`$ once per $`a`$ and reuses it for every bin.
