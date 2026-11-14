## Explanation

**Purpose.** This file holds the C++ functions that make the cluster halo model ([[cosmolike/halo_cluster.c]]), the cluster redshift distributions ([[cosmolike/redshift_spline_cluster.c]]), and the cluster radial weights ([[cosmolike/radial_weights_cluster.c]]) callable from Python, one number at a time (tests) or on whole arrays (notebooks): the cluster counterpart of [[cosmolike/halo_wrapper.cpp]]. It holds no physics: Each wrapper checks its input, warms the cluster tables on the calling thread where they depend on the cosmology, and calls one C function, in a serial loop for the arrays.

**How it fits, across files.**
- **Who calls it:** Python, through a project's pybind11 module; the header [[cosmolike/halo_wrapper_cluster.hpp]] traces `ci.ncl_richness(a)` → `m.def("ncl_richness", …)` in the project's `interface.cpp` → `ncl_richness_cpp` → `ncl_richness`, and gives the rule that the Python name is the C name. No module on this site binds these functions (the Roman module, [[roman_real/interface/interface.cpp]], has no clusters); the DES cluster project's is outside the map. The core's README lists it among the notebook wrappers, whose Armadillo arrays have physical axes and are converted to NumPy by CARMA (`cosmolike/README.md`, lines 314–346); the developers' working notes (`SKILL.md`, "Notebook C++ wrappers") name it, with `cosmo2D_wrapper.cpp`, as the model for them.
- **What it calls:** the C functions in the table below; [[cosmolike/halo_cluster.c#cluster_warmup|`cluster_warmup`]]; and, for the radial weights, [[cosmolike/cosmo3D.c#hoverh0|`hoverh0`]], [[cosmolike/cosmo3D.c#chi|`chi`]], and [[cosmolike/cosmo3D.c#f_K|`f_K`]], since the C weights take $H/H_0$ and $f_K$ from their caller.
- **Global state read:** `cluster.richness_nbin`, `cluster.zdist_nbin`, and `cluster.zdist_table`, to size the arrays and check that the bins were set (by [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::init_cluster_richness_bins|`init_cluster_richness_bins`]] and [[cosmolike/generic_interface_cluster.cpp#cosmolike_interface::set_cluster_zdist|`set_cluster_zdist`]]). It sets nothing.

**The functions.** Each has a scalar overload (the C function's arguments, one value) and an array overload (the continuous arguments as arrays, every bin returned, axes in the C argument order; an `arma::Mat` or `arma::Cube` that carma hands to Python as a numpy array of that shape). The equations are on the pages of the core functions.

| Python name | C++ functions (scalar; array) | Core function | Warm-up | What it returns |
| --- | --- | --- | --- | --- |
| `prob_richness_bin_given_m` | [[#cosmolike_interface::prob_richness_bin_given_m_cpp\|prob_richness_bin_given_m_cpp]], [[#cosmolike_interface::prob_richness_bin_given_m_cpp (2)\|prob_richness_bin_given_m_cpp (2)]] | [[cosmolike/halo_cluster.c#prob_richness_bin_given_m\|prob_richness_bin_given_m]] | no | $P(\alpha\mid M,z)$: one value; or (nlnM, nz, richness bins) |
| `ncl_richness` | [[#cosmolike_interface::ncl_richness_cpp\|ncl_richness_cpp]], [[#cosmolike_interface::ncl_richness_cpp (2)\|ncl_richness_cpp (2)]] | [[cosmolike/halo_cluster.c#ncl_richness\|ncl_richness]] | yes | $n_\alpha(a)$ in $(c/H_0)^{-3}$: one value; or (na, richness bins) |
| `bcl_richness` | [[#cosmolike_interface::bcl_richness_cpp\|bcl_richness_cpp]], [[#cosmolike_interface::bcl_richness_cpp (2)\|bcl_richness_cpp (2)]] | [[cosmolike/halo_cluster.c#bcl_richness\|bcl_richness]] | yes | $b_\alpha(a)$: one value; or (na, richness bins) |
| `pcm_1h_richness` | [[#cosmolike_interface::pcm_1h_richness_cpp\|pcm_1h_richness_cpp]], [[#cosmolike_interface::pcm_1h_richness_cpp (2)\|pcm_1h_richness_cpp (2)]] | [[cosmolike/halo_cluster.c#pcm_1h_richness\|pcm_1h_richness]] | yes | $P^{1h}_\alpha(k,a)$ in $(c/H_0)^3$: one value; or (nk, na, richness bins); the array overload aborts on $k\le0$ |
| `phi_cluster` | [[#cosmolike_interface::phi_cluster_cpp\|phi_cluster_cpp]], [[#cosmolike_interface::phi_cluster_cpp (2)\|phi_cluster_cpp (2)]] | [[cosmolike/redshift_spline_cluster.c#phi_cluster\|phi_cluster]] | no | $\langle\phi_i\mid z\rangle$: one value; or (nz, cluster bins) |
| `nz_cluster` | [[#cosmolike_interface::nz_cluster_cpp\|nz_cluster_cpp]], [[#cosmolike_interface::nz_cluster_cpp (2)\|nz_cluster_cpp (2)]] | [[cosmolike/redshift_spline_cluster.c#nz_cluster\|nz_cluster]] | yes | $n_i(z)$ per unit $z$: one value; or (nz, cluster bins, richness bins) |
| `g_cluster` | [[#cosmolike_interface::g_cluster_cpp\|g_cluster_cpp]], [[#cosmolike_interface::g_cluster_cpp (2)\|g_cluster_cpp (2)]] | [[cosmolike/redshift_spline_cluster.c#g_cluster\|g_cluster]] | yes | $g_i(a)$: one value; or (na, cluster bins, richness bins) |
| `W_cluster` | [[#cosmolike_interface::W_cluster_cpp\|W_cluster_cpp]], [[#cosmolike_interface::W_cluster_cpp (2)\|W_cluster_cpp (2)]] | [[cosmolike/radial_weights_cluster.c#W_cluster\|W_cluster]] | yes | $n_i(z)\,H/H_0$, with $H/H_0$ from `hoverh0(a)`: one value; or (na, cluster bins, richness bins) |
| `W_mag_cluster` | [[#cosmolike_interface::W_mag_cluster_cpp\|W_mag_cluster_cpp]], [[#cosmolike_interface::W_mag_cluster_cpp (2)\|W_mag_cluster_cpp (2)]] | [[cosmolike/radial_weights_cluster.c#W_mag_cluster\|W_mag_cluster]] | yes | $\tfrac32\Omega_m f_K g_i/a$ without $C_c$, with $f_K$ from `f_K(chi(a))`: one value; or (na, cluster bins, richness bins) |

**Input checks.** The array overloads abort (`spdlog::critical`, `exit(1)`) on an empty array, on bins not yet set (they size the output before any C check runs), and, where the table read needs it, on $k \le 0$ ([[#cosmolike_interface::check_wavenumber|`check_wavenumber`]]) or $a$ outside $(0, 1)$ ([[#cosmolike_interface::check_scale_factor|`check_scale_factor`]]); the scalar overloads leave the checks to the C functions. The warm-up is skipped for `prob_richness_bin_given_m` and `phi_cluster`, which need no cosmology (the selection-kernel table is built by the first, serial, read).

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

Aborts unless $k > 0$ (the one-halo table is read at $\ln k$).

### cosmolike_interface::check_scale_factor

Aborts unless $0 < a < 1$, where the radial weights are defined.

### cosmolike_interface::pcm_1h_richness_cpp

The comment adds that `cluster_warmup` builds the one-halo table only when cluster lensing is in the data vector; otherwise the first read builds it, on the calling thread.

### cosmolike_interface::W_cluster_cpp (2)

Computes $H/H_0$ = `hoverh0(a)` once per $a$ and reuses it for every bin.

### cosmolike_interface::W_mag_cluster_cpp (2)

Computes $f_K(\chi(a))$ once per $a$ and reuses it for every bin.
