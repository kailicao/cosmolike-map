## Explanation

**Purpose.** The notebook (Armadillo) layer of the cluster covariance components: five wrappers that check Armadillo inputs, copy them into padded C workspaces (`malloc2d`, `malloc3d`) with contiguous rows, call one cluster C routine each, and return a Python dict of NumPy arrays exported by CARMA. The production layer, [cosmolike/covariances/cluster_interface_cov.cpp](cluster_interface_cov.cpp.md), does the same on borrowed NumPy arrays and repeats the same checks; its page gives the equations of each quantity. One wrapper, [`covariance_cluster_nonlimber_cpp`](#cosmolike_interfacecovariance_cluster_nonlimber_cpp), serves both layers and is the only one that builds an input itself (the radial snapshot).

**How it fits.**
- **Who calls it:** the notebook bindings of [`bind_covariance_cluster`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/generic_interface_cluster_cov.cpp#L33-L242), under the same Python names as the production functions (`covariance_counts_shell`, `covariance_cluster_spectra`, `covariance_cluster_nonlimber`, `covariance_cluster_moments`, `covariance_cluster_halo_samples`), after copying each NumPy argument with `notebook_input_cov` ([cosmolike/covariances/notebook_bindings_cov.hpp](notebook_bindings_cov.hpp.md)); and the production `covariance_cluster_nonlimber`. No module in the checkouts binds them (see [cosmolike/generic_interface_cluster.hpp](../generic_interface_cluster.hpp.md)).
- **What it calls:** [`counts_shell_cluster_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/counts_cluster_cov.c#L112-L237), [`limber_cluster_cov`](spectra_cluster_cov.c.md#limber_cluster_cov), [`cluster_nonlimber_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cluster_cov.c#L119-L243) with [`radial_inputs_cov`](spectra_cov.c.md#radial_inputs_cov) and [`free_radial_cov`](spectra_cov.c.md#free_radial_cov), [`moments_cluster_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/moments_cluster_cov.c#L102-L417), [`halo_samples_cluster_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cluster_cov.c#L101-L340); `malloc2d`, `malloc3d` ([cosmolike/basics.c](../basics.c.md)).
- **Global state read:** for the non-Limber correction `cosmology.chi`, `cosmology.G`, `cosmology.lnPL`, `redshift.clustering_nbin`, `redshift.shear_nbin`, `cluster.zdist_nbin`, `cluster.richness_nbin`; for the halo samples the model settings listed on [cosmolike/covariances/cluster_interface_cov.cpp](cluster_interface_cov.cpp.md). Nothing is set.
- **Declared in:** [cosmolike/covariances/cluster_wrapper_cov.hpp](cluster_wrapper_cov.hpp.md).

| Python name | Wrapper | Core function |
| --- | --- | --- |
| `covariance_counts_shell` | [covariance_counts_shell_cpp](#cosmolike_interfacecovariance_counts_shell_cpp) | [counts_shell_cluster_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/counts_cluster_cov.c#L112-L237) |
| `covariance_cluster_spectra` | [covariance_cluster_spectra_cpp](#cosmolike_interfacecovariance_cluster_spectra_cpp) | [limber_cluster_cov](spectra_cluster_cov.c.md#limber_cluster_cov) |
| `covariance_cluster_nonlimber` | [covariance_cluster_nonlimber_cpp](#cosmolike_interfacecovariance_cluster_nonlimber_cpp) | [cluster_nonlimber_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cluster_cov.c#L119-L243) |
| `covariance_cluster_moments` | [covariance_cluster_moments_cpp](#cosmolike_interfacecovariance_cluster_moments_cpp) | [moments_cluster_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/moments_cluster_cov.c#L102-L417) |
| `covariance_cluster_halo_samples` | [covariance_cluster_halo_samples_cpp](#cosmolike_interfacecovariance_cluster_halo_samples_cpp) | [halo_samples_cluster_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cluster_cov.c#L101-L340) |

**The non-Limber correction.** Following Fang et al. ([2020a](https://ui.adsabs.harvard.edu/abs/2020JCAP...05..010F)), the hybrid spectrum of each pair of joint-forecast fields is

```math
C_\ell = C^\mathrm{Limber}_\ell[P_\mathrm{NL}] + C^\mathrm{exact}_\ell[P_\mathrm{lin}] - C^\mathrm{Limber}_\ell[P_\mathrm{lin}],
```

both linear terms on the separable field $`D(a)\,\delta(k,1)`$; the wrapper returns the last two terms, for every pair of lenses, clusters (redshift bin major, richness minor), and sources, $`\ell = 2,\dots,`$ `nonlimber_lmax`, zero for source–source pairs. With `include_rsd`, each lens and cluster transfer gains the Kaiser term $`-\int d\chi\,W f D\,j_\ell''(k\chi)`$. The radial snapshot is built here, without IA, from the caller's `a_edges`, `nquad`, and `nwindow`, so that the matched Limber term uses the same windows and nodes as the caller's Limber spectra.

**Design.** As in the production layer, every check prints through spdlog and ends the process (`exit(1)`), before any allocation; the C routines trust the sizes. Results are copied back by physical index, so the Python arrays keep explicit axes (state, selection, $`k`$, or pair of $`k`$) rather than C's flat rows.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Bugs, by priority

The comment of `covariance_counts_shell_cpp` that describes an exception is gathered, with the others in the covariance bindings, in one entry on [cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md) (suspected bug 1).

### cosmolike_interface::covariance_counts_shell_cpp

Checks shapes, $`0\lt{}\Omega_\mathrm{s}\le4\pi`$, finite positive distances, finite nonnegative densities, and finite derivatives; copies density and derivative into planes 0 and 1 of one `malloc3d(4, ncount, nnode)` workspace, lets `counts_shell_cluster_cov` write planes 2 and 3, and returns `shell_density` and `shell_response`.

### cosmolike_interface::covariance_cluster_spectra_cpp

Checks and copies as its production twin [`covariance_cluster_spectra`](cluster_interface_cov.cpp.md#cosmolike_interfacecovariance_cluster_spectra); returns `cluster_base` and the symmetric `cluster_cluster`.

### cosmolike_interface::covariance_cluster_nonlimber_cpp

Checks `a_edges` (at least two, strictly increasing inside $`(0,1)`$), `nwindow` $`\ge 2`$, `nquad` in the supported list, `nonlimber_lmax` $`\ge 2`$, `nonlimber_nchi` $`=2^n+1\ge65`$, and `nonlimber_chi_min` $`\gt{}0`$, and that `set_cosmology` and the samples have run (the docstring's other requirements, a flat cosmology with massless neutrinos and cluster magnification 0, are checked by [`cluster_nonlimber_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/nonlimber_cluster_cov.c#L119-L243), which stops the process); builds the radial snapshot (owned by a `unique_ptr` released by `free_radial_cov`), calls `cluster_nonlimber_cov` with `a_edges[0]` as the far end of the FFTLog grid, and expands its triangle into the symmetric `correction` cube. The field count is `nlens + zdist_nbin*richness_nbin + nsource`.

### cosmolike_interface::covariance_cluster_moments_cpp

Checks shapes, finiteness, and nonnegative weights, copies into C's `[state][selection][mass]` and `[state][k][mass]` rows, and unpacks the flat population row `state*nselection + selection` into the seven named arrays.

### cosmolike_interface::covariance_cluster_halo_samples_cpp

Checks the initialized model and the inputs as [`covariance_cluster_halo_samples`](cluster_interface_cov.cpp.md#cosmolike_interfacecovariance_cluster_halo_samples) does, then samples `weight`, `bias`, and `profile` on the caller's mass nodes, ready for `covariance_cluster_moments_cpp`.
