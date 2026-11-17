## Explanation

**Purpose.** The production bindings of the cluster parts of the joint covariance (galaxy, shear, and selected-cluster fields, the cluster "6x2pt+N" forecast: `cosmolike/covariances/README.md`, [lines 892–894](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L892-L894)). They borrow C-contiguous float64 NumPy arrays (`noconvert()`; int32 for richness indices), check them, describe their rows to C with small pointer vectors, call the cluster C routines, and return new NumPy arrays in a dict. Four more bindings sample the core's cluster tables (the data-vector code's readers) into arrays. No integral is done here (`cosmolike/covariances/README.md`, lines [102–103](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L102-L103) and [126–127](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L126-L127), "Production interface and notebook wrappers").

**How it fits.**
- **Who calls it:** [`bind_covariance_cluster`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/generic_interface_cluster_cov.cpp#L33-L242) calls [`bind_production_cluster_cov`](#cosmolike_interfacebind_production_cluster_cov), which adds these functions to the submodule `module.covariance` that `bind_covariance` ([cosmolike/covariances/generic_interface_cov.cpp](generic_interface_cov.cpp.md)) created first. The Roman interface ([roman_real/interface/interface.cpp](../../roman_real/interface/interface.cpp.md)) calls only `bind_covariance`, so no module in the checkouts has these functions; the core's README says that the DES cluster notebook uses `forecast_cluster.py`, which calls them (`README.md`, [lines 365–375](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/README.md#L365-L375)) (see [cosmolike/generic_interface_cluster.hpp](../generic_interface_cluster.hpp.md), where the question is asked). From Python, the shared `counts_cluster.py` and the joint cluster forecast (`forecast_cluster.py`, both in the core's `cosmolike_notebook_utils/covariance/`, which this site does not map) call them, per the covariance README.
- **What it calls:** [`counts_shell_cluster_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/counts_cluster_cov.c#L112-L237), [`limber_cluster_cov`](spectra_cluster_cov.c.md#limber_cluster_cov), [`moments_cluster_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/moments_cluster_cov.c#L102-L417), [`halo_samples_cluster_cov`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cluster_cov.c#L101-L340); for the non-Limber correction, the notebook wrapper [`covariance_cluster_nonlimber_cpp`](cluster_wrapper_cov.cpp.md#cosmolike_interfacecovariance_cluster_nonlimber_cpp) (one function serves both layers); the core's readers `phi_cluster` ([cosmolike/redshift_spline_cluster.c](../redshift_spline_cluster.c.md)), `ncl_richness`, `bcl_richness`, `pcm_1h_richness`, and `cluster_warmup` ([cosmolike/halo_cluster.c](../halo_cluster.c.md)).
- **Global state read:** `cosmology.Omega_nu`, `cosmology.Omega_m`, `like.halo_model`, and the cluster structure (`cluster.richness_nbin`, `cluster.zdist_nbin`, `cluster.mor_model`, `cluster.selection_model`, `cluster.mor`, `cluster.mor_pivot_mass`, `cluster.mor_pivot_1pz`, `cluster.hmf_alpha_mode`, declared in [cosmolike/structs_cluster.h](../structs_cluster.h.md)), `limits.a_min`, `limits.halo_m`. Nothing is set; the readers fill their lazy tables.

| Python name (`module.covariance.…`) | Function here | Core function | Returns |
| --- | --- | --- | --- |
| `covariance_counts_shell` | [covariance_counts_shell](#cosmolike_interfacecovariance_counts_shell) | [counts_shell_cluster_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/counts_cluster_cov.c#L112-L237) | `shell_density` $`S_i`$, `shell_response` $`\Phi_i^N`$, `[ncount, nnode]` in $`L^{-1}`$ |
| `covariance_cluster_spectra` | [covariance_cluster_spectra](#cosmolike_interfacecovariance_cluster_spectra) | [limber_cluster_cov](spectra_cluster_cov.c.md#limber_cluster_cov) | `cluster_base [nell, ncluster, nbase]`, `cluster_cluster [nell, ncluster, ncluster]` |
| `covariance_cluster_moments` | [covariance_cluster_moments](#cosmolike_interfacecovariance_cluster_moments) | [moments_cluster_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/moments_cluster_cov.c#L102-L417) | `density`, `biased_density`, `J01`, `J11`, `J02`, `J03_KKQ`, `J03_KQQ` |
| `covariance_cluster_halo_samples` | [covariance_cluster_halo_samples](#cosmolike_interfacecovariance_cluster_halo_samples) | [halo_samples_cluster_cov](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/covariances/halo_cluster_cov.c#L101-L340) | `weight`, `bias`, `profile` on the caller's mass nodes |
| `covariance_cluster_nonlimber` | lambda | [covariance_cluster_nonlimber_cpp](cluster_wrapper_cov.cpp.md#cosmolike_interfacecovariance_cluster_nonlimber_cpp) | `ell`, `correction [nell, nfield, nfield]` |
| `phi_cluster` | lambda in [bind_production_catalog_cov](#cosmolike_interfacebind_production_catalog_cov) | `phi_cluster` | $`\langle\phi_i\vert z\rangle`$, `[node, zbin]` |
| `ncl_richness`, `bcl_richness` | lambda (one loop registers both) | `ncl_richness`, `bcl_richness` | selected abundance $`n_\lambda(a)`$ in $`(c/H_0)^{-3}`$, or bias $`b_\lambda(a)`$, `[node, richness]` |
| `pcm_1h_richness` | lambda | `pcm_1h_richness` | one-halo cluster–matter power, `[k, a, richness]` in $`(c/H_0)^3`$ |

**The quantities.** With one length unit $`L`$ ($`c/H_0`$ in the survey workflow):

- *Count shells:* $`S_i = \Omega_\mathrm{s} f_K^2 n_i`$ and $`\Phi_i^N = \Omega_\mathrm{s} f_K^2\,\partial n_i/\partial\delta_b`$ ([cosmolike/covariances/counts_cluster_cov.c](counts_cluster_cov.c.md)).
- *Cluster spectra* (Limber, $`k = (\ell+1/2)/f_K`$, summed over radial nodes with weights $`\Delta\chi`$): with $`q_c`$ the normalized cluster window ($`\int q_c\,d\chi = 1`$), $`b_c`$ its selected bias, $`W_g`$ a biased galaxy window, $`W_s`$ a lensing window, and $`F_\ell`$ the core's spin factor,
  
  $$\displaystyle C\_{cc'} = \sum \Delta\chi\\,\frac{q\_cb\_c\\,q\_{c'}b\_{c'}\\,P\_\mathrm{NL}}{f\_K^2},\qquad C\_{cg} = \sum \Delta\chi\\,\frac{q\_cb\_c\\,W\_g\\,P\_\mathrm{NL}}{f\_K^2},\qquad C\_{cs} = F\_\ell\sum \Delta\chi\\,\frac{q\_c\\,W\_s\\,(b\_cP\_\mathrm{NL} + P^\mathrm{1h}\_{cm})}{f\_K^2}.$$
  
  Only cluster lensing has the selected halos' own profile $`P^\mathrm{1h}_{cm}`$; no noise, IA, magnification, or RSD.
- *Selected moments:* with $`dn\,S_i`$ the selected abundance per mass node (`weight`, the membership probability entering once) and $`p(k) = (M/\rho)\,u(k\vert M)`$, sums over mass of $`dn\,S_i\,b^\beta \prod p`$: $`J_{01}(K)`$, $`J_{11}(K)`$, $`J_{02}(K,Q)`$, $`J_{03}`$ with $`p(K)^2p(Q)`$ (`J03_KKQ`) and $`p(K)p(Q)^2`$ (`J03_KQQ`); pairs of $`k`$ in upper-triangle order.
- *Halo samples:* `weight` $`= \Delta\ln M\,(dn/d\ln M)\,S_\lambda(M,z)`$ from the Tinker ([2010](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T)) mass function and the lognormal richness selection, the linear halo bias, and $`(M/\rho_m)\,u_\mathrm{NFW}`$.

**Design.** Every check prints through spdlog and ends the process with `exit(1)`. Shapes, finiteness, and domains are checked before any allocation; `covariance_cluster_halo_samples` also requires the one model its C routine supports (massless neutrinos, `HMF_TINKER_2010`, `HALO_PROFILE_NFW`, `CLUSTER_MOR_LOGNORMAL` with positive scatter and pivots, `CLUSTER_SELECTION_NONE`, `hmf_alpha_mode` 0 or 1). The C routines run their own OpenMP loops; the catalog readers here are serial, and call `cluster_warmup()` first so that the lazy tables are built on this thread (`phi_cluster` builds its table on its first read). The readers return zero outside their tables.

## Not called on the paths documented here

- [bind_production_cluster_cov](#cosmolike_interfacebind_production_cluster_cov): called only by `bind_covariance_cluster` ([cosmolike/covariances/generic_interface_cluster_cov.cpp](generic_interface_cluster_cov.cpp.md)), which no module calls, so none of these bindings is reachable from Python in the checkouts (as for [cosmolike/generic_interface_cluster.hpp](../generic_interface_cluster.hpp.md)); the cluster code serves a DES project that the Python version does not cover.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **Readers outside their tables.** Log the calls with $`a`$ outside the cluster grid during a Roman cluster covariance; if there are none, the zero return never acts.

## Bugs, by priority

1. **(d)** **Suspected.** **Another function's name in the error messages.** The four catalog readers (`phi_cluster`, `ncl_richness`, `bcl_richness`, `pcm_1h_richness`) report their errors as `covariance_cluster_halo_samples`, so a failure names another function. **A possible fix:** Pass each reader's own name to `critical`.

The comment of `covariance_counts_shell` that describes an exception is gathered, with the others in the covariance bindings, in one entry on [cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md) (suspected bug 1).

### cosmolike_interface::covariance_counts_shell

Checks ranks, shapes, $`0\lt{}\Omega_\mathrm{s}\le4\pi`$, finite positive distances, finite nonnegative densities, and finite derivatives of either sign; builds row-pointer vectors over the NumPy arrays and calls `counts_shell_cluster_cov` into two new arrays.

### cosmolike_interface::covariance_cluster_spectra

Checks ranks and shapes, finite values, $`\ell\ge2`$, positive distances and weights, $`0\le`$ `nlens` $`\le`$ `nbase`, richness indices in range; points C at the rows (a two-level map for the profile cube), and unpacks C's row order (the `ncluster*nbase` cluster-major cross pairs, then the cluster upper triangle) into explicit field axes, writing both triangles of `cluster_cluster` from one value.

### cosmolike_interface::covariance_cluster_moments

Checks shapes, finiteness, and nonnegative weights; maps the flat population row `state*nselection + selection` of C onto the `[state, selection]` axes of the output arrays, which C writes directly.

### cosmolike_interface::covariance_cluster_halo_samples

Checks shapes, the initialized model (above), $`a`$ in $`[`$`limits.a_min`$`, 1)`$, $`k\ge0`$, $`\ln M`$ within `limits.halo_m`, and $`\Delta\ln M\gt{}0`$; C writes straight into the three output arrays.

### cosmolike_interface::bind_production_catalog_cov

Registers the four catalog readers (table above) as serial loops over the core's public C readers.

### cosmolike_interface::bind_production_cluster_cov

Looks up `parent.covariance` (an `AttributeError` at import if `bind_covariance` has not created it) and registers the readers and the five bindings above with their docstrings; `covariance_cluster_nonlimber` has the defaults `nonlimber_nchi = 4097` and `nonlimber_chi_min = 1e-6`.
