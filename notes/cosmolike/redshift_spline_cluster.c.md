## Explanation

**Purpose.** This file turns the clusters' redshift selection into the redshift distributions and lensing efficiencies of the cluster sample, and holds the tomographic pair maps of the cluster two-point blocks: the cluster analog of [cosmolike/redshift_spline.c](redshift_spline.c.md). Its comment names the model: the DES Y6 methods paper (arXiv 2503.13631), with the Y1 choices of arXiv 2008.10757.

**How it fits.**
- **Inputs:** the selection kernels $`\langle\phi_i\mid z\rangle`$, the probability that a cluster at true redshift $`z`$ has its photometric $`z_\lambda`$ in bin $`i`$ (Y1 eq. 6), given from Python as a table by [`set_cluster_zdist`](generic_interface_cluster.cpp.md#cosmolike_interfaceset_cluster_zdist) (`cluster.zdist_table`, with each kernel's support `cluster.zdist_z` and the nominal edges `cluster.zbin`); `cluster.kernel_mode`; the bin counts `cluster.zdist_nbin`, `cluster.richness_nbin`, `redshift.shear_nbin`, `redshift.clustering_nbin`, and `cluster.cg_lens_bin` (from [`init_cluster_pairs`](generic_interface_cluster.cpp.md#cosmolike_interfaceinit_cluster_pairs)); the accuracy settings `Ntable.nz_fine_sampling_factor` and `Ntable.N_a`; the distances of [cosmolike/cosmo3D.c](cosmo3D.c.md) ([`chi_all`](cosmo3D.c.md#chi_all), [`hoverh0v2`](cosmo3D.c.md#hoverh0v2)).
- **Who calls it:** the radial weights of [cosmolike/radial_weights_cluster.c](radial_weights_cluster.c.md); the Limber and count integrals of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) (`amin_cluster`, `amax_cluster`, `phi_cluster`, `nz_cluster`, the pair maps); [cosmolike/halo_cluster.c](halo_cluster.c.md) (whose [`cluster_warmup`](halo_cluster.c.md#cluster_warmup) fills the tables here serially); the interface [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md) (`zmid_cluster` and the pair maps, for the data-vector layout); the notebook wrappers [cosmolike/halo_wrapper_cluster.cpp](halo_wrapper_cluster.cpp.md) and [cosmolike/cosmo2D_wrapper_cluster.cpp](cosmo2D_wrapper_cluster.cpp.md); and `phi_cluster` in the cluster covariance ([cosmolike/covariances/cluster_interface_cov.cpp](covariances/cluster_interface_cov.cpp.md), [cosmolike/covariances/generic_interface_cluster_cov.cpp](covariances/generic_interface_cluster_cov.cpp.md), [cosmolike/covariances/nonlimber_cluster_cov.c](covariances/nonlimber_cluster_cov.c.md)).
- **What it calls:** [`ncl_richness`](halo_cluster.c.md#ncl_richness) (abundance kernel only), the allocators of [cosmolike/basics.c](basics.c.md) and [`fdiff2`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/basics.h#L388-L391) for the cache keys.
- **Output:** numbers per call, and, through the pair maps, the counts `cluster.cs_npowerspectra`, `cluster.cg_npowerspectra`, and `cluster.cc_npowerspectra` (this file is their only writer, apart from the reset to 0 in [`reset_cluster_struct`](structs_cluster.c.md#reset_cluster_struct)); `cluster.cc_npowerspectra` is always `cluster.zdist_nbin`.

**The selection kernel** ([`selection_kernel_table`](#selection_kernel_table), [`phi_cluster`](#phi_cluster)). $`\langle\phi_i\mid z\rangle`$ is the piecewise-linear interpolant of the Python table on the support $`[z^i_\mathrm{min}, z^i_\mathrm{max}]`$ (`cluster.zdist_z`) and 0 outside. It is resampled onto a uniform fine grid per bin, whose ends are the support's edges and whose step is the smallest input step divided by the smallest integer $`r`$ that brings it below $`\Delta z_\mathrm{ref}/f`$ ($`\Delta z_\mathrm{ref}`$ = `DZ_FINE_REFERENCE` = $`2.5\times10^{-3}`$, $`f`$ = `Ntable.nz_fine_sampling_factor`). With $`r`$ an integer, every input node of a uniform table is a fine node, so the linear read reproduces the input interpolant exactly. The comment explains the choice of a linear read over the spline of `nz_lens_photoz`: A cubic spline through a top-hat edge overshoots by about 11% and rings, which would give a negative cluster density. The comment also states that these kernels are selection probabilities, not histograms, so the histogram option of `redshift_spline.c` (`photoz_histogram_akima`) does not apply to them.

**The cluster $`n(z)`$** ([`cluster_kernel_tables`](#cluster_kernel_tables), [`nz_cluster`](#nz_cluster)). On the same fine nodes $`z_k`$,

```math
u_i(z) = \frac{dV}{dz}\,\langle\phi_i\mid z\rangle\;[\,n_\alpha(z)\,],\qquad \frac{dV}{dz} = \frac{\chi^2}{H/H_0},\qquad n_i(z) = \frac{u_i(z)}{\int_{z^i_\mathrm{min}}^{z^i_\mathrm{max}} u_i\,dz},
```

$`dV/dz`$ per steradian in $`(c/H_0)^3`$, and the factor $`n_\alpha(z)`$, the comoving density of the clusters of richness bin $`\alpha`$ (`ncl_richness`), only for `CLUSTER_KERNEL_ABUNDANCE`; under the volume kernel (Y1 eq. 15, "what DES ran") the table has one row shared by every richness bin. The normalization is the trapezoid over the fine nodes, the exact integral of the linearly read curve, so the tabulated $`n_i`$ integrates to 1 up to round-off.

**The lensing efficiency** ([`g_cluster`](#g_cluster)), for cluster magnification:

```math
g_i(a) = \int_{z(a)}^{z^i_\mathrm{max}} dz'\,n_i(z')\left[1-\frac{\chi(a)}{\chi(z')}\right] = P(z(a)) - \chi(a)\,Q(z(a)),
```

```math
P(z) = \int_z^{z^i_\mathrm{max}} n_i\,dz',\qquad Q(z) = \int_z^{z^i_\mathrm{max}} \frac{n_i}{\chi}\,dz'.
```

This is `g_lens` of `redshift_spline.c` written in $`z`$; the factorization holds for a flat universe, which the comment says the library is (`set_cosmological_parameters` sets $`\Omega_v = 1-\Omega_m`$, so $`f_K = \chi`$). $`P`$ and $`Q`$ are cumulative trapezoids over the fine nodes from the far edge toward the observer; $`g`$ is tabulated on a uniform $`a`$ grid of $`f\,(N_a-1)+1`$ nodes from $`a(z^i_\mathrm{max})`$ to $`a = 1`$, with the partial fine cell added exactly at nodes inside the support, and read linearly. In front of the support $`g = 1 - \chi(a)\,Q(z^i_\mathrm{min})`$; behind its far edge $`g = 0`$.

**The pair maps** ([`cluster_pair_maps`](#cluster_pair_maps)): a flat pair index $`n`$ for each cluster block.

| Block | Pairs | Order | Accessors |
| --- | --- | --- | --- |
| cluster lensing (cs) | every (cluster bin, source bin) | cluster-major, $`n = n_i N_s + n_s`$ ("lighthouse order"; unwanted pairs are masked, not removed) | [N_cs](#n_cs), [ZC_cs](#zc_cs), [ZS_cs](#zs_cs) |
| cluster–galaxy (cg) | cluster bin $`i`$ with lens bin `cluster.cg_lens_bin[i]`, where that is a valid lens bin | by $`i`$ | [N_cg](#n_cg), [ZC_cg](#zc_cg), [ZG_cg](#zg_cg) |
| cluster–cluster (cc) | richness pairs $`\alpha\le\beta`$, auto in redshift | row-major: (0,0), (0,1), …, (1,1), … | [N_cc_richness](#n_cc_richness), [NL1_cc](#nl1_cc), [NL2_cc](#nl2_cc) |

They write `cluster.cs_npowerspectra` $`= N_\mathrm{cl}N_s`$, `cluster.cg_npowerspectra` (the valid entries), and `cluster.cc_npowerspectra` $`= N_\mathrm{cl}`$ (the cluster bins, each holding $`R(R+1)/2`$ richness pairs, which have no field).

**Caches.** Three static tables, each tagged with the keys it was built with, compared by `fdiff2`:

| Table | Rebuilt or refilled when |
| --- | --- |
| `phi_` (selection kernels) | `Ntable.random`, `cluster.random_zdist` |
| `kernel_` ($`n_i`$, $`g_i`$) | rebuilt on `Ntable.random`, `cluster.random_zdist`, `cluster.random_model`; refilled also on `cosmology.random`, and on `cluster.random_mor` under the abundance kernel |
| `pairs_` | `cluster.random_pairs`, or any of the four bin counts |

A refill is not thread-safe; the comment says the first call after a change must run outside OpenMP regions, which [`cluster_warmup`](halo_cluster.c.md#cluster_warmup) ensures for the kernel tables (one call fills every bin and row) and the interface for the pair maps. This file integrates by the trapezoid rule over fine $`z`$ nodes, for the reasons its comment gives ([lines 589–602](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/redshift_spline_cluster.c#L589-L602)), where `redshift_spline.c` uses Gauss–Legendre rules.

**Design.** An abundance-kernel row with no predicted clusters is set to 0 with a warning, "so a sampler rejects the point instead of the process aborting"; an empty volume kernel aborts. The fine grid needs $`z^i_\mathrm{min} \gt{} 0`$, since $`Q`$ divides by $`\chi(z)`$.

## Questions for the experts

1. **Flatness.** The factorization $`g = P - \chi Q`$ and $`dV/dz = \chi^2/(H/H_0)`$ assume $`f_K = \chi`$, while [`W_mag_cluster`](radial_weights_cluster.c.md#w_mag_cluster) takes $`f_K`$. If curvature is ever allowed (as `cosmo3D.c` computes $`f_K`$), these tables would silently differ from the curved-space ones; should the file check $`\Omega_K = 0`$, or use $`f_K`$?

## Tests to run

1. **The kernels and the area** (`cluster.area_nz`). Weight the two-point kernels $`n_i(z)`$ by $`A(z)`$ as the counts are, for the Cardinal area; the cluster two-point functions should change by less than their statistical errors.
2. **All cs pairs computed.** Time the cs block with and without the pairs whose source bin lies in front of the cluster bin; if they take a sizable share of the run, a pair cut would pay.

### amin_cluster

$`a_\mathrm{min} = 1/(1+z^i_\mathrm{max})`$: the far edge of the support of $`\langle\phi_i\mid z\rangle`$ (not of the nominal edges, since a Gaussian photo-z kernel leaks beyond them).

### amax_cluster

$`a_\mathrm{max} = 1/(1+z^i_\mathrm{min})`$: the near edge of the support. The density kernel vanishes in front of it; the magnification kernel does not.

### zmid_cluster

The nominal midpoint $`\bar z = (z^i_{\lambda,\mathrm{min}} + z^i_{\lambda,\mathrm{max}})/2`$ from `cluster.zbin`, used for the Y6 selection bias (eq. 23) and the physical scale cuts; aborts if the nominal edges were never set.

### fine_z_node

The redshift of fine node $`k`$ of bin $`i`$; the last node is the support edge itself, not $`z_\mathrm{min} + (n-1)\,\Delta z`$.

### fine_z_read

A linear read of a fine-grid table by direct index, $`r = (z - z_\mathrm{min})/\Delta z`$, clamped to the first and last cells.

### selection_kernel_table

Builds `phi_` (the selection kernel section above). Aborts on a missing table, bad bin counts, a $`z`$ column not strictly increasing, a support outside the table or not above $`z = 0`$, or a negative or non-finite kernel value.

### phi_cluster

$`\langle\phi_i\mid z\rangle`$ at true redshift $`z`$, 0 outside the support; it needs no cosmology.

### kernel_nrows

The number of $`n(z)`$ rows per cluster bin: 1 for the volume kernel, `cluster.richness_nbin` for the abundance kernel.

### kernel_row

The table row of richness bin `nl`: `nl` under the abundance kernel, 0 under the volume kernel (where `nl` is checked only when richness bins exist).

### cluster_kernel_tables

Builds and fills `kernel_`: per bin, $`\chi`$ and $`dV/dz`$ at the fine nodes, then per row the weights $`u`$, their normalization, the running sums $`P`$ and $`Q`$, and $`g`$ on the $`a`$ grid (equations above). Serial by design: The comment says a refill is too little work for an OpenMP region, and serial running lets it build `ncl_richness`'s lazy tables on first use.

### nz_cluster

The normalized $`n_i(z)`$ per unit $`z`$ (abundance kernel: of richness bin `nl`), read linearly from the fine grid; 0 outside the support.

### g_cluster

$`g_i(a)`$, read linearly from the uniform $`a`$ grid; 0 for $`a \le a(z^i_\mathrm{max})`$ and nonzero up to $`a = 1`$ (unlike `g_lens`, which is 0 in its last cell, as the comment notes). Aborts unless $`0 \lt{} a \le 1`$.

### cluster_pair_maps

Builds `pairs_` and writes the three pair counts into `cluster` (the table above). With every count 0 and `cluster.random_pairs` 0 it builds nothing, and the maps stay empty.

### N_cs

The cs pair index of (cluster bin, source bin): $`n_i N_s + n_s`$.

### ZC_cs

The cluster bin of cs pair $`n`$.

### ZS_cs

The source bin of cs pair $`n`$.

### N_cg

The cg pair index of (cluster bin, lens bin), $`-1`$ when that lens bin is not the one paired with the cluster bin.

### ZC_cg

The cluster bin of cg pair $`n`$.

### ZG_cg

The lens bin of cg pair $`n`$.

### N_cc_richness

The cc index of the richness pair $`(\alpha, \beta)`$, symmetric in its arguments.

### NL1_cc

The first (smaller) richness bin of cc pair $`n`$.

### NL2_cc

The second richness bin of cc pair $`n`$ ($`\ge`$ the first).
