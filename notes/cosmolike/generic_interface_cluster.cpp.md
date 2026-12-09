## Explanation

**Purpose.** This file is the C++ interface of the cluster likelihood: the joint analysis of cluster counts (N), cluster lensing (cs), cluster–cluster clustering (cc), and cluster–galaxy clustering (cg), alone or with the 3x2pt probes. It holds three things, as its header's comment lists them: the setters of the global `cluster` ([cosmolike/structs_cluster.h](structs_cluster.h.md)), the assembly of the joint theory vector with the two parts of the model applied at the data-vector level (the Y transform of cluster lensing and the scale-dependent selection bias), and the class `IPCluster`, which holds the mask, the data, and the inverse covariance and returns $`\chi^2`$. It is written beside [cosmolike/generic_interface.cpp](generic_interface.cpp.md) without editing it, and mirrors its galaxy setters and its `IP` singleton. The model follows arXiv:2503.13631 (To et al., the DES multiprobe cluster framework, per the README), whose equation numbers the comments cite; "lighthouse" in the comments is the developers' reference code for it, not in the checkouts.

**How it fits.**
- **Who calls it:** a Python likelihood through a pybind11 module that is not in the two checkouts (see [cosmolike/generic_interface_cluster.hpp](generic_interface_cluster.hpp.md), Not called on the paths documented here); the README places the analysis in the `des_cluster` project. In the core, the notebook wrapper [cosmolike/cosmo2D_wrapper_cluster.cpp](cosmo2D_wrapper_cluster.cpp.md) (`w_sigma_cluster_tomo_cpp`) uses the Y transform, and `cocoa_nz_testing.py` calls `compute_data_vector_cluster_masked`.
- **Inputs:** the setters' arguments (richness bins, the selection kernels $`\langle\phi_i\mid z\rangle`$, the cluster area, the pairs, the nuisance parameters), and three files read by `init_data_cluster`: the mask, the data vector, and the covariance (text, or a NumPy `.npy` file holding the packed upper triangle).
- **What it calls:** the pair maps of [cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md) ([`N_cs`](redshift_spline_cluster.c.md#n_cs), [`N_cc_richness`](redshift_spline_cluster.c.md#n_cc_richness), [`ZC_cg`](redshift_spline_cluster.c.md#zc_cg) and the other index maps); the real-space engines of [cosmolike/cosmo2D.c](cosmo2D.c.md) ([`xi_pm_tomo`](cosmo2D.c.md#xi_pm_tomo), [`w_gammat_tomo`](cosmo2D.c.md#w_gammat_tomo), [`w_gg_tomo`](cosmo2D.c.md#w_gg_tomo)) and of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) ([`w_cg_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3324-L3368), [`N_cluster_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3512-L3569), [`w_cc_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3272-L3312), [`w_gammat_cluster_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3226-L3262)); [`cluster_warmup`](halo_cluster.c.md#cluster_warmup); and from the core interface [`RandomNumber`](generic_interface.hpp.md#cosmolike_interfacerandomnumber) (the cache keys), [`read_table`](generic_interface.cpp.md#cosmolike_interfaceread_table), [`compute_binning_real_space`](generic_interface.cpp.md#cosmolike_interfacecompute_binning_real_space), [`compute_data_vector_Mx2pt_N_sizes`](generic_interface.hpp.md#cosmolike_interfacecompute_data_vector_mx2pt_n_sizes), and [`PointMass`](generic_interface.hpp.md#cosmolike_interfacepointmass).
- **Output:** the global `cluster`, `like.probe[]` (through `init_probes_cluster`), the cache keys `cluster.random_model`, `random_zdist`, `random_mor`, `random_selection`, `random_pairs`, `random_area`, which the tables of [cosmolike/halo_cluster.c](halo_cluster.c.md), [cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md), and [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) compare with their stamps; and, to Python, the theory vector and $`\chi^2`$.

**The order of the calls.** After the core's `initial_setup`: [`reset_cluster`](#cosmolike_interfacereset_cluster), the probes, the model, the richness bins, the selection kernels, then [`init_cluster_pairs`](#cosmolike_interfaceinit_cluster_pairs) (a new number of cluster bins clears the pairing), then [`init_data_cluster`](#cosmolike_interfaceinit_data_cluster), whose block sizes depend on all of them and on the core's `init_ntomo_powerspectra` and `init_binning`. At each sampled point: the nuisance setters, then [`compute_data_vector_cluster_masked`](#cosmolike_interfacecompute_data_vector_cluster_masked) and [`IPCluster::get_chi2`](#cosmolike_interfaceipclusterget_chi2). Every setter checks sizes and NaNs, stops the program on a bad value (`critical`, `exit(1)`), and draws a new cache key only when a value changed (`fdiff`); `init_cluster_pairs` always draws.

**The joint data vector,** with $`N_\theta`$ = `Ntable.Ntheta`, $`N_\lambda`$ = `cluster.richness_nbin`, and $`N_{\lambda\lambda} = N_\lambda(N_\lambda+1)/2`$ richness pairs, in the order of [`cluster_block`](generic_interface_cluster.hpp.md#cosmolike_interfacecluster_block):

| Block | Statistic | Layout | Size |
| --- | --- | --- | --- |
| ss | $`\xi_+`$ then $`\xi_-`$, times $`(1+m^i)(1+m^j)`$ | [shear pair][$`\theta`$] | $`2N_\theta \times`$ `tomo.shear_Npowerspectra` |
| gs | $`\gamma_t`$ plus the point-mass term, times $`(1+m^j)`$ | [lens–source pair][$`\theta`$] | $`N_\theta \times`$ `tomo.ggl_Npowerspectra` |
| gg | $`w`$, auto pairs | [lens bin][$`\theta`$] | $`N_\theta \times`$ `tomo.clustering_Npowerspectra` |
| cg | $`B\,w_\mathrm{cg}`$ | [cg pair][$`\lambda`$][$`\theta`$] | $`N_\theta N_\lambda \times`$ `cluster.cg_npowerspectra` |
| N | counts, no factor | [cluster z bin][$`\lambda`$] | `cluster.zdist_nbin` $`\times N_\lambda`$ |
| cc | $`B^2\,w_\mathrm{cc}`$ | [cluster z bin][$`\lambda`$ pair][$`\theta`$] | $`N_\theta N_{\lambda\lambda} \times`$ `cluster.cc_npowerspectra` |
| cs | $`B\,(T\gamma_t)`$ or $`B\,\gamma_t`$, times $`(1+m^j)`$ | [cs pair][$`\lambda`$][$`\theta`$] | $`N_\theta N_\lambda \times`$ `cluster.cs_npowerspectra` |

Every block keeps its slots when its probe is off (the mask zeroes it), so all probe combinations read the same files. The first three blocks are computed as in the core's real-space recipe; the cluster pair counts are written by the pair maps, which [`warmup_cluster_pair_maps`](#cosmolike_interfacewarmup_cluster_pair_maps) builds single-threaded before every reader.

**The Y transform** ([`compute_cluster_ytransform_matrix`](#cosmolike_interfacecompute_cluster_ytransform_matrix); Eq. 15 of arXiv:2503.13631 and Park, Rozo & Krause ([2021](https://ui.adsabs.harvard.edu/abs/2021PhRvL.126b1301P)), arXiv:2004.07504, per the comment). The comment derives it from

```math
Y(R) = \Sigma(R) - \Sigma(R_\mathrm{max}) = \int_{\ln R}^{\ln R_\mathrm{max}} d\ln R'\,\left[2\Delta\Sigma + \frac{d\Delta\Sigma}{d\ln R'}\right],
```

which removes the mass enclosed within $`R`$. With $`R = f_K(\chi(\bar z))\,\theta`$ and $`\gamma_t = \Delta\Sigma/\Sigma_\mathrm{crit}`$, the same map acts on $`\gamma_t`$ in $`\ln\theta`$. On the $`N = N_\theta`$ angular bins, uniform in $`\ln\theta`$ with $`\Delta = \ln(\theta_\mathrm{max}/\theta_\mathrm{min})/N`$ (`Ntable.vt`):

```math
\Sigma_i = \sum_k T_{ik}\,\gamma_t(\theta_k),\qquad T = 2S + SD,
```

where $`S`$ is the trapezoid rule from bin $`i`$ to the last bin ($`S_{ii} = S_{i,N-1} = \Delta/2`$, $`S_{ij} = \Delta`$ between, last row zero) and $`D`$ is $`d/d\ln\theta`$ by finite differences: central stencils of half-width $`\min(i, N-1-i, 4)`$ (orders 2 to 8) and one-sided five-point stencils in the first and last rows, divided by $`\Delta`$. The last row of $`T`$ is zero, so the last bin of every cs row carries nothing; `IPCluster` masks it. Since $`T`$ reads $`\gamma_t`$ down to bin $`i-4`$, the cs filler computes $`\gamma_t`$ at every bin of a row that has any unmasked entry. At least five bins are required.

**The selection bias** ([`compute_cluster_selection_factor`](#cosmolike_interfacecompute_cluster_selection_factor), Eq. 23 of arXiv:2503.13631 per the comment), only under `CLUSTER_SELECTION_Y6`:

```math
B(\theta) = \left[b_{s1} + b_{s2}\,e^{-R/r_0}\right]\left(\frac{1+\bar z}{1.45}\right)^{s_3},\qquad R = \theta\,f_K(\chi(\bar z)),
```

with `cluster.selection` = $`\{b_{s1}, b_{s2}, r_0, s_3\}`$, $`r_0`$ and $`R`$ in comoving $`\mathrm{Mpc}/h`$ ($`f_K`$ times `cosmology.coverH0`), $`\theta`$ the area-weighted bin centers in radians, and $`\bar z`$ the nominal midpoint of the cluster bin ([`zmid_cluster`](redshift_spline_cluster.c.md#zmid_cluster)). The redshift factor is the lighthouse extension ($`s_3 = 0`$ in the paper, per the comment). One factor per cluster leg: cs and cg carry $`B`$, cc carries $`B^2`$, counts none. Under the Y1 model the selection bias enters the halo bias instead ([cosmolike/halo_cluster.c](halo_cluster.c.md)), and $`B = 1`$ here.

**The covariance** ([`IPCluster::set_inv_cov`](#cosmolike_interfaceipclusterset_inv_cov)). Off-diagonal entries are zeroed where either index is masked; then the squeezed matrix (unmasked entries only) is checked and inverted through its correlation matrix $`R = D^{-1/2}CD^{-1/2}`$, $`C^{-1} = D^{-1/2}R^{-1}D^{-1/2}`$, because the variances span about 19 orders of magnitude ($`\xi_-`$ near $`10^{-15}`$, counts near $`10^4`$, per the comment). Then $`\chi^2 = \delta^\mathsf{T}C^{-1}\delta`$ with $`\delta`$ the squeezed theory minus data.

**Design.** Two interface-level switches live here as file statics, not in `cluster`: `cluster_adopt_limber_cc` and `cluster_adopt_limber_cg`. Hard-coded: the $`z`$ floor $`10^{-5}`$ of the kernel table, the pivot $`1+z = 1.45`$ of the selection factor, the full sky as 41253 $`\mathrm{deg}^2`$, and the inversion's residual tolerance $`10^{-8}`$. Not in the joint vector: the core's baryon principal components and the CMB-lensing probes (always off in `init_probes_cluster`).

## Questions for the experts

1. **The comment on the non-Limber switch.** The comment of `init_cluster_adopt_limber` in [cosmolike/generic_interface_cluster.hpp](generic_interface_cluster.hpp.md) ([lines 258–261](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface_cluster.hpp#L258-L261)) says the engines of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) are Limber only and that 0 aborts at the first $`w_\mathrm{cc}`$ or $`w_\mathrm{cg}`$, but [`w_cc_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3272-L3312) and [`w_cg_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3324-L3368) implement the non-Limber path (FFTLog with the FKEM split below `LMAX_NOLIMBER`), and the block fillers pass the switches to them (lines [1266](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L1266), [1318](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L1318)). Should the comment be updated? The same wording is in [cosmolike/cosmo2D_wrapper_cluster.cpp](cosmo2D_wrapper_cluster.cpp.md), question 1. **Our reading (Nov 6, 2026, from the papers and code):** Yes: The comment differs from the code. [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) implements the non-Limber path below `LMAX_NOLIMBER` (its header comment, [line 17](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L17)), and the block fillers pass the switches to `w_cc_tomo` and `w_cg_tomo`, `generic_interface_cluster.cpp`, [lines 1266](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface_cluster.cpp#L1266) and 1318.
2. **Baryons.** The joint vector has no baryon principal components, unlike the core's 3x2pt vector. Are baryonic effects modeled elsewhere for cluster runs, or not needed there?

## Tests to run

1. **$`\bar z`$ of the selection factor** (`compute_cluster_selection_factor`). Replace the bin midpoint by the abundance-weighted mean redshift of each DES bin; the factor and the counts should change by less than their statistical errors for the midpoint to be good enough.
2. **A mask that does not follow the probe flags** (`IPCluster::set_mask`). Call `set_mask`, then turn a probe off with `init_probes_cluster`, and compute $`\chi^2`$; if it changes by the turned-off block's $`\chi^2`$ against 0, the mask must be rebuilt (or checked) whenever the probes change.
3. **The stencils of $`D`$** (the $`Y`$ transform). Apply the stencils to an analytic $`\Sigma(\theta)`$ (a power law) at the analysis's $`N_\theta`$, and compare with the exact derivative; the error at the second and second-to-last bins, where the order drops to 2, should stay below 1% of the statistical error. **Run (Nov 20, 2026), with the matrices of [`compute_cluster_ytransform_matrix`](#cosmolike_interfacecompute_cluster_ytransform_matrix) rebuilt in NumPy:** On a power law $`\theta^{-\alpha}`$ ($`\alpha`$ from 0.8 to 1.5) with 15 bins from 2.5 to 250 arcmin, the derivative is off by 1.0% to 3.6% at the second and second-to-last bins, against $`5\times10^{-4}`$ to $`2\times10^{-2}`$ at the one-sided ends and at most $`3.4\times10^{-6}`$ in the eighth-order interior (with 10 bins, 2.3% to 8.1% at the second bins; with 20, 0.6% to 2.0%). The statistical error to compare with needs a cluster covariance, which the checkouts do not hold.

### cosmolike_interface

The namespace of the whole file (the core interface's).

### cosmolike_interface::cluster_richness_npairs

$`N_\lambda(N_\lambda+1)/2`$, the number of richness pairs $`\lambda_1\le\lambda_2`$ of the cc block.

### cosmolike_interface::any_cluster_probe

1 when any of the four cluster probes is on.

### cosmolike_interface::warmup_cluster_pair_maps

Calls one accessor of each pair map of [cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md) (`N_cs(0,0)`, `N_cc_richness(0,0)`, `ZC_cg(0)`), which rebuilds the map and writes `cluster.cs_npowerspectra`, `cc_npowerspectra`, `cg_npowerspectra` when `cluster.random_pairs` or a bin count changed. It runs single-threaded, never inside an OpenMP region (the comment cites "the ZL/ZS race of pitfalls #2b": the developers' working notes, `references/pitfalls.md`, item 2b, a double-checked-locking race on a static sentinel of the pair maps).

### cosmolike_interface::check_cluster_state

Before the files are read and before each theory vector: with any cluster probe on, requires the selection kernels and the richness bins, builds the pair maps, requires a cg pair when cg is on, and at least five angular bins for the Y transform.

### cosmolike_interface::reset_cluster

Resets `cluster` to the defaults of [`reset_cluster_struct`](structs_cluster.c.md#reset_cluster_struct), then draws fresh values for five cache keys (so no table of a previous model in the same process matches), clears `IPCluster` and sets both Limber switches back to 1. To be called after the core's `initial_setup`.

### cosmolike_interface::init_probes_cluster

Sets the probe flags from a name, case and surrounding blanks ignored:

| Name | ss | gs | gg | cg | N | cc | cs |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `4x2pt_n` (CL+GC of arXiv:2503.13631) | 0 | 0 | 1 | 1 | 1 | 1 | 1 |
| `6x2pt_n` (CL+3x2pt) | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `n`, `n_cc`, `n_cs`, `cs`, `cc`, `cg` | 0 | 0 | 0 | as named | as named | as named | as named |
| `3x2pt` | 1 | 1 | 1 | 0 | 0 | 0 | 0 |

`like.probe[PROBE_SS/GS/GG]` and `cluster.probe[]` are set; `like.probe` of gk, ks, kk is set to 0.

### cosmolike_interface::init_cluster_probes

The four cluster flags one by one (N, cs, cc, cg), each 0 or 1; `like.probe` is untouched.

### cosmolike_interface::init_cluster_model

Sets `cluster.mor_model` (only `CLUSTER_MOR_LOGNORMAL`), `kernel_mode` (volume or abundance weighting of the cluster kernel), `selection_model` (none, Y1, Y6), `ytransform`, `include_ia` (intrinsic alignments of the sources in the two-halo lensing term), and `magnification` (the cluster magnification coefficient, $`-2`$ in Eq. 28 per the header's comment). Draws `cluster.random_model` when any of them changed.

### cosmolike_interface::init_cluster_hmf_alpha_mode

Chooses the amplitude $`\alpha`$ of the Tinker et al. ([2010](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T)) multiplicity: fixed at 0.368 (`CLUSTER_HMF_ALPHA_FIXED`, the DES convention and the default) or halo.c's $`\alpha(a)`$ normalized by $`\int b f\,d\nu = 1`$ (`CLUSTER_HMF_ALPHA_NORMALIZED`). Draws `cluster.random_model` on a change; the tables of [cosmolike/halo_cluster.c](halo_cluster.c.md) then refill.

### cosmolike_interface::init_cluster_adopt_limber

Sets the file's two Limber switches for $`w_\mathrm{cc}`$ and $`w_\mathrm{cg}`$, read by [`compute_cc_block_masked`](#cosmolike_interfacecompute_cc_block_masked) and [`compute_cg_block_masked`](#cosmolike_interfacecompute_cg_block_masked); 0 selects the non-Limber path of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) (the header's comment still says it aborts: question 1).

### cosmolike_interface::init_cluster_richness_bins

Sets the observed-richness bins $`[\lambda_\mathrm{min}, \lambda_\mathrm{max})`$ in `cluster.richness`, with $`0 \lt{} \lambda_\mathrm{min} \lt{} \lambda_\mathrm{max}`$ and `cluster.richness_nbin`. A changed edge draws `cluster.random_model`; a new number of bins also `cluster.random_pairs`.

### cosmolike_interface::set_cluster_zdist

Installs the selection kernels $`\langle\phi_i\mid z\rangle`$ (column 0 of the table is $`z`$, column $`i+1`$ bin $`i`$) in `cluster.zdist_table`, with the $`z`$ grid in its last row, and the nominal edges in `cluster.zbin`. With `CLUSTER_ZDIST_ZLOW` the $`z`$ column lists left cell edges, and the stored $`z`$ are the cell centers (the last cell repeats the previous width); the comment says the DES and lighthouse tables use this convention. The support of each bin, `cluster.zdist_z`, runs from the first to the last nonzero entry, widened by one grid point so that the linear interpolant's ramp to zero stays inside the integration range; `cluster.zdist_zall` spans the table, from $`z \ge 10^{-5}`$. Any change draws `cluster.random_zdist`; a new number of bins also clears `cluster.cg_lens_bin` and draws `cluster.random_pairs`, so `init_cluster_pairs` must run again.

### cosmolike_interface::set_cluster_area

Installs the cluster sample's area as a function of $`z`$ (column 1 in $`\mathrm{deg}^2`$, at most the full sky) in `cluster.area_table`; [`N_cluster_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3512-L3569) then integrates it, interpolated linearly, and stops outside it. A table with no rows removes it, and the counts use the constant `survey.area`. Draws `cluster.random_area` on a change.

### cosmolike_interface::init_cluster_pairs

Sets `cluster.cg_lens_bin` (the lens bin paired with each cluster bin in $`w_\mathrm{cg}`$, $`-1`$ for none), always draws `cluster.random_pairs`, and builds the pair maps. The rules of the pairs live in the maps ([cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md)): every (cluster bin, source bin) pair for cs, unwanted ones masked rather than removed; every cluster bin with all richness pairs for cc.

### cosmolike_interface::set_nuisance_cluster_mor

Sets `cluster.mor` = $`\{\ln\lambda_0, A_\lambda, \sigma_\mathrm{int}, B_\lambda\}`$, the parameters of the mass–richness relation (Eqs. 18–19 of arXiv:2503.13631; the relation is written out on [cosmolike/halo_cluster.c](halo_cluster.c.md)). Draws `cluster.random_mor` on a change.

### cosmolike_interface::set_nuisance_cluster_selection

Sets `cluster.selection`: $`\{b_{s1}, b_{s2}, r_0, s_3\}`$ under Y6, $`\{b_{s0}, b_{s1}, b_{s2}, \text{unused}\}`$ under Y1. Requires $`r_0 \gt{} 0`$ when the model is already Y6. Draws `cluster.random_selection` on a change; only the Y1 bias tables read that key, since the Y6 factor is computed at every call.

### cosmolike_interface::init_data_cluster

Checks the cluster state, then reads the mask, the data, and the covariance into `IPCluster`, in that order.

### cosmolike_interface::compute_data_vector_cluster_sizes

The seven block sizes (table above), the first three from the core's real-space 3x2pt sizes. They do not depend on the probe flags.

### cosmolike_interface::compute_data_vector_cluster_starts

The offset of each block: the summed sizes of the blocks before it.

### cosmolike_interface::compute_cluster_ytransform_matrix

The $`N_\theta\times N_\theta`$ matrix $`T = 2S + SD`$ of the Y transform (equations above).

### cosmolike_interface::compute_cluster_selection_factor

The matrix $`B`$ of (cluster bin) $`\times`$ (angular bin) of Eq. 23; all ones unless the selection model is Y6.

### cosmolike_interface::compute_ss_block_masked

$`\xi_\pm`$ at the unmasked entries, times $`(1+m^i)(1+m^j)`$ (`nuisance.shear_calibration_m`); Limber only.

### cosmolike_interface::compute_gs_block_masked

$`\gamma_t`$ plus the point-mass term of [`PointMass`](generic_interface.hpp.md#cosmolike_interfacepointmass), times $`(1+m^j)`$ of the source bin, with the core's Limber switch `like.adopt_limber[LIMBER_GS]`.

### cosmolike_interface::compute_gg_block_masked

$`w`$ of each lens bin with itself, with `like.adopt_limber[LIMBER_GG]`.

### cosmolike_interface::compute_cg_block_masked

$`B\,w_\mathrm{cg}`$ for each cg pair and richness bin.

### cosmolike_interface::compute_N_block_masked

The expected counts of each (cluster bin, richness bin), from [`N_cluster_tomo`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L3512-L3569), with no selection or calibration factor.

### cosmolike_interface::compute_cc_block_masked

$`B^2\,w_\mathrm{cc}`$ for each cluster bin and richness pair.

### cosmolike_interface::compute_cs_block_masked

For each (cs pair, richness bin) row with any unmasked entry: $`\gamma_t`$ at every bin (at the unmasked ones only without the Y transform), then $`T\gamma_t`$, then times $`B`$ and $`(1+m^j)`$; masked entries are set to 0.

### cosmolike_interface::compute_data_vector_cluster_masked

The theory vector in the full layout: requires the mask, checks the state, checks the size against the mask, fills the galaxy blocks whose `like.probe` is on, then, with any cluster probe on, builds the pair maps and the cluster tables single-threaded ([`cluster_warmup`](halo_cluster.c.md#cluster_warmup)), computes $`B`$ (and $`T`$ when cs and the Y transform are on), and fills the cluster blocks whose flag is on.

### cosmolike_interface::IPCluster::reset

Clears the mask, data, and covariance, and their flags.

### cosmolike_interface::IPCluster::set_mask

Reads column 1 of the mask file (one row per entry of the joint vector, each 0 or 1), zeroes the blocks of the probes that are off, and, with cs and the Y transform on, the last angular bin of every cs row. Builds the map from full to squeezed indices, and marks data and covariance as unset.

### cosmolike_interface::IPCluster::set_data

Reads column 1 of the data file, zeroed off the mask, in both layouts.

### cosmolike_interface::is_npy_file

True when the file starts with the NumPy magic string; the format is recognized by content, not by name.

### cosmolike_interface::read_npy_packed_upper_cov

Reads a covariance stored as the packed upper triangle (row by row, `C[np.triu_indices(n)]`) of little-endian doubles in a `.npy` file of version 1 to 3, and returns it as the $`(i, j, \mathrm{cov})`$ table of the three-column text format. The comment's reason: For the cluster data set ($`n = 2812`$) it is $`32\,\mathrm{MB}`$ instead of $`124\,\mathrm{MB}`$ of text, and the doubles are exact. It refuses a big-endian host, any other header, and a file that is too short or too long.

### cosmolike_interface::IPCluster::set_inv_cov

Reads the covariance (three columns $`(i,j,\mathrm{cov})`$; four, summing Gaussian and non-Gaussian; ten, CosmoCov's, summing columns 8 and 9; or `.npy`), mirrors each entry, zeroes off-diagonal entries at masked indices, squeezes, checks positive variances and a positive-definite correlation matrix (`eig_sym`), inverts it by `solve` with a residual check ($`\max|RR^{-1}-I| \lt{} 10^{-8}`$), rescales, and expands the inverse to the full layout. The algebra runs on one thread ([`set_blas_single_threaded`](generic_interface.cpp.md#cosmolike_interfaceset_blas_single_threaded) and [`ScopedSerialAlgebra`](generic_interface.hpp.md#cosmolike_interfacescopedserialalgebra)): The comment says a threaded OpenBLAS factorization gave a wrong inverse in the core's `IP::set_inv_cov`.

### cosmolike_interface::IPCluster::get_chi2

$`\chi^2 = \delta^\mathsf{T}C^{-1}\delta`$ on the squeezed layout, $`\delta`$ = squeezed theory minus data; requires data and covariance, and stops on a negative value.

### cosmolike_interface::IPCluster::expand_theory_data_vector_from_sqzd

A squeezed vector back to the full layout, zeros at masked entries.

### cosmolike_interface::IPCluster::sqzd_theory_data_vector

A full-layout vector reduced to its unmasked entries.
