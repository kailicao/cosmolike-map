## Explanation

**Purpose.** This file is the halo model of galaxy clusters selected by observed richness $`\lambda`$: the cluster counterpart of [cosmolike/halo.c](halo.c.md) for the DES cluster analyses (the model of arXiv:2503.13631, whose equation numbers the comments cite; the Y1 options from arXiv:2008.10757). A cluster is a halo of mass $`M`$ ($`M_\mathrm{200m}`$) whose richness scatters around a mean set by $`M`$ and $`z`$. Weighting the halo mass function by the probability of landing in richness bin $`\lambda_\alpha`$ gives three tables: the comoving number density $`n_\alpha(a)`$, the mean linear bias $`b_\alpha(a)`$, and the one-halo cluster–matter spectrum $`P^\mathrm{1h}_\alpha(k,a)`$. The file's long opening comment states the physics, the tables, the cache keys, the threading, and the SIMD rules; this page adds how the pieces connect and what is left open.

**How it fits.**
- **Inputs:** the global `cluster` ([cosmolike/structs_cluster.h](structs_cluster.h.md)), set by [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md): the richness bins `cluster.richness`, the mass–richness parameters `cluster.mor` and their pivots `cluster.mor_pivot_mass` ($`5\times10^{14}\,M_\odot/h`$) and `cluster.mor_pivot_1pz` (1.45), the selection model and `cluster.selection`, `cluster.hmf_alpha_mode`, the redshift supports `cluster.zdist_z`, and the mass range `cluster.m` ($`[10^{12}, 10^{16}]\,M_\odot/h`$, set only by the defaults of [cosmolike/structs_cluster.c](structs_cluster.c.md)); and from the core `cosmology.rho_crit`, `cosmology.Omega_m`, `like.halo_model[]`, `limits.halo_m`, `limits.k_cH0`, and the `Ntable` grid sizes (`halo_na_lens`, `halo_nm`, `halo_spline_pad`, `halo_nk_step`, `halo_nfw_n`, `N_k_nlin`, `high_def_integration`, `LMAX`).
- **What it calls:** from [cosmolike/halo.c](halo.c.md) [`fnu`](halo.c.md#fnu) (normalized mode, and the check), [`hb1nu`](halo.c.md#hb1nu), [`conc`](halo.c.md#conc), [`dlognudlogm`](halo.c.md#dlognudlogm) and [`u_nfw_c`](halo.c.md#u_nfw_c) (the check); from [cosmolike/cosmo3D.c](cosmo3D.c.md) [`sigma2`](cosmo3D.c.md#sigma2), [`omega_halo_field`](cosmo3D.c.md#omega_halo_field), [`f_K`](cosmo3D.c.md#f_k), and [`chi`](cosmo3D.c.md#chi); [`spline_coeffs_uniform`](basics.c.md#spline_coeffs_uniform); and, in the warm-up, [`phi_cluster`](redshift_spline_cluster.c.md#phi_cluster), [`nz_cluster`](redshift_spline_cluster.c.md#nz_cluster), [`g_cluster`](redshift_spline_cluster.c.md#g_cluster).
- **Who calls it:** the counts and spectra of [cosmolike/cosmo2D_cluster.c](cosmo2D_cluster.c.md) (`N_cluster_tomo` reads $`n_\alpha`$; the cc and cg spectra $`b_\alpha`$; the cs spectra $`P^\mathrm{1h}_\alpha`$ through [`pcm_1h_richness_fill`](#pcm_1h_richness_fill)); the abundance-weighted kernel of [cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md); the cluster covariances ([cosmolike/covariances/halo_cluster_cov.c](covariances/halo_cluster_cov.c.md), [cosmolike/covariances/nonlimber_cluster_cov.c](covariances/nonlimber_cluster_cov.c.md), [cosmolike/covariances/cluster_interface_cov.cpp](covariances/cluster_interface_cov.cpp.md)); the notebook wrappers of [cosmolike/halo_wrapper_cluster.cpp](halo_wrapper_cluster.cpp.md), which expose the five public functions; and [cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md), which calls [`cluster_warmup`](#cluster_warmup) before every data vector.
- **Output:** numbers per call; nothing is written. The tables are file statics.

**The mass–richness relation** (MOR; Eqs. 18–19 of arXiv:2503.13631 per the comment). Log-normal in $`\lambda`$ at fixed $`M`$, with `cluster.mor` $`=\{\ln\lambda_0, A_\lambda, \sigma_\mathrm{int}, B_\lambda\}`$:

```math
\mu(M,z)\equiv\langle\ln\lambda\mid M,z\rangle = \ln\lambda_0 + A_\lambda\ln\frac{M}{M_\mathrm{piv}} + B_\lambda\ln\frac{1+z}{1+z_\mathrm{piv}},\qquad \sigma^2_{\ln\lambda} = \sigma_\mathrm{int}^2 + \frac{e^{\mu}-1}{e^{2\mu}},
```

the Poisson term only when $`\mu \gt{} 0`$. This is the direction opposite to Krause & Eifler ([2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.470.2100K), Eqs. 2–3), who write $`\ln\bar M(\lambda)`$ and a scatter $`\sigma_{\ln M\mid\lambda}`$. Since $`\sigma`$ depends on $`\mu`$ only, the probability of richness bin $`\alpha = [\lambda_\mathrm{min}, \lambda_\mathrm{max})`$ is exact in closed form:

```math
P(\alpha\mid M,z) = \tfrac12\left[\mathrm{erf}(x_\mathrm{max}) - \mathrm{erf}(x_\mathrm{min})\right],\qquad x = \frac{\ln\lambda_\mathrm{edge}-\mu}{\sqrt2\,\sigma_{\ln\lambda}},
```

computed from the complementary error functions when both edges lie on one side of the mean, to keep precision in the tails ([`richness_bin_probability`](#richness_bin_probability)).

**The three tables** (Eqs. 16, 21, 22 of arXiv:2503.13631 per the comment):

```math
n_\alpha(a) = \int d\ln M\,\frac{dn}{d\ln M}\,P(\alpha\mid M,z),\qquad b_\alpha(a) = \frac{1}{n_\alpha}\int d\ln M\,\frac{dn}{d\ln M}\,P(\alpha\mid M,z)\,b_\mathrm{h}(M,a)\,S(M,z),
```

```math
P^\mathrm{1h}_\alpha(k,a) = \frac{1}{n_\alpha}\int d\ln M\,\frac{dn}{d\ln M}\,P(\alpha\mid M,z)\,\frac{M}{\bar\rho_\mathrm{m}}\,\tilde u_\mathrm{m}(k,M),
```

with the ingredients of [cosmolike/halo.c](halo.c.md):
- $`dn/d\ln M = (\rho_\mathrm{hmf}/M)\,\nu f(\nu)\,d\ln\nu/d\ln M`$, $`\nu = \delta_c/\sigma_\mathrm{cb}(M,a)`$, $`\delta_c = 1.686`$; $`\rho_\mathrm{hmf} = \rho_\mathrm{crit}(\Omega_m-\Omega_\nu)`$, the cold-matter density (`omega_halo_field`), while $`M_\mathrm{200m}`$ and the lensing window $`M/\bar\rho_\mathrm{m}`$ use the total $`\bar\rho_\mathrm{m} = \rho_\mathrm{crit}\Omega_m`$. The variance comes from `sigma2(m, a)` at each scale factor; the comment says it is integrated from $`P_\mathrm{cb}(k,a)`$, because neutrino free-streaming makes its growth depend on mass.
- $`f(\nu)`$, the Tinker et al. ([2010](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T)) multiplicity (arXiv:1001.3162, Eq. 8), $`f(\nu) = \alpha[1+(\beta\nu)^{-2\phi}]\nu^{2\eta}e^{-\gamma\nu^2/2}`$, with $`\beta`$, $`\gamma`$, $`\phi`$, $`\eta`$ evolved in $`a`$ (Eqs. 9–12, frozen at $`z = 3`$). The amplitude follows `cluster.hmf_alpha_mode`: $`\alpha = 0.368`$ at every $`z`$ (the default, the DES convention; a private copy of halo.c's shape, [`cluster_tinker_fnu`](#cluster_tinker_fnu)) or halo.c's $`\alpha(a)`$ from $`\int b f\,d\nu = 1`$ ([`fnu`](halo.c.md#fnu)). Only $`n_\alpha`$ depends on the choice, since $`\alpha`$ cancels in the ratios.
- $`b_\mathrm{h}`$ from [`hb1nu`](halo.c.md#hb1nu); $`S = b_{s0}(M/M_\mathrm{piv})^{b_{s1}}\,((1+z)/(1+z_\mathrm{piv}))^{b_{s2}}`$ under `CLUSTER_SELECTION_Y1` (Y1 Eqs. 1 and F1 per the comment), 1 otherwise; the Y6 selection bias is applied on the data vector instead ([cosmolike/generic_interface_cluster.cpp](generic_interface_cluster.cpp.md)).
- $`\tilde u_\mathrm{m}`$, the NFW profile truncated at $`r_\Delta = (3M/4\pi\Delta\bar\rho_\mathrm{m})^{1/3}`$, $`\Delta = 200`$, with $c = $ [`conc`](halo.c.md#conc)$`(M,a)`$, the transform of Krause & Eifler (2017, Eq. 12; the comment cites astro-ph/0206508, Eq. 81) rewritten with the auxiliary functions $`f`$, $`g`$ of the sine and cosine integrals (Abramowitz & Stegun 5.2.6–5.2.7, per the comment):

```math
\tilde u_\mathrm{m}\,m(c) = [g(x)-g(x_u)] + 2g(x_u)\sin^2\frac{cx}{2} + \left[f(x_u)-\frac{1}{x_u}\right]\sin(cx),\quad x = kr_s,\ x_u = (1+c)x,\ m(c) = \ln(1+c)-\frac{c}{1+c},
```

with $`f`$ and $`G(t) = g(t) + \ln t`$ tabulated linearly in $`\ln t`$ up to $`t = 50`$ and an asymptotic series above.

The integrals are Gauss–Legendre sums in $`\ln M`$ over `cluster.m`, with 64 to 1024 nodes ([`cluster_mass_node_count`](#cluster_mass_node_count)). $`n_\alpha`$ and $`b_\alpha`$ are tabulated on `Ntable.halo_na_lens` nodes uniform in $`a`$ over the union of the cluster bins' supports, plus pad nodes beyond each end, and read with a natural cubic spline (of $`\ln n_\alpha`$ and of $`b_\alpha`$); $`\ln P^\mathrm{1h}_\alpha`$ on the same $`a`$ nodes (no pads) and on a $`\ln k`$ grid four times denser than that of halo.c's `p_gm` (the comment: A narrow mass window keeps the ringing of the truncated NFW transform), read by a cubic spline in $`\ln k`$ and linearly in $`a`$. All three return 0 outside the $`a`$ range; $`P^\mathrm{1h}`$ is held flat below $`k_\mathrm{min}`$ and continued as a power law above the last $`\ln k`$ node, with a warning once if the Limber integrals reach beyond it. $`n_\alpha`$ has a floor of $`10^{-10}\,(c/H_0)^{-3}`$ in the ratios, so an empty bin gives $`b_\alpha, P^\mathrm{1h}_\alpha\to0`$ instead of 0/0.

**Caches.** The tables refill when any of `cosmology.random`, `Ntable.random`, `cluster.random_model`, `cluster.random_zdist`, `cluster.random_mor` changed (and `cluster.random_selection` under Y1), and are reallocated on `Ntable.random` or `cluster.random_model`. The private NFW table rebuilds on `Ntable.random`. Each refill checks the private copies against halo.c: the Tinker shape against `fnu` ([`cluster_tinker_check`](#cluster_tinker_check)) and the NFW kernel against `u_nfw_c` ([`cluster_nfw_check`](#cluster_nfw_check)), and stops on a mismatch.

**Design.** Tables are built lazily on the first read after a key changed, with threaded loops inside; that first read must run outside any parallel region, which is the purpose of `cluster_warmup`. The NFW kernel and the batch read are vectorized with SIMDe (four doubles per vector, AVX2 or NEON), written so that every lane is bitwise the scalar path; the vector paths are commented line by line, as the developers' working notes ask (`SKILL.md`, "SIMD code a student can read"). `CLUSTER_A_TOP` = 0.9999999 caps the $`a`$ grid below 1, because halo.c's `fnu` requires $`a \lt{} 1`$. The developers' working notes, `references/halo_model_options.md` ("Caveat 1"), say this file checks `like.halo_model[0]` (Tinker 2010 only, in `cluster_tinker_check`) and `[3]` (NFW only, in `cluster_p1h_table`), but not `[1]` (bias) or `[2]` (concentration).

## Questions for the experts

1. **Does a note on the growth factor predate the $`(M, a)`$ table?** The developers' working notes, `references/fable_review_growth_factor.md` ("Halo model / mass function"), describe the cluster counts at "[halo_cluster.c:1626](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/halo_cluster.c#L1626) (AR_GROWTH fill)", with $`\sigma(M)`$ tabulated at $`a = 1`$ and rescaled by a scale-independent growth factor, and flag a 2–3% bias in the counts at $`w = -0.9`$. The current code has no `AR_GROWTH` row: It calls [`sigma2`](cosmo3D.c.md#sigma2)`(m, a)`, which reads a table in $`(M, a)`$ of the cold-matter variance ([`sigma2_field`](cosmo3D.c.md#sigma2_field)), as `references/neutrino_growth_plan.md` plans ("no D rescaling"). Is the flag of the review therefore settled for the counts, and can the review note be marked as describing the old code? **Our reading (Nov 6, 2026, from the papers and code):** Yes, for the code: The counts no longer rescale $`\sigma(M)`$ at $`a = 1`$; `halo_cluster.c` evaluates $`\nu`$ from [`sigma2`](cosmo3D.c.md#sigma2)`(m, a)` ([line 1651](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo3D.c#L1651)) and has no `AR_GROWTH` row, so the review note describes older code.
2. **The scatter.** The Poisson term $`(e^\mu-1)/e^{2\mu}`$ is the variance of $`\ln\lambda`$ for a Poisson $`\lambda-1`$ about $`e^\mu`$, used only when $`\mu \gt{} 0`$. Is $`\sigma_\mathrm{int}`$ the intrinsic scatter in $`\ln\lambda`$ at fixed mass, as in arXiv:2503.13631, and is the switch at $`\mu = 0`$ (that is, $`\lambda = 1`$) the paper's? **Our partial reading (Nov 6, 2026, from the papers and code):** Yes for $`\sigma_\mathrm{int}`$: The paper's log-normal scatter is $`\sigma^2_{\ln\lambda} = \sigma^2_\mathrm{intrinsic} + (e^{\langle\ln\lambda\rangle}-1)/e^{2\langle\ln\lambda\rangle}`$, with a mean conditioned on $`M`$, the code's two terms (To et al. [2025](https://ui.adsabs.harvard.edu/abs/2025PhRvD.112f3537T), arXiv:2503.13631, Section II.3.3, Eqs. 18–19). The paper states no switch at $`\mu = 0`$, which is the code's guard against a negative second term. What remains: Whether the switch matters (Tests to run, 4).

## Tests to run

1. **Unguarded halo-model options** (the cluster tables). Fill the tables with the default options, switch `like.halo_model[1]` or `[2]` without changing any other input, and recompute; if the counts do not change, the tables are stale, since the options are not in the cache keys.
2. **Fixed mass range and pivots** (`cluster.m`). Lower the range's lower end from $`10^{12}`$ to $`10^{11}\thinspace M_\odot/h`$ with a richness threshold of 5 and of 20; the counts should change by less than 0.1%.
3. **$`P^\mathrm{1h}`$ beyond the table.** For `Ntable.LMAX` and the nearest cluster redshift, compare the largest Limber $`k = (\ell+1/2)/\chi`$ with `limits.k_cH0[RANGE_MAX]`; the power-law extrapolation matters only if the Limber $`k`$ exceeds it, and doubling $`k_\mathrm{max}`$ should then change the spectra by less than 0.1%.
4. **The switch at $`\mu = 0`$** (the richness scatter). Over the mass and redshift ranges integrated, find where $`\mu \lt{} 0`$ and the weight those masses carry in the counts; if it is negligible, the switch does not matter.

### mor_mean_mass_part

$`\ln\lambda_0 + A_\lambda\ln(M/M_\mathrm{piv})`$, the mass part of $`\mu`$.

### mor_mean_redshift_part

$`B_\lambda\ln((1+z)/(1+z_\mathrm{piv}))`$, the redshift part of $`\mu`$.

### mor_inv_sqrt2_sigma

$`1/(\sqrt2\,\sigma_{\ln\lambda})`$ at mean $`\mu`$, with the Poisson term written $`e^{-\mu}(1-e^{-\mu})`$ to avoid overflow and cancellation.

### richness_bin_probability

$`[\mathrm{erf}(x_\mathrm{max})-\mathrm{erf}(x_\mathrm{min})]/2`$, from upper or lower tails (`erfc`) when both edges sit on one side of the mean, which keeps relative precision down to $`10^{-300}`$.

### mor_check

Stops unless the MOR model is log-normal, $`\sigma_\mathrm{int} \gt{} 0`$, both pivots are positive, and every richness bin is a valid interval.

### prob_richness_bin_given_m

$`P(\alpha\mid M,z)`$ for one $`\ln M`$, $`z`$, and bin: public, and bitwise equal to the tables at their nodes (the same helpers in the same order).

### cluster_tinker_params

The five Tinker 2010 parameters at one $`a`$.

### cluster_tinker_params_fixed

$`\alpha = 0.368`$ and $`\beta = 0.589\,a^{-0.2}`$, $`\gamma = 0.864\,a^{0.01}`$, $`\phi = -0.729\,a^{0.08}`$, $`\eta = -0.243\,a^{-0.27}`$, with $`a`$ floored at 0.25 ($`z = 3`$).

### cluster_tinker_fnu

$`f(\nu)`$ of Eq. 8 of arXiv:1001.3162, in halo.c's order of operations.

### cluster_tinker_check

Requires `like.halo_model[0]` = `HMF_TINKER_2010`, and checks that `fnu`/`cluster_tinker_fnu` does not depend on $`\nu`$ (at $`a`$ = 0.7 and 0.2, four $`\nu`$, tolerance $`10^{-12}`$), i.e. that the private shape equals halo.c's. It also builds halo.c's lazy $`\alpha(a)`$ table, so it runs serially.

### cluster_nfw_table

The private table of $`f(t)`$ and $`G(t)`$ on `Ntable.halo_nfw_n` nodes in $`\ln t`$ from $`10^{-10}`$ to 50, from GSL's sine and cosine integrals; rebuilt on `Ntable.random`.

### cluster_nfw_um

$`\tilde u_\mathrm{m}\,m(c)`$ of one halo at one $`k`$ (equation above), from the table or the asymptotic series (Abramowitz & Stegun 5.2.34–35, per the comment); the caller divides by $`m(c)`$.

### cluster_nfw_um4

`cluster_nfw_um` on four mass nodes at once, bitwise equal to it on each lane; a copy of halo.c's [`nfw_um4`](halo.c.md#nfw_um4). Its helpers `cluster_fmadd4`, `cluster_fnmadd4`, `cluster_nfw_pos4`, `cluster_nfw_read4`, `cluster_nfw_sin4`, `cluster_nfw_series_step4`, and `cluster_nfw_G_asym4` keep the fused multiply-adds and the libm sine where the scalar path has them.

### cluster_nfw_check

Compares the private kernel with halo.c's `u_nfw_c` for $`M = 10^{14}\,M_\odot/h`$, $`c = 4`$ at three $`k`$ (on the table, at its end, in the series), tolerance $`10^{-12}`$; stops on a mismatch.

### cluster_keys_differ

1 when any cache key differs from the stamp (the selection key only under Y1).

### cluster_mass_node_count

The Gauss–Legendre node count: `Ntable.halo_nm`, doubled per step of `high_def_integration`, 1024 from 3 on, rounded up to a size GSL has tabulated (64, 96, 128, 256, 512, 1024).

### spline_horner

The house natural-spline read on a uniform grid, $`S(x_j+t) = y_j + t(b + t(c_j + td))`$.

### cluster_mass_tables

The fill of $`n_\alpha`$, $`b_\alpha`$, and the one-halo weights $`W_\alpha(a,q) = w_q\,(dn/d\ln M)_q\,P_q\,(M_q/\bar\rho_\mathrm{m})/(m(c_q)\,n_\alpha)`$ (equations above), with each factor computed at the outermost loop level it depends on: per mass node, per $`a`$ row, per ($`a`$ row, node), then the sums per (bin, $`a`$ row), threaded over rows. It checks that the mass range lies inside halo.c's tables (`limits.halo_m`), builds the $`a`$ grid with its pads (dropped where they would reach $`a\le0`$ or $`a \gt{}`$ `CLUSTER_A_TOP`), and fits the splines.

### cluster_a_spline

The spline read of $`\ln n_\alpha`$ or $`b_\alpha`$ at $`a`$ on the padded grid.

### ncl_richness

$`n_\alpha(a)`$ in $`(c/H_0)^{-3}`$; 0 outside the $`a`$ grid, the floor where the bin is empty.

### bcl_richness

$`b_\alpha(a)`$; 0 outside the $`a`$ grid.

### cluster_p1h_lnk_spacing

The $`\ln k`$ step of the $`P^\mathrm{1h}`$ table: the coarse step of halo.c's `p_gm` on its dense grid (`Ntable.N_k_nlin` nodes over `limits.k_cH0`), divided by 4.

### cluster_p1h_table

The $`P^\mathrm{1h}_\alpha`$ table: per $`a`$ node, the mass nodes whose weight exceeds $`10^{-20}`$ of the row's sum in some bin ("active"); per ($`a`$, $`k`$) node, $`\sum_q W_\alpha\,\tilde u_\mathrm{m}m(c)`$ for all bins at once, the kernel four nodes per vector but the sums in node order; then the splines in $`\ln k`$. An empty bin is held at the smallest double instead of $`\ln 0`$. Checks the profile option and both private copies, and warns once when the Limber $`k`$ exceeds the table.

### cluster_p1h_row

$`\ln P^\mathrm{1h}`$ on one $`a`$ node at $`\ln k`$, plus the linear continuation above the last node.

### pcm_1h_richness

$`P^\mathrm{1h}_\alpha(k,a)`$ in $`(c/H_0)^3`$ (Eq. 22): flat below $`k_\mathrm{min}`$, power law above the table, linear in $`a`$ between nodes, 0 outside the $`a`$ grid.

### cluster_load_pairs4

Loads two neighboring table values per lane from four addresses, for the vector spline read.

### cluster_spline_horner4

`spline_horner` on four lanes, bitwise equal to it.

### pcm_1h_richness_fill

$`P^\mathrm{1h}_\alpha`$ at $`n`$ points for every richness bin in one call, for the Limber nodes of one multipole in [`C_cs_tomo_limber_work`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/cosmo2D_cluster.c#L1273-L1477): The place of a point on the table is found once and serves every bin, four points per vector; a group with a point outside the table, and the last $`n \bmod 4`$ points, go through `pcm_1h_richness`.

### cluster_warmup

Builds every lazy cluster table on the calling thread: the mass tables, the $`P^\mathrm{1h}`$ table when cluster lensing is on, then the kernel, $`n(z)`$, and lensing-efficiency tables of [cosmolike/redshift_spline_cluster.c](redshift_spline_cluster.c.md) through one read per (cluster bin, richness bin) at the middle of its support ($`n(z)`$ after the mass tables, since the abundance-weighted kernel reads $`n_\alpha`$). Does nothing until both the redshift and richness bins are set. Must run outside any parallel region, after the step's setters.
