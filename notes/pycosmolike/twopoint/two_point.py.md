## Explanation

**Purpose.** [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) computes the package's two-point functions: the angular power spectra $`C_\ell`$ of the layout's pairs of fields (shear $`\times`$ shear, galaxy density $`\times`$ shear, galaxy density $`\times`$ galaxy density), in the Limber approximation (and beyond it for galaxy-galaxy lensing and clustering at low $`\ell`$), and from them the real-space functions $`\xi_\pm(\theta)`$, $`\gamma_t(\theta)`$, and $`w(\theta)`$, averaged over the angular bins. It does the work of the data-vector paths of [cosmolike/cosmo2D.c](../../cosmolike/cosmo2D.c.md) (the Limber engines, the non-Limber engines, and the real-space sums), with the families' state in place of CosmoLike's global structures.

**How it fits.**
- **Who builds and calls it:** [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197) builds it from the configuration, writes its switches at the setup ([apply_switches](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L210-L217)), and hands it the layout, the cosmology, and the two tracers ([setup](#twopointsetup)); [DataVector](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/datavector.py#L24-L161) calls [xi_pm](#twopointxi_pm), [gamma_t](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L1138-L1183), and [w](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L1185-L1231) in real space, and [C_ss_ells](#twopointc_ss_ells), [C_gs_ells](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L1286-L1316), and [C_gg_ells](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L1318-L1342) in Fourier space.
- **What it reads:** the tracers' arguments for the kernels ([Shear.window_args](../tracers/shear.py.md#shearwindow_args), [GalaxyDensity.window_args](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L223-L233): $`\Omega_m`$, the $`n(z)`$ interpolant with its photo-z, the lensing efficiency's table, and the alignment amplitudes or the bias), the lens bins' Limber panels ([GalaxyDensity.limber_panels](../tracers/galaxy_density.py.md#galaxydensitylimber_panels)), the cosmology at the quadrature nodes ([Cosmology.nodes](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/cosmology/cosmology.py#L323-L330), [nodes_panels](../cosmology/cosmology.py.md#cosmologynodes_panels)), $`P(k, a)`$ at the nodes ([Cosmology.limber_p](../cosmology/cosmology.py.md#cosmologylimber_p)), the interpolators' arguments (`chi_args`, `a_chi_args`, `f_growth_args`, `p_lin_args`), and the accuracy settings from the configuration (`Config.ntable()`: `LMAX`, `N_ell`, `high_def_integration`, `NL_Nchi`), not from the global structures.
- **What it calls:** the kernels of [pycosmolike/kernels/limber.py](../kernels/limber.py.md) (the Limber weights, $`P`$ at the nodes, the sums, the RSD kernel, the table fills), [pycosmolike/kernels/nonlimber.py](../kernels/nonlimber.py.md) (the radial kernels and the non-Limber sums), [pycosmolike/kernels/fftlog.py](../kernels/fftlog.py.md) (the FFTLog transforms), and [pycosmolike/kernels/legendre.py](../kernels/legendre.py.md) (the real-space operators and sums); the translation's engines in `_translated/cosmolike/cosmo2D.py` for the models those kernels do not cover (below).
- **What it writes:** at the setup only, `like.adopt_limber`, `limits.LMIN_tab`, and `limits.LMAX_NOLIMBER`, the copy the translation's engines read. Its results are returned as arrays, and the cached ones are read-only.

**The Limber spectra.** Every Limber $`C_\ell`$ is a Gauss–Legendre sum in the scale factor (Krause & Eifler 2017, Eq. 4, with $`d\chi = |d\chi/da|\,da`$), in units of $`c/H_0`$ and with $`f_K = \chi`$ (flat):

```math
C^{ij}_{AB}(\ell) = \epsilon_A(\ell)\,\epsilon_B(\ell)\sum_p w_p\,\frac{|d\chi/da|_p}{f_K(\chi_p)^2}\,q^i_A(a_p)\,q^j_B(a_p)\,P\!\left(k = \frac{\ell+\frac12}{f_K(\chi_p)},\,a_p\right),
```

with $`\epsilon = \sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}/(\ell+\frac12)^2`$ for a shear leg, $`\ell(\ell+1)/(\ell+\frac12)^2`$ for magnification, and 1 for density ([_ell_prefactors](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L339-L349)). The legs are those of [cosmolike/cosmo2D.c](../../cosmolike/cosmo2D.c.md) (its Explanation, The physics in the integrands): for shear, $`W_\kappa^i - W_\mathrm{source}^i\,C_1^i`$ with the NLA amplitude $`C_1`$ ([W_kappa](../../cosmolike/radial_weights.c.md#w_kappa), [W_source](../../cosmolike/radial_weights.c.md#w_source), [IA_A1_Z1](../../cosmolike/IA.c.md#ia_a1_z1)); for the lenses, $`b_1^i\,W_\mathrm{gal}^i + \epsilon_\kappa\,b_\mathrm{mag}^i\,W_\mathrm{mag}^i`$, plus, in clustering, the RSD kernel [W_RSD](../../cosmolike/radial_weights.c.md#w_rsd) at $`\chi_0 = (\ell+\frac12)/k`$ and $`\chi_1 = (\ell+\frac32)/k`$. Each engine runs in three steps, each a kernel: the tracers' weights at the nodes (`_limber_source_weights_nb`, `_limber_lens_weights_nb`), $`P`$ at each node and multipole (`Cosmology.limber_p`), and the sum over the nodes (`_C_ss_tomo_limber_sum_nb`, `_C_gs_tomo_limber_sum_nb`, `_C_gg_tomo_limber_sum_nb`). The source integrals run over the source sample's support shifted by the photo-z ([_source_nodes](#twopoint_source_nodes)); the lens integrals over each lens bin's padded range, in one or two panels ([_lens_nodes](#twopoint_lens_nodes)). The quadrature order follows `Ntable.high_def_integration` ([_gl_order](#twopoint_gl_order), [_gl_order_gg](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L278-L284)).

**The real-space functions** sum $`C_\ell`$ at every integer multipole $`1 \le \ell \lt{} \ell_\mathrm{max}`$ (`Ntable.LMAX`) against bin-averaged Legendre operators (Fang et al. 2020a, Eqs. 5.3–5.8):

```math
\xi_\pm^{ij}(\theta_a) = \sum_\ell \overline{G^\pm_\ell}(a)\left[C^{EE,ij}_\ell \pm C^{BB,ij}_\ell\right],\qquad \gamma_t^{ij}(\theta_a) = \sum_\ell \frac{2\ell+1}{4\pi\ell(\ell+1)}\,\overline{P^2_\ell}(a)\,C^{gs,ij}_\ell,\qquad w^i(\theta_a) = \sum_\ell \frac{2\ell+1}{4\pi}\,\overline{P_\ell}(a)\,C^{gg,ii}_\ell .
```

The operators depend only on the angular bins and $`\ell_\mathrm{max}`$, so [setup](#twopointsetup) builds them once per run (`G_pm`, `P_gs`, `P_gg`), from $`P_\ell`$ and $`P_\ell'`$ at the bins' edges ([set_bin_average](../../cosmolike/basics.c.md#set_bin_average)). The $`C_\ell`$ come from three sources, by multipole:

| Multipoles | $`\xi_\pm`$ | $`\gamma_t`$, $`w`$ (Limber) | $`\gamma_t`$, $`w`$ (beyond Limber) |
| --- | --- | --- | --- |
| $`1 \le \ell \lt{} 20`$ (`LMIN_TAB`) | exact quadrature at each integer | exact quadrature at each integer | the non-Limber engine, then Limber from the pair's freeze point |
| $`20 \le \ell \lt{} 150`$ (`LMAX_NOLIMBER`) | the Limber table | the Limber table | the non-Limber engine, then the table |
| $`150 \le \ell \lt{} \ell_\mathrm{max}`$ | the Limber table | the Limber table | the Limber table |

A Limber table holds `N_ell[NODES_DENSE]` multipoles uniform in $`\ln\ell`$ from about `LMIN_TAB` to $`\ell_\mathrm{max}+1`$ and is read at every integer by linear interpolation in $`\ln\ell`$ (`_limber_fill_interp_rows_nb`, the kernel of [limber_fill_interp](../../cosmolike/cosmo2D.c.md#limber_fill_interp)). For shear and galaxy-galaxy lensing the table is computed exactly on `N_ell[NODES_COARSE]` nodes and read onto the dense grid by a natural cubic spline in $`\ln\ell`$ ([_coarse_map](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L287-L305), [_coarse_to_dense](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L308-L315)); clustering's is exact at every node, as in the C.

**Beyond Limber** (galaxy-galaxy lensing with `twopoint.adopt_limber_gs` 0, clustering with `adopt_limber_gg` 0, at $`\ell \lt{} 150`$). The split of Fang et al. (2020a, Eq. 2.10, Sec. 4):

```math
C_\ell = C_\ell^\mathrm{FFTLog}\!\left[P_\mathrm{lin}\right] + C_\ell^\mathrm{Limber}\!\left[P_\delta\right] - C_\ell^\mathrm{Limber}\!\left[P_\mathrm{lin}\right],
```

where the first term is the exact projection of the linear spectrum with separable growth, $`P_\mathrm{lin}(k, a) \approx (D(a)/D(a_\mathrm{piv}))^2\,P_\mathrm{lin}(k, a_\mathrm{piv})`$, pivoted at each lens bin's mean redshift ($`a_\mathrm{piv} = 1`$ under "dc1"), and the third is the Limber spectrum of the same separable form, so that the two cancel at high $`\ell`$. In the code's variables ([_gs_core](#twopoint_gs_core), [_gg_core](#twopoint_gg_core)), with $`F`$ the FFTLog transforms of the radial kernels at $`y = (\ell+1)/\chi`$ and $`\Delta\ln k`$ the grid's step:

```math
C^{gs}_\ell \supset \frac{2}{\pi}\sqrt{(\ell-1)\ell(\ell+1)(\ell+2)}\;\Delta\ln k\sum_q \left[F_\mathrm{d} + F_\mathrm{RSD} + b_\mathrm{mag}\,\frac{\ell(\ell+1)}{y_q^2}F_\mathrm{mag}\right]\frac{F_\mathrm{src}}{y_q^2}\,\frac{k_q^3P_\mathrm{lin}(k_q, a_\mathrm{piv})}{D(a_\mathrm{piv})^2},\qquad C^{gg}_\ell \supset \frac{2}{\pi}\,\Delta\ln k\sum_q \left[F_\mathrm{d} + F_\mathrm{RSD} + b_\mathrm{mag}\,\frac{\ell(\ell+1)}{y_q^2}F_\mathrm{mag}\right]^2\frac{k_q^3P_\mathrm{lin}(k_q, a_\mathrm{piv})}{D(a_\mathrm{piv})^2}.
```

The radial kernels are filled on a grid of `NL_Nchi` distances, uniform in $`\ln\chi`$ between $`z = 0.002`$ and $`z = 4`$ (`_nonlimber_radial_rows_nb`), transformed forward once ([fftlog.forward](../kernels/fftlog.py.md#forward), phase 1) and back in blocks of 16 multipoles ([fftlog.inverse](../kernels/fftlog.py.md#inverse), phase 2). In real space, each pair stops at the end of the first block where $`|C_\ell/C_\ell^\mathrm{Limber} - 1|`$ falls below the tolerance (0.01 for $`\gamma_t`$; 0.002 for $`w`$, 0.01 under "dc1"), and its later multipoles are Limber; the rows whose pairs have all stopped are no longer transformed. This is the work of [C_gs_tomo_core](../../cosmolike/cosmo2D.c.md#c_gs_tomo_core) and [C_cl_tomo_core](../../cosmolike/cosmo2D.c.md#c_cl_tomo_core), with [C_gs_tomo](../../cosmolike/cosmo2D.c.md#c_gs_tomo) and [C_cl_tomo](../../cosmolike/cosmo2D.c.md#c_cl_tomo) for the continuation.

**Fourier space.** At the bands' centers, $`C^{EE}_\ell`$ is the exact Limber quadrature; $`C^{gs}_\ell`$ and $`C^{gg}_\ell`$ are the exact Limber quadrature plus, beyond Limber, the non-Limber correction $`C_\ell - C_\ell^\mathrm{Limber}[P_\delta]`$ computed at the two integers around each center below 149 and interpolated linearly in $`\ell`$ ([_add_nonlimber](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L1064-L1082)), with no early stop (the tolerance 0). This is the work of [C_gs_tomo_ells](../../cosmolike/cosmo2D.c.md#c_gs_tomo_ells) and [C_gg_tomo_ells](../../cosmolike/cosmo2D.c.md#c_gg_tomo_ells). With the version "dc1" the vectors read the Limber tables at each center instead, as the June 2025 code did, and clustering is Limber.

**The translation's engines.** The kernels cover linear bias with NLA (or no alignments), the midpoint $`n(z)`$, magnification, and RSD in clustering. TATT, the halo model's alignments, the HOD, the one-loop bias, RSD in galaxy-galaxy lensing, the Akima reconstruction of the $`n(z)`$, and the luminosity-function alignments run the translation's engines instead (`cosmo2D.C_ss_tomo_limber_work`, `C_gs_tomo_limber_work`, `C_gg_tomo_limber_work`, `C_gs_tomo_core`, `C_cl_tomo_core`), which read CosmoLike's global structures as the families wrote them; the tracers signal it by returning no arguments (`window_args` gives None), and each such fallback is logged once per engine and process at the info level. The translation's engines are the kernels' reference: The kernels keep their operations and order, and the results are the same within the tolerance of pycosmolike's `docs/checks/real-space.md` (pycosmolike's `docs/conventions.md`, Speed).

**What it keeps between calls.** The Limber tables, the cosmology at the nodes, and the three probes' sums are each kept with the versions of the families they read, and recomputed only when one changed:

| Product | Kept by |
| --- | --- |
| $`\xi_\pm`$, the shear table, the source nodes | the cosmology's and the shear's versions |
| $`\gamma_t`$, galaxy-galaxy lensing's table | the cosmology's, the shear's, and the lenses' versions (and `adopt_limber_gs`) |
| $`w`$, clustering's table, the lens nodes | the cosmology's and the lenses' versions (and `adopt_limber_gg`) |

The families raise their versions when a point changes them ([Model.update](../model.py.md#modelupdate)), in place of CosmoLike's random cache keys (`cosmology.random`, `nuisance.random_*`). The node sets are kept for the latest versions only; the non-Limber engines' work arrays ([FFTLogWork](#fftlogwork)) and the real-space sums' $`C_\ell`$ arrays are kept for their shape, across points.

**Checked.** DC1's real-space and Fourier-space vectors, which these functions compute, are frozen references of pycosmolike's `tests/test_references.py`, given bit for bit; against the translation, the real-space vector's $`\Delta\chi^2`$ is $`3.7\times10^{-25}`$, and against the C the differences are within the spread of the C's own builds except $`\xi_\pm`$ at the smallest angles (up to $`2.6\times10^{-6}`$, from the C's Legendre derivatives near $`x = 1`$) and $`\gamma_t`$ entries up to $`4.1\times10^{-12}`$, cause not settled (`docs/checks/real-space.md`, `docs/checks/fourier-space.md`).

### LimberTable

The state of one probe's Limber table: its grid in $`\ln\ell`$ (`lim`: start, end, step), the nodes `lx`, the Gauss–Legendre rule `w`, the coarse grid and each dense node's coarse cell and offset (set by `_coarse_map`), the spin prefactors at the nodes for galaxy-galaxy lensing, and the table `tab` once computed. The grids are built once per run; `tab` is replaced when a family it reads changes.

### FFTLogWork

The non-Limber engine's work arrays and its three FFTLog configurations, one per slot of a radial kernel: density ($`\nu = 1`$), RSD ($`\nu = 1.01`$, the second derivative of the spherical Bessel function), and magnification or lensing ($`\nu = 1`$), each with a window of width 0.25 and zero padding of 200, 500, and 500 points at 512 distance nodes, scaled with the number of nodes. These are the values of the C engines' statics; [sizes](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L107-L123) gives each slot's FFT length, the next even size with prime factors 2, 3, 5, and 7 only (the C's `next_fft_size`).

### TwoPoint.setup

In Fourier space only the Limber grids are built. In real space, $`\ln\ell`$ for the table reads, then $`P_\ell`$ and $`P_\ell'`$ at both edges of every angular bin (`basics._set_bin_average_rows`, the whole table at once), then the three operators by the kernels of [pycosmolike/kernels/legendre.py](../kernels/legendre.py.md), with the entries below `LMIN` (1) zero.

### TwoPoint._source_nodes

The source integrals' range is $`a \in [1/(1+z_\mathrm{max}+\Delta z),\ 1/(1+\max(z_\mathrm{min}, 10^{-6}))]`$, the support's far edge shifted by the largest positive photo-z shift $`\Delta z`$ ([Shear.zmax_photoz](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/shear.py#L270-L278)). The nodes are kept by the cosmology's and the shear's versions and the rule's order; an older set of the same kind is dropped when a new one is made.

### TwoPoint._lens_nodes

One node set per lens bin, on the panels of `GalaxyDensity.limber_panels`: The bin's range is padded by twice the photo-z shift, extended to the source sample's near edge when the bin has magnification, and split in two at the edge of the $`n(z)`$ support so that each panel takes a full rule (one panel under "dc1"). Kept by the cosmology's and the lenses' versions.

### TwoPoint._gl_order

64 nodes for galaxy-galaxy lensing and 96 for shear at integration accuracy 0, then 128, 256, …, 4096 at accuracies 1 to 6, and 8192 above; with the version "dc1" it is $`60 + 50`$ times the accuracy, the June 2025 rule. Clustering has its own ladder ([_gl_order_gg](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L278-L284): 128 at 0, 1024 at both 3 and 4).

### TwoPoint._ss_work

The NLA (or no-alignment) shear engine; TATT and the halo model's alignments go to the translation's engine before anything is computed, and a model the source windows do not cover goes there after the weights are tried.

### TwoPoint._gs_work

With `table_lin`, it also computes, in the same pass, the Limber term of the separable linear spectrum that the non-Limber correction subtracts: $`(D/D(a_\mathrm{piv}))^2 P_\mathrm{lin}(k, a_\mathrm{piv})`$ with $`b_1`$ and $`C_1`$ only, the one-loop and TATT inputs read as zeros.

### TwoPoint._gg_ells

Checks first that every lens bin's Limber range lies inside $`0 \lt{} a \lt{} 1`$ and is not empty. The RSD kernel's two shells use the cosmology's $`a(\chi)`$, $`\chi(a)`$, and $`f`$ through their twins (`_C_gg_tomo_limber_rsd_nb`), and a node whose second shell lies beyond $`\chi(a_\mathrm{min})`$ (`limits.a_min`) is left out of the sum at that multipole, as the C's mask does. Under "dc1" the linear term is $`P_\mathrm{lin}(k, a)`$ without the pivot, as the June 2025 code computed it.

### TwoPoint._nonlimber_gs

After the engine, each pair below its freeze point keeps the non-Limber values; from the freeze point on, the exact Limber values computed in the engine's pass (below `LMIN_TAB`) and then the table. The clustering counterpart, [_nonlimber_gg](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L771-L787), takes the table only above `LMIN_TAB`, as [C_cl_tomo](../../cosmolike/cosmo2D.c.md#c_cl_tomo) does.

### TwoPoint._gs_core

The magnification slot of the lens rows is transformed only where some lens bin has $`b_\mathrm{mag}(0) \neq 0`$, the RSD slot only with RSD in galaxy-galaxy lensing; the source rows use the lensing slot only. A scale factor outside the tables' range on the distance grid sends the call to the translation's engine, which reports it. The freeze test is made at a block's last multipole, on pairs whose Limber value there exceeds $`10^{-300}`$ in absolute value.

### TwoPoint._gg_core

As `_gs_core`, with two slots (density and RSD) unless some lens bin has $`|b_\mathrm{mag}(0)| \gt{} 10^{-12}`$, and with RSD only when the HOD is off. Each lens bin's rows are summed by `_C_cl_tomo_core_rows_nb`, whose exponentials come from the vectorized `exp_row` ([exp_row](../kernels/_accel.py.md#exp_row)).

### TwoPoint._fftlog_inverse

Phase 2 by the kernel; where an argument of the Gamma function is not finite, the translation's `cfftlog_ells_p2`, which gives cmath's special values there.

### TwoPoint.xi_pm

The cached tuple is returned as it is, read-only, so that a caller cannot change what later vectors read.

### TwoPoint.C_ss_ells

With the version "dc1" $`C^{EE}_\ell`$ is read from the translation's table at each band center ([C_ss_tomo_limber](../../cosmolike/cosmo2D.c.md#c_ss_tomo_limber)); $`C^{BB}_\ell`$ stays the quadrature's.
