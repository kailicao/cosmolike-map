## Explanation

**Purpose.** The lens galaxies' density field: its clustering, magnification, and RSD windows, its photo-z'd $`n(z)`$, its galaxy bias (perturbative, or the halo model's HOD), the point-mass term of galaxy-galaxy lensing, and the Limber range of each lens bin. [GalaxyDensity](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L21-L327) is a [Tracer](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/tracer.py#L107-L213) on the survey's lens sample, with the source sample as its foreground for magnification. It does the work of the interface's lens setters ([init_bias](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_bias), [set_nuisance_bias_fastpt](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_nuisance_bias_fastpt), [set_nuisance_clustering_photoz](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_nuisance_clustering_photoz), [PointMass::set_pm_vector](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/generic_interface.hpp#L500-L503), [set_nuisance_hod_cpp](../../cosmolike/halo_wrapper.cpp.md#cosmolike_interfaceset_nuisance_hod_cpp)) and of the lens ranges of [cosmolike/redshift_spline.c](../../cosmolike/redshift_spline.c.md) and [cosmolike/cosmo2D.c](../../cosmolike/cosmo2D.c.md).

**Where it sits in a run.** [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197) builds it from the configuration's `tracers` section and the two samples; at the setup, [apply_switches](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L77-L86) (the HOD switch) and [apply_models](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L88-L92) (the bias models, `like.galaxy_bias_model`); at each point, [check_params](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L94-L112) before anything is computed, then, after the cosmology and the sources, [update](#galaxydensityupdate). [TwoPoint](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/twopoint/two_point.py#L126-L1342) reads [window_args](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L223-L233) for the Limber integrals of $`\gamma_t`$ and $`w`$, [limber_panels](#galaxydensitylimber_panels) for their nodes, and [bmag_at_zero](#galaxydensitybmag_at_zero) for the non-Limber engines; [DataVector.point_mass](../datavector.py.md#datavectorpoint_mass) reads the point-mass amplitudes.

**The windows** ([cosmolike/radial_weights.c](../../cosmolike/radial_weights.c.md), where their equations and their relation to the papers are given). With $`n^i(z)`$ the photo-z'd distribution of lens bin $`i`$ and $`g_\mathrm{lens}^i`$ the lensing efficiency of the lens sample (the efficiency of [Tracer._efficiency_table](tracer.py.md#tracer_efficiency_table) over the lens $`n(z)`$, as [g_lens](../../cosmolike/redshift_spline.c.md#g_lens)),

```math
W_\mathrm{gal}^i(a) = n^i(z)\,\frac{H(z)}{H_0},\qquad W_\mathrm{mag}^i(a) = \frac{3}{2}\,\Omega_m\,\frac{f_K}{a}\,g_\mathrm{lens}^i(a),
```

and the RSD window [W_RSD](../../cosmolike/radial_weights.c.md#w_rsd), called with $`l = \ell+\tfrac12`$ as the C calls it (the [cosmolike/radial_weights.c](../../cosmolike/radial_weights.c.md) page, suspected bug 1, reproduced). The galaxy bias and the magnification bias multiply them in the kernels.

**The galaxy bias.** Six parameters per bin, $`b_1`$, $`b_2`$, $`b_{s^2}`$, $`b_3`$, $`b_\mathrm{mag}`$, and $`b_K`$, each with its redshift model (`tracers.bias_model`, [cosmolike/bias.c](../../cosmolike/bias.c.md)), from the sampled `<prefix>B1_<i>` (1 when absent), `B2_<i>`, `B3NL_<i>`, `BMAG_<i>`, and `BK_<i>`. The tidal bias is not sampled but set from $`b_1`$, as `set_nuisance_bias_fastpt` sets it:

```math
b_{s^2}^i = \begin{cases}-\tfrac{4}{7}\,(b_1^i-1), & b_2^i \ne 0,\\ 0, & b_2^i = 0.\end{cases}
```

The kernels cover $`b_1`$ per bin or as a power law, $`b_1(z) = b_{1,0}\,(1+z)^{\alpha}`$ with $`b_{1,0}`$ and $`\alpha`$ the first two entries of the $`b_1`$ row, and $`b_\mathrm{mag}`$ per bin ([bias_args](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L172-L182)); other models run on the translation.

**The HOD** (`tracers.include_HOD_GX` 1). The galaxy spectra of $`\gamma_t`$ and $`w`$ come from the halo model instead of the perturbative bias, with each lens bin's HOD $`\{\lg M_\mathrm{min}, \sigma_{\lg M}, \lg M_1, \lg M_0, \alpha, f_c\}`$ from `<prefix>HOD_LGMMIN_<i>`, `HOD_SIGMA_LGM_<i>`, `HOD_LGM1_<i>`, `HOD_LGM0_<i>`, `HOD_ALPHA_<i>`, and `HOD_FC_<i>`, and the galaxy concentration factor $`c_g = g_c\,c(M)`$ from `HOD_GC_<i>` (the spectra of [p_gm](../../cosmolike/halo.c.md#p_gm) and [p_gg](../../cosmolike/halo.c.md#p_gg), on the translation). A point that lacks one of them, or whose $`g_c`$ is not positive, is refused before anything is computed; [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197) refuses the HOD outside Limber and with TATT in galaxy-galaxy lensing, where CosmoLike's engines stop.

**The photo-z.** The lens shifts $`\Delta z^i`$ are the parameters named by `tracers.lens_photoz_param`: by default `DZ_S`, the sources' shifts, as the challenge's example yaml files tie `roman_DZ_L<i>` to `roman_DZ_S<i>`; `"DZ_L"` gives the lenses their own. The stretch $`s^i`$ stays 1: No parameter sets it, and the Roman project's interface binds no stretch setter (the core has one, [set_nuisance_clustering_photoz_stretch](../../cosmolike/generic_interface.cpp.md#cosmolike_interfaceset_nuisance_clustering_photoz_stretch)). The far edge of the photo-z'd support ([zmax_photoz](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L184-L197), as [zmax_lens_photoz](../../cosmolike/redshift_spline.c.md#zmax_lens_photoz)) is $`\max\big(z_\mathrm{all,max},\ \max_i[\bar z^i + s^i(z_\mathrm{all,max}-\bar z^i) + \Delta z^i]\big)`$ over the bins moved outward, with $`\bar z^i`$ the fiducial means.

**The Limber range of a lens bin** ([limber_range](#galaxydensitylimber_range), as [amin_lens](../../cosmolike/redshift_spline.c.md#amin_lens), [amax_lens](../../cosmolike/redshift_spline.c.md#amax_lens), and [amax_lens_nz](../../cosmolike/cosmo2D.c.md#amax_lens_nz)). With the bin's support $`[z_\mathrm{min}, z_\mathrm{max}]`$ stretched about $`\bar z^i`$,

```math
a_\mathrm{min} = \frac{1}{1+z_\mathrm{max}+2|\Delta z^i|},\qquad a_{n(z)} = \frac{1}{1+\max(z_\mathrm{min}-2|\Delta z^i|,\ 0.001)},
```

and $`a_\mathrm{max} = a_{n(z)}`$, or, with magnification ($`b_\mathrm{mag}^i(0) \ne 0`$), the near edge of the source table, $`1/[1+\max(z_\mathrm{all,min}^\mathrm{src}, 0.001)]`$, since the magnification window reaches every lens in front of the sources. [limber_panels](#galaxydensitylimber_panels) splits such a widened range at $`a_{n(z)}`$, the $`n(z)`$ panel first, so that each panel takes a full Gauss–Legendre rule ([create_cosmo_nodes_lens](../../cosmolike/cosmo2D.c.md#create_cosmo_nodes_lens)); the nodes themselves are [Cosmology.nodes_panels](../cosmology/cosmology.py.md#cosmologynodes_panels).

**The point mass** of $`\gamma_t`$, from the amplitudes `<prefix>PM<i>` ([point_mass](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/tracers/galaxy_density.py#L291-L302), as [PointMass::get_pm](../../cosmolike/generic_interface.cpp.md#cosmolike_interfacepointmassget_pm)):

```math
\gamma_t^{\mathrm{PM},ij}(\theta) = \frac{4\pi\,(G/c^2)\,B^i\,10^{13}\,g^j(a_l)}{\theta^2\,\chi_l\,a_l^3},\qquad a_l = \frac{1}{1+\bar z^i},\quad \chi_l = \chi(a_l),
```

with $`G/c^2 = 1.6\times10^{-23}`$ in CosmoLike's units and $`g^j`$ the lensing efficiency of source bin $`j`$; the definition of $`B^i`$ is discussed on the [cosmolike/generic_interface.cpp](../../cosmolike/generic_interface.cpp.md) page (question 2). It is added at the vector's assembly, so it raises no version.

**Where it was checked** (the package's `docs/checks/real-space.md`, Dec 8, 2026). With the HOD galaxy spectra, the classes give the translation's vector within the tolerance, and $`\gamma_t`$ and $`w`$ are at the edge of the spread of the C's own builds in $`\Delta\chi^2`$ ($`2.9\times10^{-20}`$ against up to $`2.8\times10^{-20}`$), with both of the halo model's mass functions compared.

### GalaxyDensity.update

In order: the bias parameters and, with the HOD, the HOD and $`g_c`$ (a change of any draws `nuisance.random_galaxy_bias`), the photo-z shifts (`nuisance.random_photoz_clustering`), then the point-mass amplitudes, handed to the translation's `PointMass` as well for its assembly. Each value is replaced only where it changed beyond `fdiff`'s tolerance; $`b_2`$ and $`b_{s^2}`$ of a bin are written together, since $`b_{s^2}`$ follows from $`b_1`$ and $`b_2`$.

### GalaxyDensity.limber_range

The support's edges are those the $`n(z)`$ interpolant left in the sample ([Sample.apply](../survey/survey.py.md#sampleapply)), so the Akima reconstruction's rewrite reaches the ranges. Magnification without a foreground sample is refused.

### GalaxyDensity.limber_panels

The split is made only when magnification reaches in front of the padded $`n(z)`$ support and the support lies inside the range. Under the configuration's `"dc1"` setting, one panel, as the June 2025 code took one rule per lens bin ([pycosmolike/support/settings.py](../support/settings.py.md), the module's docstring, point 10; the package's `docs/versions.md`, point 10).

### GalaxyDensity.bmag_at_zero

$`b_\mathrm{mag}^i`$ at $`z = 0`$, as the non-Limber engines read it and as the C's `amax_lens` tests it for magnification: the bin's own entry for the per-bin model, else the translation's [gbmag](../../cosmolike/bias.c.md#gbmag), which reports an unsupported model.
