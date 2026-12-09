## Explanation

**Purpose.** The halo model's choices for a run: the mass function, the linear halo bias, the concentration–mass relation, and the halo profile. [HaloModel](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L20-L93) computes nothing itself. The halo model's computations run on the translation of [cosmolike/halo.c](../../cosmolike/halo.c.md) (and, for the covariance, of [cosmolike/covariances/halo_cov.c](../../cosmolike/covariances/halo_cov.c.md)), which read the choices from the four slots of `like.halo_model`; the class writes them there ([apply](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L59-L63)) and evaluates through those functions.

**Who reads it.** The HOD galaxy spectra of the lens tracer (`tracers.include_HOD_GX`, [pycosmolike/tracers/galaxy_density.py](../tracers/galaxy_density.py.md)), the halo-model alignments of the shear tracer (`tracers.include_halo_IA`, [pycosmolike/tracers/shear.py](../tracers/shear.py.md)), and the covariance's super-sample response and connected trispectrum. DC1's data vectors do not read it. It depends only on the cosmology: The variance that defines the peak height is that of $`P_\mathrm{cb}`$.

**Where it sits in a run.** [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197) builds it with the default choices and writes them right after the global structures are reset, before anything else of the setup. The choices are arguments of `HaloModel`, not settings of [Config](../config.py.md#config), so no configuration reaches the other choices, and no frozen reference covers them (the package's `docs/status.md`, Known limitations).

**The choices** (the constants of [cosmolike/halo.h](../../cosmolike/halo.h.md)):

| Slot of `like.halo_model` | Attribute | 0 (default) | 1 |
| --- | --- | --- | --- |
| 0 | `mass_function` | Tinker et al. (2010) | Tinker et al. (2008) |
| 1 | `halo_bias` | Tinker et al. (2010) | Sheth, Mo & Tormen (2001) |
| 2 | `concentration` | Bhattacharya et al. (2013) | Duffy et al. (2008) |
| 3 | `profile` | NFW | (none) |

Any other value is refused with a `ValueError`. The defaults are those of [cosmolike/structs.c](../../cosmolike/structs.c.md), every slot 0.

**The halo definition,** shared by every choice, is that of [cosmolike/halo.c](../../cosmolike/halo.c.md)'s comment: A halo of mass $`M`$ is labeled by its peak height

```math
\nu(M,a) = \frac{\delta_c}{\sigma_\mathrm{cb}(M,a)},\qquad \delta_c = 1.686,
```

with $`\sigma^2_\mathrm{cb}`$ the variance of $`P_\mathrm{cb}`$ in a sphere of the Lagrangian radius of $`M`$, and $`M = \frac{4\pi}{3}R_\Delta^3\,\Delta\,\bar\rho_m`$ with $`\Delta = 200`$ times the mean matter density. `DELTA_C` and `DELTA` repeat the two constants for the reader; the translation's code holds the values, so changing them here changes nothing.

**The evaluators.** [fnu](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L66-L69) (the mass function's shape $`f(\nu)`$), [hb1nu](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L72-L75) (the linear halo bias $`b_1(\nu)`$), [conc](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L78-L81) ($`c(M,a)`$), [u_nfw_c](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L84-L87) (the NFW profile in Fourier space, normalized to 1 at $`k = 0`$), and [dlognudlogm](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/halo/halo_model.py#L90-L93) call the translation's functions of the same names ([fnu](../../cosmolike/halo.c.md#fnu), [hb1nu](../../cosmolike/halo.c.md#hb1nu), [conc](../../cosmolike/halo.c.md#conc), [u_nfw_c](../../cosmolike/halo.c.md#u_nfw_c), [dlognudlogm](../../cosmolike/halo.c.md#dlognudlogm)), in CosmoLike's units (masses in $`M_\odot/h`$, $`k`$ in $`(c/H_0)^{-1}`$), with the choices last written by `apply`; they are for inspection and tests.

**Where it was checked** (the package's `docs/checks/real-space.md`, Dec 8, 2026). The real-space vector with the HOD galaxy spectra was compared with the C under both mass functions, the second written into each code's global; in the C the two mass functions' vectors differ by $`\Delta\chi^2 = 7.6`$, and the package agrees with the C at the edge of the spread of the C's builds under each.
