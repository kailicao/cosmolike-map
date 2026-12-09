## Explanation

**Purpose.** Every setting of a run in one object, passed down to every family: [Model](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/model.py#L34-L197) builds its families from it, and [Likelihood](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/likelihood.py#L29-L322) and the covariance read their files from it. Where the C keeps the run's settings in the global structures `like`, `Ntable`, `tomo`, and `redshift` ([cosmolike/structs.h](../cosmolike/structs.h.md)), set one by one through the interface's `init_*` calls in the order of the likelihood's `initialize`, here they are a [Config](#config) of seven sections, one per family: `accuracy`, `survey`, `layout`, `cosmology`, `tracers`, `twopoint`, and `likelihood`. Each family reads the sections it needs, and the accuracy grids through [Config.ntable](#configntable).

**The defaults** are Roman's real-space choices for the data challenge DC1 (cocoa_roman_real's `likelihood/combo_3x2pt.yaml`, with `EXAMPLE_MCMC.yaml`'s NLA alignments, `IA_redshift_evolution` 3, and the three lens-source pairs left out of galaxy-galaxy lensing), and each key keeps the name of the yaml entry it comes from where there is one. The package's `configs/roman_real.yaml` writes the same choices out by section, with the challenge's file names.

**Four ways to make one:**

- `Config()` and attribute assignment (`cfg.layout.space = "fourier"`);
- [from_dict](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/config.py#L139-L157), a nested dictionary, section to key to value;
- [from_yaml](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/config.py#L160-L180), the same as a YAML file (PyYAML is imported only here), its relative file names taken from the file's folder; [roman_real](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/config.py#L183-L186) reads the package's own `configs/roman_real.yaml` with the challenge's files in a given folder;
- [from_dataset](#configfrom_dataset), CosmoLike's `.dataset` format (`key = value` lines), which names the $`n(z)`$, data, covariance, mask, and optional baryonic principal-component files and the binning; a file with `n_cl` is taken as Fourier space (the band powers of the Roman Fourier project), otherwise as real space with `n_theta` angular bins.

A key not in a section's defaults is refused at once with a `ValueError` that lists the known keys ([Section](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/config.py#L23-L56)), so a misspelled setting cannot pass silently.

**The code version** reproduced (`accuracy.cosmolike_version`, `"3ab49b0"` or the June 2025 code of the challenge, `"dc1"`) is taken from the package's setting when the configuration is made ([pycosmolike/support/settings.py](support/settings.py.md)), so that a configuration made under one setting keeps it; `Model`'s setup writes it back into that setting.

**The accuracy grids.** [ntable](#configntable) computes the fields of `Ntable` that the accuracy section sets, as [init_accuracy_boost](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_accuracy_boost) computes them from the baselines of [reset_Ntable_struct](../cosmolike/structs.c.md#reset_ntable_struct), with $`b`$ the accuracy boost:

```math
N_a = \begin{cases}(N_a^{(0)}-1)\,\min\left(2^{\lceil\log_2 b\rceil},\,16\right)+1, & b > 1,\\ \lceil N_a^{(0)}\,b\rceil, & b \le 1,\end{cases}\qquad N = \lceil N^{(0)}\,b\rceil
```

for the other grids (the dense and coarse multipole nodes of the $`C_\ell`$ tables, the $`\ln k`$ nodes of $`dC_X/d\ln k`$, the $`n(z)`$ fine sampling, the coarse $`\sigma^2(M)`$ nodes, and the halo model's node counts), with the non-Limber $`\chi`$ grid $`\lceil 512\,b\,b_\mathrm{NL}\rceil`$ ($`b_\mathrm{NL}`$ = `nonlimber_boost`), the FAST-PT internal grid `fpt_internal_boost` times $`b`$, and `FPTboost` the integer part of $`b-1`$ above 1. The dyadic rule for $`N_a`$ keeps every coarser grid's nodes among a finer grid's (the comment of `init_accuracy_boost` gives the reason). Under `"dc1"`, the baselines of $`N_a`$ and of the multipole nodes are the June 2025 code's (300, and 350 with no coarse grid).

**What it writes.** [apply_accuracy](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/config.py#L316-L334) writes these values into the translation's `Ntable`, with a new cache key (`Ntable.random`), as the interface's `init_fpt_internal_boost`, `init_nonlimber_accuracy_boost`, `init_ntable_lmax`, `init_ntable_halo_ia_lmax`, and `init_accuracy_boost` do together; `Model`'s setup calls it once, after the switches and before the samples are loaded. The tracers and the two-point functions read the same values from `ntable` directly, so their own tables do not depend on the global structure.

**A check the C does not make.** An accuracy boost of 0 or less is refused with a `ValueError`; the C and the translation take it without a check (the package's `docs/status.md`, Known limitations). A FAST-PT or non-Limber boost of 0 or less, and a `halo_ia_lmax` other than 2, 4, or 6, are refused too, with a `ValueError` where the C stops ([init_fpt_internal_boost](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_fpt_internal_boost), [init_nonlimber_accuracy_boost](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_nonlimber_accuracy_boost), [init_ntable_halo_ia_lmax](../cosmolike/generic_interface.cpp.md#cosmolike_interfaceinit_ntable_halo_ia_lmax)).

### Config

The sections are attributes made in the constructor from `DEFAULTS`, so `Config.DEFAULTS` is the full list of settings and their default values. [to_dict](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/config.py#L239-L241) gives them all back, defaults included, to write beside an output.

### Config.from_dataset

The `.dataset` keys map onto the sections line by line: `nz_lens_file`, `lens_ntomo`, `nz_source_file`, and `source_ntomo` to `survey`; `n_theta`, `theta_min_arcmin`, and `theta_max_arcmin` (or `n_cl`, `l_min`, `l_max`, and `l_max_shear`) to `layout`; `data_file`, `cov_file`, `mask_file`, and `baryon_pca_file` to `likelihood`. Everything else keeps its default, and the keyword arguments override any section after the file is read. The file names are made absolute from the dataset's folder.

### Config.ntable

The baselines are the class constants (`N_A`, `N_ELL`, `DCX_DLNK_NLNK`, `NL_NCHI`, and the others), which are the values of `reset_Ntable_struct`. The C's `init_accuracy_boost` keeps the first call's `Ntable` values as static baselines and scales them at every later call; since a configuration is applied once, right after the reset, the constants give the same values. The FAST-PT grid follows the likelihood's order of calls, in which `init_fpt_internal_boost` sets it before `init_accuracy_boost` takes it as its baseline. `FPT_INTERNAL_BASELINE` (0.5, the value of `reset_Ntable_struct`) is the FAST-PT setting of a configuration that no likelihood sets; the covariance's forecast configuration uses it.

### Config._apply_boost_baselines

Writes the same baselines into the translation's static copies of `init_accuracy_boost` and `init_nonlimber_accuracy_boost`. The covariance layer calls the translation's `init_accuracy_boost` again, with its own boost (`core_accuracyboost`, [Covariance](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/covariance/covariance.py#L376-L890)); without this step, that call would take the values this configuration just wrote as its baselines and scale them twice.
