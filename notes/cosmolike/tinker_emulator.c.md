## Explanation

**Purpose.** A Gaussian-process emulator of the parameters of the Tinker halo mass function and halo bias as functions of cosmology, with a fallback to the plain fits outside the emulator's training range. The core's README (the table of `cosmolike/`) calls it "legacy … implementation" that "the current project builds exclude"; this page describes it as legacy code. The halo model in use is [cosmolike/halo.c](halo.c.md), whose options are listed in [cosmolike/halo.h](halo.h.md); a Tinker et al. ([2008](https://ui.adsabs.harvard.edu/abs/2008ApJ...688..709T)) mass function is one of them (the developers' working notes, `references/halo_model_options.md`).

**It does not compile against the current core.** It includes `recompute.h`, which no longer exists, and calls `nu`, `delta_c`, `massfunc`, `B1`, `recompute_cosmo3D`, and `update_cosmopara`, defined nowhere in the code, and [`dlognudlogm`](halo.c.md#dlognudlogm) with one argument where [cosmolike/halo.h](halo.h.md) declares two. Nothing calls its public functions, and only this file includes [cosmolike/tinker_emulator.h](tinker_emulator.h.md).

**How it fits (as written).**
- **Inputs:** `cosmology.Omega_b`, `Omega_m`, `h0`, `w0`, `n_s`, `A_s` ([cosmolike/structs.h](structs.h.md)), and the training data in static arrays at the top of the file ([lines 21–325](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/structs.h#L21-L325)): for each emulator, the 40 training cosmologies (`emu_tinker_*_cosmopars`, 7 parameters each), the emulated values (`*_y`, already centered, with their means `*_ymean`), their variances, the kernel lengths (`*_log_lambda`), and a rotation matrix; and the mean (`emu_tinker_cosmopars_mean`) and inverse covariance (`emu_tinker_inv_covariance_cosmosample`, 6 by 6) of the training cosmologies.
- **Output:** $`dn/dM`$ ([`tinker_emulator_massfunc`](#tinker_emulator_massfunc)) and the linear halo bias ([`tinker_emulator_B1`](#tinker_emulator_b1)) at mass $`M`$ and scale factor $`a`$.

**The method.**

*The emulator.* For each emulated parameter $`p`$ separately ([`bias_emulate_single_param`](#bias_emulate_single_param), [`hmf_emulate_single_param`](#hmf_emulate_single_param)), a Gaussian process with the squared-exponential kernel of [`kernel`](#kernel),

```math
k_p(\mathbf x,\mathbf x') = \exp\left[-\sum_{d=1}^{7}\frac{(x_d-x'_d)^2}{2e^{\lambda_{p,d}}}\right],
```

over the training cosmologies $`\mathbf x_i`$ gives the mean prediction

```math
y_p(\mathbf x_*) = \bar y_p + \sum_{i,j} k_p(\mathbf x_*,\mathbf x_i)\left[K_p^{-1}\right]_{ij}y_{p,j},\qquad \left[K_p\right]_{ij} = k_p(\mathbf x_i,\mathbf x_j)+\delta_{ij}\,s_{p,i}^2,
```

with $`s_{p,i}^2`$ the training variances (`*_variances`); for the mass function the diagonal also gets the square of the mean training standard deviation, $`\left(\frac{1}{40}\sum_i s_{p,i}\right)^2`$ ([`create_inverse_covariance_matrix`](#create_inverse_covariance_matrix), which inverts $`K_p`$ by Cholesky). [`emulate_all`](#emulate_all) then rotates the vector of predictions by the stored rotation matrix, $`\mathbf y \to R\,\mathbf y`$, which suggests (an inference) that the emulator was trained on decorrelated combinations of the parameters.

*Redshift dependence.* With $`x = a - 1/2`$, each fit parameter is linear in $`x`$, $`q(z) = q_0 + q_1x`$, and the emulator gives some of the $`q_0`$, $`q_1`$, the others being constants in the code ([`predict_tinker_bias_parameters`](#predict_tinker_bias_parameters), [`predict_tinker_hmf_parameters`](#predict_tinker_hmf_parameters)).

*The mass function* ([`tinker_emulator_fnu_tinker`](#tinker_emulator_fnu_tinker)), in the form of Eq. 2 of arXiv:1804.05866 by the code's comment, with $`\sigma = \delta_c/\nu`$ and the emulated $`d, e, f, g`$:

```math
f(\sigma) = B\left[\left(\frac{\sigma}{e}\right)^{-d}+\sigma^{-f}\right]e^{-g/\sigma^2},\qquad B = \frac{2}{e^{d}g^{-d/2}\,\Gamma(d/2)+g^{-f/2}\,\Gamma(f/2)},
```

and $`dn/dM = f\,\rho_\mathrm{crit}\Omega_m\,M^{-2}\,d\ln\nu/d\ln M`$ ([`tinker_emulator_massfunc_emuonly`](#tinker_emulator_massfunc_emuonly)).

*The bias* ([`tinker_emulator_B1_emuonly`](#tinker_emulator_b1_emuonly)), Eq. 7 of arXiv:1907.13167 by the comment, with the emulated $`A, a, B, b, C, c`$:

```math
b_\mathrm{h}(\nu) = 1 - A\frac{\nu^{a}}{\nu^{a}+\delta_c^{a}} + B\nu^{b} + C\nu^{c}.
```

*The fallback.* The public functions build the cosmology vector $`(\Omega_bh^2, \Omega_ch^2, w_0, n_s, \ln(10^{10}A_s), 100h, N_\mathrm{eff}=3.04)`$, compute its distance from the training sample, $`\chi^2 = (\mathbf x-\bar{\mathbf x})^\mathsf{T}C^{-1}(\mathbf x-\bar{\mathbf x})`$ over the first six parameters ([`calculate_chisq`](#calculate_chisq)), and return the emulator for $`\chi^2 \lt{} 40`$, the plain fit (`massfunc`, `B1`) for $`\chi^2 \gt{} 45`$, and between them the linear blend

```math
w\,F_\mathrm{fit} + (1-w)\,F_\mathrm{emu},\qquad w = \frac{\chi^2-40}{45-40}.
```

**Design.** Every inverse kernel matrix is built once, on the first call, into static arrays (never freed); the emulated parameters are recomputed when `recompute_cosmo3D` reports a new cosmology. None of this is thread-safe.

## Not called on the paths documented here

- The whole file (and `tinker_emulator.h`): excluded from the builds (the core's README), and it cannot compile against the current core; `halo.c` offers a Tinker (2008) option.

## Questions for the experts

1. **The fifth cosmological parameter.** The training cosmologies' fifth column runs from 0.575 to 0.964 (mean 0.806), so it is not $`\ln(10^{10}A_s)\approx3`$, which the public functions put there (suspected bug 1); the sixth runs from 61.7 to 74.8, so it is $`H_0`$ in km/s/Mpc, as the public functions have it. The code never names the fifth quantity: Its range fits $`\sigma_8`$, and equally $`\ln(10^{9}A_s)`$ ($`A_s`$ from $`1.78`$ to $`2.62\times10^{-9}`$). The code's own names do not settle it: `predict_tinker_bias_parameters` and `predict_tinker_hmf_parameters` name their arguments `(…, n_s, H0, ln_10_10_A_s, N_eff)`, with $`H_0`$ fifth, against both the public functions and the training data. Which parameter was the emulator trained on, and is the seventh column (2.6 to 4.3, mean 3.45) $`N_\mathrm{eff}`$, as the public functions' 3.04 suggests? **Our reading (Nov 6, 2026, from the papers and code):** The fifth quantity is $`\sigma_8`$: The Aemulus training design is a Latin hypercube in $`\sigma_8`$, not $`A_s`$, with $`N_\mathrm{eff}`$ among its seven parameters (DeRose [2019](https://ui.adsabs.harvard.edu/abs/2019ApJ...875...69D), arXiv:1804.05865, Section 2 and Figure 2), so the fifth column is $`\sigma_8`$, the seventh $`N_\mathrm{eff}`$, and passing $`\ln(10^{10}A_s)`$ there is suspected bug 1. The paper does not print the column order of the training file.

## Bugs, by priority

The file is not compiled; these matter only if it is revived.

1. **(c)** **Suspected; only if the file is compiled again** (it is not compiled today). [`tinker_emulator_massfunc`](#tinker_emulator_massfunc) and [`tinker_emulator_B1`](#tinker_emulator_b1), lines [733–735](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/tinker_emulator.c#L733-L735) and [775–777](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/tinker_emulator.c#L775-L777): The cosmology vector holds $`\ln(10^{10}A_s)`$ in the fifth place, where the training cosmologies hold a quantity between 0.57 and 0.96 (question 1). With the fiducial value 3.04 there and every other parameter at the training mean, the stored $`C^{-1}`$ gives $`\chi^2 \approx 4.9\times10^{4} \gg 45`$, so the code appears always to fall back to the plain fit, without using the emulator. **A possible fix:** Pass the quantity the emulator was trained on (question 1: $`\sigma_8`$ or $`\ln(10^{9}A_s)`$, by its range), and name the arguments of the `predict_*` functions in the same order.
2. **(d)** **Suspected; only if the file is compiled again,** where it would give wrong results: [`predict_tinker_hmf_parameters`](#predict_tinker_hmf_parameters), [line 664](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/tinker_emulator.c#L664): calls `emulate_all(cosmo_emu, ystar, 0)`, type 0 being the bias emulator. The mass-function parameters would then come from the bias emulator's four outputs, and `ystar[4]`, `ystar[5]` (read for $`e`$ and $`g`$) appear never to be written (uninitialized memory). **A possible fix:** Pass type 1.
3. **(d)** **Suspected; not compiled, and unreachable from its caller.** `bias_emulate_single_param` and `hmf_emulate_single_param`, lines [467](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/tinker_emulator.c#L467) and [541](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/tinker_emulator.c#L541): An invalid parameter index would stop with `exit(0)`, the success code, so a calling script would see no failure. The only caller, `emulate_all` ([lines 563–585](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/tinker_emulator.c#L563-L585)), passes indices below `tinker_bias_nparam` (4) or `tinker_hmf_nparam` (6), which the switches cover, so the branch cannot run today. **A possible fix:** `exit(1)`, as elsewhere in the file.

### kernel

The squared-exponential kernel above, with length scales $`e^{\lambda_d/2}`$ per cosmological parameter.

### create_inverse_covariance_matrix

Builds $`K_p`$ over the training cosmologies for parameter `nparam` of emulator `type` (0 bias, 1 mass function), with the noise on its diagonal, and inverts it with GSL's Cholesky routines into `sigma_x_x_inv`.

### bias_emulate_single_param

The Gaussian-process mean of one bias parameter at cosmology `cos`. Builds the four inverse matrices on its first call.

### hmf_emulate_single_param

The same for one of the six mass-function parameters. Its loop over the rows of the mass-function matrices ([line 502](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cosmolike/tinker_emulator.c#L502)) runs over `tinker_bias_nsamp`, which works because both sample counts are 40; `tinker_hmf_nsamp` would state the intent.

### emulate_all

All parameters of one emulator, rotated by its rotation matrix.

### predict_tinker_bias_parameters

The six bias parameters $`A, a, B, b, C, c`$ at a redshift, each $`q_0 + q_1x`$ with $`x = 1/(1+z) - 1/2`$: $`A_1`$, $`B_0`$, $`B_1`$, $`c_0`$ from the emulator, $`A_0 = 4.283`$, $`a_0`$, $`a_1`$, $`b_0`$, $`b_1`$, $`C_0`$, $`C_1`$, and $`c_1`$ hard-coded.

### predict_tinker_hmf_parameters

The four mass-function parameters $`d, e, f, g`$, each $`q_0 + q_1x`$: $`d_0 = 2.393`$ and $`f_1 = 0.1163`$ hard-coded, the rest emulated (but see suspected bug 2).

### tinker_emulator_fnu_tinker

The multiplicity $`f(\sigma)`$ above, at $`\sigma = \delta_c(a)/\nu`$.

### tinker_emulator_massfunc_emuonly

$`dn/dM`$ from the emulated $`f`$, without the range check.

### calculate_chisq

The Mahalanobis distance of a cosmology from the mean of the training sample, over its first six parameters ($`N_\mathrm{eff}`$ is left out).

### get_cloest_parametes

Moves a cosmology along the line from the training mean to the $`\chi^2`$ = `chisq_goal` ellipsoid: $`\bar{\mathbf x} + \sqrt{\chi^2_\mathrm{goal}/\chi^2}\,(\mathbf x-\bar{\mathbf x})`$. Its results are unused.

### tinker_emulator_massfunc

The public mass function: emulator, fit, or the blend between the cuts.

### tinker_emulator_B1_emuonly

The emulated linear halo bias $`b_\mathrm{h}(\nu)`$ above.

### tinker_emulator_B1

The public halo bias: emulator, fit, or the blend between the cuts.
