## Explanation

**Purpose.** This file makes the halo model of [[cosmolike/halo.c]], and three inputs of it from [[cosmolike/cosmo3D.c]], callable from Python one number at a time (unit tests) or over an array of wavenumbers (notebooks). It holds no physics: Each wrapper checks its input, calls one C function (in a serial loop for the array overloads), and returns the result. Four setters write the HOD and halo-model intrinsic-alignment parameters into the global `nuisance` and draw the cache keys that make the halo tables rebuild. The cluster counterpart is [[cosmolike/halo_wrapper_cluster.cpp]].

**How it fits, across files.**
- **Declared in** [[cosmolike/halo_wrapper.hpp]], whose comments give the call chain, the units, and the threading once for the whole file.
- **Who calls it:** the Roman pybind11 module, [[roman_real/interface/interface.cpp]], which binds every function under the C name without `_cpp` (`p_gm_cpp` → `ci.p_gm`), the scalar and array overloads under the same name; and through it the Roman unit tests (`tests/data_vector/test_halo.py`, `test_halo_cache_consistency.py`, `test_hod_cell.py` in the Roman project). The halo model's production callers, the $C_\ell$ code of [[cosmolike/cosmo2D.c]], call `halo.c` directly, not this file.
- **What it calls:** the C functions in the table below; for the setters, [[cosmolike/basics.h#fdiff|`fdiff`]] and [[cosmolike/generic_interface.hpp#cosmolike_interface::RandomNumber|`RandomNumber`]].
- **Global state read:** `redshift.clustering_nbin` (to check a lens bin). **Set:** `nuisance.hod`, `nuisance.gc`, `nuisance.random_galaxy_bias` (by the HOD setters), `nuisance.ia_halo`, `nuisance.ia_red`, `nuisance.ia_hod`, `nuisance.random_ia_halo`, `nuisance.random_ia` (by the IA setter); [[cosmolike/halo.c#set_HOD|`set_HOD`]] also writes `nuisance.gb[0][ni]`.

**Units.** No conversion is made: $k$ is in $(c/H_0)^{-1}$, that is $k[h/\mathrm{Mpc}]$ times $c/H_0 = 2997.92458\ \mathrm{Mpc}/h$; spectra are in $(c/H_0)^3$; masses in $M_\odot/h$; number densities in $(c/H_0)^{-3}$ ([[cosmolike/halo_wrapper.hpp]]).

**The functions.** The equations are those of the comments, which the pages of the core functions explain; the Python name is the first column.

| Python name | C++ functions (scalar; array) | Core function | Checks | What it returns |
| --- | --- | --- | --- | --- |
| `hb1nu` | [[#cosmolike_interface::hb1nu_cpp\|hb1nu_cpp]] | [[cosmolike/halo.c#hb1nu\|hb1nu]] | none | halo bias $b(\nu)$, $\nu=\delta_c/\sigma(M,a)$ (Tinker et al. 2010, Eq. 6, by default) |
| `fnu` | [[#cosmolike_interface::fnu_cpp\|fnu_cpp]] | [[cosmolike/halo.c#fnu\|fnu]] | none | multiplicity function $f(\nu)$ |
| `conc` | [[#cosmolike_interface::conc_cpp\|conc_cpp]] | [[cosmolike/halo.c#conc\|conc]] | none | concentration $c(m)$ at $\Delta = 200$ times the mean density |
| `dlognudlogm` | [[#cosmolike_interface::dlognudlogm_cpp\|dlognudlogm_cpp]] | [[cosmolike/halo.c#dlognudlogm\|dlognudlogm]] | none | $d\ln\nu/d\ln M$ at fixed $a$ |
| `bias_norm` | [[#cosmolike_interface::bias_norm_cpp\|bias_norm_cpp]] | [[cosmolike/halo.c#bias_norm\|bias_norm]] | none | $\int b(\nu)f(\nu)\,d\nu$ over the tabulated masses |
| `u_nfw_c` | [[#cosmolike_interface::u_nfw_c_cpp\|u_nfw_c_cpp]] | [[cosmolike/halo.c#u_nfw_c\|u_nfw_c]] | none | NFW profile $\tilde u(k\mid m)$, 1 at $k=0$ |
| `ngal` | [[#cosmolike_interface::ngal_cpp\|ngal_cpp]] | [[cosmolike/halo.c#ngal\|ngal]] | bin | HOD number density of lens bin `ni` |
| `bgal` | [[#cosmolike_interface::bgal_cpp\|bgal_cpp]] | [[cosmolike/halo.c#bgal\|bgal]] | bin | mean galaxy bias of lens bin `ni` |
| `p_gm` | [[#cosmolike_interface::p_gm_cpp\|p_gm_cpp]]; [[#cosmolike_interface::p_gm_cpp (2)\|p_gm_cpp (2)]] | [[cosmolike/halo.c#p_gm\|p_gm]] | $k$, bin | $P_\mathrm{gm}(k,a)$ |
| `p_gg` | [[#cosmolike_interface::p_gg_cpp\|p_gg_cpp]]; [[#cosmolike_interface::p_gg_cpp (2)\|p_gg_cpp (2)]] | [[cosmolike/halo.c#p_gg\|p_gg]] | $k$, bins | $P_\mathrm{gg}(k,a)$, auto spectra only |
| `ia_f_red_central` | [[#cosmolike_interface::ia_f_red_central_cpp\|ia_f_red_central_cpp]] | [[cosmolike/halo.c#ia_f_red_central\|ia_f_red_central]] | $a$ | red-central fraction $f_\mathrm{rc}(a)$ |
| `ia_window_2h` | [[#cosmolike_interface::ia_window_2h_cpp\|ia_window_2h_cpp]]; [[#cosmolike_interface::ia_window_2h_cpp (2)\|ia_window_2h_cpp (2)]] | [[cosmolike/halo.c#ia_window_2h\|ia_window_2h]] | $k$ | $f_\mathrm{2h}(k)$ |
| `ia_p1h_dI` | [[#cosmolike_interface::ia_p1h_dI_cpp\|ia_p1h_dI_cpp]]; [[#cosmolike_interface::ia_p1h_dI_cpp (2)\|ia_p1h_dI_cpp (2)]] | [[cosmolike/halo.c#ia_p1h_dI\|ia_p1h_dI]] | $k$, $a$ | $P^\mathrm{1h}_{\delta I}(k,a)$, signed with $a_\mathrm{1h}$ |
| `ia_p1h_II` | [[#cosmolike_interface::ia_p1h_II_cpp\|ia_p1h_II_cpp]]; [[#cosmolike_interface::ia_p1h_II_cpp (2)\|ia_p1h_II_cpp (2)]] | [[cosmolike/halo.c#ia_p1h_II\|ia_p1h_II]] | $k$, $a$ | $P^\mathrm{1h}_{II}(k,a)\ge0$ |
| `growfac` | [[#cosmolike_interface::growfac_cpp\|growfac_cpp]] | [[cosmolike/cosmo3D.c#growfac\|growfac]] | none | growth factor $D(a)$, $D(1)=1$ |
| `p_lin` | [[#cosmolike_interface::p_lin_cpp\|p_lin_cpp]] | [[cosmolike/cosmo3D.c#p_lin\|p_lin]] | $k$ | $P_\mathrm{lin}(k,a)$ |
| `Pdelta` | [[#cosmolike_interface::Pdelta_cpp\|Pdelta_cpp]] | [[cosmolike/cosmo3D.c#Pdelta\|Pdelta]] | $k$ | $P_\delta(k,a)$, nonlinear unless the run mode is linear |
| `set_HOD` | [[#cosmolike_interface::set_HOD_cpp\|set_HOD_cpp]] | [[cosmolike/halo.c#set_HOD\|set_HOD]] | bin | sets the built-in HOD of lens bin `ni` |
| `set_nuisance_hod` | [[#cosmolike_interface::set_nuisance_hod_cpp\|set_nuisance_hod_cpp]] | none | bin, size, NaN | sets the HOD of lens bin `ni` |
| `set_nuisance_ia_halo` | [[#cosmolike_interface::set_nuisance_ia_halo_cpp\|set_nuisance_ia_halo_cpp]] | none | sizes, NaN, ranges | sets the halo-model IA parameters |

The array overloads take one array of $k$ at one $a$ and return an `arma::Col`, which reaches Python as a numpy array of shape $(n, 1)$ (the comment at the top suggests `np.ravel`).

**The halo model, as the comments state it.** A halo of mass $M$ is labeled by its peak height $\nu = \delta_c/\sigma(M,a)$, $\delta_c = 1.686$, with $\sigma$ the rms linear density of cold matter (CDM and baryons) in a sphere of mass $M$; the mass function is

$$\frac{dn}{d\ln M}=\frac{\bar\rho_\mathrm{cb}}{M}\,f(\nu)\,\nu\,\frac{d\ln\nu}{d\ln M}.$$

The HOD (the form of Zehavi et al. 2011, as the comment names it) gives $\langle N\mid M\rangle = f_c N_c(M) + N_s(M)$ from the six parameters `nuisance.hod[ni][0..5]` = $\{\lg M_\mathrm{min}, \sigma_{\lg M}, \lg M_1, \lg M_0, \alpha, f_c\}$ (Krause & Eifler 2017, Eqs. 22–23, write the same parts as $M_\mathrm{min}$, $\sigma_{\ln M}$, $M_1'$, $M_0$, $\alpha_\mathrm{sat}$, $f_\mathrm{c}$), and

$$n_g=\int d\ln M\,\frac{dn}{d\ln M}\langle N\mid M\rangle,\qquad b_g=\frac{1}{n_g}\int d\ln M\,\frac{dn}{d\ln M}\langle N\mid M\rangle\,b(M),$$

from $10^{\lg M_\mathrm{min}-2}$ to `limits.halo_m[RANGE_MAX]`. Each spectrum is a one-halo plus a two-halo term, $P_{XY} = \int dn\,u_Xu_Y + I_X I_Y P$; the comments of `p_gm_cpp` and `p_gg_cpp` sum it up as $P_\mathrm{gm} = b_g P_\delta + (\text{1-halo})/n_g$ and $P_\mathrm{gg} = b_g^2 P_\delta + (\text{1-halo})/n_g^2$.

**Halo-model intrinsic alignment** (the comments cite Fortuna et al. 2021, arXiv:2003.02700):

$$P^\mathrm{1h}_{\delta I}=a_\mathrm{1h}(a)\,f_\mathrm{1h}(k)\,S_{\delta I}(k,a),\qquad P^\mathrm{1h}_{II}=a_\mathrm{1h}(a)^2\,f_\mathrm{1h}(k)\,S_{II}(k,a),$$

$$a_\mathrm{1h}(a)=a_\mathrm{1h}\left(\frac{1+z}{1+z_\mathrm{pivot}}\right)^{\eta_\mathrm{1h}},\qquad f_\mathrm{1h}=1-e^{-(k/k_\mathrm{1h})^2},\qquad f_\mathrm{2h}=e^{-(k/k_\mathrm{2h})^2},$$

with $k_\mathrm{1h} = 4\ h/\mathrm{Mpc}$ and $k_\mathrm{2h} = 6\ h/\mathrm{Mpc}$. The sign convention: The $C_\ell$ code of [[cosmolike/cosmo2D.c]] subtracts the $\delta I$ spectrum, $P_{\delta I}^\mathrm{phys} = -[f_\mathrm{rc}C_1P_\delta f_\mathrm{2h} + P^\mathrm{1h}_{\delta I}]$, so radial alignment ($a_\mathrm{1h} > 0$) returns a positive `ia_p1h_dI`.

**Cache keys.** The halo tables remember the parameters they were built with through keys in `nuisance` ([[cosmolike/generic_interface.hpp#cosmolike_interface::RandomNumber|`RandomNumber`]]): `random_galaxy_bias` for the HOD tables (`ngal`, `bgal`, `p_gm`, `p_gg`), `random_ia_halo` for the IA tables, and `random_ia` for every IA consumer. The setters draw new keys only when a value changed (`fdiff`), except `set_HOD_cpp`, which always draws.

**Threading.** The array overloads loop serially; the parallelism is inside `halo.c`, in the table builds that a first call triggers. Unlike the cluster wrappers, nothing here calls a warm-up: The header says Python calls arrive one at a time, so a lazy build is serial already.

**Input checks.** Bad input stops the program (`spdlog::critical`, `exit(1)`), as the C code does: a lens bin outside `[0, redshift.clustering_nbin)`, $k \le 0$ or NaN, an empty $k$ array, and, for the IA readers, $a$ outside $(0, 1)$. The checks are those of the table's "Checks" column; $a$ is not checked elsewhere.

## Not called on the paths documented here

- `cosmolike_interface::set_HOD_cpp`: bound to Python as `set_HOD`, which only a test of the Roman project calls (see [[cosmolike/halo.c]]).

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

### cosmolike_interface::check_lens_bin

Stops the program unless $0 \le$ `ni` $<$ `redshift.clustering_nbin`: The HOD tables are indexed by bin, so a wrong bin would read unrelated memory.

### cosmolike_interface::check_wavenumber

Stops the program unless $k > 0$ (a NaN fails too): The spectra tables are read at $\ln k$.

### cosmolike_interface::check_wavenumbers

The array form: stops on an empty array or any $k_i \le 0$.

### cosmolike_interface::check_scale_factor

Stops the program unless $0 < a < 1$; used by the IA wrappers only.

### cosmolike_interface::fnu_cpp

$f(\nu)$ of Tinker et al. (2010) by default (Eqs. 8–12, Table 4, at $\Delta = 200$), its parameters' evolution frozen beyond $z = 3$; the amplitude $\alpha$ is set at every $a$ so that $\int b f\,d\nu = 1$, read from a table in $a$. `HMF_TINKER_2008` selects Tinker et al. (2008) instead (`like.halo_model[0]`).

### cosmolike_interface::conc_cpp

By default Bhattacharya et al. (2013), $c = 9.0\,\nu^{-0.29}D^{1.15}$ with $D = \sigma_\mathrm{cb}(m,a)/\sigma_\mathrm{cb}(m,1)$; `CONCENTRATION_DUFFY_2008` gives $c = 10.14\,(m/2\times10^{12})^{-0.081}a^{1.01}$ (`like.halo_model[2]`).

### cosmolike_interface::dlognudlogm_cpp

$d\ln\nu/d\ln M = -\tfrac12\,d\ln\sigma^2(M,a)/d\ln M$ at fixed $a$, read bilinearly in $(\ln M, a)$ from the FFTLog slope table; evaluated at the requested $a$ because massive neutrinos make the growth depend on mass.

### cosmolike_interface::bias_norm_cpp

$\int_{\nu(M_\mathrm{min})}^{\nu(M_\mathrm{max})} b(\nu)f(\nu)\,d\nu$ over the tabulated mass range: below 1 (0.83 at $z = 0$, 0.72 at $z = 1$ with the defaults, by the comment), because halos lighter than $M_\mathrm{min}$ hold much of the matter. The comment says $1 - $ `bias_norm` is the additive correction of Mead et al. (2020, arXiv:2005.00009, App. A) used by a halo-model matter spectrum in `future_port_unfinished/halo_pmm.c` (a folder of unfinished ports, by its name).

### cosmolike_interface::u_nfw_c_cpp

The truncated NFW profile in Fourier space, normalized to 1 at $k = 0$, with $r_\Delta = (3m/4\pi\Delta\rho_m)^{1/3}$ and $x = kr_\Delta/c$ (Krause & Eifler 2017, Eq. 12, writes the same form in Si and Ci). The argument $a$ is unused by the NFW form.

### cosmolike_interface::bgal_cpp

$b_g$ as defined above (the HOD-weighted halo bias divided by $n_g$); 0 outside the lens redshift range.

### cosmolike_interface::p_gg_cpp

The auto spectrum only: `halo.c` stops when `ni` $\ne$ `nj`, after this wrapper has checked both bins.

### cosmolike_interface::set_HOD_cpp

Draws a new `nuisance.random_galaxy_bias`, then calls `set_HOD`, which writes the Coupon et al. (2012) parameters of bin `ni`, `nuisance.gc[ni] = 1` and the resulting bias into `nuisance.gb[0][ni]` (not called on the paths documented here).

### cosmolike_interface::set_nuisance_hod_cpp

Writes the six HOD parameters into `nuisance.hod[ni]` and the galaxy concentration factor $f_g$ into `nuisance.gc[ni]` (the galaxies' concentration is $f_g$ times the halo's); stops on a size other than 6 or a NaN. The comment says $f_c = 0$ is read as 1. A new `nuisance.random_galaxy_bias` is drawn only if a value changed.

### cosmolike_interface::ia_f_red_central_cpp

$f_\mathrm{rc}(a) = \int d\ln M\,\frac{dn}{d\ln M}\,f_cN_c(M)\,f_\mathrm{red,cen}(M)/n_g(a)$, the weight of the NLA two-halo term; 0 outside the source range of $a$.

### cosmolike_interface::ia_p1h_dI_cpp

$P^\mathrm{1h}_{\delta I}$ (equations above): $\ln S_{\delta I}$ read bilinearly in $(a, \ln k)$ and continued with unit slope outside the table's $k$ range; 0 outside the source range or for $a_\mathrm{1h} = 0$.

### cosmolike_interface::ia_p1h_II_cpp

$P^\mathrm{1h}_{II}$, the E mode; the comment says the B mode of a radial alignment vanishes by symmetry.

### cosmolike_interface::set_nuisance_ia_halo_cpp

Writes `nuisance.ia_halo` ($a_\mathrm{1h}$, $\eta_\mathrm{1h}$, $z_\mathrm{pivot}$), `nuisance.ia_red` (the red fractions of centrals and satellites, sigmoids in $\log_{10}M$: centers and widths) and `nuisance.ia_hod` (the IA population's six HOD parameters). It stops on wrong sizes (3, 4, 6), a NaN, $|a_\mathrm{1h}| \ge 0.3$ (where the alignment profile saturates, by the comment), or a width $\le 0$. On any change it draws both `nuisance.random_ia_halo` and `nuisance.random_ia`.
