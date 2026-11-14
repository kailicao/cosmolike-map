# Pages cosmolike/cosmo2D_cluster.c to cosmolike/structs_cluster.h

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R5; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

## cosmolike/cosmo2D_cluster.c

Checked against the code: the three Limber engines (`C_cs_tomo_limber_work` lines 1273–1477, `C_cc_tomo_limber_work`, `C_cg_tomo_limber_work`), `cluster_leg_at_nodes`, the node panels, the keys, the quadrature ladder, the spin-0 and spin-2 kernels (lines 2313–2343), the non-Limber comment and pivot, the counts and their keys. The equations of $C_{cs}$, $C_{cc}$, $C_{cg}$, $N^i_\alpha$, and the kernels match the code (factors, signs, the Limber measure $w_p\,(d\chi/da)/f_K^2$). The pattern of tables resized only on `Ntable.random` does not apply here: `limber_table_cluster_update` (line 891) and `real_space_cluster_update` (line 3104) also reallocate on the row count, as the page says. Questions 1–7 are real (pivot on `nz_cluster(z, ni, 0)`, line 2451; the ladder at lines 205–217; no caller of the scalar readers outside the header).

1. **Unclear (notation).** "$W_c$ … plays the role of Krause & Eifler's $q_{\delta_{\lambda_\alpha}}$, Eq. 6": Their $q$ is the volume element $dV/d\chi\,d\Omega$ cut to the bin, while `W_cluster` is $n_c(z)\,H/H_0$, normalized to 1 over $\chi$ (radial_weights_cluster.c, its comment). Fix: Say it is the normalized counterpart of that kernel, the abundance entering through $n_c$ and $b_\alpha$.
2. **Corrected (line number).** The page repeats the developers' working notes' "line 445" for the growth factor's use; `growfac(a)` is now at line 450 (`fill_cosmo_nodes_panel`). Fix: Name the function rather than the line, and say the note's line numbers predate the file's current version.

Revised: both fixed.

## cosmolike/cosmo2D_wrapper_cluster.cpp

Checked: the table against the functions and their engines; question 1 is real (the comments at lines 212, 510, and 560 still say `limber = 0` aborts); the five-bin requirement is in the comment (lines 435–437).

1. **Format.** "No module on this site binds these functions" is not linked to the question that asks it once (the pilot's convention). Fix: Link [[cosmolike/generic_interface_cluster.hpp]], question 1.
2. **Added (cross-file).** Question 1 has a twin in the interface's header comment (`generic_interface_cluster.hpp`, lines 258–261). Fix: Link [[cosmolike/generic_interface_cluster.cpp]], question 2.
3. **Corrected (question 2 not real).** The page asked whether the cc scalar should check its cluster bin against `cluster.cc_npowerspectra`, since a bin above it "returns 0 without a message". The pair maps set `cluster.cc_npowerspectra = nbin_cluster` (redshift_spline_cluster.c line 1102), and `C_cc_tomo_limber_cubes` builds them first (`warmup_cluster_state`, line 781), so the scalar's check against `zdist_nbin` (line 864) is the same check and the case cannot arise. Fix: Remove the question.

Revised: all three fixed (question 2 removed).

## cosmolike/cosmo2D_cluster.h

Checked: the three groups of declarations, and the question (the counts comment, lines 83–86, gives only the constant `survey.area`; `cluster_counts_fill` uses the area table when `cluster.area_nz` > 0). No findings.

No change.

## cosmolike/cosmo2D_wrapper_cluster.hpp

1. **Format.** The unbound module is mentioned without the link to the question that asks it. Fix: Link [[cosmolike/generic_interface_cluster.hpp]], question 1.

Revised: link added.

## cosmolike/generic_interface_cluster.cpp

Checked: the block table and sizes (lines 960–985), the probe table (lines 177–186), the Y transform (lines 1003–1097: $S$, the one-sided and central stencils, $T = 2S + SD$, the sign of $Y = \int[2\Delta\Sigma + d\Delta\Sigma/d\ln R]$, which follows from $d\bar\Sigma/d\ln R = -2\Delta\Sigma$), the selection factor (lines 1100–1157, $R$ in $\mathrm{Mpc}/h$ through `cosmology.coverH0`), and the setters' cache keys (`set_cluster_zdist` lines 595–674, `set_nuisance_cluster_selection`, `init_cluster_pairs`). The equations and the key rules match the code.

1. **Corrected (question 2 and the note on `init_cluster_adopt_limber`).** The page says a non-Limber switch "is accepted here but aborts later" and asks whether the setter should refuse 0 "until the non-Limber path exists". The path exists: `w_cc_tomo` and `w_cg_tomo` take the flag (cosmo2D_cluster.c lines 3272–3360), with FFTLog and the FKEM split below `LMAX_NOLIMBER`, and the fillers pass the switches (lines 1266, 1318). Only the header's comment (generic_interface_cluster.hpp, lines 258–261) differs from the code. Fix: Turn question 2 into a question on that comment, linked to the wrapper's twin, and correct the note.

Revised: question 2 and the note rewritten.

## cosmolike/generic_interface_cluster.hpp

Checked: the included headers (lines 15–22), the block indices and `count` (lines 84–91), `cluster_nmor_lognormal` and `cluster_nselection` (lines 95–96), and the question (only `cocoa_nz_testing.py` line 157 calls `compute_data_vector_cluster_masked`; no pybind11 module in the checkouts). The comment of `init_cluster_adopt_limber` (lines 258–261) is asked on the source file's page (its question 2). No findings.

No change.

## cosmolike/halo_cluster.c

Checked: the MOR helpers and the bin probability (lines 215–320; the Poisson term $e^{-\mu}(1-e^{-\mu})$ only for $\mu > 0$, the erfc branches), the Tinker parameters (lines 381–405), the mass-table fill (lines 1417–1750: $\nu = \delta_c/\sqrt{\sigma^2(M,a)}$, $dn$ with $\rho_\mathrm{hmf}$, the Y1 factor $b_{s0}(M/M_\mathrm{piv})^{b_{s1}}((1+z)/1.45)^{b_{s2}}$, $W_q = dn\,P\,(M/\bar\rho_\mathrm{m})/(m(c)\,n)$, the density floor), the NFW kernel (lines 546–630), the keys (lines 1313–1340), the node ladder (lines 1349–1380), `cluster_warmup` (lines 2670–2697), and the callers against `callgraph.json`. The equations match the code. On the developers' note citing `AR_GROWTH`: The file has no `AR_GROWTH` and calls `sigma2(m, a)` (line 1651); question 1 asks it.

1. **Added (source).** The NFW transform is attributed to Krause & Eifler (2017, Eq. 12) only; the code's comment cites astro-ph/0206508, Eq. 81, and Abramowitz & Stegun 5.2.6–5.2.7 for $f$, $g$. Fix: Name the comment's references beside the notation.

Revised: references added.

## cosmolike/halo_cluster.h

1. **Unclear (notation).** In the equations of `bcl_richness` and `pcm_1h_richness` the bin probability is written $P(\alpha\mid M)$, while the first item and the source file write $P(\alpha\mid M,z)$ (the MOR depends on $z$ through $B_\lambda$). Fix: Write $P(\alpha\mid M,z)$ throughout.

Revised: both equations corrected.

## cosmolike/halo_wrapper_cluster.cpp

Checked: the table against the functions; the warm-up calls (none in `prob_richness_bin_given_m_cpp` and `phi_cluster_cpp`); the input checks (`check_wavenumber` only in `pcm_1h_richness_cpp (2)`, line 485; `check_scale_factor` only in the two radial-weight array overloads, lines 786 and 863), which makes the question real; the README's "halo profiles" (`cosmolike/README.md`, line 333). No findings.

No change.

## cosmolike/halo_wrapper_cluster.hpp

Checked against the header's comments (units, the trace, the warm-up rule). No findings.

No change.

## cosmolike/radial_weights_cluster.c

Read whole (103 lines). The two weights, their prefactors in $c/H_0$ units, the checks, and the callers (`callgraph.json`: cosmo2D_cluster.c and halo_wrapper_cluster.cpp) match the page. No findings.

No change.

## cosmolike/radial_weights_cluster.h

No findings.

No change.

## cosmolike/redshift_spline_cluster.c

Checked: the three caches and their keys (lines 209, 287–294, 497–500, 622–690, 1034–1038), the $n(z)$ fill and normalization, the running sums $P$, $Q$, and $g = P - \chi Q$ with the partial cell (lines 700–866), `g_cluster`'s range check (line 946), the pair maps (lines 1032–1106), and the comment behind question 2 (structs_cluster.h lines 151–153). The equations match the code.

1. **Corrected (small).** "this file is their only writer" of the three pair counts: `reset_cluster_struct` (structs_cluster.c lines 63–65) also sets them, to 0. Fix: Name the reset, and add that `cluster.cc_npowerspectra` is always `cluster.zdist_nbin` (line 1102), which settles the old question 2 of `cosmo2D_wrapper_cluster.cpp`.

Revised: both added.

## cosmolike/redshift_spline_cluster.h

No findings.

No change.

## cosmolike/structs_cluster.c

Read whole (81 lines): the defaults, the keys set to 0 (lines 24–29), the two `free` calls; `reset_cluster` (generic_interface_cluster.cpp lines 153–162) redraws five keys, not `random_area`. No findings.

No change.

## cosmolike/structs_cluster.h

Checked: the constants, the fields and their setters, the comments quoted (lines 59, 134, 151–153), and both questions (`cluster_selection_pivot_1pz` at generic_interface_cluster.cpp line 52, used at line 1149).

1. **Added (equation).** The table gives the Y6 selection factor as $b_{s1}+b_{s2}\exp(-\theta\chi(\bar z)/r_0)$, without the redshift factor $((1+\bar z)/1.45)^{s_3}$ that `compute_cluster_selection_factor` applies (and that question 2 is about). Fix: Write the whole factor, with $f_K$ as the code has it, and link the interface.

Revised: equation completed.
