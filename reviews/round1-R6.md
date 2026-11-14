# Pages cosmolike/cosmo2D_wrapper.cpp to cosmolike/halo_wrapper.hpp

Round 1, Nov 5, 2026, an AI reviewer; R1 to R8 are the round's eight groups of pages, each read by one reviewer, and this file is R6; the core at 3ab49b0 and the Roman project at 0559522; each finding states a problem in this site's explanation and a proposed fix, then a line Revised: or No change. The labels Corrected, Added, and Format name changes to this site's pages, not to CosmoLike's code.

No page of this group has a suspected bug of kind (a). The one suspected (b) bug (`generic_interface.cpp`, suspected bug 1) and the one suspected (c) bug (`generic_interface.cpp`, suspected bug 2) were reread against the code and hold; suspected bug 2's description is corrected below.

## cosmolike/cosmo2D_wrapper.cpp

1. **Format (line number).** Suspected bug 1 gives line 640 for the index `(int)(l + 1e-13)`; the read is at line 639. Fix: Cite line 639. The suspected bug itself holds: A negative $\ell$ below `LMAX_NOLIMBER` indexes before the row, kind (d).

All other claims checked against the code and `callgraph.json`: the overload order behind `(2)`, the bindings in `interface.cpp` (lines 606–696), the tolerances (0.01 here, 0.002 in `w_gg_tomo`), and `C_cl_tomo`'s Limber continuation of converged bins, which fills every entry this function reads.

Revised: Suspected bug 1 cites line 639.

## cosmolike/cosmo2D_wrapper.hpp

1. **Added.** The list of includers leaves out [[cosmolike/cosmo2D_wrapper_cluster.hpp]], which includes this header too. Fix: Name it.

Revised: `cosmo2D_wrapper_cluster.hpp` added to the includers.

## cosmolike/cosmo2D_scuts_wrapper.cpp

1. **Corrected.** The Design paragraph and question 1 say that only the two $d\ln\xi/d\ln k$ functions pass $k$ unchecked. The two $d\ln w_{\kappa s}/d\ln k$ functions do too (`dlnw_ks_dlnk_tomo_cpp`, lines 297–305 and 326–342: The array overload checks only that the array is non-empty). Fix: Name all four real-space derivative functions in the Design paragraph and in question 1.
2. **Unclear.** The RF equation integrates from $-\infty$ to $+\infty$, as the comments write it, while the engines integrate over the table `Ntable.dCX_dlnk_k` and treat the response as zero outside it. Fix: Say so after the equation and point to [[cosmolike/cosmo2D_scuts.c]], question 1.

Suspected bug 1 (the messages naming another function, lines 472–477 and 1093–1098) holds; kind (d) kept.

Revised: The Design paragraph and question 1 name all four unchecked overloads; a sentence after the equation says the integrals run over the table and links `cosmo2D_scuts.c`, question 1.

## cosmolike/cosmo2D_scuts_wrapper.hpp

1. **Corrected.** "normalized by the integral over all $k$, as the source computes": The source integrates over the table's $k$ range only, the responses being zero outside it (`cosmo2D_scuts.c`, lines 171–174). Fix: Say "normalized by the full integral, which the source takes over the table's $k$ range" and link question 1 of [[cosmolike/cosmo2D_scuts.c]].

Revised: the normalization sentence corrected and linked.

## cosmolike/halo_wrapper.cpp

1. **Unclear.** Question 2 says `set_HOD_cpp` "accepts any lens bin"; it checks the bin against `redshift.clustering_nbin` (`check_lens_bin`), so it accepts any bin of the sample, while `set_HOD` holds values for bins 0–4 only. Fix: "accepts any bin below `redshift.clustering_nbin`".

The table's "Checks" column, the cache keys, the units, and the order of the checks in `set_nuisance_ia_halo_cpp` (question 3) agree with the code. The `bgal` docstring concerns `interface.cpp`; this page's description of `bgal_cpp` (number-weighted mean bias) matches `halo.c`.

Revised: question 2 reworded.

## cosmolike/halo_wrapper.hpp

1. **Added.** No includers are named. Unlike the two `cosmo2D` wrapper headers, this one is included by its own source file, [[cosmolike/halo_wrapper.cpp]], so its declarations are checked at compile time; it is also included by [[cosmolike/halo_wrapper_cluster.hpp]] and [[roman_real/interface/interface.cpp]]. Fix: Add a line naming them.

Revised: an "Includers" line added.

## cosmolike/generic_interface.hpp

No findings. Suspected bugs 1–6 and question 1 were reread against the code (lines 207–260, 565, 603, 991–993, 1038–1044, 1326) and hold as written; the point-mass formula and the order "point mass, then calibration" (lines 1135–1137) match `PointMass::get_pm`; the uses of `ScopedSerialAlgebra` are the three the page names (a fourth, in `ima::RealData::set_PMmarg`, lies inside the block comment of `generic_interface.cpp`).

No change.

## cosmolike/generic_interface.cpp

1. **Corrected.** The Explanation ("it resets every structure") and the `### initial_setup` note ("Resets every global structure") overstate it: `initial_setup` (lines 432–464) resets `redshift`, `nuisance`, `cosmology`, `tomo`, `Ntable`, `like`, and `cmb`, but not `survey`, `pdeltaparams` (only its run mode is written), `limits`, `FPTbias`, or `FPTIA`, although `structs.c` has `reset_survey_struct` and `reset_pdeltaparams_struct`. Fix: List the seven structures and name those left alone.
2. **Added.** `initial_setup` calls `reset_cosmology_struct`, which drops `cosmology.lnP`, `lnPL`, `chi`, `G` without freeing them: A second call leaks them ([[cosmolike/structs.c]], suspected bug 1). Fix: Add to the `### initial_setup` note.
3. **Added.** `init_IA_fastpt` accepts `IA_NLA_LF` (line 1719), which cannot run: Nothing sets the luminosity-function tables or the model's parameters, and the first IA evaluation stops ([[cosmolike/IA.c]], suspected bug 1). Fix: Add to the `### init_IA_fastpt` note.
4. **Added.** Both `init_baryons_contamination` overloads (lines 1290–1320) load a scenario without redrawing any key, so tables cached before the call stay in use unless the caller redraws `cosmology.random`, as `compute_baryon_pcas_Mx2pt_N` does ([[cosmolike/baryons.c]], question 1). Fix: Say so in the `###` note and under the cache-key table.
5. **Added.** `set_lens_sample_size` and `set_source_sample_size` change the bin counts without redrawing `Ntable.random`, which also leaves the static arrays of [[cosmolike/cosmo2D.c]] at their old size (suspected bug 1 there); the page links only [[cosmolike/redshift_spline.c]], suspected bug 1. Fix: Link both.
6. **Added** (R3's "Notes on other pages"). Which $k$ the growth table is sampled at: This file receives $G(z)$ and does not choose it; the Roman likelihood samples it at `growth_k`, 0.05/Mpc by default ([[roman_real/likelihood/_cosmolike_prototype_base.py]], lines 698–706, whose comment gives the reason), and `set_growth`'s comment measures against CAMB at the same $k$ (line 2713), while the developers' working notes (`SKILL.md`, lines 38–44) still speaks of $5\times10^{-4}/\mathrm{Mpc}$. Fix: State this under "The tables from Python", with the note's disagreement as a question.
7. **Corrected.** Suspected bug 2 says that with `lmin = 0` "`like.ell` silently holds zeros". With $\ln 0 = -\infty$ the step `logdl` is $+\infty$ and each center is $\exp(-\infty + \infty)$, a NaN. Fix: "holds NaN" (and a negative `lmin` gives NaN as well). Kind (c) kept: Nothing stops the run there.
8. **Added.** Suspected bug 5: Under `IA_REDSHIFT_EVOLUTION`, `set_nuisance_IA` also skips the NaN test that the binned branch makes (lines 3799–3814). Fix: Add it to suspected bug 5 and its fix.

Suspected bug 1, kind (b), reread (lines 706–738, 3895–3935): With more bins than the stored table, `table[Ntomo]` lies past the row pointers; it holds. Two other points on this page (`init_bias` writing doubles into an `int` array; $C_1\rho_\mathrm{cr} = 0.01389$) are already linked from the page (`init_bias` note; question 9).

Revised: The Explanation and the `initial_setup` note list the structures reset and those left alone, with the leak (structs.c, suspected bug 1); `init_IA_fastpt` names `IA_NLA_LF` (IA.c, suspected bug 1); a paragraph under the cache-key table and the `init_baryons_contamination` note say that loading a scenario redraws no key; `set_lens_sample_size` links `cosmo2D.c`, suspected bug 1, and `set_source_sample_size` says it redraws no key; "The tables from Python" states the growth table's $k$, with a new question 11 on `SKILL.md`; suspected bug 2 says NaN; suspected bug 5 adds the missing NaN test.

## Notes on other pages

- `cosmolike/cosmo3D.c` (R3): The growth table's sampling $k$ is settled by the code the page may cite: `roman_real/likelihood/_cosmolike_prototype_base.py`, lines 698–706, sample $G$ at `growth_k` = 0.05/Mpc by default; only `SKILL.md` (lines 38–44) still says $5\times10^{-4}/\mathrm{Mpc}$. The page can state the 0.05/Mpc and ask about the note.
- `roman_real/likelihood/_cosmolike_prototype_base.py`: The same lines are worth a sentence there, if the page does not have one.
