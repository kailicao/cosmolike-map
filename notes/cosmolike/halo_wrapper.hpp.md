## Explanation

Declares the Python-facing wrappers of the halo model, defined in [[cosmolike/halo_wrapper.cpp]] (where a table lists them with their Python names), in the namespace `cosmolike_interface`. Its long comments are the file's documentation: the path of one Python call (`ci.p_gm` → `m.def("p_gm", …)` in the project's [[roman_real/interface/interface.cpp]] → [[cosmolike/halo_wrapper.cpp#cosmolike_interface::p_gm_cpp|`p_gm_cpp`]] → [[cosmolike/halo.c#p_gm|`p_gm`]], which builds its table on first use); the naming rule (the C name plus `_cpp`, and the C name in Python); the units, which are the code's own and not converted (unlike the scale-cut wrappers, whose $k$ is in $h/\mathrm{Mpc}$); and the threading (serial loops here, the parallelism inside `halo.c`).

**Declared**, grouped as in the header:
- peak-background-split kernels and concentration: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::hb1nu_cpp|`hb1nu_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::fnu_cpp|`fnu_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::conc_cpp|`conc_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::dlognudlogm_cpp|`dlognudlogm_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::bias_norm_cpp|`bias_norm_cpp`]];
- the halo profile: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::u_nfw_c_cpp|`u_nfw_c_cpp`]];
- HOD integrals: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ngal_cpp|`ngal_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::bgal_cpp|`bgal_cpp`]];
- halo-model spectra, scalar and array: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::p_gm_cpp|`p_gm_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::p_gg_cpp|`p_gg_cpp`]];
- inputs from [[cosmolike/cosmo3D.c]]: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::growfac_cpp|`growfac_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::p_lin_cpp|`p_lin_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::Pdelta_cpp|`Pdelta_cpp`]];
- HOD setters: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::set_HOD_cpp|`set_HOD_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::set_nuisance_hod_cpp|`set_nuisance_hod_cpp`]];
- halo-model intrinsic alignment: [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_f_red_central_cpp|`ia_f_red_central_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_window_2h_cpp|`ia_window_2h_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_p1h_dI_cpp|`ia_p1h_dI_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::ia_p1h_II_cpp|`ia_p1h_II_cpp`]], [[cosmolike/halo_wrapper.cpp#cosmolike_interface::set_nuisance_ia_halo_cpp|`set_nuisance_ia_halo_cpp`]].

**Includers:** its own source file, [[cosmolike/halo_wrapper.cpp]] (so, unlike the two `cosmo2D` wrapper headers, its declarations are checked against the definitions at compile time), [[cosmolike/halo_wrapper_cluster.hpp]], and the bindings, [[roman_real/interface/interface.cpp]].

The input checks (`check_lens_bin` and the others) are `static` in the source file and not declared here. The header names the unit tests that use these functions, `projects/roman_real/tests/data_vector/test_halo.py`.
