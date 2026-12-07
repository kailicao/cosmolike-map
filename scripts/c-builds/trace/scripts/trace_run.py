"""driver.py's run with init options overridden, for tracing the C vs the challenge.

Usage: python trace_run.py <variant | /abs/build/folder> <out.npy> [key=value ...]
keys: limber_gs, limber_gg, akima, interp, zmid, lmax, nl_boost, acc, no_cb (1: lnP_linear_cb := lnP_linear),
      camb=<npz>
"""
import os as _os
_BUILD = _os.path.normpath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # build/
_PROJECT = _os.path.dirname(_BUILD)
import json, os, sys, time
import numpy as np
T = _PROJECT + "/pycosmolike/tests"
sys.path.insert(0, T)
import driver

P = _BUILD + "/"
opt = dict(limber_gs=0, limber_gg=0, akima=0, interp=0, zmid=0, lmax=100000, nl_boost=1.0, acc=1.0, no_cb=0,
           camb=P + "camb_dc1_real_ml.npz", params=T + "/params/dc1_real_ml.json", fpt=1.0)
for a in sys.argv[3:]:
    k, v = a.split("=", 1)
    opt[k] = v if k in ("camb", "params") else float(v)
if sys.argv[1].startswith("/"):  # a build folder elsewhere (e.g. build/trace/c-tol01)
    import importlib
    sys.path.insert(0, sys.argv[1])
    ci = driver._wrap(importlib.import_module("cosmolike_roman_real_interface"))
else:
    ci = driver.load("c:" + sys.argv[1])
ds = driver.read_dataset(P + "dc1_real", "dc1.dataset")
ci.initial_setup()
ci.init_probes(possible_probes="3x2pt")
ci.init_binning(int(ds["n_theta"]), float(ds["theta_min_arcmin"]), float(ds["theta_max_arcmin"]))
ci.init_ggl_exclude(np.array((6, 0, 7, 0, 7, 1), dtype=np.int32))
ci.set_log_level_info()
ci.init_photoz_histogram_akima(enabled=int(opt["akima"]), preparation_factor=3)
ci.init_photoz_conventions(interpolation_type=int(opt["interp"]), zmid_convention=int(opt["zmid"]))
ci.init_fpt_internal_boost(internal_boost=opt["fpt"])
ci.init_nonlimber_accuracy_boost(nonlimber_boost=opt["nl_boost"])
ci.init_adopt_limber_gs(adopt_limber_gs=int(opt["limber_gs"]))
ci.init_adopt_limber_gg(adopt_limber_gg=int(opt["limber_gg"]))
ci.init_include_HOD_GX(include_HOD_GX=0)
ci.init_include_halo_IA(include_halo_IA=0)
ci.init_ntable_lmax(lmax=int(opt["lmax"]))
ci.init_accuracy_boost(accuracy_boost=opt["acc"], integration_accuracy=0)
ci.init_cosmo_runmode(is_linear=False)
ci.init_redshift_distributions_from_files(
    lens_multihisto_file=ds["nz_lens_file"], lens_ntomo=8, source_multihisto_file=ds["nz_source_file"], source_ntomo=8)
ci.init_data_real(ds["cov_file"], ds["mask_file"], ds["data_file"])
ci.init_IA(ia_model=0, ia_redshift_evolution=3, ia_code=0)
ci.init_bias(bias_model=np.array([0, 0, 0, 1, 0, 0], dtype=float))
c = dict(np.load(opt["camb"]))
if opt["no_cb"]:
    c["lnP_linear_cb"] = c["lnP_linear"]
p = json.load(open(opt["params"]))
ci.set_cosmology(omegam=float(c["omegam"]), omegab=float(c["omegab"]), omegan2=float(c["omegan2"]),
                 H0=float(c["H0"]), log10k_2D=c["log10k_2D"], z_2D=c["z_2D"], lnP_linear=c["lnP_linear"],
                 lnP_linear_cb=c["lnP_linear_cb"], lnP_nonlinear=c["lnP_nonlinear"], G=c["G"], z_G=c["z_G"],
                 z_1D=c["z_1D"], chi=c["chi"])
g = lambda name, d: np.array([p.get(f"roman_{name}{i+1}", d) for i in range(8)], dtype=float)
ci.set_nuisance_shear_calib(M=g("M", 0))
ci.set_nuisance_shear_photoz(bias=g("DZ_S", 0))
ci.set_nuisance_ia(A1=g("A1_", 0), A2=g("A2_", 0), B_TA=g("BTA_", 0))
ci.set_point_mass(PMV=g("PM", 0))
ci.set_nuisance_bias(B1=g("B1_", 1), B2=g("B2_", 0), B_MAG=g("BMAG_", 0), B3nl=g("B3NL_", 0), BK=g("BK_", 0))
ci.set_nuisance_clustering_photoz(bias=g("DZ_S", 0))
dv = np.array(ci.compute_data_vector_masked())
np.save(sys.argv[2], dv)
print("saved", sys.argv[2], opt, flush=True)
os._exit(0)
