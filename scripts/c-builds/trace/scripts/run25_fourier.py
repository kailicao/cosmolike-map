"""The June 2025 Fourier likelihood (cocoa_roman_fourier 407a35a) with the challenge's yaml, on the 2025
build (build25.sh fourier). Usage: python run25_fourier.py <camb.npz (2025 format)> <params.json> <out.npy>"""
import os as _os
_BUILD = _os.path.normpath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # build/
_PROJECT = _os.path.dirname(_BUILD)
import json, os, sys
import numpy as np
B = _BUILD + "/"
sys.path.insert(0, B + "trace/c25-fourier")
import cosmolike_roman_fourier_interface as ci
ds = B + "fourier/dc1_fourier/"
ci.initial_setup()
ci.init_accuracy_boost(1.0, 1.0, 0)
ci.init_probes(possible_probes="3x2pt")
ci.init_binning(15, 30, 4000, 4000)
ci.init_ggl_exclude(np.array([[7, 0], [7, 1]]).flatten())
ci.init_cosmo_runmode(is_linear=False)
ci.init_IA(ia_model=0, ia_redshift_evolution=3)
ci.init_redshift_distributions_from_files(lens_multihisto_file=ds + "challenge1.nz", lens_ntomo=8,
                                          source_multihisto_file=ds + "challenge1.nz", source_ntomo=8)
ci.init_data_fourier(ds + "cov_dc1", ds + "dc1.mask", ds + "challenge1.modelvector")
ci.init_bias(bias_model=[0, 0, 0, 1, 0])
c = np.load(sys.argv[1]); p = json.load(open(sys.argv[2]))
ci.set_cosmology(omegam=float(c["omegam"]), H0=float(c["H0"]), log10k_2D=c["log10k_2D"], z_2D=c["z_2D"],
                 lnP_linear=c["lnP_linear"], lnP_nonlinear=c["lnP_nonlinear"], G=c["G"], z_1D=c["z_1D"], chi=c["chi"])
g = lambda n: [float(p.get(f"roman_{n}{i+1}", 0.0)) for i in range(8)]
ci.set_nuisance_shear_calib(M=g("M"))
ci.set_nuisance_shear_photoz(bias=g("DZ_S"))
ci.set_nuisance_ia(A1=g("A1_"), A2=g("A2_"), B_TA=g("BTA_"))
ci.set_nuisance_bias(B1=g("B1_"), B2=g("B2_"), B_MAG=g("BMAG_"))
ci.set_nuisance_clustering_photoz(bias=g("DZ_S"))
ci.set_point_mass(PMV=g("PM"))
dv = np.array(ci.compute_data_vector_masked())
np.save(sys.argv[3], dv)
print("saved", sys.argv[3], dv.size, "chi2 (module)", ci.compute_chi2(dv), flush=True)
os._exit(0)
