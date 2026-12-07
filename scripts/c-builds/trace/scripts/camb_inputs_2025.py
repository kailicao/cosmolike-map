"""camb_inputs.py with the 2025 likelihood's grids and growth (cocoa_roman_real 8a13be5,
_cosmolike_prototype_base.py: initialize and set_cosmo_related at accuracyboost 1).
Usage: python camb_inputs_2025.py <params.json> <out.npz> [kmax] [mode]
mode: ref<m> (today's grids, z refined m times, 2025 G), k, z, z1, z2 (one grid from 2025); all (2025 grids and G), grids (2025 grids, today's G), G (today's grids, 2025 G)
"""
import os as _os
_BUILD = _os.path.normpath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # build/
_PROJECT = _os.path.dirname(_BUILD)
import json, sys
import camb
import numpy as np
sys.path.insert(0, _PROJECT + "/pycosmolike/tests")
import camb_inputs


def grids2025(ab=1.0, nz2_0=60, nk_0=500):
    """Real (June 2025): nz2_0 60, nk_0 500; Fourier (June 2025, 407a35a): 80, 600."""
    nz1, nz2, nk = int(500 + 250*ab), int(min(nz2_0 + 15*ab, 150)), int(nk_0 + 250*ab)
    z1 = np.linspace(0, 3.0, max(100, int(0.80*nz2)))
    z1 = np.concatenate((z1, np.linspace(3.0, 10.1, max(100, int(0.20*nz2)))))
    z1 = np.concatenate((z1, np.linspace(1080, 2000, 20)))
    z1[0] = 0
    z2 = np.linspace(0, 3.0, max(10, int(0.85*nz2)))
    z2 = np.concatenate((z2, np.linspace(3.01, 10, max(10, int(0.15*nz2)))))
    z2[0] = 0
    lk = np.linspace(-4.2, 2.0, nk)
    return z1, z2, lk


def main(par_file, out_file, kmax=5.0, mode="all"):
    dup = mode.endswith("_dup")  # keep 2025's repeated z = 3.0 in z_1D (for the 2025 core)
    mode = mode.removesuffix("_dup")
    p = json.load(open(par_file))
    z1, z2, lk = grids2025() if mode in ("all", "grids") else camb_inputs.grids()
    zc = None
    if mode.startswith("ref"):  # today's grids with pk_z_refinement m, CAMB on the 140-node grid; G as 2025
        import fourier_project
        z1, z2, zc, lk = fourier_project.grids(1.0, int(mode[3:]))
    if mode == "fourier":  # the June 2025 Fourier likelihood's grids and G
        z1, z2, lk = grids2025(nz2_0=80, nk_0=600)
    if mode == "k":  # today's z grids, 2025 k grid
        z1, z2, _ = camb_inputs.grids(); lk = grids2025()[2]
    if mode == "z":  # 2025 z grids, today's k grid
        z1, z2, _ = grids2025(); lk = camb_inputs.grids()[2]
    if mode == "z1":  # 2025 z_1D only
        _, z2, lk = camb_inputs.grids(); z1 = grids2025()[0]
    if mode == "z2":  # 2025 z_2D only
        z1, _, lk = camb_inputs.grids(); z2 = grids2025()[1]
    if not dup:
        z1 = np.unique(z1)  # 2025 had z = 3.0 twice; today's core requires strictly increasing
    h = p["H0"]/100.0
    mnu, tau = p.get("mnu", 0.06), p.get("tau", 0.0697186)
    ombh2 = p["omegab"]*h**2
    omch2 = (p["omegam"] - p["omegab"])*h**2 - (mnu*(3.046/3)**0.75)/94.0708
    pars = camb.set_params(H0=p["H0"], ombh2=ombh2, omch2=omch2, mnu=mnu, omk=0, tau=tau,
                           As=1e-9*p["As_1e9"], ns=p["ns"], lmax=10, kmax=kmax,
                           halofit_version="takahashi", AccuracyBoost=1.1, lens_potential_accuracy=1.0,
                           num_massive_neutrinos=1, nnu=3.046,
                           accurate_massive_neutrino_transfers=False, k_per_logint=20)
    pars.set_dark_energy(w=-1.0, wa=0.0, dark_energy_model="ppf")
    pars.set_matter_power(redshifts=z2 if zc is None else zc, kmax=kmax, silent=True)
    res = camb.get_results(pars)
    ip = lambda v, nl: res.get_matter_power_interpolator(var1=v, var2=v, nonlinear=nl, extrap_kmax=2.5e2,
                                                         hubble_units=False, k_hunit=False)
    k = 10.0**lk
    PKL = ip("delta_tot", False)
    lnPL = np.log(PKL.P(z2, k)).flatten(order="F") + np.log(h**3)
    lnPNL = np.log(ip("delta_tot", True).P(z2, k)).flatten(order="F") + np.log(h**3)
    if mode in ("all", "G", "fourier") or mode.startswith("ref"):
        zg = z2
        G = np.sqrt(PKL.P(zg, 0.0005)/PKL.P(0, 0.0005))*(1 + zg)
        G = G.ravel(); G /= G[-1]
    else:
        zg = z1[z1 <= z2[-1]]
        G = np.sqrt(PKL.P(zg, 0.05, grid=False)/PKL.P(0, 0.05))*(1 + zg)
        G /= np.sqrt(PKL.P(z2[-1], 0.05)/PKL.P(0, 0.05))*(1 + z2[-1])
    chi = res.comoving_radial_distance(z1)*h
    np.savez(out_file, omegam=p["omegam"], omegab=p["omegab"], omegan2=res.Params.omnuh2, H0=p["H0"],
             log10k_2D=lk - np.log10(h), z_2D=z2, lnP_linear=lnPL, lnP_linear_cb=lnPL,
             lnP_nonlinear=lnPNL, G=np.asarray(G).ravel(), z_G=zg, z_1D=z1, chi=chi)
    print("saved", out_file, mode, len(z1), len(z2), len(lk))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 5.0,
         sys.argv[4] if len(sys.argv) > 4 else "all")
