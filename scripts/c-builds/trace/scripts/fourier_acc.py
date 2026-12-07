"""fourier_project.py dv with init_accuracy_boost overridden.
Usage: python fourier_acc.py <acc> <integration_accuracy> <camb.npz> <out.npy> [limber_gs limber_gg]"""
import os as _os
_BUILD = _os.path.normpath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # build/
_PROJECT = _os.path.dirname(_BUILD)
import sys
sys.path.insert(0, _PROJECT + "/pycosmolike/tests")
import fourier_project as fp
acc, ia = float(sys.argv[1]), int(sys.argv[2])
orig = fp.load
def load(which):
    ci = orig(which)
    f = ci.init_accuracy_boost
    ci.init_accuracy_boost = lambda **kw: f(accuracy_boost=acc, integration_accuracy=ia)
    return ci
fp.load = load
fp.dv_main("c:default", _PROJECT + "/pycosmolike/tests/params/dc1_fourier_ml.json",
           sys.argv[3], sys.argv[4], *(sys.argv[5:7] or [1, 1]))
