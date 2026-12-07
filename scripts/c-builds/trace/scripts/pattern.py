"""Where a real-space vector differs from the challenge: per pair and theta, frac diff and chi2 contributions."""
import os as _os
_BUILD = _os.path.normpath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))  # build/
_PROJECT = _os.path.dirname(_BUILD)
import sys
import numpy as np
sys.path.insert(0, _PROJECT + "/pycosmolike/tests")
from compare import read
P = _BUILD + "/"
a = read(sys.argv[1]); b = read(P + "dc1_real/challenge1.modelvector")
mask = np.loadtxt(P + "dc1_real/dc1.mask")[:, 1] > 0
C = np.load(P + "challenge_lfs/real/cov_dc1.npy")
d = a - b
fr = np.where(np.abs(b) > 0, a / np.where(b == 0, 1, b) - 1, 0)
for name, i0, i1 in [("gammat", 1080, 1995), ("w", 1995, 2115)]:
    k = np.zeros(a.size, bool); k[i0:i1] = mask[i0:i1]
    Ck = C[np.ix_(k, k)]; x = np.linalg.solve(Ck, d[k])
    contrib = np.zeros(a.size); contrib[k] = d[k] * x
    F = fr[i0:i1].reshape(-1, 15); M = mask[i0:i1].reshape(-1, 15); Cc = contrib[i0:i1].reshape(-1, 15)
    print(name, "total", contrib.sum())
    np.set_printoptions(linewidth=250, precision=4)
    for p in range(F.shape[0]):
        print(p, "chi2 %.3f" % Cc[p].sum(), " ".join(("%+.1e" % f) if m else "    .   " for f, m in zip(F[p], M[p])))
