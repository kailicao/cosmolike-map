"""Turn a today's-format CAMB npz into the 2025 interface's: G on the z_2D grid (interpolated from G(z_G)).
Usage: python to2025.py <in.npz> <out.npz>"""
import sys
import numpy as np
c = dict(np.load(sys.argv[1]))
c["G"] = np.interp(c["z_2D"], c["z_G"], c["G"]); c["z_G"] = c["z_2D"]
np.savez(sys.argv[2], **c)
