## Explanation

Declares the radial weight functions defined in [cosmolike/radial_weights.c](radial_weights.c.md): [`W_kappa`](radial_weights.c.md#w_kappa), [`W_mag`](radial_weights.c.md#w_mag), [`W_gal`](radial_weights.c.md#w_gal), [`W_source`](radial_weights.c.md#w_source), [`f_rsd`](radial_weights.c.md#f_rsd), [`W_RSD`](radial_weights.c.md#w_rsd), [`W_k`](radial_weights.c.md#w_k), and [`W_y`](radial_weights.c.md#w_y), with C linkage for the C++ interface. `W2_kappa` is defined in the source file but not declared here. Two cluster kernels, `W_mag_cluster` and `W_cluster`, are commented out; the cluster kernels now live in the cluster files.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).
