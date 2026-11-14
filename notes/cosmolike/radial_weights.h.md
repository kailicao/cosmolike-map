## Explanation

Declares the radial weight functions defined in [[cosmolike/radial_weights.c]]: [[cosmolike/radial_weights.c#W_kappa|`W_kappa`]], [[cosmolike/radial_weights.c#W_mag|`W_mag`]], [[cosmolike/radial_weights.c#W_gal|`W_gal`]], [[cosmolike/radial_weights.c#W_source|`W_source`]], [[cosmolike/radial_weights.c#f_rsd|`f_rsd`]], [[cosmolike/radial_weights.c#W_RSD|`W_RSD`]], [[cosmolike/radial_weights.c#W_k|`W_k`]], and [[cosmolike/radial_weights.c#W_y|`W_y`]], with C linkage for the C++ interface. `W2_kappa` is defined in the source file but not declared here. Two cluster kernels, `W_mag_cluster` and `W_cluster`, are commented out; the cluster kernels now live in the cluster files.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).
