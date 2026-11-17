## Explanation

Declares [`limber_cluster_cov`](spectra_cluster_cov.c.md#limber_cluster_cov), defined in [cosmolike/covariances/spectra_cluster_cov.c](spectra_cluster_cov.c.md), with C linkage: the Limber projection of every cluster–galaxy, cluster–source, and cluster–cluster spectrum from supplied tables, each parameter commented with its shape and units (one length unit $`L`$; windows in $`L^{-1}`$, power and profiles in $`L^3`$). The trailing comment fixes the output row order: the (cluster, base) pairs cluster-major, then the cluster upper triangle, with no catalog noise. No inline code.
