## Explanation

Holds one inline template, [`notebook_input_cov`](#cosmolike_interfacenotebook_input_cov), which every notebook binding of the covariance uses to copy a NumPy argument into an owning Armadillo container before it calls a `*_cpp` wrapper: [cosmolike/covariances/generic_interface_cov.cpp](generic_interface_cov.cpp.md), [cosmolike/covariances/generic_interface_cluster_cov.cpp](generic_interface_cluster_cov.cpp.md), and [cosmolike/covariances/python_components_cov.cpp](python_components_cov.cpp.md). The production bindings ([cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md) and the files it registers) do not use it: They borrow C-contiguous NumPy arrays instead. Invalid input ends the process through `spdlog::critical` and `exit(1)`, like the data-vector layer; no C++ exception is thrown.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Bugs, by priority

The comment of `notebook_input_cov` that describes an exception is gathered, with the others in the covariance bindings, in one entry on [cosmolike/covariances/production_interface_cov.cpp](production_interface_cov.cpp.md) (suspected bug 1).

### cosmolike_interface::notebook_input_cov

`notebook_input_cov<Array>(input, rank)`: checks that `input.ndim` equals `rank` (1 for `arma::Col`, 2 for `arma::Mat`, 3 for `arma::Cube`), makes a private Fortran-ordered copy with the container's element type (`astype(dtype, order="F", copy=True)`: float64 or int32), reads it through the buffer protocol, and copies its elements with `std::copy_n` into a new Armadillo object of the same shape. Fortran order is Armadillo's own (entry $`(i,j)`$ at offset $`i + n_\mathrm{rows}\,j`$), so every axis keeps its meaning. The caller's array is never written or aliased, whether it is C-ordered, a strided view, or read-only. The comment explains why CARMA's input caster is not used: It can rearrange user arrays or keep a pointer into a temporary, and it applies Armadillo's in-object storage limit of matrices (16 elements) to cubes (64), which would give a cube of 17 to 64 elements inconsistent ownership. The cost is one extra copy per argument.
