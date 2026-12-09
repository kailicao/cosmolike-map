## Explanation

**Purpose.** Two helpers for the code that calls the kernels of `pycosmolike/kernels/` (the translation's modules and [pycosmolike/twopoint/two_point.py](../twopoint/two_point.py.md)): [rows_2d](#rows_2d), which turns the translation's row pointers into the two-dimensional arrays a kernel takes, and the number of threads of the parallel kernels ([threads](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/support/accel.py#L49-L53), [set_threads](https://github.com/kailicao/pycosmolike/blob/0e0d8311dc24bb9f7d4085033ebc98c4eddb3a12/pycosmolike/support/accel.py#L43-L46)). It is not a translation of a C file; the decorators the kernels are compiled with are in [pycosmolike/kernels/_accel.py](../kernels/_accel.py.md).

**The rule of the parallel kernels** (the module's docstring, and the package's `docs/conventions.md`, Speed): A loop over independent items (rows, pairs, blocks, multipoles) may run on several threads, but each item is computed serially, in the order of the translation's plain loop, by one thread, written only to its own entries, and no floating-point sum crosses threads, so the result is bit for bit the serial one on any number of threads. A kernel that needs work arrays splits its items into `threads()` contiguous chunks, each allocating its arrays once, rather than reading Numba's thread index, which would stop the kernel from being cached.

**The threads.** `PYCOSMOLIKE_THREADS` in the environment, read when the module is first imported, or `set_threads(n)`, which caps the number at Numba's `NUMBA_NUM_THREADS` (by default the processor count); by default 4 (`DEFAULT_THREADS`), the fastest on a 4-core laptop in the package's timings (`docs/conventions.md`).

### rows_2d

The translation keeps C's `double**` as lists of one-dimensional views, often tails of one flat buffer, as pointer arithmetic is translated. A two-dimensional array is passed as it is; a list of views evenly spaced in one buffer becomes a read-only strided view of that buffer, without a copy; anything else is copied. The values are those the plain loop reads, and nothing is written through the result.
