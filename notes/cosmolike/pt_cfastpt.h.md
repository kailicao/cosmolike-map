## Explanation

Declares the two table builders defined in [cosmolike/pt_cfastpt.c](pt_cfastpt.c.md), [`get_FPT_IA`](pt_cfastpt.c.md#get_fpt_ia) (the one-loop TATT spectra, `FPTIA.tab`) and [`get_FPT_bias`](pt_cfastpt.c.md#get_fpt_bias) (the one-loop galaxy-bias spectra, `FPTbias.tab`).

It also holds data: the table `tab_d1d3`, 800 values of $`P_{d1p3}(k)`$, the one-loop correlator of the density with the third-order bias operator, which `get_FPT_bias` interpolates into row 5 of `FPTbias.tab`. By the header's comment, it is fixed (it does not change with cosmology), in units of $`(c/H_0)^3`$ at $`a = 1`$, and the consumers scale it by $`D(a)^4`$ as they do the other rows. Its samples are uniform in $`\ln k`$ with $`k`$ in units of $`H_0/c`$: `tab_d1d3_lnkmin` $`= \ln(10^{-5}\,c/H_0) = -3.507`$ (with $`c/H_0 = 2997.92\,\mathrm{Mpc}/h`$, $`k = 10^{-5}\,h/\mathrm{Mpc}`$), steps of $`0.01\,\mathrm{dex}`$ (`tab_d1d3_dlnk` $`= 8\ln 10/800`$), so that `tab_d1d3_lnkmax` ($`10^3\,h/\mathrm{Mpc}`$) lies one step past the last sample.

## Questions for the experts

None remain: This page's questions were moved to the tests, marked as not called on the paths documented here, or dropped (Nov 6, 2026).

## Tests to run

1. **A fixed $`P_{d1p3}`$** (`tab_d1d3`). Compute $`P_{d1p3}`$ with FAST-PT at cosmologies spanning the Roman prior, and compare the galaxy spectra and the data vector with those from the table; a change of $`\chi^2`$ above 0.1 would call for recomputing it at each cosmology.
2. **Its high-$`k`$ tail** (`tab_d1d3`). Smooth the table, or set it to 0, above sample 540 ($`k \approx 2.5\thinspace h/\mathrm{Mpc}`$), and compare the galaxy spectra over the $`\ell`$ ranges used; they should change by less than 0.1%.
