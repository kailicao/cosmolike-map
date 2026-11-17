## Explanation

**Purpose.** This file expands the angular structure of FAST-PT's tensor integrals: [`J_table`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_cfastpt.c#L226-L300) turns each input term $`\{\alpha, \beta, \ell_1, \ell_2, \ell\}`$ with coefficient $`A`$ into the list of terms $`\{\alpha, \beta, J_1, J_2, J_k\}`$ with coefficients $`A\,B`$, where $`B`$ is a combination of Wigner 3-$`j`$ and 6-$`j`$ symbols. Each output term is then one power-law-times-Bessel integral that the FFTLog machinery of [cfastpt/cfastpt.c](cfastpt.c.md) evaluates. The file also holds the Wigner symbols themselves.

**How it fits.**
- **Inputs:** integer tables of terms and their coefficients, hard-coded for each one-loop TATT spectrum in [cosmolike/pt_cfastpt.c](../cosmolike/pt_cfastpt.c.md).
- **Who calls it:** only [`get_FPT_IA`](../cosmolike/pt_cfastpt.c.md#get_fpt_ia), which expands eight groups of terms (TT E and B, TA $`dE_1`$, $`0E0E`$, $`0B0B`$, mixed $`A`$, $`DEE`$, $`DBB`$) and concatenates the results into a single call of the FFTLog kernel. It sizes the output arrays with [`Nmax_from_terms`](../cosmolike/pt_cfastpt.c.md#nmax_from_terms), an upper bound from the triangle ranges.
- **What it calls:** only the C math library (`lgamma`, `exp`, `tgamma`).
- **Output:** the caller's arrays `out` and `coeff_out`; the return value is the number of rows written.

**The method.** For one input term $`(\ell_1, \ell_2, \ell)`$ with coefficient $`A`$, `J_table` loops over every $`(J_1, J_2, J_k)`$ allowed by the triangle rules and writes

```math
B = \frac{(-1)^{\ell + (J_1+J_2+J_k)/2}\,(2J_1+1)(2J_2+1)(2J_k+1)}{\pi^3}
\begin{pmatrix} J_1 & \ell_2 & \ell\\ 0&0&0\end{pmatrix}
\begin{pmatrix} \ell_1 & J_2 & \ell\\ 0&0&0\end{pmatrix}
\begin{pmatrix} \ell_1 & \ell_2 & J_k\\ 0&0&0\end{pmatrix}
\begin{pmatrix} J_1 & J_2 & J_k\\ 0&0&0\end{pmatrix}
\begin{Bmatrix} J_1 & J_2 & J_k\\ \ell_1&\ell_2&\ell\end{Bmatrix},
```

keeping only nonzero terms; $`\alpha`$ and $`\beta`$ are copied unchanged. The code's comments call this coefficient `coeff_B` and do not cite a paper (question 1). The 3-$`j`$ symbols with all $`m = 0`$ vanish unless the sum of the three $`j`$ is even, so the loops step by 2 from the parity-correct start, and the range of $`J_k`$ is the intersection of its two triangle ranges.

[`wigner_3j_jjj_000`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_cfastpt.c#L47-L80) uses the closed form, with $`J = j_1+j_2+j_3`$ even and $`\Delta(a,b,c) = \sqrt{(a+b-c)!\,(a-b+c)!\,(-a+b+c)!/(a+b+c+1)!}`$:

```math
\begin{pmatrix} j_1 & j_2 & j_3\\ 0&0&0\end{pmatrix} = (-1)^{J/2}\,\Delta(j_1,j_2,j_3)\,\frac{(J/2)!}{(J/2-j_1)!\,(J/2-j_2)!\,(J/2-j_3)!}.
```

[`wigner_6j`](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_cfastpt.c#L122-L175) uses Racah's sum over $`t`$ of $`(-1)^t (t+1)!`$ divided by seven factorials, times the four triangle coefficients of the triads $`(j_1 j_2 j_3)`$, $`(j_1 j_5 j_6)`$, $`(j_4 j_2 j_6)`$, $`(j_4 j_5 j_3)`$. With the code's remapping of the variables ($`a = j_1`$, $`b = j_2`$, $`c = j_5`$, $`d = j_4`$, $`e = j_3`$, $`f = j_6`$), its four triads and its summation limits are those of this form. Both functions work with logarithms of factorials (`lgamma`) and exponentiate once per term, so they do not overflow for large $`j`$.

**Design.** The three helpers are `static inline`, private to this file; [cfastpt/utils_cfastpt.h](utils_cfastpt.h.md) declares only `J_table`. `J_table` stops the program if the expansion is empty; it does not check that the output fits the caller's arrays.

## Not called on the paths documented here

- [factorial](https://github.com/CosmoLike/cocoa-cosmolike-core/blob/3ab49b0/cfastpt/utils_cfastpt.c#L7-L18): no caller (the Wigner functions use `lgamma`).

## Questions for the experts

1. **The source of `coeff_B`.** Which paper gives this coupling coefficient (presumably the tensor extension of FAST-PT used for the TATT spectra), and in which equation? The page should cite it. **Our reading (Nov 6, 2026, from the papers and code):** FAST-PT II gives it: $`B^{J_1J_2J_k}_{\ell_1\ell_2\ell}`$ of Eq. 2.16 is exactly the code's `coeff_B`, sign and $`\pi^3`$ included (Fang et al. [2017](https://ui.adsabs.harvard.edu/abs/2017JCAP...02..030F), arXiv:1609.05978, Section 2, Eq. 2.16).
