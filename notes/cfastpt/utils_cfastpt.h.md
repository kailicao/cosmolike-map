## Explanation

Declares [[cfastpt/utils_cfastpt.c#J_table|`J_table`]], defined in [[cfastpt/utils_cfastpt.c]]: the expansion of FAST-PT's tensor terms $\{\alpha, \beta, \ell_1, \ell_2, \ell\}$ into terms $\{\alpha, \beta, J_1, J_2, J_k\}$ with Wigner-symbol coefficients. Its only caller is [[cosmolike/pt_cfastpt.c#get_FPT_IA|`get_FPT_IA`]]; [[cfastpt/cfastpt.c]] and [[cfastpt/utils_complex_cfastpt.c]] also include the header without using `J_table`. The Wigner functions and `factorial` of that file are not declared here.
