## Explanation

Declares the intrinsic-alignment amplitudes defined in [[cosmolike/IA.c]], each in a two-bin form, which fills `res[2]`, and a one-bin form, which returns a number: [[cosmolike/IA.c#IA_A1_Z1Z2|`IA_A1_Z1Z2`]] and [[cosmolike/IA.c#IA_A1_Z1|`IA_A1_Z1`]] (the linear, NLA amplitude $C_1$), [[cosmolike/IA.c#IA_A2_Z1Z2|`IA_A2_Z1Z2`]] and [[cosmolike/IA.c#IA_A2_Z1|`IA_A2_Z1`]] (the tidal-torquing amplitude $C_2$), [[cosmolike/IA.c#IA_BTA_Z1Z2|`IA_BTA_Z1Z2`]] and [[cosmolike/IA.c#IA_BTA_Z1|`IA_BTA_Z1`]] (the density weighting $b_\mathrm{TA}$). Each takes $a$, the growth factor at $a$, and the source bin(s).

It also defines the codes of the two IA settings of [[cosmolike/structs.h]]:

| Macro | Value | Field |
| --- | --- | --- |
| `IA_MODEL_NLA`, `IA_MODEL_TATT` | 0, 1 | `nuisance.IA_MODEL`: the IA model, NLA or TATT (TATT uses the FAST-PT tables of [[cosmolike/pt_cfastpt.c]]) |
| `NO_IA`, `IA_NLA_LF`, `IA_REDSHIFT_BINNING`, `IA_REDSHIFT_EVOLUTION` | 0, 1, 2, 3 | `nuisance.IA`: the amplitudes' redshift model ([[cosmolike/IA.c]], its table) |

Both are set by [[cosmolike/generic_interface.cpp#cosmolike_interface::init_IA_fastpt|`init_IA_fastpt`]].
