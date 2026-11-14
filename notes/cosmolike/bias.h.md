## Explanation

Declares the six galaxy-bias functions defined in [[cosmolike/bias.c]] ([[cosmolike/bias.c#gb1|`gb1`]], [[cosmolike/bias.c#gb2|`gb2`]], [[cosmolike/bias.c#gbs2|`gbs2`]], [[cosmolike/bias.c#gb3|`gb3`]], [[cosmolike/bias.c#gbmag|`gbmag`]], [[cosmolike/bias.c#gbK|`gbK`]]), each a function of $z$ and the lens bin, with C linkage.

It also defines the model codes stored in `like.galaxy_bias_model` (set by `init_bias` in [[cosmolike/generic_interface.cpp]]), one group per slot:

| Slot | Codes |
| --- | --- |
| `[0]`, $b_1$ | `B1_PER_BIN` 0, `B1_PER_BIN_EVOLV` 1, `B1_PER_BIN_PASS_EVOLV` 2, `B1_GROWTH_SCALING` 3, `B1_POWER_LAW` 4 |
| `[1]`, $b_2$ | `B2_PER_BIN` 0, `B2_FROM_B1` 1 |
| `[2]`, $b_{s^2}$ | `BS2_PER_BIN` 0, `BS2_FROM_B1` 1 |
| `[3]`, $b_3$ | `B3_PER_BIN` 0, `B3_FROM_B1` 1 |
| `[4]`, $b_\mathrm{mag}$ | `BMAG_PER_BIN` 0 |
| `[5]`, $b_K$ | `BK_PER_BIN` 0 |

What each model computes is on the page of [[cosmolike/bias.c]]. The Python side passes the codes as plain numbers, so these values are part of the interface.
