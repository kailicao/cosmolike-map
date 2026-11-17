## Explanation

Declares the six galaxy-bias functions defined in [cosmolike/bias.c](bias.c.md) ([`gb1`](bias.c.md#gb1), [`gb2`](bias.c.md#gb2), [`gbs2`](bias.c.md#gbs2), [`gb3`](bias.c.md#gb3), [`gbmag`](bias.c.md#gbmag), [`gbK`](bias.c.md#gbk)), each a function of $`z`$ and the lens bin, with C linkage.

It also defines the model codes stored in `like.galaxy_bias_model` (set by `init_bias` in [cosmolike/generic_interface.cpp](generic_interface.cpp.md)), one group per slot:

| Slot | Codes |
| --- | --- |
| `[0]`, $`b_1`$ | `B1_PER_BIN` 0, `B1_PER_BIN_EVOLV` 1, `B1_PER_BIN_PASS_EVOLV` 2, `B1_GROWTH_SCALING` 3, `B1_POWER_LAW` 4 |
| `[1]`, $`b_2`$ | `B2_PER_BIN` 0, `B2_FROM_B1` 1 |
| `[2]`, $`b_{s^2}`$ | `BS2_PER_BIN` 0, `BS2_FROM_B1` 1 |
| `[3]`, $`b_3`$ | `B3_PER_BIN` 0, `B3_FROM_B1` 1 |
| `[4]`, $`b_\mathrm{mag}`$ | `BMAG_PER_BIN` 0 |
| `[5]`, $`b_K`$ | `BK_PER_BIN` 0 |

What each model computes is on the page of [cosmolike/bias.c](bias.c.md). The Python side passes the codes as plain numbers, so these values are part of the interface.
