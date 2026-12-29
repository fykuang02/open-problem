# Public research notes

2026-12-30T04:12:08+08:00 · Compared the [official card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010557/), the accepted catalogue and an all-state GitHub search for PC-10557. Prior A grades belong to the earlier results only.

- [#8367](https://github.com/OpenRSI-Foundation/physics-commons/issues/8367) [Challenge] PC-10557: settled[2] cites arXiv:2611.36879v1 quoting only local erasure while omitting that 3D toric codes (and 3D fTC) violate that exact condition, plus missing conditions (ii)-(iii)

2026-12-30T04:16:52+08:00 · Inspected #8367. Avoided relying on the contested erasure reading. Read #3123 Lemmas 4–6. Count the actual even components by their Euler tours and test many separated patches, allowing a fraction to fail.

2026-12-30T04:22:11+08:00 · Used joint deletion for even connected components and a four-step forbidden word. The patch argument uses only the six surfaces in P Lemma 6. Tested all edge orientations and connected even subgraphs of a unit cube.
