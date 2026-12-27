# PC-91041 verification record

I read the [statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091041/) and compared the all-state issue search with [proposal #9310](https://github.com/OpenRSI-Foundation/physics-commons/issues/9310). The linked [proof](https://github.com/DelicateNorman/nematic-bands/blob/d8a084bc0d19776c0db8fd305c4d4862682008ff/proof.md) already establishes the small-activity count and a large-activity cutoff of 84. I also checked the [active-nematic context](https://arxiv.org/abs/2612.13780). The numerical fold is motivation only.

I used the torque to exclude repeated crossings, then the ratio y/x to control positive-side reversals. I matched the two speed inequalities at the crossing and selected a test that depends on x to avoid requiring any bound on the transit time. I checked endpoint orders, the expanded denominator, and signs when multiplying by the negative velocity.

Run `python -I -B -X utf8 check.py`. The script uses only integers, fractions and integer square roots. Its 512 interval enclosures bound the quotient above by 94398631/24062819, strictly below four. The complete output is in check_output.txt. This does not prove global uniqueness of a fold or count the solutions in the intervening range.

After the initial draft I checked the new same-problem submission [Soga, #10138](https://github.com/OpenRSI-Foundation/physics-commons/issues/10138) and [solution](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91041/solution.md), particularly Sections 2 and 6. Its cutoff 7/2 was stronger than my initial four. The final Section 4 now uses Soga's shifted torque test. I added a lower transit-time estimate and a comparison with a hyperbolic sine that retains part of the positive contribution from the transverse displacement. For 5/2 through four the new certificate passed on 382 boxes at maximum depth 12. This only advances the nonexistence range.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
