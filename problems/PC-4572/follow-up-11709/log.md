# PC-4572 · Record of the sensitivity calculation

On 29 December 2026, Feng-Yuan Kuang used OpenAI GPT-6 via Codex to check the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11709#issuecomment-8171889369) against the archived Python routines. The reviewer supplied the negative parameter and the reversed-target test. The extension here adds reflections of all nonzero parameter values and retains the zero-parameter controls.

The run used four full sector diagonalizations, three quadratures for each and each of the old local neighborhoods. The first branch seed sometimes failed the moment check, so the script falls back to the reversed angle seed and prints the affected paths. All completed runs conserve the integrated probability to the asserted tolerance. [Output](widened_output.txt) includes the countercheck and controls that leave no factor-five excess for the orbit. This is a summary of the calculation, with no claim of a complete session transcript.
