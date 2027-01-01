# PC-91664 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Compared the benchmark numerators in #16779 with the two regimes of #17212. Grouped walks by vertical jump count and unfolded the row sequence using weak bridges. Checked both box comparisons including zero stretches and a potentially empty prefix. Integrated strict endpoint orders exactly and checked every displayed low-weight cell. This uses no numerical extrapolation of a derivative.

I rely on the span-two formula in #16779 for the evaluated lower endpoints. I do not improve its four benchmark pairs, execute the width-400 construction of #17212, or give evaluated endpoints over the whole interval.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:27 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.

## Revision of 2027-01-01

Read the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17668#issuecomment-8272508858) and rechecked the pinned proofs for #16779 and #17212. Both issues still linked the versions cited here. The half-integer reflection in my original note overlapped the two pieces already for rows (0,1,0). I replaced it by reflection through the last maximum, recorded the successive disjoint level intervals and checked inversion over all words through 13 stretches.

For comparison I constructed the memory-ten automaton from #16779 §3. Point tests suggested that the earlier pair already covered the old range. To make this rigorous I used T^18 applied to the all-ones vector and cleared the variable denominator on two compact r intervals. The resulting integer coefficient signs certify both lower and upper comparisons. As a cross-check, the full nine-step suffix graph gives the same counts by number of vertical steps through length 19. No floating-point estimate is an input to the certificate.

Averaging a perturbation of the initial endpoint as well as all subsequent endpoints made the expected extra length zero on nonzero increments and s/3 on zero increments. Jensen's inequality and the seven-stretch integral then gave a linear upper bound, allowing new evaluated cells through 17/500. The revision keeps the comparison specific to L₂ and U₁₀ and does not claim that larger automata or strips fail.

I ran `python -B -X utf8 check.py` twice on the revised materials. The two outputs matched after newline normalization on 2027-01-01 at 08:49:09 UTC. The [saved output](check_output.txt) covers the 3,400 cells and the finite comparisons. General asymptotic claims use the mathematical proof.
