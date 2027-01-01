# PC-90132 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This is a redacted summary, not a full trajectory.

The prior bound estimates hitting directly, while the source tests occupation. I reduced the probe to one entering shell, then used Chebyshev approximation with an exact zero on misses. For the converse I first placed binary choices on a planar patch and then selected exchangeable laws by canceling polynomial moments. Making both vertical detours equally long controls time-indexed moments too. The check exercises the paths and exact cancellations.

The converse does not hold the Gibbs weights fixed. I do not prove existence or the value of the angular limit or provide a numerically conditioned reconstruction.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 20:29:33 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.

## Revision following the [review of #17536](https://github.com/OpenRSI-Foundation/physics-commons/issues/17536#issuecomment-8273774357)

I checked Linial and Nisan, [*Approximate Inclusion-Exclusion* (1990)](https://doi.org/10.1007/BF02128670), [author-hosted version](https://www.cs.huji.ac.il/~nati/PAPERS/approx_incl_excl.pdf), Lemma 7 and Theorems 1 and 2. The polynomial, general-event relative estimate and obstruction are prior results. The manuscript now separates the shell reduction from the construction of equal-length walks for the two exits. I added a fixed detour after the last bit to equalize the lengths between exits as well as within each family. For a finite check I compared the full time-indexed site and directed step marginals of the uniform single-downward law and the mixture of all-downward and no-downward walks. This tests first moments only. Higher-order matching follows from the polynomial argument in the manuscript.

2027-01-01T16:46:04+08:00 · Ran and repeated `python -B -X utf8 check.py`. Both outputs matched the [saved output](check_output.txt) after newline normalization.
