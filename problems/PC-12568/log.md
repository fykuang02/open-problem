# PC-12568 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized summary of the work. Source links and external dependencies appear in [the note](README.md).

Compared the spectral obstructions in #2799 and challenge #8283 with the local density argument of #10790. A finite integer search with SciPy milp located the seven nominal positions by bounding sliding counts in the superposition with a shifted copy. I then introduced two local motifs and continuous renewal spacings, bounded the endpoint slack analytically and compared sparse and dense support patterns. The final integer script verifies the nominal gaps and finite span comparisons independently of the search.

Ran `python -B -X utf8 check.py` locally and recorded [the output](check_output.txt). The script checks the specific calculations identified above. The argument and the cited results require separate review.

I use the conditional-density convention of #10790. I do not obtain its globally positive g or cover all definitions via finite-volume limits.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:26 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
