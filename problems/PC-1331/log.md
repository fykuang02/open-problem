# PC-1331 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized summary of the work. Source links and external dependencies appear in [the note](README.md).

Read #11250 §6 and isolated the hypothesis on the uncontrolled tail. I applied a trace inequality to reciprocal-space phase vectors, used the exact orthogonality in small sets to bound spectral mass on compact sets, and passed to limits of measures. Exploratory polynomial and radial tests suggested the two weights reported here. The script independently evaluates the triangle integrals with rational arithmetic and verifies both thresholds.

Ran `python -B -X utf8 check.py` locally and recorded [the output](check_output.txt). The script checks the specific calculations identified above. The argument and the cited results require separate review.

Necessary bounds only. Neither a unique canonical limit nor a full measured structure-factor curve is derived.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:26 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
