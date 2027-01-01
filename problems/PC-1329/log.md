# PC-1329 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized summary of the work. Source links and external dependencies appear in [the note](README.md).

Read #11165 and checked the separation condition and periodic conclusion of Klatt et al., Theorems 9 and 10. I fixed the local observation stencil first, interleaved independent lines to prevent shared blocks on it, and used equal-moment sign classes to retain entropy. I checked that the nonzero top moment survives the random sign, and that three line directions prevent a zero angular coefficient. The script checks integer cancellation identities and constructs small moment classes.

Ran `python -B -X utf8 check.py` locally and recorded [the output](check_output.txt). The script checks the specific calculations identified above. The argument and the cited results require separate review.

The metric measures defect disorder relative to a crystalline reference. This does not settle the usual amorphous MRJ criterion. Rigidity is taken from Klatt et al., Theorem 9.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:26 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
