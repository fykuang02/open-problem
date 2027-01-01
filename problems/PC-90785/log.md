# PC-90785 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Redacted summary only. This is not a full session transcript.

Compared the card's numerical Ritz values with the dynamical results in #6887 and #13111. Derived a Gaussian collision moment formula for lower trials and a coefficientwise sufficient inequality for a positive upper trial. Floating-point generalized eigenvalue and linear-program searches supplied candidate vectors only. The attached standard-library program verifies the rounded integer coefficients with exact rational arithmetic, including the infinite tail by polynomial differences. It does not simulate the hard-disk flow or verify any Lyapunov exponent.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:21:43 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
