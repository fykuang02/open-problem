# PC-2318 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized work summary. See the [note](README.md) for sources and scope.

Read the profile bound of #5790 and the independent-ball and correlated-dimer constructions of #14661. A direct Taylor bound on every pair leaves long-range terms. I used a finite-range Gaussian covariance and an invertible radial compression to preserve independence at large distances. Checked the trace inequality, Fourier normalization and an exact finite shell sum with an upper bound for pi.

Ran `python -B -X utf8 check.py` locally and saved [the output](check_output.txt).

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:11 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
