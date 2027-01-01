# PC-1327 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized work summary. See the [note](README.md) for sources and scope.

Compared the Bloch and quartic arguments of #9723. Counting more equations than variables does not exclude degenerate quartics. Tested a lower rank estimate by sorted reciprocal grid boxes. Keeping only strictly sorted boxes discarded too much volume, so I counted the full orbits with multiplicities. Used the resulting margin for missing sites, and checked the normalization of the independent double-site trial measure and the common periodic boxes.

Ran `python -B -X utf8 check.py` locally and saved [the output](check_output.txt).

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:12 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
