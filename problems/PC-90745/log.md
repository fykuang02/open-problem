# PC-90745 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized work summary. See the [note](README.md) for sources and scope.

Read #5756, #6292 and #6875. The smooth-bump maximum estimate of #6875 gives a large threshold. Replaced it with Harnack on a charge surface, using the checkerboard sign to allow a larger exterior comparison ball. A second average on radius 3/4 reduces the self penalty in pinning. Verified the checkerboard and surface constants with rational estimates. The compactness radius is qualitative.

Ran `python -B -X utf8 check.py` locally and saved [the output](check_output.txt).

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:12 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
