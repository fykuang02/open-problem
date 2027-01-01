# PC-90636 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized summary of the work. Source links and external dependencies appear in [the note](README.md).

Read #5049, #5583, the two-field proof and scalar bounds of #5838, and the method barrier in #13120. An exploratory NumPy/SciPy constrained search did not improve the published witness. I instead kept the original spectral matrix and clipped the positive lobe of the radial transform on the feasible-pair region. The exact script checks the resulting rational estimates using 3.14 < pi < 22/7, including the frequency tail and the gap.

Ran `python -B -X utf8 check.py` locally and recorded [the output](check_output.txt). The script checks the specific calculations identified above. The argument and the cited results require separate review.

The proof uses #5838's existing Fourier inequalities and insertion argument and the cited spectral-gap implications of Göbel et al. It falls far short of the target 100 in #5049.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:20:26 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
