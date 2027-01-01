# PC-2941 research summary, 2027-01-01

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Sanitized summary of the work. Source links and external dependencies appear in [the note](README.md).

Read #12309, the line construction and short direction expansion in #10039, and the literature on Brewster matching. I separated the matched optical phase through a cell from the phase response to geometrical displacement. The original spectral zero cancels the former frequency only. I bounded the residual by projection onto the iid inputs and used finite-range truncation with a second-moment product estimate to control the growing-length limit. The script checks rational sensitivity constants and compares the centered layer-pair matrix derivative to its explicit formula at 54 parameter choices. It does not test localization by simulating finite spectra.

Ran `python -B -X utf8 check.py` locally and recorded [the output](check_output.txt). The script checks the specific calculations identified above. The argument and the cited results require separate review.

I take the exact process and sensitivity estimates from #10039. This joint limit gives only an upper bound for the small-detuning infinite-length Lyapunov coefficient. A fixed-detuning infinite-length lower bound remains open.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 00:23:29 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
