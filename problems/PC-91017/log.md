# PC-91017 research record

Checked the proposal's sections on sorted states, weighted failure and endpoint correction. Looked up [the low-current expansion](https://arxiv.org/abs/1305.0376). The new estimate conditions on attempts without conditioning on successful jumps. Tests check constants and the two buffer orientations.

The project statement, status table, proposal and all-state issue search were checked. Local tests run with `python -B -I -X utf8 check.py` in the study directory. This work log summarizes the review and is not a full agent trajectory. External review is pending.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
