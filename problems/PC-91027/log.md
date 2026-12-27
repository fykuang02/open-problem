# PC-91027 research record

Read the [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169), the tetrahedral recurrence and the [antipodal exclusion](https://github.com/OpenRSI-Foundation/physics-commons/issues/10041). Checked the real relaxation against the exactly enumerated integer simplex. The trine optimization uses multiplicities and triangle closure.

The project statement, status table, proposal and all-state issue search were checked. Local tests run with `python -B -I -X utf8 check.py` in the study directory. This work log summarizes the review and is not a full agent trajectory. External review is pending.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
