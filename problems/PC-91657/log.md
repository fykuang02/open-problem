# PC-91657 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This is a redacted summary, not a full trajectory.

Checked the memory problem against the Lu preprint and the counting theorem in PC-15458. Considered renewal penalties before switching to local surgery. A turn can be taken from an ordinary long walk after paying for three pieces. The main counting issue was recovering many replacement locations without paying the full subset count. A new search starting after each detected connector solves that issue. The program tests the local geometry and decoding interval.

The lower bound does not decide the requested power-saving upper bound. I use the counting theorem and Lu’s conditional implication as stated, without re-proving them.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 20:23:53 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
