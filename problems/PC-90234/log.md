# PC-90234 · Research summary

2026-12-31, China Standard Time. AI-assisted work summary. The full session trajectory is not included.

16:43–16:50. Compared #2518 and #3945. Tested a floating approximation of the minimax frequency bound. Both endpoint constraints appeared active. Solving those equalities left one parameter, which was rationalized and verified by a quadratic sign check. Refined the central ratio cells and used nested radicals for a separate integer implementation. The calculation inherits the analytic reduction in #3945 and does not audit that reduction independently.

Run `python -B check.py` in this folder. See [the output](check_output.txt). The analytical argument requires separate review.

### 31 December 2026, UTC+8, evening update

Compared the public issue and decision history with the archived draft. The original targeted computation is unchanged. Reproduction command in this directory is `python -B -X utf8 check.py`. This is a summary only.
