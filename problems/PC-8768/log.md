# PC-8768 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted research summary is not a full trajectory.

Checked #10442, its review and the uniform capped run estimate for PC-8766. Tested the downward replacement separately from the saturated top-atom case, where a tie must be broken by shielding a straight segment and using two discounted anchors. Counted all changed window tolls, including raised edges in the shield. The finite check enumerates weighted words and alternative walks between anchors on a strip. For bounded laws the separate shielded bypass forces a unit plaquette turn. Enumerated the four distinct routes and checked road length and edge count for nine sample spans. Compared the turn-count argument with Jacquet's discussion of Nakajima. For unbounded support I used a single costly edge and a controlled exterior perimeter to force a turn via two portals.

I separated high endpoint costs from the passage time of an interior segment. The added planar detour argument uses weak convergence along fixed integer rays and a finite-range animal estimate. The script does not check this probabilistic step.

Uses the probabilistic run and cap estimates of #16108. Does not reprove facet exclusion or obtain curvature.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 22:20:33 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
