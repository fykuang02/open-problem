# PC-90218 · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary omits session details and does not include a full trajectory.

Compared the problem with #2180, the projected product, translated path and star bounds of #3652, and the cut criterion of #13122. The fixed-sector matrix was explored numerically to choose rational center and leaf coefficients constrained by the global energy combination. Those exploratory eigenvalues are not used in the proof.

Checked the factorial similarity transformation, the interpolation margin for sectors through 11, and the analytic tail starting at 24. The attached Python script constructs and verifies integer witnesses directly. Rounding square roots down to whole integers in the binomial numerator was too coarse for the path estimate, so the check uses six fractional places. Finally the adjacent binomial ratio controls varying offset widths without a numerical fit.

The bound still decays exponentially. A size-independent positive stiffness remains open. The path and projected trial estimates are cited inputs from #3652.
