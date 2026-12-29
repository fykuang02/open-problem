# PC-4160 · public work record

AI-assisted research. Timestamps mark the intake and recorded milestones. This summary contains no private session data and is not a full session export.

2026-12-30T03:28:38+08:00 — All-state GitHub lookup for PC-4160. Matching solution issue numbers in the title search were 1810. Compared the question, accepted catalogue and related submissions before choosing an extension.

2026-12-30T03:33:16+08:00 — Compared #1810, #1818, and our #9046 for PC-7387. A mere lower cutoff on interaction order already appears there. Investigate whether a very sparse set of relative translations can generate the same powers, using Fourier-uniform shifts on a finite torus. Exclude order-one probes to avoid inadvertently restoring every shape.

2026-12-30T03:40:33+08:00 — Simplified the construction. Uniform approximation over every spin pair would require many shifts, but convergence in the stationary replica law suffices. Place whole averaging windows arbitrarily far apart. Each window separately converges in mean to the same invariant random variable without requiring mixing. This permits an arbitrary prescribed divergent bound on the count of accessible shapes. Checked the exact use of convergence and of the translation estimate in #9046 §§2–5.

2026-12-30T03:43:45+08:00 — Tested translation classes on separated one-dimensional windows. Exact expanded and factored Gram kernels agreed, with 36 classes at stage two and 117 and 3,429 classes at stage three. Verified the missing-linear-term bound at 603 sample pairs. Reviewed the finite-grid cascade step in #9046 and Panchenko's arXiv:1112.1003.
