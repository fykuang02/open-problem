# PC-15968 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:09+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015968/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:47+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the proposed thermal switch with the constant-frequency silica spectroscopy convention. A pointwise dispersion constraint would depend on singular data. I replaced it by three cuts in squared frequency, kept a numerator that preserves the lower-frequency sign and chose bands to isolate the loss contrast. I then bounded the integrals with rational arithmetic.

No same-card submission was found. Yu and Carruzzo discuss the Yu–Freeman thermal switch and Wang et al. measure a quartic term and negative velocity dispersion. I use acoustic Kramers–Kronig dispersion to derive an explicit signed filter with zero sensitivity to losses inside the phase windows, plus inequalities for the unmeasured tail.

## Verification

- 2027-01-02T09:39:36+08:00 · Study file modification time.
- 2027-01-02T09:48:52+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Rational interval sums with outward integer square roots bound the three window masses, gap integrals and two tail denominators. They test a conditional threshold, without using unpublished phase data.

**Scope.** The thresholds are conditional on the stated window averages and loss envelopes. I do not infer them from the fit uncertainty or identify the microscopic channel, and do not equate the acoustic branch with the total heat current.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015968/) · [Yu and Carruzzo, §1.2](https://arxiv.org/pdf/2101.02787) · [Wang et al., Figs. 2–3](https://arxiv.org/pdf/2310.11832) · [Szamel and Flenner](https://arxiv.org/abs/2505.04026) · [O'Donnell, Jaynes and Miller](https://bayes.wustl.edu/etj/articles/kramers-kronig.pdf)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
