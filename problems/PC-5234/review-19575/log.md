# PC-5234 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:15+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005234/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:47+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the proposed local symmetry breaking with the screening constraint. I chose a unitary three-wave model, separated the even rate from skew transport and imposed compensation of the mean magnetic coupling. I read the temperature and conductivity scales from the figures with pdftoppm and RGB strip averages in memory, then tested the near-peak example away from its calibration point.

The issue search found no same-card submission. Chen et al. suggest local symmetry breaking. Building on the possibility of resonant skew scattering studied by Sun et al., I construct a distribution whose first moment cancels and derive a background-independent ratio for a single effective mode, with a sign test and a quantitative constraint on transferring the mechanism between compounds.

## Verification

- 2027-01-02T09:44:38+08:00 · Study file modification time.
- 2027-01-02T09:48:52+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script integrates the scattering profile, checks the rational ratio and converts the supplied plot readings to transport estimates. The figure-reading method is documented separately and requires the source PDF.

**Scope.** The example is calibrated to approximate readings of Chen et al.’s plots. The coupling distribution is assumed, the actual microscopic centers and source of their bias are unknown, and a temperature-independent parameter choice does not fit the whole range. The Eu-LSCO constraint assumes small Hall angles and a nonnegative electronic conventional contribution.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005234/) · [Chen et al., Figs. 3–4](https://arxiv.org/pdf/2310.07696) · [Barthélemy et al.](https://arxiv.org/abs/2310.19682) · [Boulanger et al.](https://arxiv.org/abs/2310.15892) · [Sun, Chen and Kivelson](https://arxiv.org/pdf/2109.12117)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19575](https://github.com/OpenRSI-Foundation/physics-commons/issues/19575). I clarified the electronic sign and re-read the plots with a reproducible strip extractor. I retain the condition $e=Y_c^{\rm el}/T\ge0$ for the signed quantity. Since $Y_c/T<0$, subtracting $e$ increases the magnitude of the phonon denominator. This **lowers** the magnitude ratio and preserves the 0.5864 ceiling. Taking $e=-0.2$ instead would give about 0.6435. The sign at this temperature is an explicit assumption. I also supply the PDF digest, pixel summaries and sensitivity to moving the readings by two or five rows. Those scenarios are not experimental error bars.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
