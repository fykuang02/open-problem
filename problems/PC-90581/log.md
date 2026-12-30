# PC-90581 research record

## 2026-12-30T03:34:29+08:00 · Scope and proof plan

Checked the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090581/), the Physics Commons accepted-results catalogue, the same-question GitHub issue [#4903](https://github.com/OpenRSI-Foundation/physics-commons/issues/4903) and its [versioned files](https://github.com/QingyunQian/OpenProblemHunter/tree/f81b32ed7c445182718fd5dddd583fe60d7f64d4/problems/PC-090581-ring-cost). The prior contribution is listed as A. This does not grade this note. The original question already has an affirmative or negative resolution claimed there.

Vary a uniform ring by a long-wavelength modulation of stationary holding times, at unchanged stationary current and edge affinity. Use a Fourier Schur complement for the slow pair and check the sign of the second variation on either side of unit coherence.

This is a dated public research summary of evidence and reproducible tests. It excludes private conversations or internal data.

## 2026-12-30T03:42:58+08:00 · Proof and test

Kept edge currents fixed and varied holding times by a first Fourier harmonic. Included the zero Fourier mode in the quadratic coefficient. Checked slow-pair separation and a Cauchy remainder with opposite-paired rational rounding. The rational inequality proves a strict violation below the stated regime only. Searched for single-cycle dissipation-coherence counterexamples and inspected abstracts including arXiv 2112.01607, 2609.34352, 2605.15884, 2608.22934 and 2612.03519. No global priority conclusion follows from these checks.

## 2026-12-31T00:32:48+08:00 · Revision of the comparison

Following the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15031#issuecomment-8224448588), read [Eqs. (5)–(6)](https://arxiv.org/pdf/2112.01607#page=2) and [Fig. 2 and discussion](https://arxiv.org/pdf/2112.01607#page=3) in Oberreiter, Seifert and Barato. Verified the normalization $\Delta S/(4\pi^2\mathcal N)=F$ and the interval $c<1$. Credited their numerical minimization and size extrapolation explicitly. The finite-ring proof and the rational witness are unchanged. Reran `python -IB -X utf8 check.py` with exact agreement with check_output.txt. Revision and checking assisted by OpenAI Codex.
