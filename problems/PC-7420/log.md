# PC-7420 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:27:49+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007420/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:46+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the measured crossover and force balance in Amiri et al. with the single-defect and spectral literature. Projected a marked tensor patch onto the transverse component and kept pair phases. A common orientation randomization preserved a signed pair term at fixed number and positions. I tested its Bessel order and sign by direct angular integration, then separated residual and elastic contributions.

Amiri et al. report the mixed regime and flow changes, Rønning et al. solve single integer defect flows, and Pearce et al. study energy transfer in active nematics. I derive a projected mixed-charge interference term and a matched comparison with identical one-defect and position statistics but opposite pair contrast. No earlier same-question submission was located.

## Verification

- 2027-01-02T11:34:49+08:00 · Study file modification time.
- 2027-01-02T11:40:55+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks mode transforms by angular quadrature, all ordered charge combinations and both mixed signs, a matched phase flip, the band coefficient, the leading part of the vorticity cusp integral and a synthetic cross-power split.

**Scope.** Equal-time conditional theory with a specified defect reference field. The finite-band residual criterion needs measured fields. No simulation fit, proof that a given turbulent steady state meets the residual hypotheses, prediction of the full correlation length or dynamical separation of elastic feedback.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007420/) · [Amiri et al.](https://arxiv.org/pdf/2106.03144) · [Rønning et al.](https://arxiv.org/pdf/2303.07063) · [Pearce et al.](https://arxiv.org/pdf/2411.18214) · [Bray](https://arxiv.org/abs/cond-mat/9501089) · [Giomi](https://arxiv.org/abs/1409.1555)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
