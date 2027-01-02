# PC-14232 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T16:36:18+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014232/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T16:46:54+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the velocity caveat in Ayres et al. to the 40 K angular parameterization in Abdel-Jawad et al. I separated the out-rate from phase transfer, then imposed the odd-sector operator as well as the interlayer harmonic to retain the in-plane transport. Measuring the available backscattering budget gave a stronger necessary rate. I tested all six rows at equal and unequal Raman rates. Fourier collocation at 127 and 255 points verified the illustrative tilted orbit ratios.

I found no earlier solution of this card. Prestel et al. compare Raman with single-particle spectra and Ayres et al. discuss reversed scattering and anisotropic velocities. Here the velocities are held fixed. Explicit in-scattering yields a sharp compatibility test, a family of kernels with variable Raman contrast and identical transport, and a separate higher-harmonic prediction.

## Verification

- 2027-01-02T16:42:05+08:00 · Study file modification time.
- 2027-01-02T16:49:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks detailed balance, positivity, constant mode, both Raman eigenvectors, the entire odd sector, the interlayer rate and six parameter sets. Compares two angular resolutions for tilted orbits.

**Scope.** The constraints are sharp within the stated sector model, stronger than specifying finitely many transport measurements. The inverted out-rate and Raman widths at 40 K are hypotheses. There is no joint same-sample spectral fit or determination of the actual cross-compound doping dependence.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014232/) · [Hussey](https://arxiv.org/pdf/0804.2984) · [Prestel et al.](https://arxiv.org/pdf/1009.0213) · [Ayres et al.](https://arxiv.org/pdf/2012.01208) · [Abdel-Jawad et al.](https://arxiv.org/pdf/0708.2086)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
