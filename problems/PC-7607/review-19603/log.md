# PC-7607 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:02+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007607/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the finite cylinders and chose bounded-aspect tori retaining a nonintegral charge per transverse row. I used a modulus-preserving density harmonic to avoid losing powers of the Bragg weight. I checked the rank argument against the charge-index literature and restricted the cuts, currents and filters to preserve the axial momentum. I then checked the hopping estimate in the projected polarized sector and the row arithmetic for square sizes through 256.

The identifier search returned an unrelated challenge. Beyond the cylinder results of Lu et al. and Chen, Haldane and Sheng, I combine density harmonics with the determinant method of Bachmann, Bols, De Roeck and Fraas, proving the quantitative filling constraint inside each fixed transverse momentum sector even if its minimum is excited.

## Verification

- 2027-01-02T07:32:09+08:00 · Study file modification time.
- 2027-01-02T07:41:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks a 120-dimensional projected hopping Hamiltonian for each coupling, including an exact polarized eigenenergy, the harmonic oscillator-strength identity and row bound. Integer arithmetic verifies the momentum multiplicities. This does not test the large-volume gap estimate.

**Scope.** A periodic bulk Bragg peak is the order diagnostic here. I have not computed the large-torus gaps at either coupling, proved charge order, or identified a superconducting phase. A low spectrum by itself does not imply stripes.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007607/) · [Lu et al.](https://arxiv.org/abs/2304.03963) · [Chen, Haldane and Sheng](https://arxiv.org/abs/2311.15092) · [Infinite cylinders](https://arxiv.org/abs/2609.37191) · [Hastings](https://arxiv.org/abs/cond-mat/0305505) · [Bachmann et al., index](https://arxiv.org/abs/1810.07351) · [Bachmann et al., rank and determinant](https://arxiv.org/pdf/2001.06458) · [Nachtergaele, Sims and Young, Theorem 3.1](https://arxiv.org/pdf/1705.08553)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19603](https://github.com/OpenRSI-Foundation/physics-commons/issues/19603). The proof now includes the cutoff phase and linear short-time commutator bound used for the singular integral. The determinant signs are related by complex conjugation. The spectral claim is unchanged.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
