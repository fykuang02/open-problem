# PC-90741 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T14:33:28+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/5744) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T14:51:35+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read Ma’s finite-volume and spectral argument. Compared a block-square response with the integrated second derivative of the pressure. Checked the half-Dirichlet pressure theorem and the Lebowitz estimate. Used susceptibility doubling to get disjoint intervals without a regular variation assumption, and tested weighted summation separately.

[Yue Ma, #12871](https://github.com/OpenRSI-Foundation/physics-commons/issues/12871) gives a pointwise logarithmic bound and links subsequence saturation to critical long-range order. Using that result, a smeared block square and the finite-volume pressure variation, I obtain a sparseness theorem and smaller subsequence envelopes even without assuming continuity of the phase transition.

## Verification

- 2027-01-02T14:53:55+08:00 · Study file modification time.
- 2027-01-02T14:53:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks finite spectral mixtures, the block-size constant and partial summation for uneven example windows. No sampling of the interacting field is used.

**Scope.** These are logarithmic improvements and constraints on windows, not a proof of a larger power exponent. Isolated saturation, the exponent one and the absence of critical long-range order are unresolved here.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5744) · [Yue Ma, #12871](https://github.com/OpenRSI-Foundation/physics-commons/issues/12871) · [Fixed estimate](https://github.com/yuema137/physics-commons-tasks/blob/4902f8a7a171cb49ab9d64161a258e664d983282/results/pc-090741-mass-window/mass-window.md) · [McBryan and Rosen](https://www.math.csi.cuny.edu/~rosen/5-critical-point.pdf) · [Guerra, Rosen and Simon, Theorem VIII.2](https://www.numdam.org/item/AIHPA_1976__25_3_231_0.pdf)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
