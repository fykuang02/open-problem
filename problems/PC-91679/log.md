# PC-91679 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T05:33:30+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17945) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T05:45:35+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

The angular pole at 3ν would spoil a global contour shift. Reading the wall formula separately allowed a smaller tail error. Testing directly with pure wall data would give incompatible traces at the corners. I used an arc lift costing logarithmic energy, rescaled the wall mismatch and tested the weak equation with the zero-arc difference. The discrete calculation checks the subtraction signs.

[Denis Titov, #18030](https://github.com/OpenRSI-Foundation/physics-commons/issues/18030) obtains the gamma value and first correction. Using its logarithmic solution and finite-sector identity, I isolate a second power and its sign through the dilation limit of the wall mismatch energy. The Mellin continuation used for the tail is only on the walls.

## Verification

- 2027-01-02T05:43:53+08:00 · Study file modification time.
- 2027-01-02T05:47:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script evaluates an analytic trial bound and checks the signed energy identity on nine finite polar networks with nonzero arc trace. No continuum coefficient is inferred from the mesh.

**Scope.** The inputs from #18030 are pending review. Fixed reentrant angles only. No uniform endpoint or time-dependent result.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17945) · [D. S. Grebenkov](https://arxiv.org/abs/2609.02665v2) · [Denis Titov, fixed proof §§2–5](https://github.com/DTitovAI/physics-commons-research/blob/3a41f37c277097bb596c3c68fc5e30059394f8af/pc-91679/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
