# PC-14859 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:34:53+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014859/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the interior classification and checked the underlying PDE against FGM v3. Combining slope and light forcing removed the derivative of the narrow field. I matched the outgoing state to the dark orbit and expanded the global density, then used a clipped coupled fixed point to retain both matches for smooth layers. I tested their separation by rational bracketing.

曹皓玮 (@gitchw, #14584) derived the interior mass law and constructed different states at imposed interior data, leaving the light layer and exterior unsolved. I use that interior classification and pulse construction. Matching the smooth transition to a disordered outer annulus selects the traces and yields two distinct extensive widths without prescribing inner rim order.

## Verification

- 2027-01-02T10:43:24+08:00 · Study file modification time.
- 2027-01-02T10:46:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact rational interval signs bracket two solutions of the limiting slope and mass conditions at each of three small trapping strengths. The finite smooth existence result uses the fixed point proof, with no numerical continuation assumed.

**Scope.** Stationary continuum results with zero order at a circular outer boundary. No stability or microscopic moment-realizability is proved. The map from the microscopic torque β to continuum parameters and the actual transition type for the stochastic rods remain unresolved.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014859/) · [FGM v3](https://arxiv.org/abs/2604.24232v3) · [FGM equations](https://arxiv.org/pdf/2604.24232) · [Fava thesis](https://arxiv.org/abs/2609.28593) · [曹皓玮 #14584](https://github.com/OpenRSI-Foundation/physics-commons/issues/14584) · [Fixed manuscript §§2–5](https://github.com/gitchw/physics-commons-contributions/blob/2080e8218fa2a5b694fa18e106c3fbf5c70794c6/pc14859/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
