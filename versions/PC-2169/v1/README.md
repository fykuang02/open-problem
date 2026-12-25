# PC-2169 · Spin transport from inverse-square to hyperbolic exchange

**Partial result.** We prove zero spin Drude weight at every fixed positive $\kappa$, and strict power bounds on both sides of the growth of the time-averaged signed second moment. The exact KPZ exponent remains open.

In units $J=1$ let $M_2(t)=\sum_x x^2\omega(S_x^3(t)S_0^3)$ in the infinite-temperature, zero-field product trace. Take infinite volume first. For some absolute $\gamma>0$ and each fixed $0<\kappa<\infty$,
$$
 c_\kappa T^{3/5}
   \le \left(\frac1T\int_0^T M_2(t)\,dt\right)^{1/2}
   \le C_\kappa T^{1-\gamma}
     \qquad (T\ge1).
$$
The limsup of the logarithmic growth exponent of the middle quantity is at least $(3-\sqrt3)/2$. The signed moment can also probe the tails of a correlation profile. These results do not by themselves identify its central shape.

The change at $\kappa=0$ is tied to the long-distance tail of the level-one Yangian kernel. We determine the order $\kappa^{-2}$ of the first fixed fractional loss of current memory and compute the loss before this scale. At the inverse-square endpoint we also derive the entire infinite-temperature longitudinal structure factor and the transverse frequency law at any filling.

[Read the precise statements](overview.md) · [Problem, sources and comparison with prior work](sources.md) · [Dated research log](log.md)

## How to review the proofs

Each equation label is local to the linked file. The routes below share basic spin identities and the Pauli-word space in [the first section of the Drude proof](drude.md). They can otherwise be read selectively.

| Question | Proof route |
| --- | --- |
| Why does the persistent current vanish? | [Ordered spin area and the velocity measure](drude.md), including the infinite-volume convention. This proof alone settles the Drude question. |
| What forces superdiffusion of the averaged moment? | [Cutting off and time-averaging the Yangian](lower.md), especially (Y1), (Y12) and (Y14). [Sharp times, rare small values and frequency mass](sharp.md). |
| How is a strictly subballistic power proved? | [Local cubic primitive and contraction](power.md). See (P9) for the current term, (P13)–(P16) for new products and (P19)–(P22) for the iteration. A shorter independent route via [the unweighted cubic identity](triple.md) and [time averaging](upper.md) gives a weaker subballistic estimate. |
| What is uniform near the endpoint? | [Instantaneous variance](crossover.md), [uniform iteration and thresholds](uniform.md), [momentum probes and one-cut variance](profiles.md). |
| Can tiny spectral tails survive outside the main peak? | [From a gap to a few-spin test](projection.md) and [scattering waves and support](bands.md). |
| What is the quantitative change of velocity law? | [The moving spin generator](velocity.md), [its exact uniform law](law.md), [two-spin propagation](area.md), [linear loss](slope.md), [smooth onset](onset.md) and [closed form and torque spectrum](spectrum.md). The [first correction to the spin profile](profile_response.md) uses a nested limit and is independent of the fixed-parameter power estimates. |
| What happens at all momenta in the inverse-square chain? | [Finite-ring longest wave](longest.md), [moment reduction](moments.md) and [polynomial degree and the full-momentum formula](all_q.md). For a short alternative to the degree count see [the residue proof](residues.md). The [longitudinal tree calculation](filling.md) and [transverse beta law](transverse.md) allow biased product states. |

Two independent conclusions at the endpoint are worth distinguishing. The finite-size identity at the longest wavelength proves the empirical Eq. (81) of [Bulchandani and Ha](https://arxiv.org/pdf/2407.08727#page=12). At every fixed wave number $0\le q\le2\pi$ the thermodynamic connected longitudinal correlation instead has the simple expression
$$
     C^{zz}(q,t)=p(1-p)\,\operatorname{sinc}\!\left(q(2\pi-q)t/4\right)
$$
for up-spin probability $p$. The finite-size derivation and the infinite-volume limit specify the different conventions.

## Reproduction

The Commons problem uses expert review. The scripts test selected algebraic identities, finite-size spectra and constants. There is no numerical fit in the proofs. From this directory, with Python, NumPy, SciPy and SymPy available, run

```text
python algebra.py
python check_law.py
python check_longest.py
python check_moments.py --eighth
python check_transverse.py
python check_onset.py
python check_bands.py
```

Recorded environment was Python 3.14.0, NumPy 2.4.3, SciPy 1.17.1 and SymPy 1.14.0. No downloaded data, random seed, network access or GPU is needed. Floating-point roundoff can differ across libraries.

| Script | What is checked | Recorded output |
| --- | --- | --- |
| [algebra.py](algebra.py) | Nine exact rational comparisons against direct Pauli multiplication | [output](algebra_output.txt) |
| [check_law.py](check_law.py) | Rational deformation and numerical finite-ring velocity moments | [output](check_law_output.txt) |
| [check_longest.py](check_longest.py) | Direct diagonalization, twist and triangular formulas through eight sites | [output](check_longest_output.txt) |
| [check_moments.py](check_moments.py) | Longitudinal moments through order eight on rings of 2–19 sites with the flag above | [output](check_moments_output.txt) |
| [check_transverse.py](check_transverse.py) | Six transverse moments at three biases through 15 sites | [output](check_transverse_output.txt) |
| [check_onset.py](check_onset.py) | Independent ordered-pair and spectral quadratures, total torque mass and profile curvature | [output](check_onset_output.txt) |
| [check_bands.py](check_bands.py) | Residual in the two-flip equation at zero total momentum | [output](check_bands_output.txt) |

Both moment scripts work over a finite field and check consistency modulo one prime. Their finite tests do not establish the degree bounds, real-frequency positivity, infinite-volume limits or any long-time result.
