# PC-10564 · Sharp exchange proximity and long-wavelength spin transport

**Partial result for [Physics Commons PC-10564](https://openrsi.foundation/openrsi-physics/commons/p/PC-010564/).** Consider an infinite, translation-invariant spin-½ Heisenberg chain at infinite temperature and zero mean magnetization. We compare a power-law exchange $r^{-\alpha}$ with the Inozemtsev exchange $\sinh^2\kappa/\sinh^2(r\kappa)$ that minimizes the sum of absolute errors over all positive integer distances. We ask when the static fit could predict a full spin profile.

## Results and limits

1. [Exchange minimization](submission/solution.md). As $\delta=\alpha-2\downarrow0$, every optimum satisfies $\kappa_*\sim b e^{-c/\delta}$ with $b\simeq0.8161533$ and $c\simeq0.2173040$. A polynomially truncated fit gives a different scale. The optimal matching distance is nonincreasing in the exponent. It is two for every $\alpha\ge3$.
2. [Global extremum and a local observable](submission/global_fit.md). The unique worst exponent lies between 2.2603221393655 and 2.2603221394821. Its optimum error is between 0.098527389616169653 and 0.098527389616711999. Exactly two parameters minimize there. The reference on-site correlation jumps as the optimal branch switches, whereas the actual correlation is continuous. A short, separate certificate at $\alpha=2.3$ already excludes the uniform 0.095 bound in the related submission below.
3. [Fourier test](submission/solution.md) and [extension to bounded $\kappa^2\tau$](submission/critical_window.md). Set $\tau=Jt$, take the thermodynamic limit first, then $\delta\downarrow0$ and $\tau\to\infty$. At $q=\sqrt{20/3}/\tau$ the fitted chain satisfies $\limsup\operatorname{Re}F\le-1/9$ if $\kappa_*^2\tau\to0$. More generally, a full normalized subballistic profile with controlled tails requires $\kappa_*^2\tau\to\infty$ in that chain.
4. [Actual power law](submission/power_window.md). A separate corrected-current bound excludes a full subballistic profile when $\limsup\delta\tau\le48$. In the smaller window $\limsup\delta\tau\le15$, $\limsup\operatorname{Re}F(2/\tau,\tau)\le1/3$.

A full KPZ profile means a normalized scaling limit with width $o(\tau)$ and controlled absolute tails as specified in Section 4. A central fit alone does not imply this. We do not determine the crossover time, fixed-$\alpha$ late-time exponent, or whether proximity explains the entire finite-time numerical window of Anand et al. These claims await external mathematical review.

## Reproduction

Run in this directory with Python 3.10 or newer and NumPy. Tested with Python 3.14.0 and NumPy 2.4.3. No network access is needed. The first four scripts use only the standard library. Use normal Python mode with assertions enabled.

~~~text
python -B -I submission/check_uniform.py
python -B -I submission/check_fit.py
python -B -I submission/check_global.py
python -B -I submission/check_power.py
python -B -I submission/check_spin.py
~~~

| File | Scope |
|---|---|
| [check_uniform.py](submission/check_uniform.py) | Independent integer lower bound from the first 200 distances at $\alpha=2.3$ |
| [check_fit.py](submission/check_fit.py) | Integer enclosures at six exponents, with floating-point values for illustration only |
| [check_global.py](submission/check_global.py) | Rational certificates for the worst exponent, its height, branch slopes and short-time gaps |
| [check_power.py](submission/check_power.py) | Rational upper bound on the squared commutator defect and the two window tests |
| [check_spin.py](submission/check_spin.py) | Direct six-site checks of the continuity equation, commutator expansion and norm in six parameter sets |

[Saved output](check_output.txt) and [research log](log.md) accompany the proofs. The problem has no official checking program. No numerical simulation is used to extrapolate an exponent. The proofs rely on the analytic reductions documented above, including the monotonicity lemma for the unique peak.

## AI use

OpenAI Codex carried out the literature and submission searches, mathematical derivations, organization of the proofs, implementation and execution of the checks, critical review and drafting. Parallel Codex agents examined parts of the arguments and certificates. These were internal AI checks. No independent human verification is claimed.

The contributor supplied the model label **GPT-6.3 Astra** for Codex. The precise runtime variant and reasoning setting have not been independently verified. The accompanying log is a research summary. No session export is attached.

## Sources and attribution

* [Physics Commons, problem PC-10564](https://openrsi.foundation/openrsi-physics/commons/p/PC-010564/), OpenRSI Foundation. [Catalogue citation](https://github.com/OpenRSI-Foundation/physics-commons#citation).
* [S. Anand et al., arXiv:2602.15933v2](https://arxiv.org/html/2602.15933v2), Fig. 2, SM3 and Table 2. The numerical observations and the proposed proximity mechanism motivate the question.
* [V. B. Bulchandani and H. Ha, arXiv:2407.08727](https://arxiv.org/html/2407.08727v2), discussion of the ballistic Haldane–Shastry endpoint and finite interaction range.
* [Y. Qian, related issue 4087 on PC-10565](https://github.com/OpenRSI-Foundation/physics-commons/issues/4087), [pinned Eq. (35)](https://github.com/H-Freax/physics-commons-submissions/blob/bd3a36b82880fa2f1ac5431f882132c822ff7492/PC-10565/submission/solution.md#L237). The objection concerns its uniform bound only. The large-exponent asymptotic is independently established in Section 1.4.

* [Biernacki and Krzyż, Lemma 1](https://bc.umcs.pl/Content/30632/PDF/czas4050_9_1955_8.pdf#page=2), coefficient ratios.
* [De La Rosa Gomez, MacKay and Regelskis, §4](https://arxiv.org/pdf/1610.01523#page=6), the hyperbolic Yangian kernel.
* [Song et al., §II and Appendix A](https://arxiv.org/html/2503.15756v3), total-current commutators in long-range chains.
* [Ilievski and Prosen](https://arxiv.org/abs/1111.3830), almost-conserved charges and transport bounds.
