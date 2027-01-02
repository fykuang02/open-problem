# A finite-dose test of a surface mechanism for parallel-field enhancement in lead

I obtain a quantitative obstruction to explaining the first Cr increment simply by sampling the field-induced interfacial superconducting mode more strongly. The calculation allows a nonuniform transverse order parameter and reoptimization of its in-plane momentum. It is a test of a model class, subject to the film parameters and transition readings below.

## Measurements and motivating theory

I use the numerical statements of [Gardner et al., Figs. 1, 2 and 4 and surrounding text](https://web2.physics.fsu.edu/~xiong/penggroup/ParaH%20Enhancement_NPhys2011.pdf). For the same 12.36 Å film, the temperatures in K are

| condition | zero field | 8 T | change |
|---|---:|---:|---:|
| before Cr | 2.504 | 2.839 | 0.335 |
| first Cr increment | 2.466 | 2.761 | 0.295 |

The 2.761 entry is the sum of the quoted zero-field value and enhancement. The Cr-induced *losses* are therefore 38 and 78 mK. These numbers are nominal, with no assignment of experimental uncertainties. I take the GL length of about 100 Å quoted for a similar sample as a sensitivity parameter, not a measurement on this film. The thickness series is a different comparison. At 21.1 Å the absolute enhancement peaks near 5 T at 302 mK for a 3.814 K zero-field transition, whereas at 12.36 Å the enhancement still grows at 8 T.

Interfacial spin-orbit coupling can favor an in-plane phase gradient in a parallel field. See [Devizorova and Buzdin, Eqs. (9)–(12)](https://arxiv.org/pdf/2405.06619) for an undoped-film proposal and [Smidman et al.](https://arxiv.org/abs/1609.05953) for context. A surface perturbation acting only where the wavefunction piles up is a possible extension to Cr. I quantify how large that effect can be.

## One active face

Set $s=z/d\in[0,1]$, with the active face at 1. Take the quadratic eigenvalue functional at parallel field $B$ and in-plane wave vector $q$ to be
$$
 E_{B,q,\gamma}[f]=
 c\int_0^1|f'|^2ds+\int_0^1 U_{B,q}(s)|f|^2ds+
 (\sigma_{B,q}+\gamma)|f(1)|^2,\qquad
 c=(\xi/d)^2,\quad\int_0^1|f|^2ds=1.
$$
Here $U$ is a continuous bulk cost, $\sigma$ the interfacial term and $\gamma\ge0$ the Cr increment. The passive face reflects. The temperature mass is either $m(T)=(T-T_0)/T_0$ or $\log(T/T_0)$ with $T_0=2.504$ K. At onset $m(T)+\min_{q,f}E_{B,q,\gamma}=0$. Assume all non-mass coefficients independent of temperature over this range and fixed by Cr except for the displayed term. Take $U_{0,q}\ge0$ with equality at $q=0$ and $\sigma_{0,q}=0$. The minimum is assumed attained, e.g. on a physical momentum cutoff. Field-independent penetration at zero field and a field-dependent Robin attraction on one face are important assumptions.

Write $T_B$ for the clean-film onset at field $B$, $T'_B$ for the onset with the first dose, and $D_B=m(T_B)-m(T'_B)$. At zero field the ground mode is proportional to $\cos(xs)$, so
$$
 x=\sqrt{D_0/c},\qquad \gamma=cx\tan x=D_0\tan(x)/x,\quad x<\pi/2 .
$$
Suppose at one optimizing clean momentum $U_{B,q}\le U_*$, and set $a=\sqrt{(U_*+m(T_B))/c}$ for the enhancing field. Then the finite-dose bound is
$$
 \boxed{\displaystyle
 \frac{D_B}{D_0}\le\frac{\tan x}{x}\,F(a),\qquad
 F(a)=\frac{2a}{\tanh a+a\,\mathrm{sech}^2 a},\quad F(0)=1 .}
$$

Indeed the clean lowest transverse mode can be taken strictly positive and satisfies $f'(0)=0$ and $f''=(U+m(T_B))f/c$. With $g(s)=\cosh(as)$ one has $(f'g-fg')'\le0$, hence $f(s)\ge f(1)g(s)/g(1)$. Normalization gives $|f(1)|^2\le F(a)$. Using the clean optimizer as a trial vector after deposition bounds the loss by $\gamma F(a)$, including all momentum shifts and transverse relaxation. The bound on the trace itself is sharp for constant $U$ with an appropriate Robin attraction. $F$ increases strictly since $\cosh(as)/\cosh a$ decreases for each $s<1$.

For $d/\xi=0.1236$ and the log mass the observed ratio is 1.822. The bound requires $a>1.08$ and therefore $U_*>75$. The linear mass requires still more. For comparison, in a local model
$$
 U(s)=\xi^2|q+(2\pi Bd/\Phi_0)(s-1/2)\hat y|^2+U_P,\qquad \Phi_0=h/(2e).
$$
The full orbital shift across the sample in units of $1/\xi$ is only about 0.300 at 8 T. Taking $U_*\le4$ already allows substantially more than that, e.g. $|q|\xi\le1.5$ and $0\le U_P\le1$. Even at this bound:

* The log-mass model allows an 8 T dose loss below 45 mK. The linear-mass model allows below 40 mK. Both start with the observed 38 mK at zero field.
* If only the Cr coefficient becomes field dependent, $\gamma_B/\gamma_0$ must exceed 1.74 for the log mass and 1.96 for the linear one. Alternatively any extra change of the quadratic operator must have expectation in the original clean 8 T mode of at least $D_B-\gamma_0F(a)$, assuming the zero-field calibration is unchanged. With the log mass this exceeds 0.0118.
* This conclusion is not tied to the nominal length. At $\xi=50$ Å, $U_*=4$, the allowed ratio is still below 1.18 for both masses. The code also reports the length required to allow the nominal ratio at fixed $U_*$.

These conditional inequalities give tolerances against which to compare actual uncertainties. With the reference length, log mass and zero-field values held fixed, reconciling a field-independent Cr increment would require a reduction of more than 33 mK in the quoted 8 T loss.

## Two further diagnostics

**Uniform spin-flip scattering.** In the alternative additive Abrikosov–Gor'kov model using the *undosed* transition at each field as input, take
$$
 D_B=\log(T_B/T'_B)=\psi(1/2+\Gamma_B/(2\pi T'_B))-\psi(1/2).
$$
See [Leggett, Lecture 12](https://courses.physics.illinois.edu/phys598sc1/fa2008/L12.pdf) for the pair-breaking function. Since the digamma difference increases strictly and $T'_8>T'_0$, field-independent or field-reduced $\Gamma$ would imply $D_8\le D_0$. Inverting the data gives $\Gamma_8/\Gamma_0$ about 2.05. This tests additive impurity depairing in a pre-existing enhancement model. It does not presume a scalar description of a full spin-dependent collision operator.

**Field and thickness.** In the uniform thin-film truncation of Devizorova and Buzdin write the linear-mass gain as the stationary maximum of
$$
 G=A B z(1-b z^2)-z^2-KB^2
$$
on the enhancing branch, with $z=\xi q$, $A,b,K>0$ fixed for the sample. This polynomial is a low-momentum expansion and should not be maximized over all real momenta. At an interior field maximum the envelope condition gives $ABz(1-bz^2)=2KB^2$. Thus $KB^2=G+z^2>G$. For the 21.1 Å film this requires $K>0.00316$ per tesla squared. Pure uniform orbital cost $K=(2\pi\xi d/\Phi_0)^2/12$ would require $\xi>30$ nm there. For $\xi=10$ nm at that thickness the remaining cost must exceed 0.0028 per tesla squared. The same bound cannot be imposed at 8 T in the thinner film, which is still rising. In fact there the envelope gives $KB^2<G+z^2$ if the slope is positive. The calculation restricts a thickness series without fitting an unknown interfacial parameter to each enhancement.

The tests allow a field- and dose-dependent change of spin-orbit coupling, a change of the film stiffness or another microscopic process. They leave open the microscopic origin of the positive shift, the transport-to-thermodynamic mapping, and models with other interface conditions.

## Research record

[PC-3324](https://openrsi.foundation/openrsi-physics/commons/p/PC-003324/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The program inverts the dose and peak constraints, checks the trace factor by quadrature and evaluates the additive digamma model. Numerical outputs are diagnostics at nominal inputs.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
