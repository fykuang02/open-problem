# Three phase windows can exclude a weak acoustic tail above the putative cutoff

**PC-15968, conditional result.** A sharp switch in a *thermal transport fit* need not be a sharp switch in the coherent longitudinal acoustic loss. Here is a quantitative test using phase data, with a finite-window bound that is insensitive to all nonnegative loss at lower frequencies. The test is calibrated in scale to the silica experiment. Its inequalities on band averages and on gaps between bands are explicit proposed tests, not inferred experimental facts.

## Scope and scales

[Yu and Carruzzo, §1.2](https://arxiv.org/pdf/2101.02787) discuss the Yu–Freeman switch in interpreting the plateau and the renewed rise. [Wang et al., Figs. 2–3](https://arxiv.org/pdf/2310.11832) find decreasing constant-frequency phase speed in vitreous silica above about 0.5 THz. They fit an additional power attenuation $A f^4$ with $A=0.33\pm0.02$ in units of inverse nm and ordinary THz, on top of relaxation and anharmonic terms. The fit error does not bound all pointwise residuals. I use their constant-frequency convention throughout. [Szamel and Flenner](https://arxiv.org/abs/2505.04026) review microscopic mechanisms. The following is a restriction on their combined acoustic output, independent of a decomposition into mechanisms.

Frequencies are in THz, lengths in nm, slowness in ps/nm. Let $s(f)$ be the real phase slowness and $\alpha(f)$ the **power** attenuation per unit length. Assume a single effective acoustic wave number $k=2\pi f s+i\alpha/2$ with a passive dispersion representation
$$
 2\pi^2(s(f)-s_\infty)=\mathrm{PV}\int_0^\infty\frac{\alpha(t)}{t^2-f^2}\,dt,\qquad \alpha\ge0. \tag{1}
$$
This is the acoustic Kramers–Kronig relation (see [O'Donnell, Jaynes and Miller](https://bayes.wustl.edu/etj/articles/kramers-kronig.pdf)). The factor follows from the positive-frequency dispersion formula for $k/(2\pi f)$ with imaginary part $\alpha/(4\pi f)$. Assume finite $\int \alpha(t)dt/(1+t^2)$ and locally Hölder continuous loss near the three phase windows. Local continuity below a proposed cutoff is sufficient. Equation (1) is an assumption about a branch extending beyond the windows. Severe mode mixing, a different spatial dispersion law, or use of constant-momentum linewidths in its place can invalidate it.

## A sign filter in squared frequency

Choose three disjoint ordered intervals $I_i=[l_i,h_i]$ of **squared** frequency, $0<l_1<h_1<l_2<h_2<l_3<h_3<B^2$. Define
$$
 P(X)=\prod_i(X-l_i)(X-h_i),\qquad
 w_i(x)=\frac{x}{\pi\sqrt{|P(x)|}}\quad(x\in I_i).
$$
Write $c_i=\int_{I_i} w_i(x)\,dx$, $\bar s_i=c_i^{-1}\int_{I_i}w_i(x)s(\sqrt x)\,dx$. Then $c_2=c_1+c_3$ and
$$
 D=2\pi^2[c_3(\bar s_3-\bar s_2)-c_1(\bar s_2-\bar s_1)]
   =\int_0^\infty \alpha(t)K(t^2)\,dt .
$$
Inside the windows $K=0$ almost everywhere. On the gaps $K(X)=(X)/\sqrt{P(X)}$ with signs given by the following rule. From left to right the multipliers on this last expression are **minus, plus, minus, plus**. Thus all frequencies below $\sqrt{l_1}$ contribute nonpositively. In particular, they cannot compensate for a missing positive high-frequency tail.

To verify the identity, let $F(z)=z/\prod_i \sqrt{(z-l_i)(z-h_i)}$ with each square root asymptotic to $z$ at infinity. Its jumps across the three cuts give the Cauchy transform of $w_1,-w_2,w_3$ in the $1/(z-x)$ convention. Indeed, on the upper lip of any cut its own square root is positive imaginary and each factor for a higher interval is negative real. Integrating around the cuts gives the representation since the endpoint singularities are integrable and $F=O(z^{-2})$. The missing $1/z$ coefficient gives the identity for the masses. Now $K=\Re F(X+i0)$. Pair this Cauchy transform with (1), for example by first replacing the real principal-value kernel by $\Re(t^2-x+i\epsilon)^{-1}$. The assumed regularity gives convergence on the phase windows, and the explicit $F$ gives an integrable inverse-square-root bound near the six endpoints on the loss side.

## A lower bound and a test of a quadratic residual

On gap $G_1=(\sqrt{h_1},\sqrt{l_2})$ and gap $G_3=(\sqrt{h_3},B)$ take upper envelopes $U(t)$ for $\alpha(t)$. On $G_2=(\sqrt{h_2},\sqrt{l_3})$ take a lower envelope $L(t)$. Nonnegativity is sufficient elsewhere. Define
$$
 N=D+\int_{G_2}|K(t^2)| L(t)\,dt-\int_{G_1\cup G_3}|K(t^2)| U(t)\,dt .
$$
Then $\int_B^\infty K(t^2)\alpha(t)\,dt\ge N$. For $N>0$ this forces
$$
 \int_B^\infty \frac{\alpha(t)}{t^2}\,dt\ \ge\ \frac N{B^2 K(B^2)},\qquad
 \operatorname{ess\,sup}_{t\ge B}\frac{\alpha(t)}{t^2}
 \ \ge\ \frac{N}{\int_B^\infty t^2 K(t^2)\,dt}.
$$
Indeed $XK(X)=X^2/\sqrt{P(X)}$ decreases above the last window since its logarithmic derivative is $2/X-\frac12\sum_e(X-e)^{-1}<0$ with $e$ running over the six endpoints. The second integral is finite since $K(X)\sim X^{-2}$. The bounds concern the combined attenuation. If a background is independently known over the full spectrum and separately satisfies (1), its phase and loss may both be subtracted provided the remaining loss is nonnegative.

## A reproducible numerical threshold

Take $B=0.830$ THz (about 40 K in $hf/k_B$), and **ordinary frequency** windows
$$
 [0.500,0.530],\qquad [0.650,0.710],\qquad [0.795,0.825].
$$
Square their endpoints for the filter. Suppose

1. $\bar s_3-\bar s_2\ge0.4(\bar s_2-\bar s_1)\ge0$.
2. On $G_2$, $\alpha(t)\ge0.31t^4$. On $G_1,G_3$, $\alpha(t)\le0.45t^4$. The upper allowance includes $0.10t^4$ over the upper end of the fitted coefficient as a sensitivity scenario.

The enclosure code yields $c_1<0.4c_3$, hence $D\ge0$. The gap terms alone give $N>0.897$, while $B^2K(B^2)<233$ and $\int_B^\infty t^2K(t^2)\,dt<7.92$. Thus
$$
 \int_B^\infty \alpha(t)t^{-2}dt>0.0036\ {\rm ps/nm},
 \qquad \operatorname{ess\,sup}_{t\ge B}\alpha(t)t^{-2}>0.11\ {\rm ps^2/nm}.
$$
For example, removing the quartic term abruptly and keeping only a background bounded above by $0.10t^2$ everywhere above the cutoff cannot meet those data conditions in this class of acoustic models. The conditions themselves are consistent. For a mathematical example take $\alpha(t)=0.33t^4$ below 3 THz and zero above. Up to a positive factor and additive constant the phase function from (1) at $x=f^2$ is $3x-x^{3/2}\operatorname{atanh}(\sqrt x/3)$. Its derivative divided by 3 lies between $1-2y^2/(1-y^2)$ and 1 for $y=\sqrt x/3\le0.275$. Even the minimum separation of windows three and two times this lower slope exceeds 0.4 times the maximum separation of windows two and one times the upper slope.

The integer and rational enclosures integrate over each squared-frequency interval $[a,b]$ by $X=a+(b-a)u^2/d$, $d=u^2+(1-u)^2$. Then $dX/\sqrt{(X-a)(b-X)}=2du/d$. For the final gap insert a compensating $\sqrt{b-X}$ since $b=B^2$ is regular. The quartic integrand in $X$ is $X^{5/2}/(2\sqrt{|P|})$. Each remaining positive factor is bounded by endpoints on an even grid split at $u=1/2$. The tail integral uses $t=B/u$, giving the increasing integrand $1/[B\sqrt{\prod_e(1-eu^2/B^2)}]$. Square roots are bounded by integer rounding, with $3.14159<\pi<3.14160$.

## Interpretation

This rules out a class of weak-tail acoustic explanations under specified observations. The windows avoid assuming the continuation of the Rayleigh law through the phase data or knowledge of losses below 0.5 THz. Neither the published fit nor the direction of phase dispersion alone establishes both hypotheses. Testing them requires calibrated frequency-resolved data with uncertainties. A strong tail could be a different relaxation channel or a continuation of elastic scattering. A change of heat carriers can also coexist with continued coherent loss. The result by itself determines neither the microscopic source nor the heat diffusivity above the crossover.

## Research record

[PC-15968](https://openrsi.foundation/openrsi-physics/commons/p/PC-015968/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Rational interval sums with outward integer square roots bound the three window masses, gap integrals and two tail denominators. They test a conditional threshold, without using unpublished phase data.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
