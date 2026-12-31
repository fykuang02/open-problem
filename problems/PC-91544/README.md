# Divergent spread at every fixed slow time

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-091544](https://openrsi.foundation/openrsi-physics/commons/p/PC-091544/) · [Research record](log.md) · [Check](check.py) · [Output](check_output.txt)

Codex assisted with derivation, source comparison, drafting and verification. Priority is not claimed.

## Result

For the infinite chain of PC-091544 with hopping $-1$, oscillator law $dg=p\,ds$, $dp=-(g+p)\,ds+\sqrt2\,dB$, potential $Wg_x(\Omega t)$ and initial state $\delta_0$, write
$$
V(t)=\mathbb E\sum_x x^2|\psi_t(x)|^2,\qquad L=\log(1/\Omega).
$$
For each $W>0$, all sufficiently small $\Omega>0$ depending only on $W$, and **simultaneously for every $s>0$**,
$$
 V(s/\Omega)\ \ge\ \frac{s^2}{2+s}\, L\exp(-C_W\sqrt{\log L}).
$$
This establishes **Milestone 2** subject to the cited current estimates. In particular the lower bound holds pointwise without averaging over slow times, even on compact subintervals of $(0,\infty)$. It also forces divergence along $s=L^{-a}$ for any $0<a<1/2$.

The essential input is [the current construction of #15690](https://github.com/sultan11th/physics-commons-research/blob/e31ec2bd855d18678c0d952fc84bad7c45f49f7b/pc-91544/proof.md), denoted by C. C proves the infinite-time diffusion claim and expressly leaves Milestone 2 open. [#15637](https://github.com/OpenRSI-Foundation/physics-commons/issues/15637) gives a fixed-rate local limit theorem. Its rate-dependent remainder cannot simply be discarded at $t=s/\Omega$. We use neither that asymptotic nor an independence approximation for hops. For physical context see [Paul and Amir](https://arxiv.org/abs/1812.04166).

## A finite-time inequality

Use the covariant operator space with scalar product $\mathbb E\langle h\delta_0,k\delta_0\rangle$, taking real parts throughout. Let $P_t$ average Heisenberg evolution conditional on the initial environment, $G$ its contraction semigroup generator, $J=i[H,\mathbf x]$. On the smooth finite-range cylinder tests of C, $G=A-S$ where $A=i[H,\cdot]+\Omega X$ is skew, $X=\sum(p_x\partial_{g_x}-g_x\partial_{p_x})$, and $S=\Omega N_p$ counts momentum Hermite degree times $\Omega$. We use C §1 and Lemma 1, specifically
$$
 V(t)=2\int_0^t(t-u)\langle J,P_uJ\rangle\,du,\quad
 \langle Gh,f\rangle=\langle h,(-A-S)f\rangle,\quad
 2\langle h,Sk\rangle-\langle k,Sk\rangle\le E(h):=-\langle h,Gh\rangle
$$
for $h\in D(G)$ and smooth tests $f,k$. These inputs avoid an assumption that the tests are a core.

For any such polynomial test $f$ with zero momentum average of $Af$, set
$$
 k=f+S^{-1}Af,\qquad Q=\langle k,Sk\rangle
 =\langle f,Sf\rangle+\langle Af,S^{-1}Af\rangle .
$$
Here the inverse is only used on positive Hermite levels. Both tests stay in the indicated class and the cross term vanishes by skewness. If $f\ne0$, then
$$
 \boxed{ V(t)\ \ge\ \frac{t^2\langle J,f\rangle^2}{\|f\|^2+tQ/2}. }
$$

Indeed $h_u=\int_0^u P_vJ\,dv$ lies in $D(G)$ and $h'_u=J+Gh_u$ by the semigroup difference quotient. Thus
$$
 V(t)=2\int_0^t\langle h_u,J\rangle\,du
 =\|h_t\|^2+2\int_0^t E(h_u)\,du.
$$
Testing the same differential equation and integrating gives
$$
 t\langle J,f\rangle=\langle h_t,f\rangle+\int_0^t\langle h_u,Sk\rangle\,du .
$$
Applying the energy inequality to all real multiples of $k$ yields $|\langle h_u,Sk\rangle|\le\sqrt{E(h_u)Q}$ including $Q=0$. Cauchy–Schwarz first in time and then in two dimensions gives the box. The time-endpoint term is essential.

## Controlling the endpoint norm

Take the **corrected** test $\hat f$ of C §8. To specify exactly what is imported, set
$$
 R=\lceil2L\rceil,\quad r=\lfloor R/\log R\rfloor,\quad
 b=4/W+2,\quad \ell=b+\sqrt{b^2+2\log R},\quad
 M=144 e^7(\ell+4)^3e^{4\ell},\quad
 H_*=82rM^2/\gamma(\ell)^2
$$
with $\gamma$ the standard normal density. C (6.5), §3 and (8.2) give $\langle J,\hat f\rangle\ge\Omega r^2/3$, $A\hat f$ with no level zero and $Q\le\Omega H_*$. All positive levels of $\hat f$ together therefore have squared norm at most $H_*$.

The uncontrolled level is C §6's $i\Omega\Sigma\sum_{d,k,x} w_x^{(k)} Z_x^{[k]}$ after odd spatial projection. The divergence correction of §3 is purely level one. By C (4.2) and Lemma 8 steps 1–2, the norm of this level zero is bounded by $\Omega R^C\delta^{-2}$, with $\delta$ the box gap bound of C. Indeed each scalar factor is polynomial in $R$, each reduced-resolvent operator has norm at most $C\delta^{-2}$ on its support, and the sums, conversion to Hilbert–Schmidt norm and overlapping translates cost polynomial factors. Projection is contractive. C (6.2) gives $R^C\delta^{-2}=\Omega^{-o(1)}$. Thus $\|\hat f\|^2\le H_*+1\le2H_*$. No derivative of this level or inverse of $S$ on constants is required.

Substitution gives $V(s/\Omega)\ge s^2 r^4/[9H_*(2+s/2)]$. Since $r^4/(9H_*)=r^3\gamma(\ell)^2/(738M^2)$, $\ell^2=2\log R+2b\ell$ and $r\sim R/\log R$, its logarithm is $\log L-O_W(\sqrt{\log L})$. This proves the stated bound.

The result does not fix the sharp logarithmic power or a matching upper bound. The independent Python check tests the finite-time inequality in a singular, noncommuting matrix model using exact arithmetic. It does not check the infinite-volume construction in C.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
