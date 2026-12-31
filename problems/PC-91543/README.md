# A directional entropy bound for Coulomb Landau dissipation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-91543](https://openrsi.foundation/openrsi-physics/commons/p/PC-091543/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the derivation, source comparison, drafting and checks. This is a research note for review.

For the full admissible class of PC-91543, with the factor $1/2$ in $D$, I obtain
$$ D(f)M_5(f)\ge I(f)/48. $$
Together with the oscillatory upper test of [Polikarpova, #15817](https://github.com/OpenRSI-Foundation/physics-commons/issues/15817), this would give a factor below $5.76$ between endpoints. This note uses several proved estimates from that manuscript as lemmas. The upper test is separate and the sharp constant remains undetermined.

[Carrapatoso, Desvillettes and He](https://arxiv.org/abs/1510.08704) established positivity. [Qian, #15587](https://github.com/OpenRSI-Foundation/physics-commons/issues/15587) obtained $1/750$. The [manuscript for #15817](https://github.com/polioyster-ux/PC-91543/blob/0a88b6bf6e2165fe368c3ff7ec1d7ecd4f134dbf/Article.tex) obtains $1/80$. The changes here are an entropy estimate retaining the longitudinal coordinate, a smaller drift norm and a split by total weighted variance.

## Imported inequalities and conventions

Let $E$ denote expectation under $f$, $h=\langle v\rangle^{-3}$, $d\nu=hf\,dv$, $m=Eh$, $a=E(hv)/m$, $u=v-a$ and $Q=\int uu^t\,d\nu$. Put $S=\operatorname{tr}Q$, $T=S-\lambda_{\max}(Q)$, $t=E(h|v|^2)$, $M=M_5$, $x=M_3/M$. In $L^2(\nu)$ write $\Pi$ for projection onto $A+bv$ with scalar $b$, $g=\nabla\log f+v$, $G=(1-\Pi)g$. Use the weak score convention in the problem, on the positive set only. Assume $D<\infty$.

From §§2–4 of the linked manuscript use
$$
 D\ge T\|G\|^2,\quad
 S>T+8.5\,10^{-8}/T^2,\quad
 P:=\frac{I}{M\|G\|^2}\le
 (\sqrt{mx}+\tfrac13\sqrt{t(1-x)})^2\le0.26.
$$
The first follows by double centering the cross product, the second from the entropy determinant bound, and the third from the projection fixed by the mass, momentum and energy constraints. The projection estimate before division ensures $G\ne0$ since $I>0$. We also use $m\ge1/8$, $t<0.385$, $M\ge32$, $SM\ge9$, obtained by Jensen, pointwise maximization and $3=E(u\cdot v)\le\sqrt{SM}$. These inputs have the same regularity and entropy hypotheses as the question.

## A lower bound on transverse variance

In coordinates $(s,y)\in\mathbb R\times\mathbb R^2$ along a top eigenvector write $T=E[h|y-p|^2]$ with $p=a_\perp$. For $c>0$ set
$$ Z=\int e^{-|v|^2/2-ch|y-p|^2}\,dv. $$
At fixed $s$ put $R=\sqrt{1+s^2}$, $z=c|y-p|^2$. The integrand is bounded by $\sup_{r\ge R}F(r,z)$ where $F=\exp((1-r^2)/2-z/r^3)$. Bound this supremum by $F(R,z)+\int_R^\infty(\partial_rF)_+\,dr$. In polar coordinates around $p$ the area element after angular integration is $\pi\,dz/c$. Since
$$
 \int_0^\infty(\partial_rF)_+\,dz
 =\int_{r^5/3}^\infty (3z/r^4-r)F\,dz
 =3r^2 e^{1/2-5r^2/6},
$$
Tonelli gives
$$
 cZ/\pi\le\int e^{-s^2/2}(1+s^2)^{3/2}ds
 +6\int_1^\infty r^2\sqrt{r^2-1}\,e^{1/2-5r^2/6}dr
 <13.1 .
$$
The first integral is at most $\sqrt{24\pi}$ by Cauchy–Schwarz on powers one and two under a standard Gaussian. In the second use $\sqrt{r^2-1}\le r-1/(2r)$, giving $6.12 e^{-1/3}$. Relative entropy against the normalized integrand with $c=1/T$ yields
$$ 0\le H(f)+3/2+cT+\log Z\le 7/2+\log(13.1\pi T),\qquad T>0.00072 . $$
The displacement $p$ costs nothing in this argument.

## Recovering the score

Put $B=(1+3/\langle v\rangle^2)v$, $q=g-B$. Pointwise $|B|^2-|v|^2=6+3z-9z^2\le6.25$ with $z=\langle v\rangle^{-2}$. Thus $\|B\|^2/m^2\le t/m^2+6.25/m<81$.
Since $q$ is the score of $hf$, integration by parts gives $\Pi q=-3mu/S$ and $\|q\|^2\ge4m^2/T$ by testing the two transverse coordinates. Indeed $\int q\,d\nu=0$, $\int u_iq_j\,d\nu=-m\delta_{ij}$ by smooth cutoffs tending to one, since $u,q\in L^2(\nu)$ and the weak product rule holds for $\sqrt f$. Hence when $R=\sqrt{4/T-9/S}-9>0$,
$$
 \|G\|\ge mR,\quad \|\Pi g\|\le m(3/\sqrt S+9),\quad
 P\le1/32+(1+9/\sqrt{32})^2/R^2<1/32+7/R^2 .
$$

For $T\ge0.0055$ use $P\le0.26$. For $T$ in $[0.00325,0.004]$ with $S\le0.014$, or in $[0.004,0.0055]$ with $S\le0.020$, Hölder gives $x\le(4/M)^{2/3}\le(4S/9)^{2/3}$. Thus $P\le((4S/9)^{1/3}+0.207)^2<48T$ in each case. All remaining cases use the table. For $L\le T\le U$ we have $S\ge s$, $4/U-9/s>(9+k)^2$ and $1/32+7/k^2<48L$. In the first three rows use the decreasing determinant bound evaluated at $U$.

| $L$ | $U$ | $s$ | $k$ |
|---:|---:|---:|---:|
| .00072 | .001 | .086 | 53 |
| .001 | .0025 | .0161 | 23 |
| .0025 | .00325 | .01129 | 11 |
| .00325 | .004 | .014 | 9 |
| .004 | .0055 | .020 | 7 |

Consequently $I=P M\|G\|^2\le48M D$. The accompanying standard-library Python check verifies the margins by rational arithmetic. It assumes the cited analytical lemmas.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

The dependency [#15817](https://github.com/OpenRSI-Foundation/physics-commons/issues/15817) now has a request for a redacted research record. I use its analytic estimates as inputs and make no claim of acceptance for that manuscript.
