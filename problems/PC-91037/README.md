# PC-91037 · Every optimal four-bead shadow has both outer axial gaps tight

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091037/) · [Proposal #9252](https://github.com/OpenRSI-Foundation/physics-commons/issues/9252) · [Research record](log.md) · [Certificate](check.py) · [Output](check_output.txt)

**Proposed computer-assisted partial result.** In the limiting disk optimization of [Zhang and Cui, §§4–5](https://github.com/DelicateNorman/chiral-bead-torque/blob/2d9596f44cb740def1f6accb6681845f36260fd5/proof.tex) (ZC), every unrestricted maximizer satisfies

$$
 Lt=L(1-u)=1.
$$

Thus one of the two required symmetries, $t+u=1$, holds exactly. The remaining question is whether the two transverse offsets can have equal lengths at an unrestricted maximum. I do not establish this. The same gap conclusion holds for every maximizer in the half-turn class.

The key is a sign test for the derivative of the **actual** objective. I use the angular relaxation only to localize its high level set. The sign test uses the shadow geometry on one boundary disk. For related free-molecular chiral coupling see [Sarnitsky et al.](https://arxiv.org/abs/2612.33431). Their helicoid has different geometry and scattering data.

## 1. Angular representation

Write $a,b,c\ge1$ for the three axial gaps of the limiting shape (here $a$ is a gap, not the physical bead radius), $L=a+b+c$, $t=a/L$, $e=c/L=1-u$. On the two unit disks put

$$
 w=(1-t)x+ty,\qquad z=ex+(1-e)y,\qquad
 I=\mathbf1_{|w-p|\le1}\mathbf1_{|z-q|\le1},\qquad
 J=\int\det(x,y) I\,dx\,dy .
$$

Let $P=|p|$, $Q=|q|$. Orient by reflection so the angle from $p$ to $q$ is $\chi\in[0,\pi]$. If either radius vanishes the integral is zero by reflection. The following sign and angular identities are from the arc method of ZC §§6–10.

Use $r=|x|$, $s=|y|$, and pair the two choices of relative angle $\pm\theta$, $0<\theta<\pi$. Let $k=\cos\theta$ and $\psi\in[0,\pi]$ be the angle from $w$ to $z$ in the positive case. Denote the shadow half-widths by $A,B$, with

$$
 A=\arccos\operatorname{clip}_{[-1,1]} C(P,|w|),\qquad
 C(P,R)=\frac{R^2+P^2-1}{2PR},
$$

and similarly for $B$ with $Q,|z|$. Degenerate rays are null sets. On integrating the common rotation the difference $W$ of the two orientation lengths is exactly

$$
 W=\left[\pi-\max\{|\chi-\psi|,|A-B|\}
              -\max\{|\chi+\psi-\pi|,|A+B-\pi|\}\right]_+ .
 \tag{1}
$$

Indeed arc overlap as a function of circular distance has slope $-1$ between $|A-B|$ and $\pi-|A+B-\pi|$, zero elsewhere. Intersect that interval with the interval of circular distances from $|\chi-\psi|$ to $\pi-|\chi+\psi-\pi|$. Therefore $J=\int r^2s^2 W\,dr\,ds\,dk\ge0$, with both radii in $[0,1]$ and $-1\le k\le1$.

Write $d,m,\alpha,\beta$ for the absolute deviations from $\pi/2$ of $\psi,\chi,A,B$ respectively. For the penalty subtracted from $\pi$ inside (1) the two maxima either choose both angle terms, both width terms, or a mixed pair. The first two choices sum to $2\max(d,m)$ and $2\max(\alpha,\beta)$, respectively. Thus

$$
 [\pi-\max(2d,2m,2\alpha,2\beta,d+m+\alpha+\beta)]_+
 \le W\le \pi-2\max(d,m,\alpha,\beta).
 \tag{2}
$$

Let $J_0$ replace $W$ by $\pi-2d$.

## 2. Exact scalar relaxation and a cap on the angle

Set

$$
 g=1-\frac{2}{1+\sqrt{(1+b/a)(1+b/c)}},\qquad G=1-\frac2L\ge g.
$$

For a scalar $z_0\in(0,1)$ let $h=2z_0/(1-z_0^2)$. With $v\ge0$, $D=\cosh v$, $S=\sinh v$, $Y=\sqrt{(h^2-S^2)_+}$, define

$$
 F(z_0,v)=4h[D\operatorname{atan2}(D,Y)-S\operatorname{atan2}(S,Y)],
 \qquad P_0(z_0)=\tfrac16\int_0^\infty e^{-3v} F(z_0,v)\,dv.
$$

ZC §§6–8 give $J_0\le 2P_0(g)\le 2P_0(G)$. To recall why this works even with an angular cap, write $v$ as the absolute value of $\log(r/s)$ shifted by $\tfrac12\log((1-t)e/(t(1-e)))$ inside the absolute value. At $z_0=g$ the length in $k$ where $\pi/2-d>\gamma$, $0<\gamma<\pi/2$, is

$$
 2\cos\gamma\ \frac{Z}{1+Z}\sqrt{(1-S^2/Z)_+},\qquad Z=h^2\csc^2\gamma .
$$

This follows by solving $|D+\sqrt{1+h^2}\,k|<h\cot\gamma\sqrt{1-k^2}$. The length increases with $g$ and decreases with $v$. The unshifted log ratio has density $e^{-3|v|}/6$ on the real line, hence the centered case maximizes each level integral by symmetry and monotonicity. Twice the integral in $\gamma$ of the displayed length gives $F$ (ZC §7). Cutting the integral off at $\pi/2-x$ therefore gives the same centering and monotonicity bounds for $W\le\pi-2\max(d,x)$.

Here are two refinements. First, the remaining integral has the closed form

$$
 P_0(z_0)=\frac h6[(1-h^2)\arctan(1/h)+h].
 \tag{3}
$$

Indeed the two angles in $F$ have derivatives $S/Y,D/Y$ for $0<v<\operatorname{arsinh}h$ and are constant above, with integrable endpoint singularities. Integrate by parts using primitives $-e^{-2v}/4\mp e^{-4v}/8$ for $e^{-3v}D,e^{-3v}S$ respectively. This gives

$$
 \int_0^\infty e^{-3v}\frac{F}{4h}\,dv
 =\tfrac38\arctan(1/h)-\tfrac18\int_0^{\operatorname{arsinh}h}\frac{e^{-3v}}{Y}\,dv .
$$

With $S=h\sin l$ the last integral is the integral on $0\le l\le\pi/2$ of $1+4S^2-(3S+4S^3)/\sqrt{1+S^2}$. The fraction integrates to $2h+(1+2h^2)\arctan h$ by putting $y=\cos l$, yielding (3).

Second, in the removed levels $\gamma\ge\pi/2-x$ one can lower-bound the expression multiplying $2\cos\gamma$ by substituting $Z=h^2$ and dropping the square root on $[0,1]$ (using $\sqrt y\ge y$). Thus if $W\le\pi-2\max(d,x)$ throughout, then

$$
 J/L\le(1-G)[P_0(G)-C_0(G)(1-\cos x)],\quad
 C_0(z_0)=\frac{2h^2}{3(1+h^2)}\int_0^{\operatorname{arsinh}h}
 e^{-3v}(1-\sinh^2 v/h^2)\,dv .
 \tag{4}
$$

Here the removal is from the **centered capped relaxation at $G$**, which already dominates the true capped integral. Both $P_0$ and $C_0$ are increasing by the level representation and the last integrand.

The rational bisections in [check.py](check.py) certify for $1/3\le G\le3/4$ that

* $(1-G)P_0(G)<.09794$ on the full interval. For $G\ge1-2/3.65$ the sharper bound $(1-G)P_0(G)<.0962$ holds.
* The right side of (4) at $x=.28$ is below $.0962$.

For each interval use the right endpoint in $P_0$ and the left in $1-G,C_0$. Put $y=(1-G)/(1+G)=e^{-\operatorname{arsinh}h}$. In (3) use $\arctan(1/h)=2\arctan y$ with alternating series bounds, and integrate the polynomial in $e^{-v}$ in (4) explicitly. Use $1-\cos x\ge x^2/2-x^4/24$. Above $G=3/4$ use $J_0\le2\pi/9$, hence $J_0/L\le\pi/36$.

## 3. Where can a high value occur?

Assume $J/L\ge.0962$. The previous bounds and (2) give

$$
 L<3.65,\qquad m<.28,\qquad J_0-J<3.65(.09794-.0962)<.00636 .
 \tag{5}
$$

Also $P,Q<1.05$. For $P\ge1.05$, AM–GM gives $C(P,R)\ge\sqrt{1-P^{-2}}$, so $\alpha\ge\arccos(1/P)>.28$ even after clipping. This would trigger (4), and likewise for $Q$.

For the axial gaps put $H=1-2/(2+b)\ge g$. We have $H\ge1/3$, and

$$
 .0962\le J/L\le 2P_0(H)/L<.098(2+b)/L .
$$

Hence $0\le t+e-2/L<.019$ and each of $t,e$ lies between $1/L$ and $1/L+1-.0962/.098$. Consequently

$$
 .273<t,e<.352,\quad |t-e|<.019,\quad t+e<.686,\quad
 2J<.196\min\{3.65,2/(t+e-.019)\}.
 \tag{6}
$$

We further have $P,Q>.80$. Here and in the next section I use finite box bounds specified below. To see how this last exclusion works, suppose $P\le.80$. In the half of the radial square where $|x|\ge|y|$, write the radii as $\lambda,\lambda s$, $0\le s,\lambda\le1$. Both shadow lengths scale by $\lambda$, whereas $d$ is invariant. Write $R$ for $|w|$ at $\lambda=1$. Since $C(P,R)$ increases with $P$ for $R\le1$ and increases with $R$ when $P=.80$,

$$
 \alpha\ge l(R):=\arcsin\operatorname{clip}_{[0,1]}(-C(.80,R)).
$$

Use the limiting value at zero. The deficit in (2) is at least $2[l(R)-d]_+$. Integration in $\lambda$ with weight $\lambda^5$ shows that this half contributes at least

$$
 \tfrac13\int_0^1\int_{-1}^1 s^2[l(R)-d]_+\,dk\,ds .
 \tag{7}
$$

The other half gives the same formula with $t,e$ interchanged and $|z|$ at unit first radius in place of $R$. The sum of these two lower bounds exceeds $.007$ by the certificate below, contradicting (5). Reversing the labels proves the same exclusion for $Q$.

## 4. A one-sided variation of an actual gap

At $r=1$ define the boundary integral

$$
 B_x=\int_{|x|=1,|y|\le1}(1-x\cdot y)\det(x,y)I\,d\sigma_x\,dy
     =\int_0^1\int_{-1}^1 s^2(1-sk)W\,dk\,ds.
$$

Keeping $b,c,p,q$ fixed gives

$$
 \partial_a(J/L)=\frac{2J-B_x}{L^2}.
 \tag{8}
$$

Indeed upon replacing $a$ by $a+\epsilon$, change variables from the new $x$ to $x'=(Lx+\epsilon y)/(L+\epsilon)$. This restores both interpolated points at the old parameters. The determinant and area contribute the factor $(1+\epsilon/L)^3$. The new $x'$ disk has center $\epsilon y/(L+\epsilon)$ and radius $L/(L+\epsilon)$. At zero its radial derivative in direction $x$, $|x|=1$, is $-(1-x\cdot y)/L$. The moved boundary integral differentiates by dominated convergence in polar coordinates. The radial changes are uniformly $O(|\epsilon|)$ and for fixed unit $x$ both indicator boundaries are null in $y$, since each affine map has nonzero $y$ coefficient. Accounting for $1/(L+\epsilon)$ gives (8). The same formula applies to the other end after reversing labels and reflecting the transverse plane.

The finite bounds below show, throughout (6) with $.80<P,Q<1.05$ and $m<.28$, that

$$
 B_x>.196\min\{3.65,2/(t+e-.019)\}+.09 .
 \tag{9}
$$

It follows from (6) and (8) that each outer gap derivative is strictly negative at every high point. Thus each slack outer gap can be decreased to improve the objective locally. In the symmetric class, decrease both slack gaps at once, using the sum of the two derivatives. The derivatives are continuous by the boundary formula and dominated convergence.

In particular the gap conclusion holds at every maximum with value at least $.0962$. To apply it to the two global maxima I use the explicit admissible symmetric lower bound in [ZC §11 and their lower checker](https://github.com/DelicateNorman/chiral-bead-torque/blob/2d9596f44cb740def1f6accb6681845f36260fd5/verify.py). This is an external input. The sign theorem on the entire high level set is independent of that input.

## 5. Reproducing the two finite bounds

Run `python -I -B -X utf8 check.py` with NumPy and assertions enabled. The grid uses interval bounds over closed boxes. All constants in decimal form in the proof denote exact rationals.

* Enclose $t,e$ in intervals of width $1/200$ with integer left numerators $i,j$. Keep every box meeting the first three constraints of (6), allowing some extra boxes. For fixed such box, divide $s,k$ into intervals of width $1/64$ on $[0,1]$ and $[-1,1]$. Below $s,k$ denote the continuous variables.
* At $r=1$, put $D=w\cdot z$, $M=\det(w,z)$ in the positive case. Enclose the following expressions by interval arithmetic, using that $t(1-t)$ and $e(1-e)$ increase and $f$ decreases in both parameters.

$$
 \begin{aligned}
 |w|^2&=(1-t-ts)^2+2t(1-t)s(1+k),\\
 |z|^2&=(e-(1-e)s)^2+2e(1-e)s(1+k),\\
 D&=(1-t)e+t(1-e)s^2+fsk,\qquad f=(1-t)(1-e)+te,\\
 M&=(1-t-e)s\sqrt{1-k^2}.
 \end{aligned}
$$

* Bound $d=\arctan(|D|/M)$ above, taking $\pi/2$ if the lower bound on $M$ is zero. For (7) use the upper endpoint of each shadow radius in $l$. For (9) bound $\alpha,\beta$ above by bounding the absolute clipped $C$. The minimum of $C$ over the given range occurs at $.80$ and the left radius endpoint. The maximum occurs at $1.05$ and one of the two radius endpoints, since $C(1.05,R)$ is convex in $R$. When a radius interval meets zero, use the full deviation bound.
* Each angle is bounded on a grid of step $.001$. The sine series through degree 11 and through degree 13 give lower and upper bounds up to $1.570$. Dividing the lower sine by the positive upper cosine through degree 12 gives a lower tangent. All tables use rational arithmetic, rounding outwards at scale $10^5$. Inverse upper bounds use the first lower table entry strictly greater than the argument (or $1.571$). Inverse lower bounds use the last upper entry no greater than the argument (or zero). In (2) round $\pi$ down to $3.141$. The endpoint constants follow for example from $3.14159<\pi<3.14160$.
* The exact cell weight for $s^2\,ds\,dk$ is $((n+1)^3-n^3)/(3\cdot64^4)$ for left radial numerator $n$. For (7) multiply by one third and the lower positive part, then add the first-shadow sum and the reversed second-shadow sum. For (9) multiply by the lower $1-sk$ and the left bound in (2). Subtract the right side of the last inequality in (6), using $(i+j)/200$ as the lower bound on $t+e$.

The only floating operation in the spatial enclosure is a square-root guess checked by both integer inequalities. Signed 64-bit arithmetic suffices. For example the length scale is $X=64\cdot200=12800$, the absolute scaled numerators for $C$ are below $2\cdot10^4 X^2\cdot10^5$, the scaled dot products before lookup below $5 X^2\cdot10^5$, and the largest cell sum below $8192\cdot 3\cdot64^2\cdot 2\cdot64^2\cdot3141$. The final ratios are rational. See [the recorded output](check_output.txt) for the margins over 127 axial boxes.

The remaining optimization uses only $L$, $P$, $Q$ and $\chi$ with $t=e=1/L$. Exchange symmetry of $P,Q$ alone does not prove that a maximizing pair is on the diagonal.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
