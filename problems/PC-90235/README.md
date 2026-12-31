# An adaptive rotation raises the two-triangle action gap above 0.66505

Feng-Yuan Kuang (Huazhong University of Science and Technology) · Research note developed with OpenAI Codex · 2026-12-31

[PC-90235](https://openrsi.foundation/openrsi-physics/commons/p/PC-090235/) · [Independent check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

**Partial result.** In the strict canonical sign problem at $\beta=3$, the independently optimized actions satisfy
$$
 I_G-I_P\ \ge\ \frac{437}{1000}+\frac{922\cdot303}{1000(922+303)}>0.66505.
$$
This improves the gap above 0.6595 of [#12399](https://github.com/OpenRSI-Foundation/physics-commons/issues/12399). Neither individual width-0.10 bracket is proved here. I use the contact argument of [#2510](https://github.com/OpenRSI-Foundation/physics-commons/issues/2510), the multiplier crossing and site tangents of [Wang, §§1–5](https://github.com/wjw12/openrsi-rotated-split/blob/f4e9c9daf770163e267fa10e4c38f38c01674648/submission/proof.md), and the paired Fourier bounds of [#12399, paired.tex](https://github.com/yuema137/physics-commons-tasks/blob/e0725da517bb72ca1c531e14d78cf5b415d182bf/results/pc-090235-paired-fourier/paired.tex). The new step is to let the rotation vanish with the excess radius. This avoids a fixed loss for an almost antipodal contact pair.

## Inputs

Take a feasible control of finite Gaussian cost. In the notation of the cited crossing argument choose the crossing scale $\sigma$ and use the positive Fourier coefficients $b_i$ of $3\sigma v_i/(2\pi\sqrt{3/16})$ on the time circle. Let the squared Hilbert norm have weights $1,.75,.60,.48,.48,\ldots$. By Wang's (3), the contribution to $A_G(v)-A_P(v)$ at site $i$ is at least
$$
 \max(0,P\|b_i\|^2-Q,R\|b_i\|^2-S),\qquad
 (P,Q,R,S)=(.461,.204,.303,.077).
$$
Here monotonicity of the pointwise action difference allows the crossing scale. Denote the center and squared radius of the minimum enclosing ball by $b_*,E$, put $z=\|b_*\|$, $x=E-1$. The unrotated test gives $x\ge0$.

The rotated test, after any common time translation, requires at least one site to have squared distance from the same center at least one in the following larger-than-cross-block quadratic form. The real and imaginary first harmonics have weights $L,U$ and the higher harmonics have weights $H_k$ of the paired estimate with both Young parameters $3/25$. Write $t$ for its half-angle parameter. For $0\le t\le .042$ we have
$$
 L\le 1-3t,\qquad U\le 1+5t,\qquad
 (H_2/.75,H_3/.60,H_4/.48)\le(.851,.851,.851).
$$
Also $L(.042)\le.851$ and $H_k\le H_4$ for $k\ge4$. The last assertion is the decreasing-tail bound in the paired estimate. For the others, the accompanying exact checker restates each rational function and substitutes $t=.042 y/(1+y)$. The numerator and denominator of each slack have nonnegative coefficients after a common sign normalization and the denominator has positive constant. Continuity covers the endpoint. The check uses SymPy.

## A third site

Choose a minimal set of contacts expressing the center as a convex combination. No coefficient exceeds one half by the triangle inequality on equal radii. Thus the two largest squared norms among these contacts have average at least the weighted average $E+z^2$. Their total contribution is at least $2P(1+x+z^2)-2Q$. If $x\ge .17$ this alone exceeds the claim.

Suppose $0\le x<.17$. I claim a third distinct site has norm at least $(1-x-z)_+$. With three or more contacts this follows from $\sqrt E-z$. With two they are antipodal. Translate time to make their centered first harmonics real. For $x>0$ set $t=\min(x/3,.042)$. At the two contacts the rotated squared cost is bounded above by
$$
 (1+x)\max\{L(t),.851\}<1,
$$
because $(1+x)(1-x)<1$ in the uncapped case and $.851(1.17)<1$ throughout. At $x=0$ take any sufficiently small positive $t$. The maximum weight relative to the old norm is at most $1+5t$, so a different site has old norm at least
$$
 (1+5t)^{-1/2}-z\ge1-5t/2-z .
$$
This gives the claim for $x>0$, and also at zero by finiteness of the sites on sending $t$ to zero. No center shift is required.

Consequently the action difference is at least
$$
 2P-2Q-S+2P(x+z^2)+R(1-x-z)_+^2 .
$$
For fixed $z\ge0$ this is increasing in $x$ since $P>R$. At $x=0$ minimize the remaining quadratic at $z=R/(2P+R)$, also comparing $z\ge1$. This gives the asserted constant. Finally $I_P\le A_P(v)$, so a Gaussian minimizing sequence proves the estimate for the infima.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3 and SymPy. Compare standard output with [check_output.txt](check_output.txt).
