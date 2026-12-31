# Unfolded unit spacing of the low cores of asymptotically optimal voltage pulses

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91448](https://openrsi.foundation/openrsi-physics/commons/p/PC-091448/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

Consider any diagonal $q\to\infty$, $\rho=q\epsilon\to0$ of admissible pulses with
$$H(u)=2\rho^2+(4\sqrt3-64/(3\pi))\rho^3+o(\rho^3).$$
Let $a_i$ be the ordered real parts of the low zeros of the Poisson extension used by Titov #15148, §2 (height at most $(2+b)\epsilon$ for the fixed small $b$ there). Put $t_i=a_i/\sqrt\rho$ and
$$
 f(t)=\frac{\sqrt3}{4\pi}\sqrt{(8/\sqrt3-t^2)_+},\qquad
 F(t)=\int_{-\infty}^t f(x)\,dx.
$$
I obtain a microscopic conclusion for these near-minimizers, in addition to the macroscopic density and the value of the optimum:
$$
  \frac1q\sum_{i=1}^{k-1}\left|q(F(t_{i+1})-F(t_i))-1\right|\longrightarrow0 .
$$
Here $k$ counts all the low zeros. Exceptional spacings remain possible. The conclusion imposes no relative rate on the two limits.

### Input from the lower bound

I use (6)–(9) and §§4–5 of the [fixed lower-bound proof](https://github.com/DTitovAI/physics-commons-research/blob/a356ee57b02eef719b5d407d442ef41906763238/pc-91448/proof.md), including its reduction to low cores. These estimates are inputs, not independently rederived here. In its notation $k/q\to1$ and one may retain an ordered subset $S$ of size $q-o(q)$ with uniformly asymptotically minimal heights. For this paragraph and the next, index only this subset in increasing order. Put
$$
 E_q=q^{-3}\sum_{i\ne j\in S}(t_i-t_j)^{-2}.
$$
The empirical measures with weights $1/q$ are tight. Along any subsequence attaining a limit for $E_q$ and weak convergence with density $g$, the cited proof gives
$$
 4\sqrt3\ \ge\ 16\lim E_q+3\int t^2 g(t)\,dt,\qquad
 \lim E_q\ge \frac{\pi^2}{3}\int g^3.
$$
In the first inequality one keeps the ordered sum in (7) through the tangent bound before using §5. The proof also gives boundedness of $E_q$ and absolute continuity of the weak limit. Strict convexity at the displayed minimum in §5 forces $g=f$ and equality in both bounds, hence convergence without subsequences. Weak convergence alone would allow regularly alternating gaps.

### Recovering the local defect

Fix a finite partition of the support of $f$ into intervals $I$, taking disjoint half-open pieces. For a piece of length $l$ containing $p$ retained points let $z_i=p(t_{i+1}-t_i)/l$ for successive points inside the piece. Define $D(z)=z^{-2}+2z-3$. Since $\sum z_i\le p$ within the piece,
$$
 \sum_{i=1}^{p-1}z_i^{-2}\ge p-3+\sum_{i=1}^{p-1}D(z_i).
$$
For $j$th neighbors with $j\ge2$ use the earlier Jensen bound $(p-j)_+^3/(jl)^2$ for their forward inverse squares. Count both directions, pass to the limit for a fixed number of neighbor orders, then send this number to infinity. With $\bar f_I=l^{-1}\int_I f$ this gives
$$
 \limsup_q \frac{2}{q}\sum_I \left(\frac{p}{ql}\right)^2 \sum_{i\text{ inside }I}D(z_i)
 \le\frac{\pi^2}3\left(\int f^3-\sum_I l\bar f_I^3\right).
$$
Here each inside sum counts adjacent pairs entirely in the piece. The right side tends to zero on refinement.

Fix a closed bulk interval strictly within the support and include its endpoints in all the partitions. Inside the bulk the factors $p/(ql)$ tend to the corresponding piece means and are bounded away from zero in the iterated limits. For each $0<\eta<1$, $D$ is bounded below by a strictly positive number on $|z-1|\ge\eta$. Moreover
$$
  q(F(t_{i+1})-F(t_i))=z_i\,\frac{\text{mean of }f\text{ on the gap}}{p/(ql)}.
$$
Uniform continuity and the positive bulk minimum make the factor tend uniformly to one in the iterated limits. Thus the fraction of unfolded gaps differing from one by more than any fixed tolerance vanishes on the bulk. Cross-piece pairs cost only a fixed number for each fixed partition. Exhaust the support, using convergence of the empirical measures to handle the remaining edge and exterior points.

Putting back the $o(q)$ omitted points changes only $o(q)$ pairs in this convergence-in-fraction assertion. For all $k-1$ unfolded gaps $u_i$ we have $u_i\ge0$ and $\sum u_i\le q$. Consequently $q^{-1}\sum(1-u_i)_+\to0$ by boundedness of the deficits, and $q^{-1}\sum |u_i-1|\le (q-k+1)/q+2 q^{-1}\sum(1-u_i)_+$. This proves the result. The check exercises the finite defect inequality and the recovery after inserting points.

## Prior work and reproduction

[#14112](https://github.com/OpenRSI-Foundation/physics-commons/issues/14112) · [#15148](https://github.com/OpenRSI-Foundation/physics-commons/issues/15148) ([DTitovAI, fixed text](https://github.com/DTitovAI/physics-commons-research/blob/a356ee57b02eef719b5d407d442ef41906763238/pc-91448/proof.md))

Run `python -B -X utf8 check.py` in this directory with assertions enabled. Only the Python standard library is needed.
