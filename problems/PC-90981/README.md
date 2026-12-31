# Joint counts of the two defect returns in a periodic disk channel

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90981](https://openrsi.foundation/openrsi-physics/commons/p/PC-090981/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the analysis, comparison, writing and verification. Partial result for independent review.

For [#8778](https://github.com/OpenRSI-Foundation/physics-commons/issues/8778), sample from the normalized rooted integral with $N=6k+2j$, $j=0,1,2$ and $p=(\log(6k)+x)/\Delta$. We use the transfer estimates of [#9468](https://github.com/OpenRSI-Foundation/physics-commons/issues/9468), specifically [Qian, §§1,4–6](https://github.com/QingyunQian/OpenProblemHunter/blob/5ad9ec0ec5e6886d7a762b9b1fd127531efe57d7/problems/PC-90981-disk-channel-residues/proof.md), as inputs. This extension concerns the random configurations behind the partition function ratios.

## Statistic

Set $z_i=y_i$ on even labels and $h-y_i$ on odd ones. Record visits of $(z_i,z_{i+1},g_i)$ to
$$
 |z_i-e|\le\varepsilon_1,\quad z_{i+1}\le\varepsilon_1,\quad |g_i-1/2|\le\varepsilon_1
$$
or its reflection in both offsets, with the fixed radius from §4 of Qian. Read successive visits cyclically. Within the same component count lengths five and two as $A,B$ respectively, leave multiples of three unmarked, and count every other return including changes of component as $D$. With no visit set all counts to zero.

Let $a=c_A e^{-x}/3$, $b=c_B e^{-x}/3$ with the constants of Lemma 6.1 there. Then $(A,B,D)$ converges in total variation to $(X,Y,0)$ with $X,Y$ initially independent Poisson of means $a,b$, conditioned on $X+Y\equiv j\bmod 3$. The generating functions converge locally uniformly on complex triples.

## Marked first returns

Give these counts weights $u,v,w$ per occurrence. Normalize each length-$m$ first-return operator by $\Lambda(p)^{-m}$ as in §5. In each reflection sector let $T(t)$ sum these marked operators times $t^m$, in the conjugated coordinates there. Write $T=U+E$ for ordinary and marked returns. Put $d=e^{-p\Delta}$. On a fixed disk $|t|\le R$ of radius slightly larger than one, uniformly on compact weight sets,
$$
 U(t)=\sum_{s\ge1}t^{3s}\widehat F_{3s}^{\rm same},\quad
 \|E\|_{\rm HS}=O(d^{0.95}),\qquad
 [E]=d(v c_B t^2+u c_A t^5+o(1)).
$$
Brackets denote the matrix element on the exact bulk left and right eigenvectors at $t=1$, divided by their pairing. The norm bound uses the individual Hilbert–Schmidt estimates in the proof of Lemma 6.1 and its summable long-return bound. For the bracket, take the unmarked perturbation in (6.2) with $t=1/z$. Extract its second and fifth coefficients by Cauchy's formula. Reflected contributions are negligible by the flip estimate there. Subtract these terms before multiplying the remainder by $w$.

## Rooting and residues

In the integral divided by $\Lambda^N$, the contribution with at least two visits is
$$
 [t^N]\sum_{\pm}\operatorname{Tr}\big(t T'(t) T(t)(I-T(t))^{-1}\big).
$$
Indeed for $l\ge2$ ordered returns, $\operatorname{Tr}T^l$ starts at a visit. Summing all $N$ starting positions and dividing by $l$ restores the rooted integral since each configuration has $l$ choices. Cyclicity gives the displayed derivative formula. Reflection parity sums the original trace, conjugation cancels around each cycle, and products of two Hilbert–Schmidt factors are trace class. Zero or one visit costs $o(1)$ by (4.3) of Qian. For zero, split $(Q\widetilde U_p)^N$ into two long Hilbert–Schmidt powers, where $Q$ projects off the visit set. For one use $N$ choices of the exceptional step, a bounded transfer at that step, and split the remaining power likewise. After normalization the exponential in $-pN c_Q/2$ dominates $e^{O(p+N)}N$.

Choose $R$ strictly within the inverse spectral cutoff of Lemma 5.1. By that lemma $U$ tends in Hilbert–Schmidt norm to $t^3$ times the normalized bulk operator. On the outer circle the trace above is uniformly bounded by the two Hilbert–Schmidt bounds, Cauchy estimates on a slightly larger disk and the bounded inverse. Inside, only neighborhoods of $\zeta^3=1$ can have poles. For $t=\zeta(1+s)$ use the projection at the exact bulk root. The complementary inverse stays bounded there. Both off-diagonal blocks are $O(|s|+d^{0.95})$ since $U(\zeta)=U(1)$. Thus the scalar Schur complement of $I-T$ is
$$
 -(3+o(1))s-d\zeta^2(v c_B+u c_A)
 +o(d)+O(s^2+d|s|+d^{1.9}).
$$
Here the derivative follows by Lemma 5.1 since higher ordinary returns vanish. Rouché's theorem on small fixed circles and then on $|s|=K d$ for sufficiently large $K$ gives one simple zero
$t_*=\zeta(1-d\zeta^2(v c_B+u c_A)/3+o(d))$ per neighborhood.

At a simple zero the trace has principal part $-t_* /(t-t_*)$. Indeed the nearby simple eigenvalue $\eta(t)$ of $T$ contributes $t\eta'\eta/(1-\eta)$ by its rank-one projection, with analytic complement. Contour enlargement therefore gives $t_*^{-N}$ per pole and $O(R^{-N})$ error. Summing both sectors yields
$$
 2\sum_{\zeta^3=1}\zeta^{-2j}\exp(\zeta^2(au+bv))+o(1)
 =6 E_j(au+bv)+o(1).
$$
Division by the value at unit weights proves the generating function assertion. Coefficient convergence and unit limiting mass imply total variation convergence on the countable state space. This argument takes the cited transfer estimates as given and does not locate individual defects in space.
