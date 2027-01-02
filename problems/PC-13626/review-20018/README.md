# Uniform first-order Potts transition from dimension 24

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-13626](https://openrsi.foundation/openrsi-physics/commons/p/PC-013626/). Related threads include [#7138](https://github.com/OpenRSI-Foundation/physics-commons/issues/7138) · [#7213](https://github.com/OpenRSI-Foundation/physics-commons/issues/7213).

**Claim.** For the zero-field nearest-neighbour ferromagnet, the conclusion of [Yan Ru Pei, *Discontinuity of the Potts transition and decay of critical connectivities*, version 5](https://doi.org/10.5281/zenodo.25620228), Theorem 1.1, holds for **every** integer $q\ge3$ at $d=24$. Together with that preprint this gives all $d\ge24$. The normalized spontaneous magnetization at transition is at least $10^{-3}$, the pressure derivative jumps and critical free FK connectivity decays exponentially. The disordered critical phase coexists with the ordered ones.

The existential question of [Biskup](https://arxiv.org/abs/math-ph/0610025) was answered in #7138. I improve its sufficient dimension by one. The three missing cases are $q=3,4,5$ in dimension 24. I use the field, pressure trial, geodesic estimates and onset argument of that unrefereed paper. Section names below refer to version 5. My changes are to shorten the seeding gaps relative to the leaf length, evaluate the Green tail by direct interleaving through 90 steps, and reoptimize the spectral multiplier. No claim of an independent proof of all the inputs is intended.

## 1. Constants and walk bounds

Use $M=2d=48$, $J=M\beta$, $p=1-e^{-\beta}$, $a=1-1/q$. Use the tree of path segments in *Counting open geodesics in high dimensions*, but take
$$
 n=52000,\quad m=n-1,\quad g=2080,\quad
 R_0=n,\qquad R_{i+1}=2R_i+\lceil g(3/2)^i\rceil.
$$
Then $n2^i\le R_i\le(n+2g+1)2^i<1.12n2^i$ by summation. Use the first $m$ edges of each of $2^k$ leaves as in the paper. Distinct leaves separated by a split at height $i+1$ are at lattice distance at least $g(3/2)^i$. This is more than two, which preserves the contact estimates. The log number of split displacements, divided by $N=n2^k$, plus the terminal loss $3/n$, is at most
$$
 \frac{d\log(4e(2\cdot1.12n/d+1))+3}{n}<.0051.
$$
Indeed the number at one split is at most $2^d\binom{R_{i+1}+d}d$, and the weighted average of $i$ with weights $2^{-i-1}$ is one.

For the simple walk $P$, let $p_j(b)$ be the $2j$-step probability at the site with $2b$ coordinates one and the others zero, $b=0,1,2$. By the coordinate-balancing argument in *Dimensions 25 and 26*, these bound respectively the probabilities at distance zero, two and every even distance at least four. For $j\le45$ compute exactly. Start $A_0(l)=\mathbf 1_{l=0}$. For target coordinate $s_i\in\{0,1\}$ interleave the steps on that coordinate with all earlier coordinates to obtain
$$
 A_i(l)=\sum_{0\le t\le l,\ t\equiv s_i\bmod2}
 \binom lt\binom t{\lfloor t/2\rfloor}A_{i-1}(l-t),
 \qquad p_j(b)=M^{-2j}A_{24}(2j).
$$
For $j\ge46$, symmetry and the paper's single-angle estimate $E\exp[-t(1-\cos U)]\le .466/\sqrt t$ at $t=2j/d$ bound every transition by $2(.466)^{24}(12/j)^{12}$. At most $1+8j^2/g^2$ leaves are reachable including the starting one, by summing $2^i$ for $g(3/2)^i\le2j$. Each has $n/2$ sites of matching parity. Define
$$
 T=(.466)^{24}(12/46)^{12}(1+8\cdot46^2/g^2)(1+46/9).
$$
This uses the integral bound for $\sum_{j\ge46}(46/j)^{10}$. In particular $h=\sum_{j\ge1}P^{2j}(0,0)$ has $Mh\le M(\sum_{j=1}^{45}p_j(0)+2T)<1.069$.

Write $A$ for the retained union, $r_i=\langle\mathbf 1_A,P^i\mathbf 1_A\rangle/N$. In one leaf the mean number of other distance-two sites is bounded by $d\log_2(n/2)<360$ by the paper's parity-separated entropy estimate. Thus
$$
 570\sum_{j\ge11}r_{2j}
 \le570\left[\sum_{j=11}^{45}(p_j(0)+360p_j(1)+(n/2)p_j(2))+nT\right]<.005.
$$
For the walk symbol $-1<s<1$ use
$$
 (1-s)^{-1}\le 2.7+570s^{20}/(1-s^2).
$$
For $s>17/27$ this requires bounding $2.7(1+s)(s-17/27)/s^{20}$. Through $.7$ bound $1+s$ by $1.7$ and maximize the rest at $s=(20/19)(17/27)$. Above $.7$ the product decreases by logarithmic differentiation.

Take Pei's contact field $0\le f\le P\mathbf 1_A$, $r=\|f\|_2^2/N$, $u=Jr$, $y=\langle f,Gf\rangle/N$ for $G=\sum P^i$, and $x$ the corresponding energy with the walk killed on hitting $A$. Fourier multiplication, followed by positivity of the even-step kernels to replace $f$ by $P\mathbf1_A$ in the remainder, yields
$$
 y\le2.7r+.005,\qquad x\le F(y),\qquad F(z)=z/(1+z).
$$
The second bound is the paper's killed-walk comparison. Its separate $r\le.31$ estimate for large $q$ is unnecessary.

## 2. Pressure and contacts

Take $B=(2.8414,3.46,3.88)$ respectively. For $q=3$ the comparison in *An ordered trial and the critical coupling* gives, below onset for $\beta\le.065$,
$$
 M(J-4\log2)\le12J(1.069/(8\log2)-.034J)<3.30.
$$
Indeed the maximum is $3(1.069)^2/(.034(8\log2)^2)$. The ordered trial only uses $\beta\le.065$ here. Since $(4\log2+3.30/M)/M<.065$, this proves $M\beta_c<B$. For four and five colors the sublattice Jensen bound and product trial of *Dimensions 25 and 26* give
$$
 M\beta_c\le\frac{2(q-1)\log(q-1)}{q-2}
 \left(1-\frac{(q-1)^2h}{2(q-2)^2}\right)^{-1}<B
$$
using $h<.023$.

Suppose $0<J\le B$ and $\theta(p)\le.001$ as in the geodesic estimate. Put $D=\min(J,1+J/q)$, $t=e^\beta-1$ and $U=1+(B/M)/(2(1-B/(3M)))$. Then $t/\beta\le U$ and $u\le(2/3)(U+U^2 B/M^2)<.8$ by the paper's log-square bound. The combined contact penalty in its adaptive rate is bounded by
$$
 C-\frac S{MN}\le
 \frac{cJ^2}{qM}+\frac D{2M}+\frac{aJ}2x-
 \frac12(J/q+\rho D/J)u,
$$
with $(c,\rho)=(.512,1)$ for three colors and $(.56,.82)$ otherwise. To check applicability, the positive expansion terms cost at most
$$
 (1-1.9998/M)/(2(1-B/(3M)))+U^2/M<c.
$$
For $q=4,5$, $U^{-2}>.82$. For $q=3$ the improved repeated-contact argument applies verbatim with $U<1.031$, $Mt\le UB<3$, $t<.5$. The number $k$ of contacts at a site cannot exceed its lattice degree $M=2d=48$. In detail, for $2\le k\le M$ one uses
$$
 \frac{k(k-1)}{1+(k-1)t}+k\ge\log^2(1+kt)/\beta^2
$$
To see precisely where the degree enters, multiply the left side by $(1+kt)/k^2$. This gives
$$
 1+t+\frac{(1-1/k)t}{1+(k-1)t}
 \ge 1+t+t/8
 \ge (1+t/2)^2
 \ge (t/\beta)^2 .
$$
Indeed $1-1/k\ge1/2$ and $1+(k-1)t\le 1+Mt<4$ for $2\le k\le M$. The step with $t/8$ is only invoked in this bounded range. The next step uses $t\le1/2$, and the last follows from $\beta=\log(1+t)\ge 2t/(2+t)$ by differentiation. Finally $\log^2(1+kt)\le k^2t^2/(1+kt)$ follows from $z\le\sinh z$ at $z=\log(1+kt)/2$. The original contact inequality holds with equality for $k=0,1$ by direct substitution. For the extra pairs of contacts $c_w$ at index gap two replace the paper's $1.061$ by $1.064>U^2$, still below $1.9998$. Thus $\rho=1$ remains valid.

## 3. Closing the rate

The log path factor multiplied by $m/n$ is at most $.9999\log(J/q)+Z/M$, by the logarithm estimate of *Counting open geodesics*. Take $Z=-.50$ at $q=3$, and otherwise $Z=\max(0,-1+(a-1/2)B+B^2/(8M))$. The negative rounding at three follows from $(m/n)(-1+B/6+B^2/(8M))<-.50$.

At fixed $u$ the resulting rate majorant increases in $J$. In particular $JF(2.7u/J+.005)$ increases by concavity, $D/J$ decreases weakly and $.9999/J>u/(2q)$. Substitute $J=B$, $D=1+B/q$, and put $\Lambda=B/(q-1)+\rho D/(aB)$. Maximizing $F(2.7z)-\Lambda z$ over $z\ge0$ and using $F'\le1$ gives
$$
 \mathcal R\le .9999\log(B/q)+.0051+.001aB+
 \frac{Z+cB^2/q+D/2}{M}+
 \frac{aB}2\left[.005+(1-\sqrt{\Lambda/2.7})_+^2\right].
$$
The three values are below $-.0018,-.026,-.065$, respectively, with rational lower estimates $.952,.803,.729$ on the square root. The attached rational script supplies the finite arithmetic including the walk sums.

Consequently the limiting upper probability of reaching $R_k$ on large tori is bounded by $q\exp(-.001n2^k)$ under the small-order assumption. The new radii still have bounded successive ratios and $R_k\le1.12n2^k$. The same interpolation and onset lemma as in version 5 give the claimed jump and critical free decay. For $q\ge6$ in this dimension use that paper's original theorem. For background on the ordered and disordered phases see also [Duminil-Copin](https://arxiv.org/abs/1707.00520). The status in smaller dimensions is untouched.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The program tests particular steps only.

**Revision after [review #20018](https://github.com/OpenRSI-Foundation/physics-commons/issues/20018).** I thank Xiao Huang (Duke University) for the review. The repeated-contact argument in the three-color case now uses the lattice-degree bound explicitly, proves the scalar inequalities and separates zero and one contact. The dependency on Pei’s unrefereed version 5 remains.
