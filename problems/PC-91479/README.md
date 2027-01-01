# A sharp reciprocal-detuning penalty for four traps near a half ring

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91479](https://openrsi.foundation/openrsi-physics/commons/p/PC-091479/). Related threads include [#14371](https://github.com/OpenRSI-Foundation/physics-commons/issues/14371) · [#15390](https://github.com/OpenRSI-Foundation/physics-commons/issues/15390) · [#15492](https://github.com/OpenRSI-Foundation/physics-commons/issues/15492) · [#16615](https://github.com/OpenRSI-Foundation/physics-commons/issues/16615).

## Dependence on prior work

This is a **conditional extension** of the [proposed unrestricted solution, #15492](https://github.com/JRMark-Lab/openphysics/blob/5634d028a4ec7e78fd057969493fef11819e427f/PC-91479/proof.md), here called P. I take as inputs its spectral estimates, packing inequalities, lattice motion argument and propagation tests, with the parameter substitutions specified below. I have not independently certified P. For context see the [order-law proof of Zhang and Cui](https://github.com/DelicateNorman/slowest-quantum-ring-mode/blob/ea26cbd25eb1378fb8d082e5305556edfc1796bb/proof.md), [Xie's restricted prefactors](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91479/README.md) and the formulation review #16615. Those strength-floor and leading gap constraints differ from the finer detuning considered here.

[u9lyfish's 30 December 2026 comment on #15492](https://github.com/OpenRSI-Foundation/physics-commons/issues/15492#issuecomment-8233117893) already states the necessity of $\operatorname{dist}(1/(2|\alpha-1/2|),2\mathbb Z)\to0$ for the unrestricted prefactor as part of a broader criterion. I credit that observation to u9lyfish. My contribution here is the conditional sharp value $T_r$ at **positive** limiting detuning $r$ and matching sequences for those $r$. I include $r=0$ for normalization and comparison.

## Statement

Consider the four-site absorption problem on an odd ring with unit hopping. Use P's ordering with the two strongest traps at $0,u$ in either order, then the third at $v$ and the weakest at $w$, with $0<u<v<w<N$. Restrict to sequences with $v=o(N)$ and $\alpha=(w-v)/(N-v)\to1/2$. Define
$$
 n=N^{1/7},\quad
 W_N=\frac{N^{15/7}}{2\pi^2}\min_\lambda(-\Im\lambda),\qquad
 K_N=\frac{1}{|2\alpha-1|}=\frac{N-v}{|2w-v-N|},\qquad
 r_N=\operatorname{dist}(K_N,2\mathbb Z).
$$
Use $r_N=1$ at exact equality of the long arcs. Under the P inputs, if $r_N\to r\in[0,1]$ then
$$
 \limsup W_N\le T_r=\left(\frac{16384}{5[8-(1-r)^2]}\right)^{1/7}. \tag{1}
$$
For every $r$ there is a sequence at **all sufficiently large odd sizes** with $r_N\to r$ and $W_N\to T_r$. For comparison, the necessity already given by u9lyfish also follows by subsequence extraction from (1). Every asymptotically unrestricted optimizer must have $r_N\to0$, since P Section 8 already forces half-ring geometry and $T_0$ is its unrestricted answer. Equivalently the long-arc fraction must take the form
$$
 \alpha=\tfrac12\pm\frac1{2K}+o(n^{-2})
$$
for even positive integers $K\asymp n$. The new quantitative information is the loss $T_0-T_r$ at fixed $r>0$. P's leading limit for $n|\alpha-1/2|$ alone cannot detect it.

## Upper bound

Take a subsequence approaching a positive limsup $W$. P Sections 2–4 give finite positive subsequential limits $b=\lim n^6\gamma_w$, $y=\lim n^4\gamma_v$, with
$$
 b\le 8/W,\qquad yb\ge 5W^3/16.
$$
Use P's cost rule at every threshold below $W$ and pass to $W$. In the lattice
$$
 \left\{\left(\frac{q}{n\sqrt{y_N W}},\sqrt{b_N/W}\ n(q\alpha-l)\right):q,l\in\mathbb Z\right\},
 \quad b_N=n^6\gamma_w,\quad y_N=n^4\gamma_v ,
$$
every nonzero bounded vector sequence has limiting lower squared length at least $1/2$, improved to $1$ for growing $|q|$. The limiting squared covolume is
$$
 D=\frac b{y W^2}\le\frac{1024}{5W^7}.
$$
Pass to a limit of shortest squared lengths. If it is at least one then $D\ge3/4$ by planar lattice reduction (project perpendicular to a shortest vector, then lift the complementary generator to height at most half that length). This is stronger than required.

Otherwise the shortest vectors have bounded $q$ by the cost rule. Extract a constant positive $q$ after reversal. Necessarily $l=q/2$, and primitivity forces $q=2$. This also excludes exact equality of the arcs on this subsequence. Thus
$$
 S=\lim (b_N/W)n^2(2\alpha-1)^2\in[1/2,1),\qquad
 K_N/n\to\sqrt{b/(WS)} .
$$
Choose the positive odd integer $Q$ closest to $K_N$. Then $|Q-K_N|=1-r_N$, and taking $l=(Q+\operatorname{sgn}(2\alpha-1))/2$ gives exactly $|Q\alpha-l|=(1-r_N)/(2K_N)$. This growing vector forces
$$
 1\le D/S+S(1-r)^2/4 .
$$
Since $S-S^2(1-r)^2/4$ increases on $[1/2,1]$, it follows that $D\ge[8-(1-r)^2]/16$. Combining bounds proves (1).

## Matching construction and parameter checks

Fix $T=T_r$, $b=8/T$, $y=5T^3/(16b)$ and both strong strengths equal to 2. These satisfy
$$
 yb=5T^3/16,\qquad
 \frac{b^2}{4yT}=1-\frac{(1-r)^2}{8},\qquad
 \frac1{bT}=\frac18 . \tag{2}
$$
Use P Sections 5–6 with $u$ a power of two in $[n^{7/4},2n^{7/4}]$, $v$ odd in $[n^{9/2},2n^{9/2}]$. Instead of its even $K$, let $K$ be an even integer nearest to $bn/2$ **plus $r$** (round first, then add). Center the allowed integer choices of $w$ by
$$
 |w-v-(N-v)(1/2+1/(2K))|\le\epsilon n^5.
$$
Here are the input checks for using P with this shifted center.

* P Section 6.1 uses the two three-dimensional covolumes $\sqrt{yb}$ and the vector $e=(0,0,2/\sqrt b)$ of squared norm $T/2$. These identities persist. The projected target Gram matrix with diagonal $7T/8$ and off-diagonal $3T/8$ has determinant $5T^2/8$, as required. The two lifted heights are $|e|/2$.
* For fixed $\epsilon>0$, the estimate in P Section 6.2 for the second lattice uses $\xi=(w-u)/(N-u)=1/2+(1/b+o(1))/n$ at small indices and the conditional interval length comparable to $\epsilon q n^{-2}$ at larger ones. For the third lattice the conditional short-interval count allows arbitrary starting point. These facts are unchanged, including the meshes and the powers of two in $u$. In Section 6.3 the small translations in $v,w$ have the same scales and boundary losses since $K\sim bn/2$ is independent of $v$. The lattice shears only rescale by fixed positive constants as $b,y$ change. Thus the support and diagonal selection argument of P yields $B_n,C_n$ of P (9) tending to the same type of target with these parameters and $\epsilon\downarrow0$. This step relies on P's proof, not solely on the statement of its prefactor.
* The resulting $\alpha=1/2+1/(2K)+o(n^{-2})$ gives $K_N=K+o(1)$. For the first lattice take any growing positive $q$ of bounded cost. Necessarily $q=O(n)$ and $q=Kj+O(1)$ with bounded integer $j=2l-q$ of the same parity as $q$. Growth excludes $j=0$. For $j\ge2$ the first squared coordinate alone, divided by $T$, has lower limit at least $4[1-(1-r)^2/8]>1$. For $j=1$ the distance $|q-K|$ is at least $1-r$ by parity. By (2) the normalized squared cost has lower limit at least
$$
 1-(1-r)^2/8+(1-r)^2/8=1 .
$$
This replaces precisely the growing-harmonic test P (12).

Finally the two long lengths still have fractions $1/2\pm1/(bn)+o(n^{-1})$. The bounded-frequency determinant in P Section 7 gives scaled widths $8k^2/b\ge T$ for positive integer $k$. The growing-frequency propagation estimates there use fixed positive $b,y$, the same short-gap scales, and the three lattice exclusions just checked. In the three ranges $m=O(n)$, $n\ll m=O(n^3)$, and $m\gg n^3$ respectively they would produce growing vectors of squared cost below $T$ by a fixed margin if the width were below $T$ by that margin. This completes the matching conditional lower bound.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) check specific steps only. See the [redacted research summary](log.md).
