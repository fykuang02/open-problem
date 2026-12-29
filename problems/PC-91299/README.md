# A uniform strict improvement of the global Coulomb-chain factor 64/27

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91299](https://openrsi.foundation/openrsi-physics/commons/p/PC-091299/) · Partial result for review

## Claim

Let $g_N$ denote the infimum of the squared ratios $\beta$ for which the axial chain minimizes the energy among all configurations. In the notation of the question, for every $N\ge6$,

$$
 b_N\le g_N\le(64/27-10^{-37})b_N .
$$

The number is chosen for a transparent margin. The point is to exclude a sequence approaching the pairwise constant. The estimate is far from proving equality of the thresholds.

## Scaling and the scalar deficit

Set $a=\min(q_{i+1}-q_i)$, $u=q/a$, $w=x/a$, $v=y/a$ after sorting the competitor by $x$ with any tie order. Write $d=u_j-u_i\ge j-i$ for $i<j$, $X=(w_j-w_i)/d$, $Y=(v_j-v_i)/d$, $r=(X^2+Y^2)^{1/2}>0$, $t=X/r$. Put $c=32/27$, $B=a^3 b_N$, $Q=\sum_{i<j}(v_j-v_i)^2/d^3$, and

$$
 F=1/r-2+X+cY^2,\qquad
 D=\tfrac12 a^3\|w-u\|^2+\sum_{i<j} F/d.
$$

The force equation $a^3u_i=\sum_{j\ne i}\operatorname{sgn}(u_i-u_j)/|u_i-u_j|^2$ gives exactly

$$
 a(V_\beta-E_0)=D+c(B\|v\|^2-Q)+(\beta/b_N-2c)B\|v\|^2/2.
$$

By a test on a minimum gap and the row-sum bound, $2\le B\le4\sum_{m\ge1}m^{-3}\le6$. Also

$$
 F=t(r-1)^2/r+(1-t)c(r-3/4)^2(r+3/2)/r+c r^2 t(1-t).
$$

Use $\epsilon=10^{-24}$. Two consequences are useful.

1. When $F<\epsilon Y^2$, we have $Y\ne0$ and $t<2\epsilon$ by the last term. The middle term gives $|r-3/4|\le2\sqrt\epsilon\,r$. Thus $X<3\epsilon$ and $0.749<|Y|<0.751$.
2. When $F<\epsilon$, either $|X-1|,|Y|<10^{-11}$ or $X,||Y|-3/4|<10^{-11}$. Indeed for $t\ge1/2$ the first term forces $1/2<r<2$ and $|r-1|\le2\sqrt\epsilon$. The last gives $Y^2\le4\epsilon/c$. For $t<1/2$ the middle term forces $|r-3/4|\le2\sqrt\epsilon$ and the last gives $X^2\le\epsilon/c$. These give the stated component bounds.

## A block cannot isolate a short gap

Suppose $a^3<10^{-12}$. Every pair with $d\le4$ is contained in a consecutive block of 64 sites with diameter at most $R=10^8$ in $u$. Start from the interval of the pair and append one adjacent site at a time across a gap at most $T=R/64$. If the process stalls at $m<64$, its diameter is at most $R$ and both exterior gaps, if present, exceed $T$.

On the block the exterior force has derivative in magnitude at most
$4\sum_{k\ge0}(T+k)^{-3}\le6/T^2$ by unit spacing. Subtract the block average from the force equation and sum over the block up to and including the left endpoint $i$ of the original pair. The internal forces have zero block average and the cut sum has magnitude at least $1/16$, since every crossing force has the same sign. The trap and exterior variations together are at most
$64R(10^{-12}+6/T^2)<1/16$, a contradiction. This also handles a cut in the whole chain.

## Summing the near-equality cases

The contribution to $Q$ from edges $d>4$ is at most $4\sum_{k\ge4} k^{-3}\|v\|^2\le(3/16)\|v\|^2$, grouping distances on each side in unit bins. Among short edges, those with $F\ge\epsilon Y^2$ contribute at most $D/\epsilon$. Each remaining short edge has $(v_j-v_i)^2<10$ by consequence 1.

If $a^3\ge10^{-12}$, each such remaining edge has $|(w_j-u_j)-(w_i-u_i)|>0.99$ and thus costs at least $0.49$ in the sum of squared displacements of its endpoints. Each site belongs to at most eight short edges, so their remaining contribution is at most $400\cdot10^{12}D$.

Otherwise choose one block as above per remaining edge. Each site, and hence each particular pair of sites, belongs to at most $4\cdot127=508$ chosen blocks counted with multiplicity, since a starting left endpoint is within 63 indices and has at most four choices of right endpoint. If some pair in the chosen block has $F\ge\epsilon$, charge the edge's contribution to this witness. Together these charges cost at most $5080 R D/\epsilon$.

In each other block all pairs satisfy consequence 2, with absolute errors at most $10^{-3}$ after multiplying by distance. The selected edge is vertical to that accuracy. Each third point must have both its connections to the selected endpoints vertical. Two horizontal connections would make the selected vertical displacement at most $0.002$, and one of each would make the selected horizontal displacement at least $0.998$. It follows that all points have horizontal coordinates within $0.001$ of the first endpoint, so every mutual connection is vertical. Their vertical positions are pairwise separated by at least $0.7$. Sorting these positions and using the pairwise formula for variance gives

$$
 \sum_{\rm block} v_i^2\ge (0.7)^2\,64(64^2-1)/12>10^4 .
$$

All such edges together therefore contribute at most $(5080/10^4)\|v\|^2$. Combining both regimes and the tail proves

$$
 Q\le 0.70\|v\|^2+6\cdot10^{35} D .
$$

If $Q\ge1.70\|v\|^2$, then $D\ge10^{-36}\|v\|^2$. Otherwise $c(B\|v\|^2-Q)\ge0.30c\|v\|^2$. As both deficits are nonnegative, the energy identity at $\beta/b_N=2c-10^{-37}$ proves the upper bound. The transverse Hessian gives the lower bound by a small displacement.

## Attribution and checks

[Zhang and Cui, #11850](https://github.com/OpenRSI-Foundation/physics-commons/issues/11850) gave the global factor 64/27 and the scalar comparison. [#13049](https://github.com/OpenRSI-Foundation/physics-commons/issues/13049) treats a transverse strip at the exact threshold for large N. The present estimate changes the global factor without a strip hypothesis.

For the local instability context see [Fishman et al.](https://arxiv.org/abs/0710.1831). The argument below the original global factor uses no continuum-density model.

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The check uses rational arithmetic for the quantitative margins in the proof. No numerical optimization over configurations is invoked.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
