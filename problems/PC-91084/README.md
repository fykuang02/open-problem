# PC-91084 · A diameter cutoff of 8.5 for the quantum-walk swallowtail

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091084/) · Partial result. I reduce the diameter cutoff of 800 in §8 of the [proposal's proof](https://github.com/DelicateNorman/quantum-walk-front-phase/blob/64738310e236064035885241de001e4d04db4173/proof.tex) to $17/2$. At fixed root centroid this cuts the three-dimensional gap search volume by a factor exceeding 800,000. The remaining compact search is unresolved.

## Comparison to a symmetric trial

Following [proposal #9438](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438) write

$$
 P(x)=x^5/5+ax^3/3+bx^2/2+cx,\qquad
 I=\int_{\mathbb R}e^{iP(x)}dx=2\pi F(a,b,c).
$$

I prove the following inequality independent of the proposal's asymptotic reduction. If $P'$ has four distinct real roots of diameter at least $17/2$, then $|I|\le 3.84337$. At $(a,b,c)=(-17/5,0,61/50)$ one has $I>3.86$. Thus the claim about maximizers follows using the four-real-root result in §§6–7 of the proposal. That note relates the scaled phase defect to $6^{3/5}|b|/4$ at the maximizing parameters. This calculation alone does not force $b=0$.

The trial is elementary. On $[-31/10,31/10]$ the degree-118 cosine Taylor polynomial evaluated at $P(x)$ integrates to more than $3.93$ by the rational code below. This polynomial is a global lower bound for cosine, by successive double integration starting with $\cos t\le1$. On the tails $P'$ is monotone with magnitude exceeding 60, so the combined error is at most $4/60$ by integration by parts. Oddness of $P$ makes $I$ real.

## An upper bound by random phase lengths

Write $r_1<\cdots<r_4$ for the roots, $p=P'$. Each finite gap contains exactly one root of $p'$ by interlacing. Cut there and at the four $r_i$. The resulting eight branches start at a root of $p$, with $|p|$ increasing as one moves away from that root. On a branch the phase increment in absolute value, $s$, is a monotone coordinate. The length element is $w(s)ds$ with $w=1/|p|$ decreasing, extended by zero at the far end of a finite branch.

Introduce a random threshold $T$ with survival probability $\cos(s/2)$ for $0\le s\le\pi$, zero thereafter. It has mean two. Let $E$ consist of the initial pieces $s\le T$ of the eight branches. Then

$$
 |I|\le {\mathbb E}|E|.
$$

Indeed on a phase interval $[0,u]$ the unweighted oscillatory integral has modulus at most $2\sin(\min(u,\pi)/2)$, the integral of the survival probability up to $u$. Decompose a decreasing weight into superlevel intervals, use the triangle inequality, and sum over branches. One can first truncate the unbounded intervals and then pass to the limit by the oscillatory tail bound. This keeps the locations and phase budgets of all eight pieces.

For a consecutive block of $k$ roots, denote the union of its pieces by $E_k$. The expected integral of $|p|$ over $E_k$ is at most $4k$ by the definition of $T$. Suppose each external root stays at distance at least $d_j>0$ from these pieces for every threshold. Then

$$
 {\mathbb E}|E_k|\le
 \left(\frac{k\,4^{k+1}}{\prod_{j\text{ external}}d_j}\right)^{1/(k+1)}.
 \tag{1}
$$

To prove it, on any measurable set $A$ of finite length $m$,

$$
 \int_A \prod_{i=1}^k|x-y_i|\,dx\ \ge\ m^{k+1}/4^k\qquad(k=1,2,3).
$$

The 1-Lipschitz map $x\mapsto |A\cap(-\infty,x]|$ sends restricted length to Lebesgue measure on $[0,m]$. Contract both the roots and the variable by this map. On $[-1,1]$ the monic polynomial of minimal integral absolute value is $2^{-k} U_k$, with $U_k(\cos t)=\sin((k+1)t)/\sin t$. Indeed its sign annihilates lower-degree polynomials, since after multiplication by $\sin t$ they are sums of sine modes of orders at most $k$, orthogonal to the sign of $\sin((k+1)t)$. The integral of $|U_k|$ is two. Scaling proves the bound. Apply this to the block, multiply by the external distances, take expectations and use Jensen to give (1).

## Exact finite exclusion of the exterior

The certificate uses lower bounds on gaps, so it also covers arbitrarily large controls. Given actual gaps of sum at least $17/2$, floor each after multiplication by 16. The resulting nonnegative integers sum to at least 133. Reduce some of them further to get a triple summing to 133. It suffices to treat each such triple divided by 16 as componentwise lower bounds. Reflection allows the first integer to be at least the last.

For each lower-bound configuration call the root locations $x_i$, with $x_1=0$. For a branch starting at $r_i$ in direction $e=\pm1$ toward the next root, find $u\le x_{i+e}-x_i$ in the positive direction (use absolute gap in either direction) for which

$$
 \int_0^u t\prod_{j\ne i}\big(|x_i-x_j|-\operatorname{sgn}((j-i)e)t\big)\,dt
 >22/7 .
$$

The actual phase increment out to distance $u$ can only be larger, because each factor is nonnegative and actual gaps dominate the chosen ones. Thus the branch piece ends within $u$, either by reaching the threshold or by ending at the cut. If there is no such certificate, skip blocks relying on this estimate. For every block bounded on the left by an external root use this estimate at its leftmost root in the negative direction. All other pieces of the block lie to the right of that leftmost root except its own negative branch. Subtract $u$ from each lower-bound distance to an external root on the left. Treat the right end in the same way. At an unbounded end no external distance is required on that side.

The [integer checker](check.py) uses multiples of $1/256$ for $u$. It skips nonpositive distances, evaluates (1) rounded up to multiples of $10^{-5}$, and uses the least sum over partitions into blocks of sizes 1–3. A sentinel of 99 for an unavailable bound is harmless because every accepted sum is below four and uses only finite certified costs. The worst sum is $384337/100000$, at gap indices $(81,24,28)$ up to reflection. Run `python -I -B -X utf8 check.py` with Python 3.9+ for the [results](check_output.txt).

For context see [Bhandari and Durganandini on complex hopping](https://arxiv.org/abs/2101.11240), [DLMF §36.2 on the swallowtail](https://dlmf.nist.gov/36.2), and [Rogers on sharp sublevel methods](https://arxiv.org/abs/math/0311013). The reduction here uses a distribution of phase budgets and a blockwise integral bound. It does not rely on a numerical search for stationary controls.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
