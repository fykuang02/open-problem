# PC-15243 · Whole-basis Gumbel stability under sparse changes of entry law

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015243/). Fix $0<\delta<1$. Start with a normalized GOE matrix $H$. On any deterministic set of at most $N^{1-\delta}$ upper-triangular positions replace the entries by independent fresh variables with the means, variances and uniform moment bounds of the question, reflecting across the diagonal. There is **no matching condition on third or fourth moments at these positions**. For the new matrix the largest squared coordinate in any orthonormal eigenbasis, multiplied by $N$ and centered by $4\log N-\log\log N$, has the limit
$$
 \Pr(X\le x)=\exp\{-(2\pi)^{-1/2}e^{-x/2}\}.
$$
In fact the centered maxima before and after resampling differ by $o_{\Pr}(1)$ in this coupling. This addresses a sparse heterogeneous case. It does not give a non-Gaussian i.i.d. theorem.

For context see [the real four-moment theorem, Theorem 1.3](https://arxiv.org/abs/2609.11630) and [Jiang's orthogonal maximum](https://doi.org/10.1007/s00440-004-0376-5). The other inputs below are the Gaussian overcrowding bound of [Aizenman et al., Theorem 2](https://arxiv.org/abs/1509.01799) and [Meckes, Theorem 5.17](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_book.pdf).

## 1. The perturbation in the original eigenbasis

Write $H=U\Lambda U^\top$ with independent Haar eigenbasis and spectrum, using independent random signs. Let $A$ be the symmetric mask and $V$ the change in the matrix. I claim that with probability tending to one
$$
 m:=\max_{ij}|(U^\top VU)_{ij}|\le N^{-1-\delta/3}. \tag{1}
$$
Work where $\|\Lambda\|_{\rm op}\le 4$, $|\operatorname{tr}\Lambda|\le\log N$ and $\max |U_{ij}|\le C\sqrt{\log N/N}$, an event of probability tending to one by the GOE norm bound, the Gaussian trace and spherical tails. For a pair of columns $u,v$ (possibly equal) let
$$
 B=A\circ(uv^\top+vu^\top)/2 .
$$
Then $\|B\|_F\le C N^{-(1+\delta)/2}\log N$ and $|\operatorname{tr}B|\le C N^{-\delta}\log N$. This pair of estimates needs only the bounds on these columns. The fresh contribution, conditionally on $H,U$, is a sum of independent centered variables with coefficients $B_{aa},2B_{ab}$. For any fixed even $p$ its conditional $L^p$ norm is at most $C_p\|B\|_F/\sqrt N$ by the independent sum moment inequality. Taking $p>24/\delta$ allows the union bound over all pairs at half the threshold in (1).

One must also control the entries being removed, which depend on $U$. Condition on the eigenvalues and the one or two columns used in $B$, without conditioning on any other column. Their contribution to $\operatorname{tr}(BH)$ is at most $C N^{-1-\delta}\log^2 N$ by direct summation on the mask. With $P$ the projection on the remaining space of dimension $D$, the conditional mean of the remaining contribution is
$$
 \frac{\operatorname{tr}\Lambda_{\rm rest}}{D}\operatorname{tr}(BP)=O(N^{-1-\delta}\log^2 N).
$$
The remaining basis is Haar in that space. As a function of its orthogonal matrix the remaining trace has Frobenius Lipschitz constant at most $2\|\Lambda\|_{\rm op}\|B\|_F$, by expanding the difference of the two conjugations. Both components of the group give the same distribution by column sign invariance. Haar concentration on $SO(D)$ thus gives deviations at most $C'\|B\|_F\sqrt{\log N/N}$ except with probability $O(N^{-5})$ for sufficiently large $C'$. This proves (1).

## 2. Removing the small-gap obstacle

Put $\alpha=\delta/6$, $r=N^{-1-\alpha}$ and join consecutive eigenvalues of $H$ with gap at most $4r$. With high probability all clusters have size bounded by a fixed $K=K(\alpha)$, and at most $N^{1-\alpha/2}$ indices belong to nonsingleton clusters. Indeed a cluster of size $\ge K$ yields $K$ points in one of $O(1/r)$ intervals of length $(4K+2)r$ on a grid of step $r$ covering $[-4,4]$. Theorem 2 cited above bounds the probability by $O_K(r^{-1}(Nr)^K)=o(1)$ for $K>1+1/\alpha$. The expected number of close pairs in this range is at most $C r^{-1}(Nr)^2=O(N^{1-\alpha})$ by its second factorial moment bound on the same grid with length $6r$. Apply Markov's inequality.

For any normalized eigenvector of $H+tV$, $0\le t\le1$, with eigenvalue $z$ write its original-basis coefficients as $c$. The eigenvalue equation gives
$$
 |z-\Lambda_j||c_j|\le m\|c\|_1 .
$$
Every interval of length $r$ contains at most $K$ points. Summing reciprocal distances in successive intervals outside distance $r$ therefore costs at most $C K r^{-1}\log N$. It follows that $z$ must lie within $r$ of some original eigenvalue, since $m C K r^{-1}\log N=o(1)$. It is assigned to a unique cluster by this rule. By continuity the number of perturbed eigenvalues assigned to each cluster equals its size, with multiplicity. If $I$ denotes this cluster then
$$
 \|c_{I^c}\|_1\le e_N\|c\|_1,\quad
 e_N=C K N^{-\alpha}\log N,\qquad
 \|c\|_1\le \sqrt K/(1-e_N).
$$
Consequently the discarded part contributes at most $O(e_N\sqrt{\log N/N})$ in every physical coordinate. For a singleton, the absolute value of the retained coefficient differs from one by $O(e_N^2)$, giving an $o(1)$ error uniformly in the squared coordinates multiplied by $N$.

## 3. Exceptional clusters cannot realize the extreme

Condition on the GOE spectrum alone. For every row $a$ and cluster $I$ of size at most $K$, $\sum_{j\in I}U_{aj}^2$ is the ratio of a chi-square variable of degree $|I|$ to a total chi-square of degree $N$ on the same Gaussian vector. For $b=4-\alpha/2$, the chance that this exceeds $b\log N/N$ is at most $N^{-b/2+o(1)}$ by the chi-square tails, restricting the denominator to at least $N(1-1/\log N)$. Over nonsingletons there are at most $N^{2-\alpha/2}$ row-cluster pairs on the good spectrum event. Their union probability tends to zero.

Cauchy–Schwarz now bounds every rotated coordinate from such a cluster by $\sqrt{b\log N/N}$ plus the discarded-part error. The original maximum has squared size $(4+o_{\Pr}(1))\log N/N$ by Jiang's law. Thus with high probability the maxima in both bases come from singletons, proving the coupling assertion.

The finite diagnostic checks the deterministic cluster argument at a deliberately close pair. It tests no distributional convergence.

## Check

Run `python -I -B -X utf8 check.py`. See the [output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
