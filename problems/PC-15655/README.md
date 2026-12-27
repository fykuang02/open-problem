# PC-15655 · An edge energy versus block concentration inequality for real Gaussian bands

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015655/). In the real periodic block model let $p_i$ be the squared norm of a real unit vector $u$ on block $i$. There are numerical constants $c,C>0$ such that for $n\ge3$ and $t\ge0$ the following holds simultaneously for all such vectors with probability at least $1-2e^{-t}$,
$$
 |u^\top H u|+c\big(\max_i p_i-1/n\big)^4
 \le 2+C\sqrt{(\log(2n)+t)/W}. \tag{1}
$$
In the question's edge window $||\lambda|-2|\le C_0 W^{-4/5}$, this gives
$$
 \max_i p_i \le 1/n+C_{C_0}\big[(\log(2n)+t)/W\big]^{1/8}. \tag{2}
$$
In particular, if $n$ is polynomially bounded in $W$ and $W\ll N^{5/6}$, every spatial interval carrying half of an edge eigenvector's mass has length at least $c'W^{9/8}/(\log W)^{1/8}$ with high probability. The same bound applies to real linear combinations of eigenvectors near the same edge. An interval of length $s$ intersects at most $s/W+2$ blocks, and $n\gg W^{1/5}$ in this regime.

**Scope.** This controls concentration from below in length. The requested exponential localization upper bound and the exponent $6/5$ remain open here. See [Fan and Zou](https://arxiv.org/abs/2609.23389) for the ensemble, [Drogin](https://arxiv.org/abs/2508.05802) for one-dimensional localization and [Yang and Yin](https://arxiv.org/abs/2505.11993) for the complex Gaussian edge. I adapt the Gaussian comparison principle in [van Handel, Lemma 4.6 and proof of Theorem 4.1](https://arxiv.org/abs/1502.05003). The step used for the mass bound is to retain a deterministic deficit in that comparison instead of taking a global norm bound.

## 1. Gaussian comparison with a deterministic penalty

Write $A$ for the matrix with ones on the diagonal and at adjacent positions on the ring, $S=A/3$, and define
$$
 D(p)=\sum_i(\sqrt{p_i}-\sqrt{(Sp)_i})^2 .
$$
Let $g_i$ be independent standard Gaussian vectors in $\mathbb R^W$ and $h_i$ independent standard scalar Gaussians, independent of the $g_i$. With $u_i$ denoting the block, compare
$$
 X_u=u^\top Hu,\qquad
 Y_u=\frac2{\sqrt{3W}}\sum_i\sqrt{(Ap)_i}\,g_i^\top u_i
       +\frac1{\sqrt{3W}}\sum_i h_i p_i .
$$
I give the increment calculation to fix all constants, including the diagonal variance. For a second unit vector $v$ put $q_i=\|v_i\|^2$, $z_i=u_i^\top v_i$, $a_i=\sqrt{(Ap)_i(Aq)_i}$. Then
$$
 \frac{3W}{2}\mathbb E(X_u-X_v)^2
 \le p^\top Ap+q^\top Aq-2z^\top Az .
$$
Equality would hold for doubled diagonal variance, so the model's actual variance gives the inequality. For $Y$, the same scaled quantity equals
$$
 2p^\top Ap+2q^\top Aq-4z^\top a+\tfrac12\|p-q\|^2 .
$$
To see dominance write $z=b-d$ for its positive and negative parts, both nonnegative. In the difference of the two displayed right sides, replacing $z$ by $b$ decreases the expression by
$$
 2d^\top Ad+4d^\top(a-Ab)\ge0 ,
$$
using $b_i\le\sqrt{p_i q_i}$ and Cauchy–Schwarz. Next $a\le A(p+q)/2$ componentwise. Thus with $m=(p+q)/2$ the difference is bounded below by
$$
 2(m-b)^\top A(m-b)+\tfrac12(p-q)^\top(A+I)(p-q)\ge0.
$$
Here $m-b\ge0$, $A$ has nonnegative entries and $A+I$ is positive semidefinite by the cycle Fourier transform.

Sudakov–Fernique with common deterministic offset $D(p)$ gives
$$
 \mathbb E\sup_u(X_u+D(p))\le \mathbb E\sup_u(Y_u+D(p)).
$$
The offset version follows by the same Gaussian interpolation of the logarithm of the sum of exponentials on finite nets, since the Hessian involves only the probability weights, followed by the compact limit. Pointwise, with $Z=\max_i(\|g_i\|-\sqrt W)_+$,
$$
 Y_u\le 2(1+Z/\sqrt W)\sum_i\sqrt{p_i(Sp)_i}+\frac{\max_i |h_i|}{\sqrt{3W}} .
$$
The first term without the fluctuation equals $2-D(p)$. The expected maxima of the Gaussian fluctuations are $O(\sqrt{\log(2n)})$ by Gaussian concentration and $\mathbb E\|g_i\|\le\sqrt W$. Finally the random supremum for $X$ is $\sqrt{2/W}$-Lipschitz in independent standard Gaussians, since the coefficient norm squared for each $u$ is bounded by $2p^\top Ap/(3W)\le2/W$. Gaussian concentration and the same argument for $-H$ now yield the claimed right side of (1) with penalty $D(p)$.

## 2. From block smoothing to interval mass

Put $\Delta=\|p-Sp\|_1\le 2\sqrt{D(p)}$ by Cauchy–Schwarz. The periodic differences $d_i=p_i-p_{i-1}$ sum to zero and satisfy $\sum_i |d_{i+1}-d_i|=3\Delta$. Hence $\max_i |d_i|\le3\Delta$. Averaging the $k$ successive values starting at a maximizer yields
$$
 \max_i p_i\le 1/k+3(k-1)\Delta,\qquad 1\le k\le n.
$$
For $0<\Delta\le1$ take $k=\min(n,\lceil\Delta^{-1/2}\rceil)$, obtaining $\max_i p_i\le1/n+4\sqrt\Delta$. The zero and large cases are immediate. This proves (1), then (2) by the edge Rayleigh quotient. A real orthonormal eigenbasis always exists, and complex combinations on the same side obey (2) by taking the weighted average of the real and imaginary block probabilities after normalization.

The finite diagnostic checks the comparison including sign-changing block overlaps and the deterministic mass inequality. It is independent of edge eigenvalue sampling.

## Check

Run `python -I -B -X utf8 check.py`. See the [output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
