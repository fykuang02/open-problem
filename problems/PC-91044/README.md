# PC-91044 · A spherical cap bound on two-port photon bunching

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091044/) · Partial result. The universal upper bound on the scaled optical prefactor below is 1.0722. The proposed value near 1.00651 remains possible.

## A finite charge-two packing inequality

For unit columns in $\mathbb C^2$ let $I(x)=\prod_i|u_i^*x|^2$ on $\mathbb{CP}^1$ with invariant probability. For $n\ge2$, I obtain

$$
 \log D_n:=\log(e^n\mathbb E I)
 \ \ge\ B_n:=
 -\log\!\left(\frac45+\frac15(1-1/n)^{-n}\right)
 +\frac{\log(5(1-1/n))}{4-5/n}.
$$

This holds for every configuration, with a further penalty for repeated or close rays below. The spherical formulation is related to [Bombieri-type inequalities](https://arxiv.org/abs/2507.20303) and [exponential Green energies](https://arxiv.org/abs/2610.15004). The proof is independent of the optical asymptotics.

Using the reduction of [proposal #9359](https://github.com/OpenRSI-Foundation/physics-commons/issues/9359), [§§1–7 of the pinned proof](https://github.com/DelicateNorman/two-mode-bunching-limit/blob/ddd9474e8712ee51fbae52af0417f4cc0038a825/proof.tex), the packing constant satisfies

$$
 \Theta=\lim_{n\to\infty}\min D_n
 \ge\frac{5^{1/4}}{4/5+e/5}>1.1128,\qquad
 \lim_{n\to\infty}n(2/e)^nR_n
 =\frac{(9/8)^{3/2}}{\Theta}<1.0722.
$$

This makes the strict inequality $\Theta>1$ in that proof quantitative without assuming triangular order.

## Proof by mixing a ray with a circle

Set $y=1/n$. Given $x$ choose a unit $x^\perp$ orthogonal to it and average over the circle $x'=\sqrt{1-y}\,x+e^{i\alpha}\sqrt y\,x^\perp$ with uniform $\alpha$. Both $x$ and $x'$ have the invariant marginal law. Write $s_i=|u_i^*x|^2$. Each $s_i$ is uniform on $[0,1]$, as follows by normalizing two independent complex Gaussians. In particular $\mathbb E\log I=-n$.

Let $J(x)$ denote the circle mean of $I(x')$. By the mean of $\log|A+Be^{i\alpha}|^2$ being $\log\max(|A|^2,|B|^2)$, followed by arithmetic-geometric mean,

$$
 J(x)\ge I(x)(1-y)^n\prod_i T_i,\qquad
 T_i=\max\left(1,\frac{y(1-s_i)}{(1-y)s_i}\right).
$$

Null sets with $I(x)=0$ may be omitted. For $0<\omega<1$, mix $(1-\omega)I(x)+\omega J(x)/(1-y)^n$. The log of its mean bounds the mean of its log from above. Therefore with $L(t)=1-\omega+\omega t$,

$$
 \log D_n+\log(1-\omega+\omega(1-y)^{-n})
 \ge \mathbb E\log L\!\left(\prod_i T_i\right)
 \ge \sum_i\mathbb E\log L(T_i).
$$

Indeed $L(uv)-L(u)L(v)=\omega(1-\omega)(u-1)(v-1)\ge0$ for $u,v\ge1$. This step handles dependent factors without assuming that the caps are disjoint.

Only $s_i<y$ contributes. With $a=\omega/(1-y)$ and $s_i=yt$,

$$
 \sum_i\mathbb E\log L(T_i)=
 ny\int_0^1\log(1-a+a/t)\,dt
 =\frac{a}{1-a}\log(1/a)
$$

with the value one by continuity at $a=1$. Taking $\omega=1/5$ proves the result.

## A penalty for paired zeros

For any matching of the labels, first group each matched pair and keep the exact factor $L(T_iT_j)$. The lower bound gains

$$
 \sum_{\{i,j\}\text{ matched}}\mathbb E
 \log\!\left(\frac{L(T_iT_j)}{L(T_i)L(T_j)}\right).
$$

Each contribution is nonnegative and is positive when the two caps intersect with positive area. For $m$ disjoint identical-ray pairs the extra term is at least $m C_n/n$, with

$$
 u_n(t)=\frac{1-yt}{(1-y)t},\qquad
 C_n=\int_0^1\log\frac{L(u_n(t)^2)}{L(u_n(t))^2}\,dt
 \longrightarrow \arctan 2-\tfrac12\log 5.
$$

The log ratio is bounded by $\log 5$, so dominated convergence applies. The limiting integral is the integral of $\log(1+4t^2)-2\log(1+4t)+\log5$, giving the stated value. Consequently a sequence with $\liminf 2m/n\ge0.42$ has $\liminf D_n>1.1858$, above the triangular competitor (less than 1.1856). Such repeated columns cannot minimize the spherical quantity asymptotically. The bound does not exclude irregular simple zeros from improving on the triangle.

Run `python -I -B -X utf8 check.py` for the [rational checks](check_output.txt). The code bounds $\pi$ by Machin's arctangent identity. For $q=e^{-2\pi Y}$ it keeps the first triangular product factor $1+q$ and bounds the remaining product from below by $1-q^2/(1-q)$. No claim of a minimizer classification is made.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
