# PC-8159 · A radial certificate for exact unit-step correlations

**Partial answer to [the terminal-intensity problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008159/).** Write $V=|B(0,D)|$. I obtain translation-invariant simple processes with the specified pair function and no singular contact measure whenever
$$
 \rho V\le
 \begin{cases}
 1041/2000=0.5205 & d=2,\\
 961/2000=0.4805 & d=3 .
 \end{cases} \tag{1}
$$
These are lower bounds on realizable intensities. The target is $\rho V=1$, which remains open here in both dimensions.

The construction uses the product hierarchy of [Kuna, Lebowitz and Speer, Sec. 3](https://arxiv.org/pdf/math-ph/0612075#page=8), equivalently [Shearer's process](https://www.cambridge.org/core/journals/advances-in-applied-probability/article/abs/shearers-point-process-the-hardsphere-model-and-a-continuum-lovasz-local-lemma/11CE8EB91F2EF2090FC7337F5DED0FA5). The usual $1/e$ bound for this hierarchy can already be improved by hard-sphere cluster expansions. In particular [Fernández, Procacci and Scoppola, p. 4](https://arxiv.org/pdf/0705.1658#page=4) report $0.5107$ in the plane. The radial deletion step is related to the damping procedure in [Michelen and Perkins](https://arxiv.org/pdf/2109.01094#page=6). Here I retain the radius of the preceding deleted ball and certify strict inequalities for negative activity by integer arithmetic. No optimality within the hierarchy is asserted.

## 1. The positivity test

Scale $D=1$. Put $H_n(x_1,\ldots,x_n)=\prod_{i<j}\mathbf1_{\{|x_i-x_j|\ge1\}}$, with $H_0=1$. For bounded measurable $A$ consider
$$
 Z(A,u)=\sum_{n\ge0}\frac{(-u)^n}{n!}\int_{A^n}H_n .
$$
This is a polynomial by packing. It suffices to prove $Z(A,\rho)>0$ for every bounded $A$. Indeed the densities for exactly $n$ points in a window $\Lambda$, integrated on $\Lambda^n$ with divisor $n!$, are then
$$
 \rho^n H_n(x_1,\ldots,x_n)
 Z\left(\Lambda\setminus\bigcup_i B(x_i,1),\rho\right).
$$
They are nonnegative. Integrating over extra points to recover the factorial moment densities cancels all terms with a positive number $j$ of extra variables by $\sum_k(-1)^k\binom jk=0$. The remaining densities are precisely $\rho^n H_n$, including normalization at $n=0$. The same finite inversion determines each window law uniquely from its factorial moments. This proves consistency under restriction, so extension along growing boxes gives the required process. Invariance follows from uniqueness and the invariant moment densities. The pair density is absolutely continuous.

## 2. A one-variable inequality

For a fixed large box $\Lambda$ and $u\ge0$ where all $Z(A,u)$ for $A\subset\Lambda$ are bounded uniformly away from zero, write
$$
 P(x,A,u)=\log\frac{Z(A\setminus B(x,1),u)}{Z(A,u)}.
$$
Removing concentric shells gives the exact identity
$$
 P(x,A,u)=u\int_{A\cap B(x,1)}
 \exp P(y,A\setminus B(x,|x-y|),u)\,dy. \tag{2}
$$
To see it, differentiate $Z(A\setminus B(x,r),u)$ in $r$. In each polynomial term one particle is on the removed shell, with the remaining ones restricted to avoid its ball. Thus the derivative is $u$ times the surface integral over $y\in A\cap\partial B(x,r)$ of $Z((A\setminus B(x,r))\setminus B(y,1),u)$. This holds almost everywhere by polar integration, with absolute continuity since all sums are finite. Divide by the partition function before integrating from zero to one.

Call $(x,A)$ admissible at radius $s\in(0,1]$ if $A$ omits an open ball of radius $s$ with $x$ on its boundary. At $s=0$ there is no restriction. At distance $r$ from such $x$, the fraction of directions available is at most $w_d(s,r)$, where
$$
 w_2=1-\frac{\arccos c}{\pi},\qquad w_3=\frac{1+c}{2},
 \qquad c=\min(1,r/(2s)),
$$
taking $c=1$ at $s=0$. Indeed the forbidden directions have cosine greater than $r/(2s)$ with respect to the inward radius. Every integrand on the right of (2) is itself in the class at radius $r=|x-y|$.

Suppose a bounded positive step function $U$ has strictly positive infimum and satisfies with uniform positive slack
$$
 U(s)> a \int_0^1 d\,r^{d-1}w_d(s,r)e^{U(r)}\,dr
 \quad(0\le s\le1). \tag{3}
$$
I claim positivity up to $\rho=a/V$. The infimum of $Z(A,u)$ over subsets of the box starts at one and is continuous by the uniform polynomial bounds. Up to its first zero, the supremum of $P(x,A,u)-U(s)$ over all admissible triples is also continuous on compact parameter intervals by the same bounds and the denominator lower bound. It starts negative and cannot first reach zero. At such a parameter (2) and (3) would force a uniform negative margin for $u\le\rho$. Attainment of the supremum is unnecessary.

Finally,
$$
 \partial_u\log Z(A,u)=-\int_A e^{P(x,A,u)}\,dx\ge-|\Lambda|e^{U(0)}.
$$
This follows by differentiating the polynomial and marking a particle. Integrating rules out a first zero of the infimum through $\rho$, proving the claim in every box.

## 3. Finite certificate

Use $N=160$ equal radial bins indexed by $i=0,\ldots,N-1$, with bin $i$ starting at $i/N$ and the last including one. For bin $i$ and integration bin $j-1$ use the angular upper estimate $W_{ij}/G$ at the smaller parent radius $i/N$ and larger child radius $j/N$, rounded upward on the grid $G=8192$. These are the monotone worst endpoints. Set $H=10^7$. For each dimension the [certificate](check.py) constructs positive integers $u_i$, $E_i\ge H\exp(u_i/H)$ and verifies, with $a$ from (1),
$$
 u_i G N^d >
 a \sum_{j=1}^N W_{ij}\big[j^d-(j-1)^d\big] E_{j-1}
 \quad\text{for every }i.
$$
Thus $U=u_i/H$ on each bin satisfies (3). For reproducibility the search starts with zero and applies the upper sum with $a$ increased by $0.0002$, rounding upward, until the original strict test passes. Only the final inequalities matter.

In two dimensions the code finds $k$ with $\cos(\pi k/G)\ge j/(2i)$ and uses $W_{ij}=G-k$ when $0<j<2i$. The comparison uses a lower bound obtained by replacing $\pi$ by $355/113$, truncating the cosine series through degree 14 and rounding down. On this range the remainder is nonnegative by alternating tails. In three dimensions the angular expression is rational. The exponential series terms through order 18 are each rounded up recursively. Since $u_i/H\le2$, the tail beyond order 18 is bounded by $2/17$ times the last term. The [output](check_output.txt) reports the minimum slack with its common denominator. Every comparison is rational or integer.

[Record](log.md). Run `python -B -I -X utf8 check.py` with the standard library.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
