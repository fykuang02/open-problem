# PC-14875 · Weak bonds force large peaks at fixed bandwidth

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014875/) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Partial results for the stated real Gaussian model.** Put $n=L^3$, $b=b_W$, $q=b-1$ and keep $W\ge1$ fixed. Write $(\lambda_k,u_k)$ for ordered eigenpairs. For any fixed bulk energy $E$ and $0<\alpha<2/(q+2)$, with probability tending to one there is a pair satisfying

$$
 |\lambda_k-E|\le4n^{-\alpha},\qquad
 \|u_k\|_\infty^2\ge c_W n^{-1+\alpha}/\log n .
 \tag{1}
$$

Thus a uniform $n^{-1+o(1)}$ bound on squared largest entries, which would suffice for the participation test, fails here. This does **not** disprove the proposed participation bound. A second estimate gives anomalous annealed higher participation moments even in arbitrarily short energy windows. I also give a sufficient condition for the requested deterministic-rank participation bound using just two singular directions in a one-site minor.

For background see [Bourgade](https://arxiv.org/abs/1807.03031), [the complex Gaussian growing-bandwidth result](https://arxiv.org/abs/2507.20274), and [the rank-one spectral criterion of Aizenman and Warzel](https://arxiv.org/abs/1412.3681). The sensitivity of amplitude tails is familiar from the [physics literature](https://arxiv.org/abs/cond-mat/9507091). Here the source of the bound is the explicit lower tail of a fixed-dimensional vector of real Gaussian bonds.

## 1. Averaging at one site

Delete site $i$ to obtain the minor $A$. Let $D=H_{ii}$ and write the coupling column as $P^Tr$, where $P$ restricts to the $q$ neighbors of $i$. Conditional on $A$, $D$ and the entries of $r$ are independent centered Gaussians of variance $1/b$. Write $p$ for this scalar density. Put

$$
 C(x)=P(A-x)^{-1}P^T,\quad
 K(x)=P(A-x)^{-2}P^T,\quad
 d(x)=x+r^TC(x)r .
$$

For real $x$ off the minor spectrum, setting $D=d(x)$ makes $x$ an eigenvalue with squared site weight

$$
 w(x)=1/(1+r^TK(x)r)=1/d'(x).
 \tag{2}
$$

These follow by solving the two block equations. On each interval between consecutive minor eigenvalues the rank is fixed by interlacing. The outer intervals are included. Thus for bounded nonnegative $F$ and any interval $I$,

$$
 \mathbb E_D\sum_{\lambda_k\in I}|u_k(i)|^2 F(|u_k(i)|^2)
 =\int_I p(d(x))F(w(x))\,dx .
 \tag{3}
$$

Indeed each increasing branch is integrated over its image in $D$ and the derivative cancels the site weight. Persistent minor eigenvalues with zero site weight make no contribution. Degeneracies have probability zero by the discriminant and continuous independent diagonals. This argument also applies to any principal submatrix. Taking $F=1$ gives the site spectral averaging bound $\|p\|_\infty |I|$, hence expected counts bounded by dimension times this number.

## 2. A high-probability obstruction

Set $\eta=n^{-\alpha}$. Choose at least $n/b$ sites at mutual graph distance greater than one by greedy deletion of closed neighborhoods. Their incident entry sets, including diagonals, are disjoint. Mark a chosen site when

$$
 |D-E|\le\eta,\qquad |r|^2\le\eta/(\log n)^2 .
$$

The expected mark count $M$ is bounded below by a constant times $n\eta^{1+q/2}(\log n)^{-q}$, which diverges. Independence gives at least $M/2$ marks with probability tending to one.

Conditional just on this site's $D,r$, its minor retains its original law. Set $z=D+i\eta$. By (3) for the minor, its spectral measure at each neighbor has expected density bounded by $\|p\|_\infty$. By domination of a nonnegative matrix by its trace on the neighbor block,

$$
 \mathbb E_A |r^TC(z)r|
 \le |r|^2\mathbb E_A\operatorname{tr}\big(P|A-z|^{-1}P^T\big)
 \le C_W|r|^2(1+\log(1/\eta)).
$$

For the last bound integrate within distance one of $D$ against the bounded expected density and use total mass outside. Thus each marked site has conditional probability $O_W(1/\log n)$ of violating $|r^TC(z)r|\le\eta/2$. By (3) and Markov, the chance the minor has more than $n\eta\log n$ eigenvalues in $[D-3\eta,D+3\eta]$ is also $O_W(1/\log n)$. The expected number of bad marks is $o(M)$, so at least one good mark exists with high probability. This step does not condition on the other marks.

For that site the Schur formula gives

$$
 \eta\,\operatorname{Im}(H-z)^{-1}_{ii}
 =\eta\,\operatorname{Im}\frac1{-i\eta-r^TC(z)r}
 \ge 2/5.
$$

Indeed the absolute real part of the denominator is at most $\eta/2$, the negative imaginary part is in $[\eta,3\eta/2]$. Outside the indicated interval the spectral weight multiplier $\eta^2/((\lambda-D)^2+\eta^2)$ is at most $1/10$. Hence the interval carries at least $3/10$ of the site mass. It has at most $1+n\eta\log n$ eigenvalues by interlacing. This proves (1).

## 3. A window-independent lower tail

Let $I$ be any interval in a fixed compact energy range. There are positive constants $c_1,c_2$ depending on the range and $W$ such that for $1\le t\le n$

$$
 \mathbb E\sum_{\lambda_k\in I}\sum_i |u_k(i)|^2
 {\bf1}_{n|u_k(i)|^2\ge c_1t}
 \ge c_2 n|I|\,t^{-q/2}.
 \tag{4}
$$

Here is a uniform estimate at each fixed real $x$. With probability at least $1/2$ over the minor,

$$
 \|C(x)\|\le C_W,\qquad \|K(x)\|\le C_W n.
 \tag{5}
$$

For the first inequality condition on everything in the minor except the mean $\xi$ of the $q$ diagonal entries at the neighboring sites, keeping their centered differences. This Gaussian mean is independent of the conditioned variables, of variance $1/(bq)$. Taking the Schur complement of the remaining sites gives $C(x)=(\xi I_q+B_x)^{-1}$ with $B_x$ fixed real symmetric. The complementary block is invertible almost surely at fixed $x$ by independent continuous diagonals. The chance any of the $q$ shifted eigenvalues lies within $1/C_W$ of zero is at most $2q\|\mathrm{density}(\xi)\|_\infty/C_W$.

For the second inequality exclude a minor eigenvalue within $\delta/n$ of $x$ at a probability cost at most $2\delta\|p\|_\infty$ by (3). The trace of $K$ with this part of the spectrum removed has expectation at most $2q\|p\|_\infty n/\delta$ by integration of the inverse square at each neighbor. Take $\delta$ small and $C_W$ large, then apply Markov and a union bound.

Independently of (5), the event $|r|^2\le 1/t$ has probability at least $c_W t^{-q/2}$. On the intersection, $p(d(x))$ is bounded below on the specified energy range and $w(x)\ge t/((1+C_W)n)$. Use (3) with the corresponding indicator and sum over sites to obtain (4).

In particular, for $p_0>1$ integrate (4) against $t^{p_0-2}dt$ to obtain

$$
 \frac{\mathbb E\sum_{\lambda_k\in I}\sum_i |u_k(i)|^{2p_0}}{n|I|}
 \ge c_{p_0,W,I_*}\ n^{1-p_0}
 \int_1^n t^{p_0-2-q/2}dt,
$$

where $I_*$ is the fixed compact range containing $I$ of positive length. Relative to $n^{1-p_0}$ this grows logarithmically at $p_0=1+q/2$ and polynomially above. Because $q\ge6$, these high moments do not settle the exponent at $p_0=2$.

## 4. A two-direction criterion at a prescribed rank

Fix a deterministic interior rank $k$. For one deleted site let $J=(\mu_{k-1},\mu_k)$ be the corresponding gap of the ordered minor spectrum, $m$ its midpoint, and $\kappa_1\ge\kappa_2$ the top two eigenvalues of $K(m)$. A sufficient condition for participation number at least $n^{1-o(1)}$ in the sense of the question is

$$
 \mathbb E_A\frac{|J|}{\sqrt{(1+\kappa_1)(1+\kappa_2)}}
 \le n^{-2+o(1)}.
 \tag{6}
$$

Indeed $K(x)\ge K(m)/4$ in quadratic-form order throughout $J$ by comparison of distances to each minor eigenvalue. Restrict (3) to this rank and take $F(w)=w$. By translation symmetry and the upper bound on $p$,

$$
 \mathbb E\sum_i |u_k(i)|^4
 \le C_W n\,\mathbb E_A\left[ |J|\,
 \mathbb E_{g}\left(1+\frac{\kappa_1g_1^2+\kappa_2g_2^2}{4b}\right)^{-1}\right],
$$

where the inner expectation over independent standard normals is inside the minor average. Write $D_*=\sqrt{(1+\kappa_1)(1+\kappa_2)}$. The denominator is at least $D_*\prod_{j=1}^2\min(1,|g_j|/\sqrt{4b})$ by taking the geometric mean of the two individual bounds. Since it is also at least one, raising the latter bound to $0<s<1$ and integrating shows that the Gaussian average is at most $C_W(1-s)^{-2}D_*^{-s}$. Hölder gives

$$
 \mathbb E_A |J| D_*^{-s}\le
 \left(\mathbb E_A\frac{|J|}{D_*}\right)^s(\mathbb E_A |J|)^{1-s},
$$

where the mean gap is at most polynomial by the Frobenius norm. With $s=1-1/\log n$, (6) and Markov give the claimed implication.

The unresolved part of this criterion is a lower-tail bound on two **minor** directions, weighted by the rank gap. I have no proof of (6) at fixed $W$, nor of GOE level statistics. The eigenpair found in (1) is selected after seeing the matrix. No conclusion about a bad eigenvector at a prescribed rank follows from it.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
