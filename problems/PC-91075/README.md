# PC-91075 · Order-one stability for rate packets of width smaller than N to the power −2/5

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091075/) · [Zhang and Cui, proposal #9493](https://github.com/OpenRSI-Foundation/physics-commons/issues/9493) · [Their proof, especially Sections 1–3 and 10](https://github.com/DelicateNorman/thermal-control-airy-time/blob/ecfd0ef4a0bb2adae22b88bce0ac87c5a39febc0/proof.tex)

**Partial theorem.** Let $a_N$ be the largest zero of the monic degree-$N$ polynomial minimizing $\int_0^\infty |P(u)|e^{-u}\,du$. For distinct rates as in the question, put $l=N^{-1}\sum_j\lambda_j$ and $w=\max\lambda_j-\min\lambda_j$. Uniformly for $w=o(N^{-2/5})$,
$$
 T_N=\frac{a_N}{N}\sum_{j=1}^N\frac1{\lambda_j}+o(1).
 \tag{1}
$$
In particular, writing $s_*$ for the proposal's Airy coefficient,
$$
 T_N-\tau_N-s_* L_N=
 \frac{a_N-2N-s_*(2N)^{1/3}}{l}+o(1).
 \tag{2}
$$
There is no minimum spacing hypothesis. For example even spreads of order $N^{-9/20}$ can give a diverging correction to $a_N/l$ of order $N^{1/10}$, which (1) captures. The proposal gives a necessary point-mass test by first fixing $N$ and then taking the rates arbitrarily close. Here the reduction holds in a specified joint limit. I do not prove convergence of the polynomial remainder or extend (1) to macroscopic spreads.

## 1. Switch sensitivities without small denominators

Use the reversed control of the proposal, alternating with final value $+1$ and switches $0<t_1<\cdots<t_N=T$. It satisfies
$$
 H(\lambda_j)=0,\qquad H(z)=\int_0^\infty g(u)e^{-zu}\,du .
$$
Existence and optimality follow from Sections 1–2 of the proposal. The switch list is unique. For example, for any extra exponential its best $L^1$ residual against the span has sign $\pm g$ by interpolation at the switches and orthogonality. Two such best residuals must have the same sign almost everywhere by equality in the triangle inequality, hence the same switches. Smooth dependence on distinct rates follows by the implicit function theorem since $G_{ji}=e^{-\lambda_j t_i}$ is invertible. In increasing rate order,
$$
 \partial_{\lambda_j}t_i=\tfrac12(-1)^{N-i}(G^{-1})_{ij}H'(\lambda_j).
 \tag{3}
$$
All these derivatives are negative. Indeed $H$ has only the stated positive zeros, each simple. Otherwise $g$ annihilates a system of $N+1$ exponentials with possible polynomial factors for multiplicities. This system is Chebyshev by repeated division by one exponential and differentiation, so interpolation gives a nonzero element with precisely the prescribed $N$ switches as its simple zeros, contradicting orthogonality. Since $H(z)>0$ near $0+$, $H'(\lambda_j)$ has sign $(-1)^j$. The determinant sign for increasing lists of size $m$ is $(-1)^{m(m-1)/2}$ by the formula below, giving the assertion by cofactors.

For lists $b,y$ of length $m$ denote by $I(b;y)$ the unitary Haar average
$$
 \int\exp\{-\operatorname{tr}(\operatorname{diag}(b) U
                          \operatorname{diag}(y)U^*)\}\,dU .
$$
The [Harish-Chandra–Itzykson–Zuber formula, Appendix A](https://arxiv.org/pdf/1610.08104) expresses $\det(e^{-b_i y_j})$ as $I(b;y)$ times the two increasing-convention Vandermondes and a dimension-only signed constant. Coincident arguments follow by continuity after division. With $\lambda,t$ the full lists, write $t^-$ for deletion of $T$ and put
$$
 J(s)=\int_0^\infty\prod_i|u-t_i|\ I(\lambda\cup s\,;\, t\cup u)\,du ,
$$
where union here appends one entry with multiplicities. Then
$$
 D_j:=-\partial_{\lambda_j}T
   =K\, I(\lambda\setminus\lambda_j\,;\,t^-)\,J(\lambda_j),
 \tag{4}
$$
where $K>0$ is independent of $j$.

Indeed the residual of $e^{-su}$ interpolated in the span at $t$ is an augmented determinant divided by $\det G$. For distinct extra $s$ its sign is $\pm g$, so
$$
 |H(s)|=\|\text{residual}\|_1
 =K_N\left(\prod_i |s-\lambda_i|\right)J(s)/I(\lambda;t),
 \tag{5}
$$
with $K_N>0$ depending only on dimension. At $s=\lambda_j$ take the absolute derivative by a limit. The product excluding $j$ cancels the inverse product in the cofactor of (3). All remaining rate-dependent factors outside the displayed integrals are common to every $j$, proving (4).

## 2. A uniform expansion for one marked row

Here is the estimate used to compare the unequal dimensions in (4). Write $\langle A\rangle=\operatorname{tr}(A)/m$. Center $b$ to obtain $X=\operatorname{diag}(b-\bar b)$ of operator norm at most $w\le1$, with diagonal entries $x_i$. Center and scale $y$ to form $Y=\operatorname{diag}(y-\bar y)/m$ of bounded operator norm. Take $M=UYU^*$ with density proportional to $\exp[-m\operatorname{tr}(XM)]$ relative to Haar measure. Set $s_k=\langle Y^k\rangle$. Then
$$
 \mathbb E M_{ii}=-x_i s_2+(x_i^2-\langle X^2\rangle)s_3
                  +O(w^3+w/m).
 \tag{6}
$$
Constants are uniform at fixed bound on $\|Y\|$. In particular the negative log derivative of $I(b;y)$ in $b_i$ is $\bar y+m\,\mathbb E M_{ii}$.

For the proof let $\partial_{ji}$ act on $M$ by commutator $[E_{ji},M]$, where $E_{ji}$ is the matrix unit. This is a complex linear combination of unitary infinitesimal changes of variables. Haar invariance gives
$$
 \mathbb E\,\partial_{ji} f=m(x_j-x_i)\mathbb E[M_{ij}f].
$$
For a word $V$ in $M,X$, take $f=V_{ji}$ and sum over $j$, dividing by $m$. On the right $\sum_j(x_j-x_i)M_{ij}V_{ji}=(MXV-x_iMV)_{ii}$. On the left the commutator would give $V_{ii}-V_{jj}$ if it also acted on $X$. Removing those actions gives
$$
 \mathbb E V_{ii}=\mathbb E\langle V\rangle+
 \mathbb E(MXV-x_iMV)_{ii}
 -\sum_{V=A X B}\mathbb E\left[(\langle XA\rangle-x_i\langle A\rangle)B_{ii}\right],
 \tag{7}
$$
where the sum is over occurrences of $X$. For a scalar multiplier $F$ insert $F$ inside every expectation and add $-m^{-1}\sum_j\mathbb E[(\partial_{ji}F)V_{ji}]$ on the right.

Write $F_k=\langle X M^k\rangle$. Its derivative is $(x_j-x_i)(M^k)_{ij}/m$. Thus the additional term is bounded by $C w\sup\|V\|/m^2$ by row and column Cauchy–Schwarz. Use $V=M^k$ with multiplier $F_k$, multiply by $x_i$ and average over $i$. The constant $s_k$ drops out. This gives
$$
 \mathbb E F_k^2\le Cw^2\mathbb E|F_k|+C w^2/m^2,\qquad
 \|F_k\|_2\le C(w^2+w/m).
 \tag{8}
$$
All powers here are fixed. First (7) yields $\mathbb E(M^k)_{ii}=s_k+O(w)$. Applying it to $M^p X M^q$ and using (8) gives
$$
 \mathbb E(M^p X M^q)_{ii}=x_i s_p s_q+O(w^2+w/m).
 \tag{9}
$$
Indeed its trace term is $\mathbb E F_{p+q}$ and the single correction is $-\mathbb E[F_p(M^q)_{ii}]+x_i s_p\mathbb E(M^q)_{ii}$. Since $s_1=0$, using (9) in (7) for $M^2$ gives
$$
 \mathbb E(M^2)_{ii}=s_2-x_i s_3+O(w^2+w/m),\qquad
 \mathbb E F_2=-\langle X^2\rangle s_3+O(w^3+w^2/m).
 \tag{10}
$$

For clarity the higher word needed below satisfies
$$
 \mathbb E(M X M X M)_{ii}=O(w^3+w^2/m).
$$
In (7) its mean trace is the average of $x_j\mathbb E(M X M^2)_{jj}$, controlled by (9). The term with an extra $X$ is cubic. The two occurrence corrections contain $F_1(MXM)_{ii}$, $x_i F_2 M_{ii}$, and $\langle X M X M\rangle M_{ii}$. The first two are controlled by (8). For the last use (7) with $V=M$ and multiplier $\langle X M X M\rangle$, of size $O(w^2)$ and derivative $2(x_j-x_i)(M X M)_{ij}/m$. This gives $O(w^3+w^2/m^2)$.

Finally (7) for $M X M$ has mean trace $\mathbb E F_2$. Its extra terms are the higher word just bounded, $-x_i\mathbb E(M^2 X M)_{ii}$ and $-\mathbb E[F_1 M_{ii}]$. Bound the second by (9) and the last by the scalar version of (7) with $V=M$, giving $O(w\mathbb E|F_1|+w/m^2)$. Hence $\mathbb E(M X M)_{ii}=-\langle X^2\rangle s_3+O(w^3+w/m)$. Substitution into (7) for $M$, with (10), proves (6).

## 3. Size of the switches

Write $S=\sum_i t_i$. We need
$$
 T/N=2/l+O(w+N^{-2/3}),\qquad
 S/N^2=1/(2l)+O(w+N^{-1/2}).
 \tag{11}
$$
As all rates collapse to $l$ at fixed $N$, the switches tend to the scaled zeros of the monic $L^1$ minimizer for $e^{-u}$. One justification is to take divided differences of the moment equations along the straight collapse. Their limits are the moments against $u^k e^{-lu}$ for $0\le k<N$. The simple polynomial zeros give a nonsingular switch Jacobian by the Vandermonde formula, so the implicit function theorem produces a local branch with strict ordering. Uniqueness identifies it. The same reasoning applies at any positive common rate. By (3), the switches lie between the corresponding polynomial zeros divided by $\max\lambda_j$ and by $\min\lambda_j$, by collapsing along straight lines to these extremes. We use the proposal's Section 10 result $a_N=2N+O(N^{1/3})$ for the first assertion.

Here is a short estimate on the sum of polynomial zeros. Write $P_N$ for the monic minimizer, $B_j(u)=(-1)^j L_j(2u)$ for ordinary Laguerre polynomials, and $b_j=2^j/j!$ for their leading coefficients. Then
$$
 \int_0^\infty e^{-u}|P_N(u)|\,du
 \le b_N^{-1}\int_0^\infty e^{-u}|B_N(u)|\,du
 \le C b_N^{-1}\sqrt N.
$$
The last step uses Cauchy–Schwarz with factor $(1+u/N)^{-1}$, orthogonality in $e^{-2u}$, and the three-term recurrence for $u B_N$ with coefficients $O(N)$. By [DLMF 18.14.8](https://dlmf.nist.gov/18.14) we have $e^{-u}|B_{N-1}(u)|\le1$. Hence the coefficient of $B_{N-1}$ in $P_N$ is at most $C b_N^{-1}\sqrt N$ in absolute value, by integrating the product in $e^{-2u}$ and using squared norm $1/2$. As $b_{N-1}/b_N=N/2$, the sum of roots of $P_N$ differs from that of $B_N$ by $O(N^{3/2})$. The latter is $N^2/2$ by its first two coefficients. See also [DLMF on orthogonality](https://dlmf.nist.gov/18.3) and [recurrences](https://dlmf.nist.gov/18.9). This proves (11).

## 4. A dilation identity for the extra integration variable

In the integral $J(s)$, $s$ between the extreme rates, let $\mathbb E_s$ denote expectation in $u$ with the normalized positive integrand. Uniformly in $s$,
$$
 \mathbb E_s u/N=1/l+O(w+Nw^3+1/N).
 \tag{12}
$$
First, for sufficiently large fixed $C_*$ we may discard $u>C_* N$ in estimates involving any fixed polynomial in $u,N$, at exponentially small cost. In fact $t_i\le C N$ by (11). The ratio of the unitary integral at $u$ to that at zero lies between $e^{-2u}$ and $e^{-u}$ by the range of the rates. For a lower bound integrate on $[(C+1)N,(C+1)N+1]$, where the absolute product is at least $N^N$. For the far tail use $u^N e^{-u}$ and take $C_*$ sufficiently large.

For lists of equal length define
$$
 Q(b;y)= -\left.\frac{d}{dr}\log I(b;ry)\right|_{r=1}
       =\sum_i b_i\left(\bar y+m\mathbb E M_{ii}\right).
$$
The first variation of the norm in (5) with respect to the interpolation nodes vanishes at the actual switches. Indeed the residual changes to first order only by an element of the original span and its sign is $\pm g$. Differentiation under the integral is justified by the finite exponential expansion and the null zero set. Dilate all nodes by $r$, changing variables $u\mapsto ru$ in $J$. This gives the exact identity
$$
 \mathbb E_s Q(\lambda\cup s\,;\, t\cup u)- Q(\lambda;t)=N+1 .
 \tag{13}
$$
The extra power $r^{N+1}$ comes from the product and the differential. First use distinct $s$, then continuity at a rate. This identity holds for the full interpolation interval, regardless of the gaps.

For $m=N,N+1$ on the truncated range, (6), centering, and boundedness give
$$
 Q(b;y)=\bar b\sum_i y_i-m^2\langle X^2\rangle s_2
             +O(N^2w^3+Nw^2).
$$
On appending one entry to each list, $\langle X^2\rangle$ changes by $O(w^2/N)$ and $s_2$ by $O(1/N)$, including the change in normalization of $Y$. Thus the quadratic terms differ by $O(Nw^2)$. The linear difference is $lu+O(Nw)$ since the mean rate changes by $O(w/N)$. Applying (13) proves (12).

## 5. Cancelling the marked derivatives

To compare $D_j$ and $D_k$ in (4), interpolate the marked entry $s$ between $\lambda_k$ and $\lambda_j$. In $J$ this entry is appended to the full rate list. In the minor start with both $j,k$ removed and append $s$. This latter factor runs **in the reverse direction** in the ratio. Thus
$$
 \log(D_j/D_k)=
 \int_{\lambda_k}^{\lambda_j}
 \left[\partial_s\log J(s)
 -\partial_s\log I((\lambda\setminus\{\lambda_j,\lambda_k\})\cup s\,;\,t^-)\right]ds .
$$
For the integrand use (6) in dimensions $N+1,N-1$. The marked centered entries differ by $O(w/N)$ and the second empirical rate moments by $O(w^2/N)$. The normalized centered moments $s_2,s_3$ of the time lists differ by $O(1/N)$ on the truncated range, since only two entries and the normalizations change. Hence the linear and quadratic terms of $m\mathbb E M_{ii}$ cancel to $O(w+w^2)$, leaving a total error $O(w+Nw^3)$ including the remainders. For the constant terms use (11)–(12). The integrand equals
$$
 \frac{S-T}{N-1}-\frac{S+\mathbb E_s u}{N+1}+O(w+Nw^3)
 =-\frac2l+O(w+Nw^3+N^{-1/2}).
$$
Exponentially small tail errors are absorbed here. Define $E=w+Nw^3+N^{-1/2}$. Comparing with the integral of $-2/s$ gives
$$
 \left|\log\frac{\lambda_j^2 D_j}{\lambda_k^2 D_k}\right|\le C w E .
 \tag{14}
$$
Thus all $\lambda_j^2 D_j$ are equal up to relative $O(w E)$ errors. Since scaling all rates divides all times by the same factor, $\sum_j\lambda_j D_j=T$. Put $P=\sum_j\lambda_j^{-1}$. The common normalization in (14) is then $T/P$, uniformly bounded by (11).

Finally interpolate from the common mean $l$ along the straight ray to the rates. Every intermediate packet has the same mean and width at most $w$. For distinct positive interpolation parameters,
$$
 \left|\frac{d}{dr}\frac{T(r)}{P(r)}\right|
 \le \frac1{P(r)}\sum_j|\lambda_j-l|
 \left|D_j(r)-\frac{T(r)}{P(r)\lambda_j(r)^2}\right|
 \le C w^2 E .
$$
At zero the limiting ratio is $a_N/N$ by Section 3. Integration yields absolute error $O(N w^3+N^2 w^5+\sqrt N w^2)$ in (1), vanishing in the claimed range. For (2) note $P/N=1/l+O(w^2)$ and $L_N=(2N)^{1/3}(1/l+O(w^2))$, using Taylor expansion about the mean. Since $a_N-2N=O(N^{1/3})$, the substitution errors vanish.

Run `python -I -B -X utf8 check.py` with mpmath for finite checks of the signs, the cofactor cancellation, the dilation identity and the small-width exponent balances. Those checks are independent of the asymptotic error estimates.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, mpmath 1.3.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
