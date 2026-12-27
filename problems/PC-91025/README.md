# PC-91025 · Sharp entropy and uniqueness for all four-site fermion blocks

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091025/). For $N=4$ and $R=2,3$ I prove the proposed entropy inequality for all admissible seas. Only rotations of the regular sea attain equality up to null sets.

I use the strip map and determinant representation of [Qian, #10036](https://github.com/OpenRSI-Foundation/physics-commons/issues/10036). That proof treats $N\le3k$, including some $N>2R$. Here a nonzero cubic term in the strip expansion is allowed. I give a quantitative entropy deficit by averaging a supporting inequality at a partial isometry. The [proposal #9153](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153) gives $R=2,N=3$, local analysis and a large-block asymptotic. For background see [Carrasco et al.](https://arxiv.org/abs/1701.05355).

## Reduction

Let $s=2\mathbf1_E-1$, $F(z)=2\sum_{j>0}\widehat s_j z^j$ with Fourier convention $e^{-ij\theta}$, and $B=\tan(\pi F/4)$. The real part of $F$ is the harmonic extension of $s$, hence $B$ is inner. For arcs $(a_j,b_j)$ the exponential $e^{i\pi F/2}$ is the product of $(1-ze^{-ib_j})/(1-ze^{-ia_j})$ by the logarithm series. Thus $B$ is rational of degree at most $R$ and vanishes to order $k$ at zero.

Henceforth $N=4$. For the length-$N$ nilpotent shift $J$ with $Je_j=e_{j+1}$ for $0\le j<N-1$ and $Je_{N-1}=0$, let $T=B(J)$, a contraction by compression of multiplication by $B$. Then $T^4=0$, and with $A=T-T^3/3$,
$$
 H=\pi(C_N-I/2)=A+A^*.
$$
If $B=P_0/Q_0$, multiplication of $Q_0 f$ for $\deg f<N-R$ does not truncate. Hence $T$ has at least $p=N-R$ unit singular values. Let $P$ be any rank-$p$ subprojection of their right singular space, $U=TP$ and $V=T(I-P)$. For the regular pattern $T$ is a phased $J^R$, with $T^2=0$ and rank $p$. Write $a=\|V\|_F$ and $b=\|T^2\|_F$.

## A cubic error absorbed after integration

For $0<t<2/\pi$, use
$$
 Y_\pm=A(I\mp tA)^{-1}=T\pm tT^2+dT^3,\qquad d=t^2-1/3.
$$
Congruence by $(I\mp tA)^{-1}$ takes $I\mp tH$ to $I-t^2Y_\pm^*Y_\pm$, preserving determinant since $A$ is strictly triangular. The former is positive by the correlation spectrum. On the ball $t\|Y\|<1$ define $\Phi(Y)=-\log\det(I-t^2Y^*Y)$. Its power series after subtracting $t^2\|Y\|_F^2$ is convex, since each remaining term is a positive multiple of a Schatten norm power. Thus
$$
 \Phi(Y)\ge\Phi(U)+\frac{2t^2}{1-t^2}\Re\operatorname{Tr} U^*(Y-U)+t^2\|Y-U\|_F^2 .
$$
Here $\Phi(U)=-p\log(1-t^2)$ equals the regular value. Average over the two signs, divide the excess by $t^2$, and discard $d^2\|T^3\|_F^2$. The result is at least
$$
 a^2+t^2 b^2 +2d\Re\operatorname{Tr}
 \left[\left(\frac{P}{1-t^2}+(I-P)T^*T\right)T^2\right].
$$

The average of $\Phi(Y_\pm)$ is $-\tfrac12\log\det(I-t^2H^2)$. By the scalar logarithm series,
$$
 \log2-h(1/2+x)=-\tfrac12\int_0^1\log(1-4u^2x^2)\,\frac{du}{u^2}.
$$
Thus the entropy advantage of the regular sea is $4/\pi^2$ times the uniform average of the divided excess over $0<t<2/\pi$. Denote this uniform average by brackets. Write $M=\operatorname{Tr} T^*T^3$. Since $U=T-V$, the averaged lower bound becomes
$$
 a^2+\langle t^2\rangle b^2-C\Re M +D\Re\operatorname{Tr}V^*T^3,\quad
 C=\left\langle\frac{-2d}{1-t^2}\right\rangle,\quad D=C+2\langle d\rangle.
$$
Here $\langle t^2\rangle>.13$, $.35<C<.46$, $|D|<.1$. Indeed $C=2-\frac43\langle1/(1-t^2)\rangle$. Bound the integrand below by $1+t^2+t^4$ and above by $1+t^2/(1-4/\pi^2)$, using $3.14<\pi<22/7$. The last trace has modulus at most $ab$ by contraction.

## Four sites

Write $T=xJ+yJ^2+zJ^3$ with complex coefficients. Then $|M|=|x|^3|z|$ and $b^2=2|x|^4+4|xy|^2$.

* For $R=2$, the Blaschke factorization gives $|y|=1-|x|^2$, $|z|=|x|(1-|x|^2)$, also valid in degree one. With $q=|x|^2$, $b^2/4-|M|=q(1-5q/2+2q^2)\ge0$.
* For $R=3$, the nontrivial three-by-three triangular block has singular values $1,\sigma,\tau$, with $a^2=\sigma^2+\tau^2$. The sum of squared two-row minors is
$$
 3|x|^4+2|xy|^2+|y^2-xz|^2
 =a^2+\sigma^2\tau^2\le1.5a^2.
$$
Consequently $|M|\le |xy|^2+|x|^2|y^2-xz|\le b^2/4+.75a^2$ by twice the product bound.

In both cases the entropy advantage is at least
$$
 \frac4{\pi^2}\left(.65a^2+.015 b^2-.1ab\right).
$$
This quadratic is positive definite. Equality forces $a=b=0$. Thus $T$ has rank $4-R$. Since the rank also equals $4-k$, $k=R$, forcing $B$ to be a phased monomial. Inverting the strip map gives the desired regular sea. Conversely the regular sea attains equality.

The proof does not address all larger blocks. The [script](check.py) checks exact rational margins and tests genuinely complex two- and three-arc examples against the proved bound. Run `python -I -B check.py` for the [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
