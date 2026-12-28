# A cubic current test for the information and clamped-stiffness bounds

Partial result for [PC-90223, proposal #2331](https://github.com/OpenRSI-Foundation/physics-commons/issues/2331), concerning the conjecture of [Xun, Masaoka, Cao and Watanabe](https://arxiv.org/abs/2611.26139). Use the ordinary cosine XY interaction in three dimensions with coupling one, inverse temperature $\beta$, and a state $\mu$ selected by the positive field as in the question. Write $\rho_L$ for the dimensionless clamped stiffness and $I_R=e\exp(2M_R)/(\pi\kappa R)$ for the two-reader information expression. No vortices are excluded.

## 1. Common bound

For both $D=\limsup_L\rho_L$ and $D=\limsup_R I_R$,
$$
 D\le \beta-\frac16
 -\frac1\beta\left(\frac1{72}+\frac A6\right)
 -\frac1{\beta^2}\left(\frac1{324}+\frac{\Gamma}{24}+\frac A{36}+\frac B4\right)
 + O(\beta^{-3}\log^2\beta),\qquad \beta\to\infty .
 \tag{1}
$$
In particular the coefficient subtracted at order $\beta^{-1}$ is greater than $0.01925$. This is a one-sided asymptotic bound. It does not prove the limits agree or exist. The correction $A/6$ comes from fluctuations of the cubic part of the current.

Orient each bond in a positive coordinate direction. Write $\nabla$ for the terminal minus initial difference. With $G=(-\Delta)^{-1}$, where $-\Delta=\nabla^*\nabla$, set $P=\nabla G\nabla^*$, the orthogonal gradient projection on square-summable bonds. Use $i,j$ only for direction-one bonds and $d$ for bonds in all directions. Let $i_0=(0,e_1)$ and $q=P_{i_0 i_0}=1/3$ by Fourier symmetry. The constants are
$$
 \begin{split}
 A&=\sum_j P_{i_0 j}^3,\qquad
 \Gamma=\sum_d P_{i_0 d}^4,\\
 B&=\sum_{d:\,{\rm initial}(d)=0}
       \sum_{i,j} P_{ij}P_{di}^2 P_{dj}^2 .
 \end{split}
$$
All sums converge absolutely since every row has squared norm at most one. Also $B\ge0$ by positivity of the projection. For $A$ the longitudinal multiplier is $\lambda(k)=a_1/(a_1+a_2+a_3)$ with $a_j=2-2\cos k_j$. By Fourier convolution,
$$
 A=\int\lambda(k)\lambda(l)\lambda(k+l)\,dk\,dl ,
$$
using probability Haar measure. This follows by pairing $\lambda$ with its convolution square, whose Fourier series converges absolutely. Replace each $\lambda$ from below by the nonnegative polynomial
$$
 \frac{a_1}{12}\sum_{n=0}^{16}\left(1-\frac{a_1+a_2+a_3}{12}\right)^n.
$$
Summing cubes of its Fourier coefficients gives $A>0.03218$ by the finite integer computation in [check.py](check.py).

The input from [Zhang and Cui, #2610](https://github.com/OpenRSI-Foundation/physics-commons/issues/2610) is [their common upper bound](https://github.com/DelicateNorman/pc-90223/blob/e036a9a7961d1821ac54a8619061a4f7d1cac59e/submission/proof.md), including the earlier [information estimate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/710ed879a7c1dce42041d4cac57a6fcee3f3a242/compass/current.md). With $c=\mathbb E_\mu\cos(\nabla\theta)_{i_0}$, a side-$l$ cube of sites $\Lambda$, and $T$ the sum of $\sin(\nabla\theta)_i$ on all longitudinal bonds touching $\Lambda$,
$$
 D\le\beta c-\beta^2\sup_l \frac{v_l}{(l+1)^3},\qquad
 v_l=\mathbb E_\mu\operatorname{Var}(T\mid \theta_{\Lambda^c}).
 \tag{2}
$$
Their estimates yield the common asymptotic upper bound $\beta-1/6+o(1)$ and strict improvement over $\beta c$. I give a quantitative current subtraction uniform in the testing cube and evaluate the cosine term to the needed order.

## 2. The cosine term

In the angle coordinates centered at the selecting field let $\phi_x=\sqrt\beta\,h(\theta_x)$ for a smooth periodic function equal to the principal angle near zero, and $X_d=(\nabla\phi)_d$. By the exponential and magnetization bounds in [Giuliani and Ott, Proposition 1.2](https://arxiv.org/abs/2302.07299) as used in the [reader lower bound](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/710ed879a7c1dce42041d4cac57a6fcee3f3a242/compass/lower.md), the probability at any given site of leaving a fixed such neighborhood is $O(e^{-c_0\beta})$. All fixed moments of $\phi_x$ are uniformly bounded by the transverse spin tail there. The expansions below hold in each fixed finite moment norm. This accounts also for angles outside the local chart. In particular
$$
 \sqrt\beta\sin(\nabla\theta)_d=X_d-X_d^3/(6\beta)+O_{L^p}(\beta^{-2}).
$$

For a polynomial $F$ of bounded degree in a fixed number of the $X_d$, with bounded coefficients, one has uniformly in the bond locations
$$
 \mathbb E X_i F=\sum_d P_{id}\mathbb E\partial_d F+O(\beta^{-1}\log\beta),
 \tag{3}
$$
where $\partial_d$ is the formal derivative in $X_d$. To see this, use a test $a=G\nabla^*\delta_i$ cut off smoothly on radius $R=\beta^2$ around the bond, retaining it inside $R$ and zero outside $2R$. Then
$$
 \|\nabla a\|_1=O(\log R),\quad
 \|-\Delta a-\nabla^*\delta_i\|_1=O(R^{-1}),\quad
 \|\nabla a-P\delta_i\|_\infty=O(R^{-3}).
$$
These follow from the bounds $C(1+|x|)^{-1-j}$ for order $j=1,2$ differences of $G$ and the product rule. For instance the multiplier of the differenced Green function on a smooth dyadic annulus of radius $r$ has inverse transform bounded by $C_M r^{1+j}(1+r|x|)^{-M}$ by rescaling and integrating by parts. Sum the annuli and include the smooth remainder.

In the Gibbs integration by parts under $\theta\mapsto\theta+t a/\sqrt\beta$, the derivative of $F$ averages to $\mathbb E[F\sum_d(\nabla a)_d\sqrt\beta\sin(\nabla\theta)_d]$. Its left side is $\sum_d(\nabla a)_d\mathbb E\partial_d F$ up to exponentially small error. Inserting the sine expansion on the right gives (3) by summation by parts. Iterating (3) gives Wick moments with covariance $P$ up to $O(\beta^{-1}\log\beta)$.

Write $m_j=\mathbb E X_i^j$. A one-site integration by parts with test $\phi_0$ gives
$$
 \mathbb E X_i\sqrt\beta\sin(\nabla\theta)_i=q+O(e^{-c_1\beta})
$$
by translation and cubic symmetry, summing the two incident bonds in each direction. Hence $m_2=q+q^2/(2\beta)+O(\beta^{-2}\log\beta)$ using $m_4=3q^2+O(\beta^{-1}\log\beta)$. Repeat the proof of (3) with $F=X_i^3$, retaining the cubic sine term:
$$
 m_4=3q m_2+\frac1{6\beta}\sum_d(\nabla a)_d
        \left(9q^2 P_{id}+6P_{id}^3\right)
        +O(\beta^{-2}\log^2\beta).
$$
The parenthesis is the Wick moment for $X_i^3 X_d^3$. Here the cutoff error $O(R^{-1})$ is small enough. Replacing $\nabla a$ by $P\delta_i$ in the sum costs $O(R^{-3/2})$ there by the difference bounds and Cauchy–Schwarz. Using $\sum_dP_{id}^2=q$ gives
$$
 m_4=3q^2+(3q^3+\Gamma)/\beta+O(\beta^{-2}\log^2\beta).
$$
Finally subtract half the angle times its sine from one minus its cosine. The one-site identity and $m_6=15q^3+O(\beta^{-1}\log\beta)$ give
$$
 \begin{split}
 1-c&=\frac{q}{2\beta}+\frac{m_4}{24\beta^2}-\frac{m_6}{360\beta^3}
       +O(\beta^{-4})\\
 &=\frac{q}{2\beta}+\frac{q^2}{8\beta^2}
    +\frac{q^3/12+\Gamma/24}{\beta^3}
    +O(\beta^{-4}\log^2\beta).
 \end{split}
 \tag{4}
$$

## 3. A conditionally centered test with a volume-uniform estimate

In this section $Q=\nabla(-\Delta_{\Lambda,D})^{-1}\nabla^*$ denotes the orthogonal projection onto gradients of functions supported on $\Lambda$, using zero extension. All bonds are restricted to those touching $\Lambda$. Let $a_i$ be the supported potential satisfying $\nabla a_i=Q\delta_i$. Define
$$
 A_l=\sum_{i,j}Q_{ij}^3,\qquad
 B_l=\sum_{d,i,j} Q_{ij}Q_{di}^2Q_{dj}^2 .
$$
Write $U=-\beta\sum_d\cos(\nabla\theta)_d$ for the conditional energy. Form translation likelihood ratios and a third-order score
$$
 R_i(t)=\exp[U(\theta)-U(\theta-t a_i/\sqrt\beta)],
 \qquad W=\sum_i R_i'''(0).
$$
Each ratio has conditional mean one. Differentiating the expectation of $T$ after translation gives the exact identities
$$
 \mathbb E(W\mid\theta_{\Lambda^c})=0,\qquad
 \mathbb E(TW)=-\beta^{-3/2}c A_l .
 \tag{5}
$$
All derivatives here are on finite products of circles with smooth densities. The following second moment estimate uses an absolute error constant independent of $l$:
$$
 \mathbb E W^2=
 6(1-3q/(2\beta))A_l-9 B_l/\beta+O(l^3/\beta^2).
 \tag{6}
$$

To prove (6) let $u=t a_i/\sqrt\beta$ and $v=s a_j/\sqrt\beta$. After a translation of the integration variable the conditional mean of $R_i(t)R_j(s)$ is the conditional mean of
$$
 \exp[U(\theta+u+v)-U(\theta+u)-U(\theta+v)+U(\theta)].
$$
Call the mixed derivatives of the exponent at zero $C_{ab}$, where $a,b\ge1$ count $t,s$ derivatives. The mixed derivative of order $(3,3)$ of the exponential is
$$
 6 C_{11}^3+9C_{11}C_{22}+9 C_{12}C_{21}+C_{33}.
$$
We sum its expectation over $i,j$. Put $c_d=\cos(\nabla\theta)_d$ and $s_d=\sin(\nabla\theta)_d$. In matrix notation, restricting to longitudinal entries after multiplication, and using $Q^{[r]}$ for entrywise powers,
$$
 \begin{array}{ll}
 C_{11}=Q\,{\rm diag}(c_d) Q,&
 C_{22}=-\beta^{-1}Q^{[2]}\,{\rm diag}(c_d) Q^{[2]},\\
 C_{12}=-\beta^{-1/2}Q\,{\rm diag}(s_d) Q^{[2]},&
 C_{21}=C_{12}^{\mathsf T},\\
 C_{33}=\beta^{-2}Q^{[3]}\,{\rm diag}(c_d) Q^{[3]} .
 \end{array}
$$

The matrices $Q,Q^{[2]},Q^{[3]}$ have operator norm at most one, the latter two by absolute row and column sums. Denote the Frobenius norm by $\|\cdot\|_F$. Then
$$
 \mathbb E\|C_{11}-Q\|_F^2\le\sum_d\mathbb E(1-c_d)^2=O(l^3/\beta^2)
$$
with $Q$ also restricted after the indicated products. Moreover $\mathbb E(C_{11}-Q)=(c-1)Q$. Expanding cubes about $Q_{ij}$, the linear correction to $\sum Q_{ij}^3$ is $3(c-1)A_l$ and the remaining contribution is $O(l^3/\beta^2)$ since entries are bounded. Likewise replacing $c_d$ by one in $\beta C_{22}$ costs $O(l^{3/2}/\beta)$ in root-mean-square Frobenius norm. Both $C_{11}$ and $\beta C_{22}$ have norm $\|\cdot\|_F=O(l^{3/2})$. Thus the $C_{11}C_{22}$ entrywise sum gives $-B_l/\beta+O(l^3/\beta^2)$. Also $\mathbb E\|C_{12}\|_F^2\le\beta^{-1}\sum_d\mathbb E s_d^2=O(l^3/\beta^2)$, and the sum of absolute entries of $C_{33}$ is $O(l^3/\beta^2)$ by the absolute row bounds. This proves (6).

## 4. Removing the cube

We have $A_l/(l+1)^3\to A$ and $B_l/(l+1)^3\to B$. For an anchored bond a diverging distance from the boundary, translate it to the origin. The translated $Q$ converges strongly to $P$ because its range lies in the closed gradient space and eventually contains every fixed finitely supported function's gradient. These gradients span a dense subspace there by the Fourier definition of $P$. Thus the anchored row converges in $\ell^2$, so its sum of longitudinal cubes converges and its vector of squared longitudinal entries converges in $\ell^1$. The contribution per anchored $d$ to $B_l$ is the $Q$ quadratic form on this latter vector. Both types of contributions are uniformly bounded by one. Boundary layers of fixed thickness have vanishing volume fraction, giving the stated limits.

Conditional centering and Cauchy–Schwarz in (5) give $v_l\mathbb E W^2\ge c^2 A_l^2/\beta^3$. With (6) and sufficiently large $\beta$, we obtain
$$
 \begin{split}
 \beta^2\sup_l\frac{v_l}{(l+1)^3}
 &\ge\frac{c^2 A^2/\beta}
 {6 A-(9q A+9 B)/\beta+C/\beta^2}\\
 &=\frac{A}{6\beta}+\frac{A/36+B/4}{\beta^2}+O(\beta^{-3}).
 \end{split}
$$
Together with (2),(4) this proves (1). In particular it is unnecessary to approximate the Gibbs law in a cube whose side grows with inverse temperature. The order of limits remains that of the question.

## Reproduction and limitations

Run `python -B -I -X utf8 check.py` for exact Fourier-polynomial bounds and combinatorial checks of the mixed derivative. [Output](check_output.txt) · [Research record](log.md). These calculations do not bound the remaining nonlocal current variance from above. Matching lower bounds on the stiffness and reader performance remain open.
