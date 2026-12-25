# PC-1568 appendix · Recovering initial statistics from based monodromy

This appendix proves a static spectral encoding result. It applies at a single time, for example at initialization. The subsequent moment calculation uses the polynomial vector field of the discretized equation. It can start directly from joint field moments. The inverse proved here supplies an optional way of obtaining those moments from spectral input. It gives no linear evolution of scattering coordinates.

## 1. Data and conclusions

Fix a period $P>0$, the origin $0$ and the ordered component basis. Use the continuous representative of a complex periodic $H^1$ field and put

$$
 K_B=\left\{q:\int_0^P (|q|^2+|q'|^2)\,dx\le B^2\right\},
 \qquad
 A_q(x,\lambda)=
 \begin{pmatrix}-i\lambda&q(x)\\-\overline{q(x)}&i\lambda\end{pmatrix}.
$$

Let $F_q'=A_qF_q$, $F_q(0,\lambda)=I$ and $M_q(\lambda)=F_q(P,\lambda)$. Write $S(q)$ for the sequence of real and imaginary parts of all four entries of $M_q(\lambda)$ at all $\lambda\in\mathbb Q$, in any fixed effective enumeration. All these evaluations use the same field and the same base.

**Proposition.** The map $S$ is injective. On $K_B$ with the uniform norm it is a homeomorphism onto its image in the product topology. For a probability law on $K_B$, the joint moments of the coordinates of $S$ of all finite orders determine the field law. Given a known finite bound $B$, one can uniformly approximate every polynomial of finitely many field samples and their conjugates by polynomials in finitely many coordinates of $S$, with a verifiable error. Section 4 specifies the effective input needed to compute such expectations.

No spatial homogeneity or simplicity of the Floquet spectrum is needed. The joint moments include products across different spectral parameters. We make no claim of recovery from separate one-parameter marginals. The trace alone fails even for deterministic data. For $D=\operatorname{diag}(e^{i\theta/2},e^{-i\theta/2})$, the field $e^{i\theta}q$ gives $DM_qD^{-1}$. Distinct nonzero constant fields differing by a phase thus have identical traces, and their point masses are homogeneous laws.

## 2. Injectivity

### Transformation kernels for the first column

Write $A_q=D_\lambda+Q_q$ with $D_\lambda=\operatorname{diag}(-i\lambda,i\lambda)$ and $Q_q$ off diagonal. Set $E(t)=\exp(tD_\lambda)$ and $e_1=(1,0)^{\mathsf T}$. Variation of constants gives

$$
 F_q(x,\lambda)=E(x)+\int_0^x E(x-t)Q_q(t)F_q(t,\lambda)\,dt .
$$

For real $\lambda$ the order $n\ge1$ term obtained by iterating this identity on $e_1$ is the integral of

$$
 E(x-t_n)\left(\prod_{k=n,\ldots,1} Q_q(t_k)E(t_k-t_{k-1})\right)e_1
$$

over $0<t_1<\cdots<t_n<x$, with $t_0=0$, $t_{n+1}=x$ and factors written in descending order from left to right. Each $Q_q$ switches components. The total length in component two is

$$
 s=\sum_{\substack{1\le k\le n\\ k\ {\rm odd}}}(t_{k+1}-t_k).
$$

The phase is $e^{-i\lambda x}e^{2i\lambda s}$. The remaining scalar is a product of $-\bar q(t_k)$ at odd switches and $q(t_k)$ at even switches. The final component is one for even $n$ and two for odd $n$. For fixed $x,t_2,\ldots,t_n$, changing $t_1$ to $s$ has absolute Jacobian one, also when $n=1$ and $s=x-t_1$. Keep the indicator of the original inequalities after substitution and integrate the scalar over the remaining ordered variables. This defines a measurable kernel supported on $0\le s\le x$ with bound

$$
 \|q\|_\infty^n\,\frac{x^{n-1}}{(n-1)!}.
$$

These bounds are summable uniformly on the triangle. Summing the positive even orders into $a_q$ and the odd orders into $b_q$, and restoring the zeroth order, gives

$$
 \begin{aligned}
 (F_q)_{11}(x,\lambda)&=e^{-i\lambda x}
 \left(1+\int_0^x a_q(x,s)e^{2i\lambda s}\,ds\right),\\
 (F_q)_{21}(x,\lambda)&=e^{-i\lambda x}
 \int_0^x b_q(x,s)e^{2i\lambda s}\,ds .
 \end{aligned}
$$

Both kernels have absolute value at most $L e^{PL}$ if $\|q\|_\infty\le L$. The integral expansion itself converges by the simplex bound $(xL)^n/n!$. These estimates justify summation under the integrals.

### Reduction to a backward integral inequality

Suppose $S(p)=S(q)$. The integral expansion is continuous in real $\lambda$ by uniform convergence, so $M_p=M_q$ on the whole real axis. Since $\operatorname{tr}A_p=0$, differentiation of the determinant gives $\det F_p=1$. For $d=q-p$,

$$
 (F_p^{-1}F_q)'=F_p^{-1}
 \begin{pmatrix}0&d\\-\bar d&0\end{pmatrix}F_q .
$$

The product on the left is $I$ at both endpoints. Its derivative has entry $21$ equal to $-\bar d (F_p)_{11}(F_q)_{11}-d(F_p)_{21}(F_q)_{21}$. Integrate and change the overall sign. For each $x$ extend all kernels by zero outside $[0,x]$ and let $*$ denote convolution in the second argument at that $x$. Put

$$
 U=a_p+a_q+a_p*a_q,\qquad V=b_p*b_q .
$$

These kernels vanish outside $[0,2x]$ and satisfy $|U|+|V|\le C=2A+2PA^2$ for $A=Le^{PL}$ and $L=\max(\|p\|_\infty,\|q\|_\infty)$. Indeed each convolution integrates over a set of length at most $x$. The identity becomes

$$
 0=\int_0^P e^{-2i\lambda x}
 \left\{\bar d(x)+\int_0^{2x}e^{2i\lambda s}
 [\bar d(x)U(x,s)+d(x)V(x,s)]\,ds\right\}\,dx .
$$

With $y=x-s$, the inner range is $-x\le y\le x$. Absolute integrability permits exchanging the integrations. Hence $\int_{-P}^P e^{-2i\lambda y}g(y)\,dy=0$ for every real $\lambda$, where

$$
 g(y)=\mathbf 1_{[0,P]}(y)\bar d(y)
   +\int_{|y|}^P [\bar d(x)U(x,x-y)+d(x)V(x,x-y)]\,dx .
$$

Here the first summand is defined to be zero for $y<0$. Differentiation at $\lambda=0$ annihilates every polynomial moment of this integrable compactly supported density. Polynomials are uniformly dense in continuous functions on the interval, so the finite measure $g(y)\,dy$ is zero. For almost every $0<y<P$ this implies

$$
 |d(y)|\le C\int_y^P |d(x)|\,dx .
$$

The absolutely continuous function $H(t)=\int_{P-t}^P|d(x)|\,dx$ has $H(0)=0$ and $H'(t)\le C H(t)$ almost everywhere. Thus $e^{-Ct}H(t)$ is nonincreasing and nonnegative, hence zero. Continuity gives $p=q$ everywhere.

## 3. Compactness and the law

For $q\in K_B$ the fundamental theorem of calculus and Cauchy–Schwarz give

$$
 |q(x)-q(y)|\le B|x-y|^{1/2},\qquad
 \|q\|_\infty\le L_B=(P^{-1/2}+\sqrt P)B .
$$

For the second bound start at a point where $|q|\le B/\sqrt P$. Arzelà–Ascoli gives a uniformly convergent subsequence of any sequence in $K_B$. A further subsequence converges weakly in periodic $H^1$. Its weak limit agrees with the uniform limit by $L^2$ convergence and has norm at most $B$ by weak lower semicontinuity. Thus $K_B$ is compact in the stated topology.

For real $\lambda$, $A_q^*=-A_q$ gives $F_q^*F_q=I$ by differentiation. Using the identity for $(F_p^{-1}F_q)'$ without assuming matching endpoints, in the Euclidean operator norm we obtain

$$
 \|M_q(\lambda)-M_p(\lambda)\|
 \le \int_0^P |q-p|\,dx \le P\|q-p\|_\infty .                    \tag{I.1}
$$

This estimate also holds for piecewise constant inputs. Thus $S$ takes values continuously in $[-1,1]^{\mathbb N}$. A continuous injection from a compact space into a Hausdorff space is a homeomorphism onto its image, since images of closed subsets are compact and hence closed.

The real algebra of finite coordinate polynomials on $S(K_B)$ contains constants and separates points. The real Stone–Weierstrass theorem makes it uniformly dense in the continuous real functions there. Apply it separately to the real and imaginary parts of $G\circ S^{-1}$ for any continuous $G$ on $K_B$. Coefficients may be approximated by complex rationals since every monomial is bounded by one. Integrating the approximants determines $\mathbb E G$ and hence the probability law on the compact metric space $K_B$. This also identifies the $H^1$ Borel law. Indeed the squared $H^1$ distance to a fixed $H^1$ field is the increasing limit of its finite weighted Fourier sums, continuous in the uniform topology at each finite cutoff. Balls with centers in a countable dense subset generate the $H^1$ Borel sets, and the embedding into continuous functions is continuous in the other direction.

## 4. An effective uniform approximation

Assume that $P>0$ and an upper radius $B>0$ are computable reals, meaning that certified rational enclosures of arbitrarily small width are available. A larger known rational radius works as well. The zero-radius case gives just the zero field. Fix a positive rational tolerance $\varepsilon$. Let $G$ be a polynomial with computable coefficients in $q(x_j),\overline{q(x_j)}$ at finitely many computable positions in $[0,P]$. The search below takes place on the whole ball independently of the law.

### Finite nets inside the ball

Use $\phi_k(x)=P^{-1/2}e^{2\pi i kx/P}$, $w_k=1+(2\pi k/P)^2$, and $q=\sum c_k\phi_k$. Parseval gives $\sum w_k|c_k|^2\le B^2$. For $m\ge1$ the uniform truncation error is at most

$$
 \frac B{\sqrt P}\left(\sum_{|k|>m}w_k^{-1}\right)^{1/2}
 \le \frac{B\sqrt P}{\pi\sqrt{2m}} .
$$

The inequality follows from $\sum_{k>m}k^{-2}\le 1/m$. In the retained modes round the real and imaginary parts of each $\sqrt{w_k}c_k/B$ toward zero to a multiple of $2^{-m}$. The resulting vector belongs to the finite list of such lattice vectors in the closed Euclidean unit ball. Membership in this list is an exact rational test. Map every vector $v$ in the list back to

$$
 p_v=\sum_{|k|\le m}\frac{Bv_k}{\sqrt{w_k}}\phi_k .
$$

Each $p_v$ belongs to $K_B$. Rounding costs at most $B\sqrt{2(2m+1)}\,2^{-m}$ in $H^1$. By Section 3 these points form a uniform net of radius

$$
 \rho_m=\frac{B\sqrt P}{\pi\sqrt{2m}}
       +L_B\sqrt{2(2m+1)}\,2^{-m}\longrightarrow0 .
$$

### Certifying one candidate

Let $R(z)=\sum_\alpha r_\alpha z^\alpha$ be a finite polynomial with complex rational coefficients in the real spectral coordinates. A monomial difference telescopes one factor at a time. By (I.1) a uniform Lipschitz bound for $R\circ S$ in field sup norm is $L_R=P\sum_\alpha |r_\alpha|\,|\alpha|$. If the coefficients and total degrees of the monomials of $G$ are $g_\beta,d_\beta$, a bound for $G$ is

$$
 L_G=\sum_{d_\beta>0}|g_\beta|d_\beta
                   \max(1,L_B)^{d_\beta-1}.
$$

Thus for every $m$,

$$
 \sup_{q\in K_B}|G(q)-R(S(q))|
 \le \max_v |G(p_v)-R(S(p_v))|+(L_G+L_R)\rho_m .             \tag{I.2}
$$

The right side can be enclosed to arbitrary accuracy. To see this explicitly, approximate $p_v$ by its left endpoint values on $J$ equal subintervals of length $\ell=P/J$. The sup error is at most $B\sqrt\ell$, so the endpoint matrix error is at most $PB\sqrt\ell$ by (I.1). The approximate matrix is the ordered product of the $J$ exponentials $\exp(\ell A_{p_v}(j\ell,\lambda))$, with later factors on the left. For a single factor, the degree-$a$ exponential truncation has error bounded by

$$
 e^b b^{a+1}/(a+1)!,\qquad b=\ell(|\lambda|+L_B).
$$

If every factor is computed to total operator error $\eta$ including arithmetic, unitarity of the exact factors and telescoping bound the product error by $(1+\eta)^J-1$. First choose $J$, then $\eta$ and $a$, to make the two errors as small as desired. All trigonometric polynomial evaluations and finite arithmetic can be enclosed by increasing precision. Real coordinate enclosures may be intersected with $[-1,1]$. These facts give enclosures of the finite maximum and both other terms in (I.2), without any evaluation of $S^{-1}$.

### Termination and expectation error

Enumerate the candidate polynomials $R_1,R_2,\ldots$. At stage $m$ compute, for each of the first $m$ candidates on the level-$m$ net, a rational upper bound on the right side of (I.2) exceeding that side by at most $2^{-m}$. Accept the first bound strictly below $\varepsilon/2$. Each stage uses only finite operations. By Section 3 some fixed candidate has true uniform error below $\varepsilon/4$. Its net maximum never exceeds that error, since every net point lies inside $K_B$. Its Lipschitz bound is fixed while $\rho_m$ and $2^{-m}$ vanish. Thus the test eventually succeeds, including when other candidates have errors exactly at the threshold. This argument requires no known modulus of continuity for the inverse.

To obtain the expectation, assume access to each requested joint moment $\mathbb E S^\alpha$ to any specified absolute accuracy. Equivalently one may supply mixed moments of the entries of $M$ and their conjugates, expanding real and imaginary parts by linearity. For an accepted polynomial choose a rational $C_R\ge1+\sum |r_\alpha|$ and obtain each moment to error at most $\varepsilon/(2C_R)$. Exact rational summation of these approximate moments against $r_\alpha$ adds error at most $\varepsilon/2$. The total error is below $\varepsilon$. The same proof uses unnormalized expectations for any subprobability measure, with the constant moment equal to its mass.

For a fixed mesh, any finite polynomial obtained by propagating a polynomial observable backwards through finitely many truncated time steps and substituting the initial transfer products is of the prescribed sample form, provided its parameters are computable. The search can be applied to that whole polynomial with its own tolerance. This accounts for any large factors such as powers of $h^{-1}$ before inverse approximation. No assertion of feasible search size or a mesh-independent required moment order follows.

## 5. Input requirements and limits of recovery

**Starting from a field law.** If joint field sample moments are computable directly, the last polynomial can be averaged immediately. The forward spectral moments on $K_B$ are also computable from these data. Use the piecewise constant product above for the random $q$, then truncate each exponential. Every resulting entry is a polynomial in finitely many samples and conjugates. For a product of $d$ entries or conjugate entries, a uniform error $\delta$ per entry gives product error at most $(1+\delta)^d-1$ by telescoping, since the exact entries have modulus at most one. The same bound holds after integration. This avoids any implicit assumption that an arbitrary law given only by its existence is numerically accessible.

**Unbounded laws.** The full real spectral sequence still determines an $H^1$ law abstractly. Its joint moments determine its law on the compact cube by the same polynomial argument, and $S(H^1)=\bigcup_{n\ge1}S(K_n)$ is a countable union of compact sets. The continuous inverses on these sets agree on overlaps and define a Borel inverse into the uniform topology, hence also into $H^1$ by the Fourier argument in Section 3. For effective use of Section 4 on a cutoff, assume access to moments restricted to $\{\|q\|_{H^1}\le B\}$, including its mass, either on the field side or on the spectral side. The indicator of this set need not be continuous in the spectral topology. For example, a single Fourier mode of fixed $H^1$ norm greater than $B$ tends uniformly to zero as its frequency tends to infinity, and (I.1) gives spectral convergence. Abstract determination alone supplies no precision bound for this restriction. Quantifying the discarded contribution further requires a tail estimate for the particular observable.

**Stability.** Even all real parameters equipped with the supremum matrix norm do not in general give a Lipschitz inverse for point evaluation. Fix $x_\ast=P/2$, $0<\delta<\min(1,P/2)$ and $a>0$ small enough that $8a^2/3\le B^2$. The periodic tent

$$
 q_\delta(x)=a\sqrt\delta\,(1-|x-x_\ast|/\delta)_+
$$

has squared $H^1$ norm $2a^2+2a^2\delta^2/3$ and peak $a\sqrt\delta$. Yet (I.1) bounds $\sup_{\lambda\in\mathbb R}\|M_{q_\delta}(\lambda)-M_0(\lambda)\|$ by $a\delta^{3/2}$. The ratio of the peak to this bound diverges. The search proves convergence with refinable joint data on a known ball. It offers no fixed noise tolerance for arbitrarily accurate reconstruction.

The continuum argument reconstructs initial statistics at one time. The exact extreme-coefficient identities on the lattice are separate algebraic readouts. Neither step solves the time evolution by a linear phase rule in spectral variables.
