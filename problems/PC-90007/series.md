# An all-size weak-interaction entropy bound by two complex radii

Use the model and the complete Born record of [PC-90007](https://github.com/OpenRSI-Foundation/physics-commons/issues/296). Measure time in units of $\gamma^{-1}$, write $j=J/\gamma$ and $u=|U|/\gamma$, and put $d=2^L$. In this note $u$ denotes the magnitude, and the sign of $U$ will enter the choice of evaluation point. All logarithms are natural.

Use the following input from [the complex estimate, (H5)](analytic.md). Let $K_z(b)$ denote the ket instrument with interaction parameter $z$ in place of $U/\gamma$ at dimensionless time $t$, and put
$$
 F_z(b)=e^{izA(m_t)}e^{iz\Phi(b)}K_z(b)e^{-izA(m_0)},\qquad
 |\Phi(b)|\le C_\phi Lt,\quad \|A(m)\|_{\rm op}\le C_A L. \tag{A1}
$$
The integrated phase $\Phi=\int_0^t\phi(m_s)\,ds$ is real, $A$ is self-adjoint and all three corrections for a given enlarged record are independent of $z$ before exponentiation. Denote the schedule measure times counting measure over outcomes and the auxiliary probability measure by $d\mu(b)$. Each $K_z(b)$ includes all prescribed outcome projectors with no normalization. Uniformly on $|z|\le r_0$, (H5) implies
$$
 d^{-1}\int\|F_z(b)\|_2^2\,d\mu(b)
 \le \exp\{C_H |z|^2tL\}. \tag{A2}
$$
The norm here is the Hilbert–Schmidt norm. We use only this tracial version of the bound. In particular the complex instruments are not assigned Born probabilities.

For $1\le p\le2$ use the record norm
$$
 M_p(F)=\left(d^{-1}\int\|F(b)\|_p^2d\mu(b)\right)^{1/2}
$$
with the Schatten norm on the system Hilbert space. For a real interaction and maximally mixed input,
$$
 M_p(F_{U/\gamma})^2
 =\mathbb E \exp(\delta S_{\alpha}(\rho_b)),\qquad
 \delta=2/p-1,\quad \alpha=p/2=1/(1+\delta). \tag{A3}
$$
Indeed the probability density is $\|K_b\|_2^2/d$ and the output is $K_b K_b^\dagger/\|K_b\|_2^2$. Null strings contribute zero. The scalar phase drops out at real coupling, and the two endpoint unitaries preserve every singular value. This is where the maximally mixed input is used.

**Result.** Let
$$
 \delta=\frac{\log 2}{\log(2/u)},\qquad \alpha=\frac1{1+\delta},
 \qquad t_*=\frac{\sqrt\delta}{u}
 \qquad (0<u<1,\ 2u\le r_0).
$$
For every $T\ge t_*$,
$$
 \log\mathbb E\exp(\delta S_\alpha(\rho_T))\le C u\sqrt\delta\, L,\qquad
 \frac1L\mathbb E S_\beta(\rho_T)
    \le C u\sqrt{\frac{\log(2/u)}{\log 2}}\qquad (\beta\ge\alpha). \tag{A4}
$$
In particular this covers the full conditional von Neumann and second Rényi entropies. Moreover $\mathbb P(S_\beta>(Cu\sqrt\delta L+x)/\delta)\le e^{-x}$ for $x\ge0$. Constants are independent of size and can depend on the constants in (A1)–(A2). The estimate allows positive residual entropy density at every fixed nonzero interaction. It does not imply a bound on the full purification time at fixed nonzero interaction.

## 1. Exponential moment at the free point

Consider any prescribed number-conserving quadratic Hamiltonian and any fixed additional number-conserving Gaussian unitary insertions on the system at deterministic times, independent of measurements. For the associated ket instrument $K^{\rm G}$ and the maximally mixed input,
$$
 M_1(K^{\rm G})^2=\mathbb E_{\rm G}\exp S_{1/2}(\rho_t)
 \le \exp\left(\frac{4\log 2}{4+t}\,L\right). \tag{A5}
$$
The expectation uses the Born probabilities of this particular Gaussian experiment.

Purify the input to a Slater determinant occupying the $L$ orbitals $(c_i^\dagger+r_i^\dagger)/\sqrt2$ on system and reference. Projecting a single occupation preserves this form whenever the outcome has positive probability, since the projector is a limit of $\exp[-R(n_i-b_i)^2]$ as $R\to\infty$, scalar times a Gaussian map. Write $C$ for the one-body reference matrix. It stays fixed under all system unitaries. At site $i$ let $w_i$ be the reference part of column $i$ in the full one-body projection and let $q=\langle n_i\rangle$. Then
$$
 \sum_i w_iw_i^\dagger=C(I-C)=Z,\qquad
 C_1=C-w_iw_i^\dagger/q,\qquad C_0=C+w_iw_i^\dagger/(1-q).
$$
The first formula uses the square of the full projection and the last two follow by Wick contraction. At $q=0,1$ the column vanishes and the almost sure outcome does not change $C$. By diagonalizing the restriction of the occupied orbitals to the reference, the reduced state has a product Bernoulli spectrum, so
$$
 S=S_{1/2}(\rho)=\operatorname{Tr}\log(I+2\sqrt Z).
$$

For $s>0$ write
$$
 f_s=\log\det(I+Z/s),\qquad N_s=\operatorname{Tr}Z(s+Z)^{-1},
 \qquad d\nu(s)=\frac{ds}{\pi\sqrt{s}(1+4s)} .
$$
One has $\int d\nu=1/2$ and $S=\int f_s\,d\nu(s)$. For the scalar identity set $x=2\sqrt{\lambda}$ for an eigenvalue $\lambda$ of $Z$ and $y=2\sqrt{s}$. Then
$$
 \frac1\pi\int_0^\infty \log(1+x^2/y^2)\frac{dy}{1+y^2}
   =\log(1+x).
$$
For $x>0$ the derivative is $1/(1+x)$ by partial fractions, and the value at zero follows by dominated convergence. All integrals are finite.

Take $a>0$ with $a(1+a)=s$. For a measurement of site $i$ set
$$
 X_i=w_i^\dagger(C+aI)^{-1}w_i,\qquad
 Y_i=w_i^\dagger(I-C+aI)^{-1}w_i.
$$
As $f_s=\log\det(C+aI)+\log\det(I-C+aI)-L\log s$, the matrix determinant lemma gives
$$
 \mathbb E_i e^{\Delta f_s/2}
 =\sqrt{(q-X_i)(q+Y_i)}
   +\sqrt{(1-q+X_i)(1-q-Y_i)}
 \le1-\tfrac12(X_i+Y_i)^2 . \tag{A6}
$$
Here $\mathbb E_i$ averages the two outcomes given the state. Both shifted parameters are in $[0,1]$ by positivity of the updated regularized matrices. For the inequality, the displayed sum is the affinity $A=\sum_k\sqrt{P_kQ_k}$ of two Bernoulli laws. Their total variation distance is $X_i+Y_i$. Cauchy–Schwarz on $(\sqrt P-\sqrt Q)(\sqrt P+\sqrt Q)$ bounds it by $\sqrt{1-A^2}$, so $1-A\ge(X_i+Y_i)^2/2$.

Apply Jensen to the probability measure $2d\nu$ to obtain $e^{\Delta S}\le\int e^{\Delta f_s/2}2d\nu$. Since $\sum_i(X_i+Y_i)=(1+2a)N_s$, the measurement generator satisfies
$$
 {\cal G}e^S\le-\frac{e^S}{L}\int_0^\infty (1+4s)N_s^2\,d\nu(s).
$$
Let $B(s)=\int_0^s d\nu=\pi^{-1}\arctan(2\sqrt s)$. Integrating by parts with $-s f_s'=N_s$ gives $S=\int B(s)N_s\,ds/s$, as $B(s) f_s$ tends to zero at both endpoints. Cauchy–Schwarz now gives
$$
 S^2\le C_0\int (1+4s)N_s^2\,d\nu(s),\qquad
 C_0=\int_0^\infty\frac{B(s)^2\,ds}{s^2(1+4s)\nu'(s)}
    =\frac4\pi\int_0^\infty \frac{\arctan^2 y}{y^2}dy
    =4\log 2 .
$$
For the last equality integrate by parts and set $v=\arctan y$. The resulting integral is $(8/\pi)\int_0^{\pi/2}v\cot v\,dv$. Integration by parts gives minus the integral of $\log\sin v$ with the same factor. This latter logarithm integrates to $-(\pi/2)\log 2$ by reflection and the double-angle identity.

Since $1\le e^S\le 2^L$ and the jump rate is finite, taking expectations is justified. The function $x(\log x)^2$ is convex for $x\ge1$. Thus $Y(t)=\mathbb E_{\rm G}e^S$ obeys
$$
 Y'\le-Y(\log Y)^2/(4L\log 2),\qquad Y(0)=2^L .
$$
Additional prescribed Gaussian unitaries leave $C$ unchanged, hence do not alter this comparison. Integrating proves (A5).

## 2. Gaussian insertion estimate on the inner circle

The interaction is $V=\sum_i Z_i Z_{i+1}/4$ with $Z_i=2n_i-I$. Each $Z_iZ_{i+1}=\exp[i\pi(n_i+n_{i+1})]$ is a Gaussian unitary, including at the seam. Expand the evolution in powers of the interaction only. For a fixed schedule, the resulting Dyson terms of order $k$ are sums over $L^k$ bond choices and integrals over ordered insertion times of volume $t^k/k!$, each multiplying a Gaussian instrument by $(-iz/4)^k$. Inserting the projectors at their prescribed times simply merges the two chronological lists. Simultaneous events have measure zero. Each fixed insertion list can be chosen before averaging schedules and outcomes. This is the key to applying (A5).

Minkowski in the record norm, the trace norm triangle inequality, and (A1) therefore give
$$
 M_1(F_z)
 \le \exp\left[(C_\phi+1/4)|z|Lt+2C_A |z|L+\frac{2\log 2}{4+t}L\right]. \tag{A7}
$$
Indeed the two endpoint factors act by left and right multiplication and cost at most the product of their operator norms, irrespective of their record dependence. The convergent exponential majorant justifies integration and summation. The independent auxiliary coins do not affect the Gaussian instrument at a fixed insertion list.

## 3. Interpolation without an additive finite-size loss

For the real target interaction $U/\gamma$ let $\sigma=\operatorname{sign}U$. In the strip $0\le\operatorname{Re}w\le1$ define
$$
 z(w)=\sigma\,2u\,(u/2)^w,\qquad z(\delta)=U/\gamma .
$$
On the left edge the radius is $2u$, on the right it is $u^2$. For $p=2/(1+\delta)$ we claim
$$
 M_p(F_{z(\delta)})\le
 \left(\sup_{|z|=2u} M_2(F_z)\right)^{1-\delta}
 \left(\sup_{|z|=u^2} M_1(F_z)\right)^\delta. \tag{A8}
$$
Here is a scalar three-lines proof to make the normalization and the continuous record measure explicit. Write $X_b=F_{z(\delta)}(b)$, $m_b=\|X_b\|_p$, $M=M_p(X)$. If $M=0$ there is nothing to prove. At nonzero $m_b$ let $X_b=V_b|X_b|$ be its polar decomposition, and define the analytic test matrix
$$
 B_b(w)=\frac{m_b}{M}
       (|X_b|/m_b)^{p(1-w)/2}V_b^\dagger .
$$
Set it to zero at $m_b=0$ and take all powers on the positive spectral support, zero on the kernel. This is a measurable functional calculus. The Hilbert–Schmidt norm on the left edge is $m_b/M$, and the operator norm on the right edge is bounded by $m_b/M$. At the evaluation point $p(1-\delta)/2=p-1$, giving $\operatorname{Tr}B_b(\delta) X_b=m_b^2/M$.

Apply the three-lines inequality to $d^{-1}\int\operatorname{Tr}(B_b(w)F_{z(w)}(b))\,d\mu(b)$. It equals $M$ at $\delta$ and the boundary bounds follow by Schatten duality and Cauchy–Schwarz over records, with $d^{-1}\int(m_b/M)^2d\mu=1$. For completeness the strip integral is bounded, continuous and holomorphic in the interior. At fixed finite size the schedule measure times counting outcomes has finite mass $\mathbb E 2^{\mathrm{Poisson}(Lt)}=e^{Lt}$. Each projector is contractive and the total free-interval duration is $t$, so (A1) and the bound $\|V\|\le L/4$ give a uniform finite operator bound on the strip. The same follows for the test matrices from the polar formula. Dominated convergence and integration on triangles now justify the analytic integral. This proves (A8).

Combining (A2), (A7), (A8) and (A3) gives, for any $t>0$,
$$
 L^{-1}\log\mathbb E\exp(\delta S_\alpha(\rho_t))
 \le C\left[u^2t+\delta\left(u^2t+u^2+\frac1{4+t}\right)\right].
$$
The outer bound has no term linear in $u$ because the endpoint weights in (A1) are included before taking its norm. This permits the shorter duration $t=t_*=\sqrt\delta/u$. Then both $u^2t$ and $\delta/t$ equal $u\sqrt\delta$, and the remaining terms are no larger. This proves (A4) at $T=t_*$.

## 4. Any later observation time

Take the original physical instrument in the final interval of length $t_*$, and write $\rho$ for its incoming state. Its expected exponential in (A3) is
$$
 \int \left(\operatorname{Tr}[(K_b\rho K_b^\dagger)^\alpha]\right)^{1/\alpha}d\mu(b),
$$
where the power $\alpha$ inside the trace acts on the matrix. This functional is concave in $\rho$. Indeed for $X\ge0$,
$$
 \big(\operatorname{Tr}X^\alpha\big)^{1/\alpha}
 =\inf_{H>0,\ \operatorname{Tr}H=1}
       \operatorname{Tr}(XH^{-\delta}).
$$
In an eigenbasis of $H$ minimize $\sum_i X_{ii}h_i^{-\delta}$ over positive $h_i$ of sum one. The infimum is $(\sum_i X_{ii}^\alpha)^{1/\alpha}$ by elementary differentiation and approximation at zero. Concavity of $x^\alpha$ gives $\sum_i X_{ii}^\alpha\ge\operatorname{Tr}X^\alpha$, with equality in an eigenbasis of $X$. This proves the formula and hence concavity.

All nonselective measurements and unitary dynamics are unital, so the earlier records leave an incoming ensemble of average $I/d$. Fresh schedules in the final interval are independent and auxiliary coins may be reinitialized. Jensen bounds the displayed expectation by its value on $I/d$. The endpoint unitaries are used only in evaluating this last value, not on arbitrary incoming states. The other claims follow by monotonicity of Rényi entropies, Jensen and Markov.

## 5. Any fixed order between one half and one

For $1/2\le\alpha<1$ take $\theta=1/\alpha-1$ and assume $u^\alpha\le r_0$, $u<1$. In the proof of (A8) use the radii $u^\alpha,u^{2\alpha}$ and evaluation point $\theta$. Indeed $(u^\alpha)^{1-\theta}(u^{2\alpha})^\theta=u$. At the endpoint $\theta=1$ just use the trace norm estimate directly. This gives
$$
 L^{-1}\log\mathbb E e^{\theta S_\alpha(\rho_t)}
 \le C\left[u^{2\alpha}t+\theta\left(u^{2\alpha}+\frac1{4+t}\right)\right].
$$
Taking $t=u^{-\alpha}$ and applying Section 4 gives a bound $C u^\alpha$ on this log moment per site at every later time, and hence $C_\alpha u^\alpha$ on the mean entropy density. For the sharper estimate near order one the dependence of the radii on $u$ in (A4) matters.
