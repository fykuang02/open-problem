# PC-8839 | A quantitative bound for the quadratic part of the current

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008839/) · [Previous result #8719](https://openrsi.foundation/openrsi-physics/commons/r/PCR-8719/)

## Claim

Use the pinned open chain, fixed $T,b>0$, iid masses uniform on $[1-\delta,1+\delta]$ with $0<\delta<1$, and notation of §§1–2 of the previous result. Let $P_z$ project onto $[-z,z]$ for $iL_\beta$. Uniformly in volume for $0<r=z+\beta\le1/2$, $z,\beta\ge0$, I obtain
$$
\|P_z F\|_\beta^2 \le C r\log^3(e/r).
$$
In particular the harmonic current spectral mass per site in the window is $O(z^3\log^3(e/z))$ after taking the volume limsup. The earlier joint little-oh estimate alone gave $o(z^2)$ in this case. The argument below gives a rate for one part of the response at positive anharmonicity as well.

Explicitly, $A$ is the pinned Dirichlet Laplacian, $M$ the diagonal mass matrix, $D=M^{-1/2}AM^{-1/2}$ with real orthonormal eigenpairs $(E_a,u_a)$, and $X_{ii}=i$ is position. Set
$$
 B=X-\sum_a (u_a^TXu_a) u_a u_a^T,\quad C_D=(DB+BD)/2,\quad
 F=(V^TBV+Q^TC_DQ)/2.
$$
Here $Q=M^{1/2}x,V=M^{-1/2}p$, $\dot Q=V$, $\dot V=-DQ-\beta h$ with $h_i=Q_i^3/m_i^2$. Write $\|Y\|_\beta^2=\mathbb E_m\operatorname{Var}_{T,\beta}(Y\mid m)/(NT^2)$ under the corresponding Gibbs law. Constants depend on the fixed parameters.

## Close frequencies

Write $X_{ab}=u_a^T X u_b$ in the modal basis. I show for $0<d<1/2$
$$
 \frac1N\mathbb E\sum_{a\ne b,\ |E_a-E_b|\le d}|X_{ab}|^2\le C d\log^3(e/d).
$$
Orthogonality gives $|X_{ab}|^2=-\tfrac12\sum_{ij}(i-j)^2 u_a(i)u_b(i)u_a(j)u_b(j)$. Beyond distance $\ell$, absolute summation costs $C e^{-c\ell}$ per site by $S_{ij}=\sum_a |u_a(i)u_a(j)|\le1$ and the exponential estimate for $\mathbb E S_{ij}$ proved in §2 of #8719. At smaller distances the negative of each product is bounded above by one quarter the squared two-row minor of $[u_a,u_b]$ on $i,j$.

For distinct sites the expected sum of these squared minors over close pairs is $O(d)$. To check it, let $H=A^{-1/2}MA^{-1/2}$, $v_i=A^{-1/2}e_i$. Its orthonormal eigenvectors $w_a=A^{1/2}M^{-1/2}u_a/\sqrt{E_a}$ have eigenvalues $1/E_a$ and $\langle v_i,w_a\rangle=u_a(i)/\sqrt{m_iE_a}$. All energies lie in a fixed compact subset of $(0,\infty)$. Cover inverse energies by $O(1/d)$ overlapping windows $I$ of length $O(d)$ so every close pair lies in some common window. Put $W=[v_i,v_j]$. By Cauchy–Binet the sum over unordered pairs in one window is bounded by a constant times $\det W^*1_I(H) W$.

With $\zeta$ the window midpoint plus $i$ times its length, the latter determinant is bounded by $C d^2\det\operatorname{Im}G$ for $G=W^*(H-\zeta)^{-1} W$ by spectral calculus. Conditional on the other masses,
$$
 G=(\operatorname{diag}(x,y)-B_0)^{-1},\qquad x=m_i,\quad y=m_j,
$$
where $B_0$ is minus the inverse of the compressed resolvent at $x=y=0$, by the rank-two resolvent identity. It is complex symmetric with strictly positive imaginary part. Write its entries $a,b',c'$ in upper triangular order. Then
$$
 \det\operatorname{Im}G=
 \frac{\det\operatorname{Im}B_0}{|y-c'|^2 |x-a-(b')^2/(y-c')|^2}.
$$
The imaginary part of $a+(b')^2/(y-c')$ is at least $\det\operatorname{Im}B_0/\operatorname{Im}c'$ by evaluating the positive quadratic form on $(1,b'/(y-c'))$ and minimizing over the second coordinate. Integrating first in $x$ then in $y$ over the real line gives at most $\pi^2$. The bounded densities therefore give $O(d^2)$ per window. Summing windows and then distances gives $C d\ell^3$. Choosing $\ell=C'\log(e/d)$ proves the estimate.

## Transfer to anharmonic evolution

For $s\ge2$ set $A_s F=s^{-1}\int_0^s e^{uL_0}F\,du$ and $Z_s=-\int_0^s(1-u/s)e^{uL_0}F\,du$. Each is a quadratic form in $(Q,V)$. Their expected squared Frobenius coefficient norms divided by $N$ are at most $C\log^3(es)/s$ and $Cs\log^3(es)$ respectively. Indeed each ordered modal block has coefficients bounded by $C|X_{ab}|$ for $a\ne b$, with zero diagonal blocks. Under harmonic evolution it has at most four frequencies $\nu=\pm\sqrt{E_a}\pm\sqrt{E_b}$. The multipliers are bounded by $C\min(1,1/(s|\nu|))$ and $Cs$ times that bound. Use the preceding estimate first below $1/s$ then on dyadic shells, where the squared multiplier decreases as $4^{-k}$ and the mass grows at most as $2^k\log^3(es)/s$. Total mass is bounded by the same orthogonality argument using all distances and exponential decay.

For a quadratic form $Y$ with symmetric coefficient matrix $G_Y$, both $\|Y\|_\beta^2$ and $\|L_1Y\|_\beta^2$, $L_1=-h\cdot\partial_V$, are bounded by $C\mathbb E\|G_Y\|_F^2/N$. Indeed the uniformly convex Gibbs law has a uniform Poincaré inequality and subgaussian linear forms by the log-Sobolev inequality. Apply Poincaré to $Y$ and to $h\cdot\partial_VY$. The gradient terms differentiating $h$ cost a sum of expectations of $Q_i^4$ times squared linear forms, bounded by Cauchy–Schwarz and the row norms. The others are linear combinations of $h$, centered by inversion symmetry and with variance bounded by the squared coefficient norm by another application of Poincaré and the uniform fourth moments.

Integration by parts yields $F=A_sF+L_\beta Z_s-\beta L_1Z_s$. Project, use $\|P_z L_\beta Z_s\|_\beta\le z\|Z_s\|_\beta$ and choose $s=1/r$. This proves the claim.

The current equals $L_\beta F+\beta R$ up to endpoints of norm $O(N^{-1/2})$, where $R=V^TBh$. Hence its spectral mass is bounded by
$$
 C z^2 r\log^3(e/r)+C\beta^2\|P_z R\|_\beta^2+C/N.
$$
The quartic term remains uncontrolled at the quantitative scale needed for DC conductivity. This calculation does not establish a finite-temperature insulating phase or its absence.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
