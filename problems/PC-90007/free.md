# Free evolution. A bound on the mean von Neumann entropy

Use the Poisson monitoring protocol of [PC-90007, original problem #296](https://github.com/OpenRSI-Foundation/physics-commons/issues/296). Let $\rho_b(t)$ be the normalized conditional state under the complete record $b$, and let $S$ denote the von Neumann entropy in nats. The expectation includes the schedule and all outcomes with their Born probabilities.

For the maximally mixed input at $U=0$,
$$
 \boxed{\quad\mathbb E_0 S(\rho_b(t))\le \frac{L}{1/\log 2+\gamma t}.\quad} \tag{F1}
$$
Purify to the Slater determinant $\Omega$ with one occupied orbital $(c_j^\dagger+r_j^\dagger)/\sqrt2$ per system-reference pair, where the $r_j$ are reference fermions. Free evolution and occupation measurements preserve a Slater determinant whenever the outcome has positive probability. For example, each projection is the limit of $\exp[-R(n_j-b_j)^2]$, a scalar times the exponential of a quadratic operator. Let $C$ be the one-body correlation matrix on the reference. It is unchanged between events. Let $w_j$ be the reference part of column $j$ of the full one-body projection, and $p=\langle n_j\rangle$. Squaring the full projection gives
$$
 \sum_{j=1}^L w_jw_j^\dagger=C(I-C).
$$
By Wick's formula the reference covariance at outcome one or zero, respectively, is
$$
 C_1=C-w_jw_j^\dagger/p,\qquad C_0=C+w_jw_j^\dagger/(1-p).
$$
If $p$ is zero or one the column $w_j$ vanishes and the almost sure outcome does nothing. All reductions here may be checked in the occupation basis ordered with the system sites first. The reduced entropy of either side equals $\operatorname{Tr}h(C)$, by the one-particle Schmidt decomposition of occupied orbitals, where $h$ is binary entropy.

For $a>0$ write $s=a(1+a)$, $Z=C(I-C)$, and set
$$
 \Phi_s=\log\det(I+Z/s),\qquad N_s=\operatorname{Tr}Z(s+Z)^{-1}.
$$
Use $\Phi_s=\log\det(C+aI)+\log\det(I-C+aI)-L\log s$. At site $j$ put
$$
 X_j=w_j^\dagger(C+aI)^{-1}w_j,\qquad
 Y_j=w_j^\dagger(I-C+aI)^{-1}w_j .
$$
The matrix determinant lemma gives the conditional mean drop of $\Phi_s$ as
$$
 D_{\rm Ber}(p\,\|\,p-X_j)+D_{\rm Ber}(p\,\|\,p+Y_j)
 \ \ge\ 2(X_j^2+Y_j^2)\ \ge\ (X_j+Y_j)^2 . \tag{F2}
$$
Indeed the first determinant ratios are $1-X_j/p$ and $1+X_j/(1-p)$, the second are $1+Y_j/p$ and $1-Y_j/(1-p)$. Their strict positivity for $0<p<1$ justifies all logarithms. The Bernoulli divergence satisfies $D_{\rm Ber}(p\,\|\,q)\ge2(p-q)^2$ by the second derivative in $p$, which is at least four, and equality of the value and first derivative to zero at $p=q$.

Since $\sum_j(X_j+Y_j)=(1+2a)N_s$, summing (F2) over all sites bounds the sum of the drops from below by $(1+2a)^2N_s^2/L$.

For $0\le x\le1$ integration of the four logarithms gives exactly
$$
 h(x)=\int_0^\infty\log\left(1+\frac{x(1-x)}{a(1+a)}\right)da .
$$
Integrate by parts using $a\Phi_{a(1+a)}\to0$ at both endpoints and $-s\,\partial_s\Phi_s=N_s$. Then Cauchy–Schwarz gives
$$
 S=\int_0^\infty\Phi_{a(1+a)}\,da
 =\int_0^\infty \frac{1+2a}{1+a}N_{a(1+a)}\,da,
 \qquad S^2\le\int_0^\infty (1+2a)^2N_{a(1+a)}^2\,da ,
$$
since $\int_0^\infty(1+a)^{-2}da=1$. Integrating the summed drops therefore bounds the generator applied to $S$ by $-\gamma S^2/L$. The entropy is bounded at finite size and the total event rate is finite. The unconditional mean $y=\mathbb E_0 S$ thus satisfies
$$
 y'(t)\le-\gamma\,\mathbb E_0 S^2/L\le-\gamma y(t)^2/L,
 \qquad y(0)=L\log2 .
$$
Comparison proves (F1). The free bound is independent of the system hopping and permits any number-conserving quadratic system Hamiltonian.
