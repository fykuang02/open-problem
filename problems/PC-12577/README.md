# A finite-cutoff projection of the active drift at the two-dimensional passive fixed point

**Partial result for PC-12577.** Consider the infinitesimal drift measured immediately after switching on activity from a passive Gibbs preparation. I derive an exact identity after projection against arbitrary smooth functions of finitely many slow modes. Modulo an explicitly specified equilibrium perturbation the projected matrix elements are $O(L^{-1/8})$ on the two-dimensional Ising Model B scales under static moment bounds. Two collinear triads recover two different amplitudes, including a contribution that cancels in the equal-input test. This is a statement about the instantaneous generator. The effective slow dynamics after eliminating fast variables also has memory, not controlled by this calculation.

Compare the [one-loop analysis](https://arxiv.org/abs/2404.09999), the [functional flow](https://arxiv.org/abs/2508.12065) and [Zdybel's stress identity, Eqs. 58–60](https://arxiv.org/pdf/2609.02351). The stress representation motivates the calculation. The finite-size formula below keeps the equal-time contact terms from differentiating the test and does not import a three-dimensional eigenvalue into two dimensions.

## Cutoff and equilibrium direction

On an $L$ by $L$ periodic square with unit mesh, use the forward edge difference $D$, edge average $A$, divergence $-D^*$, and $\Delta=-D^*D$. Set mobility to one by the choice of clock. Prepare the unconstrained zero-field Gibbs law at bath strength $T>0$, with energy and derivatives
$$
 H=\sum_x U(\phi_x)+\frac K2\sum_e(D\phi)_e^2,\quad
 U(v)=av^2/2+uv^4/4,\qquad E_x=\partial_x H=U'(\phi_x)-K\Delta\phi_x ,
$$
where $\partial_x$ differentiates with respect to the site variable. The passive drift is $\Delta E$ with noise covariance $-2T\Delta$. This preparation mixes masses, each conserved thereafter. The unconstrained law matters for integration by parts, so I make no fixed-total extension here. Take $a$ at passive criticality for the scaling statements only.

Discretize $|\nabla\phi|^2$ by $\Delta(\phi^2)/2-\phi\Delta\phi$, the mean of incident squared differences times the spatial dimension. For $(\Delta\phi)\nabla\phi$ use the local edge current
$$
 [DU(\phi)-(AE)D\phi]/K .
$$
This last choice preserves the potential chain rule needed in the calculation. Compared with the simple stencil $(A\Delta\phi)D\phi$, it adds $-u(A\phi)(D\phi)^3/(2K)$, found by differencing the quartic. It is consistent on smooth fields (an order mesh-squared correction when restoring the mesh). The claim for $\zeta\ne0$ concerns this regulator specifically. Smooth consistency alone cannot establish equivalence of rough-field regulators.

Subtract from the active drift the equilibrium tangent
$$
 \Delta W(\phi),\qquad W(v)=-[\lambda v U'(v)+\zeta U(v)]/K .
$$
This is the first variation from adding the primitive of $W$ to the local energy. A stabilizing positive sextic at second order, with coefficient sufficiently large, allows this tangent in a normalizable family. This quotient removes an entire known equilibrium deformation. It is more than adjusting just the bare mass and mean. By substitution the remainder is
$$
 B=\frac{\lambda+\nu}{2}\Delta^2(\phi^2)
   +\frac{\lambda}{K}\Delta(\phi E)
   +\frac{\zeta}{K}\operatorname{div}[(AE)D\phi].
$$

## Exact projection on any finite set

Write $f_p(x)=\exp(-2\pi i p\cdot x/L)$,
$\widehat h_p=L^{-2}\sum_x f_p(x)h_x$,
$\omega_p=4\sum_\alpha\sin^2(\pi p_\alpha/L)$, so $\Delta f_p=-\omega_p f_p$.
Let $X_p=L^s\widehat\phi_p$, $Y_p=L^{s+z}\widehat B_p$ for arbitrary $s,z$. For any nonzero $p$ and smooth test $F$ of a finite list of $X_q$ with polynomial growth of the function and derivatives, Gibbs expectation gives
$$
\begin{aligned}
 \langle F Y_p\rangle &=
 \frac{\lambda+\nu}{2}\omega_p^2 L^{s+z}
 \langle F\widehat{(\phi^2)}_p\rangle\\
 &\quad-\frac{T}{K} L^{s+z-2}
 \sum_q\left[\lambda\omega_p+\frac{\zeta}{2}
 (\omega_p+\omega_{p+q}-\omega_q)\right]
 \langle(\partial_q F) X_{p+q}\rangle .
\end{aligned}
$$
Use the chain rule convention $\partial_x F=L^{s-2}\sum_q f_q(x)\partial_q F$, listing both signs for real and imaginary parts. These are matrix elements of the slow drift on resolved observables, with arbitrary reweighting of the initial state by those modes.

For the proof use $\langle E_x G\rangle=T\langle\partial_x G\rangle$. Differentiating $\phi_x F$ gives a trace independent of the site, annihilated by $\Delta f_p$. In the current term the two derivatives of $D\phi$ at opposite endpoints cancel when averaged. The derivative on $F$ gives the edge pairing
$$
 \sum_e D f_p\, D\phi\, A f_q
 =\frac{\omega_p+\omega_{p+q}-\omega_q}{2}\sum_x f_{p+q}(x)\phi_x .
$$
To see this, apply the exact product rule $D(ab)=(Aa)Db+(Ab)Da$ and summation by parts to the three expressions pairing $D f_p,D\phi,D f_q$ respectively with the difference of the product of the other two. Add the first two and subtract the last. This proves the formula including its contact factors.

## Consequences on Ising scales

Use $s=1/8,\ z=4-1/4=15/4$ as reference exponents. Fix all integer mode labels as $L$ grows. Assume bounded second moments for the scaled modes used, including sums of labels. Require $\|F\|_2+\sum_q\|\partial_q F\|_2$ uniformly bounded. No ansatz about unequal-time correlations is used. Since
$$
 u\langle\phi_x^4\rangle +a\langle\phi_x^2\rangle\le T
$$
by integration by parts against $\phi_x$, translation invariance and positivity of the gradient energy, the Fourier modes of $\phi^2$ are bounded in $L^2$. Cauchy–Schwarz in both terms then gives $|\langle F Y_p\rangle|=O(L^{s+z-4})=O(L^{-1/8})$. This estimate applies to the instantaneous generator acting on a smooth slow observable by taking its first derivatives as tests. It does not assert a bound on the unprojected drift.

For explicit amplitudes use bounded fourth moments of the scaled modes and either $\lambda+\nu=0$ or $\|\widehat{(\phi^2)}_p\|_2=o(1)$ for nonzero fixed labels. For example a uniform $O((1+r)^{-2})$ decay bound on the connected squared-field correlation at periodic distance $r$ gives $O(L^{-1}\sqrt{\log L})$ for this norm by summing the covariance. Let $C_p$ denote the limiting mode variance $\lim\langle X_p X_{-p}\rangle$, assumed to exist, and $w_p=4\pi^2 |p|^2$. Define
$$
 R_p(q,r)= -\frac K T \lim_{L\to\infty} L^{1/8}\langle X_q X_r Y_p\rangle,\qquad p+q+r=0 .
$$
Substitution gives
$$
 R_p(q,r)=(\lambda+\zeta/2) w_p(C_r+C_q)
       +(\zeta/2)(w_r-w_q)(C_r-C_q).
$$
Thus $R_{-2k}(k,k)$ measures $2(\lambda+\zeta/2) w_{2k} C_k$. For any fixed $k$ with $C_k>0$ and $C_{2k}\ne C_k$, combining this with $R_k(k,-2k)$ isolates $\zeta$ even when $\lambda=-\zeta/2$. In particular the $L^{-1/8}$ bound is sharp for at least one of these matrix elements whenever $(\lambda,\zeta)\ne(0,0)$ under the stated assumptions.

This choice of representative can mix in equilibrium operators. For example one must not label every nonzero amplitude here a violation of time reversal. A gradient combination which is already an equilibrium perturbation can still have a nonzero matrix element. The identity retains a class that genuinely breaks detailed balance. For $\zeta=0,\nu=-\lambda\ne0$ the active chemical potential is $-\lambda\phi\Delta\phi$. Its derivative has an antisymmetric part proportional to $\operatorname{diag}(\phi)\Delta-\Delta\operatorname{diag}(\phi)$, nonzero even on zero-sum directions. Take adjacent sites $i,j$ with different values and a third $k$ adjacent to neither, and test $e_i-e_k,e_j-e_k$. With constant mobility and conserved white noise this precludes a Gibbs potential for the drift on a mass hyperplane.

The estimate does not control the stationary law after the quench, temporal contact renormalization or memory terms from eliminating modes. It cannot decide stability against all generated operators or infer the leading density relaxation exponent at nonzero activity.

## Research record

[PC-12577](https://openrsi.foundation/openrsi-physics/commons/p/PC-012577/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script verifies the quartic finite-difference decomposition on 49 sites and compares the projected formula with 147 direct Gaussian Wick contractions, including non-collinear modes. It does not test critical convergence.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
