# The collision-time response of smooth Ishimori profiles and a thermal singularity

For [PC-13932](https://openrsi.foundation/openrsi-physics/commons/p/PC-013932/) I find a uniform response law on the time scale of a comparable-width encounter, and an obstruction to continuing that argument into a hot background. For smooth profiles of scale $s$, the spin-field change relative to integrable dynamics is $O(\delta/s^2)$ over $O(s^2/J)$ time. There is a forced continuum equation for its leading coefficient. In contrast, the instantaneous perturbation of a thermal bond has infinite second moment at every $\delta>0$, and an order-$J$ perturbation already occurs with probability of order $\delta^{2/3}$ per bond.

[McRoberts and Moessner](https://arxiv.org/pdf/2402.18662) estimate a destruction probability of order $\delta^2s^2$ from overlap. [The earlier scattering study](https://arxiv.org/pdf/2207.08866) discusses near elasticity and exceptions in isolated encounters. The results below separate an isolated smooth encounter from the infinite-temperature decay problem. They do **not** measure the latter rate or rule out $\Gamma\sim\delta^2/s$ in a thermal ensemble.

## The response theorem

Take a fixed periodic interval in the coordinate $x=i h$, $h=1/s$, and $\tau=Jh^2 t$. Use a sequence of meshes fitting that interval. Let $U$ be any smooth unit-vector solution on a fixed $0\le\tau\le T$ of
$$
 U_\tau=U\times U_{xx}.
$$
Initialize both lattice chains by the same samples of $U(0)$. In particular one can use localized structures with widths and relative velocities of order one in the stretched variables, observed through an encounter on this interval. The period may be chosen large but is fixed. The assumption is smoothness of the **continuum** motion, with no initial lattice noise.

Write $D=D_+$ for forward difference divided by $h$, $D_-$ for backward difference and $\|v\|_{H_h^1}^2=h\sum_i(|v_i|^2+|Dv_i|^2)$. Suppress the sampling symbol on continuum fields. Uniformly in $0\le\delta\le1$ and $\tau\in[0,T]$, for small $h$,
$$
 \boxed{\ \|S_{1-\delta}-S_1+\delta h^2 W\|_{H_h^1}
          \le C_T\delta h^4\ },
 \tag{1}
$$
where $W(0)=0$ and
$$
 W_\tau=W\times U_{xx}+U\times W_{xx}
        +\tfrac14 U\times\partial_x(|U_x|^2 U_x).
 \tag{2}
$$
The constant depends on the smooth solution and period. In particular the squared profile change, measured per width, is $\delta^2 h^4\|W\|_{H^1}^2+O(\delta^2 h^6)$ by periodic quadrature. The norm controls pointwise spins as well. If a fixed smooth post-collision diagnostic separates a surviving outgoing structure from failure by a positive margin in this norm, the deformation alone cannot cross that margin in the stated limit. The result includes positional changes and phases, so it is an upper bound for the distance after optimizing those parameters. Squared distance is not a destruction probability.

A check on sharpness uses $U=(r\cos(x-c\tau),r\sin(x-c\tau),c)$, $r^2+c^2=1$. For this smooth wave the exact lattice angular velocity is $-c k_h^2/(1-\gamma h^2 r^2 k_h^2/4)$ with $k_h^2=4\sin^2(h/2)/h^2$. Equation (2) gives $W=-c r^2\tau U_x/4$, a nonzero phase response for $rc\ne0$. This example checks the coefficient, without making a claim of inelastic scattering.

## Stability on a whole encounter

Choose the overall spin precession convention giving $U_\tau$ above. Differentiating the Hamiltonian and using the unit bond identity $S_i\cdot S_{i+1}=1-h^2|DS_i|^2/2$ gives
$$
 S_\tau=F_\gamma(S)=S\times D_- A_\gamma(DS),\qquad
 A_\gamma(p)=\frac{p}{1-\gamma h^2|p|^2/4}.
$$
Use this last expression also to extend $F_\gamma$ to comparison fields that need not have unit length. Put $\Phi_\gamma(p)=-2\log(1-\gamma h^2|p|^2/4)/(\gamma h^2)$, continuously extended at zero coupling. Then $\nabla\Phi_\gamma=A_\gamma$. On any fixed bounded gradient ball its Hessian is bounded above and below by positive constants, and its third derivative is $O(h^2)$ uniformly in the coupling.

Here is a stability estimate that avoids exponential growth in the microscopic time $h^{-2}$. Compare $S$ with $R$ of residual $e=R_\tau-F_\gamma(R)$. Suppose $R,DR$ are bounded in sup norm, $B=D_-A_\gamma(DR)$ bounded in $H_h^1$, and $h^2\|DR_\tau\|_\infty$ bounded. Put $v=S-R$, $p=DS$, $q=DR$, $a=A_\gamma(p)-A_\gamma(q)$, and use the mesh inner product. For bounded $p$ define
$$
 E=\tfrac12\|v\|_2^2+
 h\sum_i\big[\Phi_\gamma(p_i)-\Phi_\gamma(q_i)-A_\gamma(q_i)\cdot Dv_i\big]
 \asymp\|v\|_{H_h^1}^2.
$$
We have $v_\tau=S\times D_-a+v\times B-e$. The derivative of the gradient part is
$$
 -\langle D_-a,v_\tau\rangle+
 \langle a-A_\gamma'(q)Dv,q_\tau\rangle .
$$
The highest derivative cancels because $D_-a\cdot(S\times D_-a)=0$. Sum by parts on $v\times B-e$, using $\|a\|_2\le C\|Dv\|_2$ and the uniform one-dimensional product bound in $H_h^1$ from piecewise linear interpolation. The last term costs at most $C h^2\|q_\tau\|_\infty\|Dv\|_2^2$. For the $L^2$ part use $v\times S=v\times R$ before summing by parts. Consequently
$$
 E'\le C E+C\sqrt{E}\,\|e\|_{H_h^1}.
$$
For equal initial data and residual $O(h^2)$ or smaller the integrated estimate closes the bounded-gradient assumption by continuity, since $\|Dv\|_\infty\le h^{-1/2}\|Dv\|_2$. In particular the singular denominator stays away from zero and the lattice ODE continues to $T$.

## Two comparison fields

Taylor expansion at bond midpoints for a smooth sampled field gives in $H_h^1$
$$
 F_\gamma(U)=U\times U_{xx}
 +h^2\left[\tfrac1{12}U\times U_{xxxx}
        +\tfrac\gamma4 U\times\partial_x(|U_x|^2 U_x)\right]+O(h^4).
$$
The remainder and its first $\gamma$ derivative are uniform by the rational flux formula. Let $V$ solve the same linearized equation as (2) with the entire square bracket at $\gamma=1$ as forcing and zero initial data. Both linear equations have smooth tangent solutions. Indeed the normal component follows by differentiating $U\cdot V=0$. In a smooth oriented periodic tangent frame the projected second derivative has principal term $J_0\partial_x^2$ with constant skew rotation $J_0$. The connection contributes a real scalar times $\partial_x$ since its matrix is a multiple of $J_0$. Remaining terms are smooth and of order zero. Differentiating to any spatial order, the constant skew principal part integrates to zero and the scalar transport term costs only bounded coefficient derivatives. Fourier projection and these uniform Sobolev estimates give existence and uniqueness. Such a frame exists over the cylinder since its oriented plane bundle is trivial.

First compare $S_1$ to $R=U+h^2 V$. Its residual is $O(h^4)$ in $H_h^1$. Stability gives the same error for $S_1-R$. The inverse bound $\|D u\|_2\le 2h^{-1}\|u\|_2$ used twice then implies
$$
 \|S_1-U\|_{H_h^3}=O(h^2)
$$
where the norm sums forward differences through order three. This step supplies the needed uniform control of a lattice reference throughout the collision.

Next use $R=S_1-\delta h^2 W$ with coupling $\gamma=1-\delta$. On bounded $H_h^3$ balls the maps $F_\gamma$ and $h^{-2}\partial_\gamma F_\gamma$ into $H_h^1$ have uniformly bounded first two field derivatives. This follows by the difference product rule and the smooth flux on the bounded gradient ball, with $h^{-2}\partial_\gamma A_\gamma=|p|^2p/[4(1-\gamma h^2|p|^2/4)^2]$. The comparison field satisfies the stability hypotheses since $S_{1,\tau}=F_1(S_1)$ is bounded in $H_h^1$ and $\|D S_{1,\tau}\|_\infty=O(h^{-1/2})$. Its residual is
$$
 F_1(S_1)-F_\gamma(S_1)
 +\delta h^2\big(F_\gamma'(S_1) W-W_\tau\big)
 +O_{H_h^1}(\delta^2h^4).
$$
Replacing $S_1$ by $U$ costs $O(\delta h^4)$ by the derivative bounds. The first difference now gives precisely $\delta h^2$ times the forcing in (2), up to $O(\delta h^4)$. In the second term the differentiated Taylor expansion gives the continuum linearization to $O(h^2)$. Equation (2) cancels the leading pieces. Stability proves (1), retaining the factor $\delta$ even for $\delta\ll h^2$.

## A thermal bond probes a different limit

At infinite temperature let $z=(1+S_i\cdot S_{i+1})/2$. Along an open segment these variables are independent uniforms, by conditioning successively on all spins through the left end of each new bond. The magnitude of the **difference** of the two bond torques at the same spin configuration in microscopic units is
$$
 D_\delta(z)=\frac{2J\delta(1-z)^{3/2}}{\sqrt z\, [z+\delta(1-z)]}.
$$
This is a one-bond quantity before summing the two neighbors. For $1\le p<2$ substitution $z=\delta y$ and dominated convergence give
$$
 \mathbb E D_\delta^p \sim (2J)^p\delta^{1-p/2}
 \mathrm B(1-p/2,3p/2-1).
$$
The integrand after scaling is bounded for $\delta<1/2$ by $y^{-p/2}(1+y/2)^{-p}$. In particular the mean is asymptotic to $2\pi J\sqrt\delta$. For every $\delta>0$ the second moment diverges logarithmically at the antipodal end. There is another scale relevant to a region of $s$ bonds. For any fixed $c>0$ monotonicity and substitution $z=\delta^{2/3}u$ give
$$
 \Pr(D_\delta>cJ)\sim (2/c)^{2/3}\delta^{2/3}.
$$
Thus if $s\delta^{2/3}\to b$ the probability of at least one such bond tends to $1-\exp[-(2/c)^{2/3}b]$ for finite $b$, and to one for divergent $b$.

These equal-time results show why an unweighted instantaneous variance or a smooth overlap volume cannot by itself justify the thermal calculation. Conditioning on a hot soliton, projecting onto its decay mode and averaging over the duration of rapidly precessing bonds could change these scalings. None of those operations is supplied by the static distribution. The comparable-size **thermal** collision rate remains undetermined.

## Reproduction

Run **python -I -B -X utf8 check.py** with NumPy and SciPy. It tests the exact helix velocity, compares the scaled deformation of two nonuniform counterwinding packets on three meshes, and checks the torque integrals and thresholds. The packet comparison is a consistency test of (1), without interpreting the packets as exact thermal solitons.
