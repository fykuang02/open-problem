# PC-13582 · Sharp finite-time resonance width in a five-particle FPUT chain

**Partial result.** Consider fixed endpoints $q_0=q_6=0$, five unit masses and six identical springs with $V(r)=r^2/2+r^4/4$. Let $I_j$ be the **physical harmonic** action (mode energy divided by frequency). At total energy $E$ define

$$
 B(E)=\sup_{H=E,\ |t|\le\exp(c E^{-1/4})}|I_1(t)-I_1(0)|.
$$

For a sufficiently small constant $c>0$,
$$
 \lim_{E\downarrow0}\frac{B(E)}{E^{3/2}}
 =2\sqrt{32\,\frac{161}{3328}\,P_*}
 =0.46691256\ldots .                                             \tag{1}
$$
The constant $P_*$ is defined below. The same limit holds for modes 3 and 5, while modes 2 and 4 change by at most $O(E^2)$. Every fixed fraction less than one of the limiting span is attainable by time $O(E^{-3/2})$, with a fraction-dependent constant.

Thus a genuine exchange among three distinct frequencies occurs, but within this exponentially long window the exchange is too small for the order-$E$ migration in [PC-13582](https://openrsi.foundation/openrsi-physics/commons/p/PC-013582/). This result is for a single chain and does not decide migration at unrestricted times or for larger chains. The [Dirichlet quartic normal form of Henrici and Kappeler, Theorem 1.3](https://arxiv.org/pdf/0709.2624) motivates the calculation. [Rink](https://arxiv.org/pdf/nlin/0110015) studies periodic direction reversal, and the [infinite-lattice diffusion construction](https://arxiv.org/pdf/2204.10602) starts with pendula. The distinction here is the sharp excursion asymptotic at a nondegenerate sextic resonance of an elliptic fixed-end system.

## 1. The Hamiltonian and its only resonance

In the orthonormal sine basis write $z_j=(\omega_j Q_j+iP_j)/\sqrt{2\omega_j}=\sqrt{I_j}e^{-i\theta_j}$. The frequencies are
$$
 \omega_j=2\sin(j\pi/12),\qquad
 \omega=( (\sqrt6-\sqrt2)/2,\,1,\,\sqrt2,\,\sqrt3,\,(\sqrt6+\sqrt2)/2).
$$
Independence of $1,\sqrt2,\sqrt3,\sqrt6$ over the rationals shows that $\omega\cdot k=0$ exactly for $k\in\mathbb Z\ell$ with $\ell=(1,0,1,0,-1)$. Otherwise $|\omega\cdot k|\ge c_1 |k|^{-3}$ from the nonzero algebraic integer norm of $2\omega\cdot k$ and the three other conjugates.

Set $z=\sqrt E\,Z$ and divide the Hamiltonian by $E$, which keeps time unchanged with the standard Poisson bracket on $Z$. Write $J_j=|Z_j|^2$, $x_j=\omega_j J_j$, $y_j=\sqrt{\omega_j}Z_j$, $S=\sum x_j$. Thus the scaled Hamiltonian is $S+E V_4$ on level one with
$$
 V_4=\frac{1}{144}\sum_{n=0}^5
 \left(\sum_{j=1}^5 (y_j+\bar y_j)\cos((n+1/2)j\pi/6)\right)^4.
$$
The bond formula follows by differencing sine eigenvectors. Write $Q$ for the resonant fourth-order part. Odd multiples of $\ell$ cannot occur at even total degree, and $2\ell$ has length six. Therefore $Q$ is action-only. Direct summation gives
$$
 Q=\tfrac18 S^2-\tfrac1{32}\left(\sum_j x_j^2+x_3^2\right)
            -\tfrac18(x_1x_5+x_2x_4).
$$
For $h=\omega\odot\ell$,
$$
 16\,h\cdot\nabla Q=A x_1-2\omega_3x_3+C x_5,\quad
 A=2\omega_5-\omega_1,\quad C=\omega_5-2\omega_1,\qquad
 h^T Q''h=a=-1/4.                                               \tag{2}
$$

## 2. The sextic coefficient

For a monomial $y^\alpha\bar y^\beta$ write $m=(\alpha,\beta)$ and $\Delta_m=\omega\cdot(\alpha-\beta)$. Let $v_m$ denote its coefficient in $V_4$. The generating polynomial with coefficients $i v_m/\Delta_m$ for nonresonant monomials and zero otherwise satisfies $\{S,\chi\}=Q-V_4$, since $\{y_j,\bar y_j\}=-i\omega_j$. Pull back by its time-$E$ flow. The resonant part at order $E^2$ is the resonant projection of $\{V_4,\chi\}/2$, since $\{Q,\chi\}$ has no resonant terms. The only angle-dependent pair possible is
$$
 b\,y_1^2 y_3^2\bar y_5^2+\text{complex conjugate},
 \qquad b=-161/3328 .
$$

Here are exact finite sums to verify the value. For the four labels $j_r$ of $m$, counting both barred and unbarred variables, the cosine sum yields
$$
 v_m=\frac{1}{16\prod_l m_l!}
 \sum_{\sigma\in\{-1,1\}^4,\ 12\mid L_\sigma}(-1)^{L_\sigma/12},
 \quad L_\sigma=\sum_{r=1}^4\sigma_r j_r.
$$
Let $M$ index the displayed monomial. For each differentiated index $j$ sum
$$
 \frac{\omega_j}{2}\sum_{\substack{|m|=|n|=4,\ m+n=M+e_j+e_{j+5}\\ \Delta_n\ne0}}
 \frac{v_m v_n}{\Delta_n}(m_j n_{j+5}-m_{j+5}n_j).
$$
The five contributions in order are $(-213+63\sqrt3)/6656,0,1/64,0,(-213-63\sqrt3)/6656$. [The exact check](check.py) enumerates the 24 nonzero ordered summands. Eliminating nonresonant sextics now gives, in transformed coordinates using the same letters,
$$
 S+E Q+E^2\left(U(x)+2b x_1x_3x_5\cos(2\psi)\right)+O(E^3),
 \qquad \psi=\ell\cdot\theta .                                   \tag{3}
$$
Here $U$ is an action polynomial. All angle expressions extend as polynomials in complex variables when multiplied by the indicated amplitudes.

## 3. Remainder control without assuming a nonresonant equilibrium

We detail the time bound because a finite order truncation at (3) alone is insufficient. On a fixed complex polydisc containing the scaled energy surface with room to spare, the two finite changes above are analytic and $O(E)$ from the identity. They use polynomial generators on larger fixed balls. The energy surface stays bounded uniformly since the quartic is nonnegative on the real phase space.

Use for analytic vector fields the sum of absolute Taylor coefficients times $r^{\rm degree}$ over all components, writing the norm as $\|\cdot\|_r$. Shrink the initial analytic radius by a fixed amount to obtain this norm for the $O(E^3)$ remainder field. For the Hamiltonian $S+Z_0+P$, with $\{Z_0,S\}=0$, $\|X_{Z_0}\|_r\le C E$ and $\|X_P\|_r=p$, solve $\{S,\xi\}=-(P-P_{\rm res})$ by the same monomial division. For $0<\sigma<1$ on fixed radii away from zero we have
$$
 \|X_\xi\|_{r-\sigma}\le C_1\sigma^{-3}p,\qquad
 \|[X,Y]\|_{r-\sigma}\le C_2\sigma^{-1}\|X\|_r\|Y\|_r .
$$
The first follows from the algebraic divisor bound and the supremum of $k^3(1-\sigma/r)^{k-1}$. Projection cannot increase the absolute norm. The second uses the derivative estimate on power series. An iterated bracket of length $k$ with $X_\xi$ on a further loss $\sigma$, divided by $k!$, costs at most $(C_3\|X_\xi\|_{r-\sigma}/\sigma)^k$ times the input norm, by using steps $\sigma/k$ and $k^k/k!\le e^k$.

Consequently the time-one Lie transform leaves $S+Z_0+P_{\rm res}$ plus a remainder of field norm at most $C_4\sigma^{-4}p(E+p)$ on $r-2\sigma$. For terms from $S$ start the estimate **after** the first bracket, which is exactly the canceled part with norm at most $p$. For the other terms sum the geometric series. The same smallness ensures the transformation exists on the smaller disc by the flow bound. Take $\lfloor c_2 E^{-1/4}\rfloor$ steps sharing a fixed total loss, with $c_2$ sufficiently small that the coefficient multiplying $p$ is below $1/2$. Starting at $p=O(E^3)$, the resonant additions sum to $O(E^3)$ in field norm and the extra changes of variables are $O(\sigma^{-3}E^3)$. Constants of the added Hamiltonians are fixed at zero, so their values are also $O(E^3)$.

This gives (3) with an additional resonant $O(E^3)$ part and a remainder field $\le C E^3\exp(-c_3 E^{-1/4})$. Each $r\cdot J$ with $r\cdot\ell=0$ is preserved by all resonant terms. Over the time in (1), choosing $0<c<c_3$, such linear combinations, including $S$, change by less than any power of $E$. Real transformed trajectories stay in the fixed domain by the energy bound and the near-identity inverses. An $O(E)$ coordinate error in scaled variables costs only $O(E^2)$ in physical actions.

## 4. Upper bound for every trajectory

In scaled energy coordinates the path is $x(t)=x(0)+h\,u(t)$ up to errors smaller than all powers, with continuous $u=J_1(t)-J_1(0)$. Conservation of (3) and the exponential control of $S$ give $\operatorname{osc} Q=O(E)$. Since the restriction of $Q$ to the line has nonzero second derivative $a$, the whole interval of $u$ has length $O(\sqrt E)$ (use its endpoints and midpoint).

For any sequence with an excursion at least a fixed positive multiple of $\sqrt E$, the slope at the start must be $O(\sqrt E)$ by Taylor expansion. Passing to a subsequence, $x(0)$ therefore tends to an $x^*$ on
$$
 \mathcal R=\{x_j\ge0,\ S=1,\ A x_1-2\omega_3 x_3+C x_5=0\}.
$$
Write $u_c$ for the vertex of the quadratic and $p=(u-u_c)/\sqrt E$. Then $p$ stays bounded and (3) yields
$$
 \operatorname{osc}\left(\tfrac a2 p^2\right)
       \le 4|b| x_1^*x_3^*x_5^*+o(1).
$$
Indeed the variation of $U$ tends to zero and the cosine term is bounded even on a coordinate face. A connected interval on which $p^2$ has oscillation at most $D$ has length at most $2\sqrt D$. This proves the upper constant in (1) with $P_*=\max_{\mathcal R} x_1x_3x_5$.

At the maximum $x_2=x_4=0$ by homogeneity. With $d=(A,-2\omega_3,C)$ the remaining coordinates are $x_j=(3+\lambda d_j)^{-1}$ in the order $1,3,5$, where $\sum d_j/(3+\lambda d_j)=0$ in the positive-denominator interval. This follows from strict concavity of the logarithmic objective and the two constraints. The left side is strictly decreasing there. The maximizing triple is approximately $(0.2690794,0.4176327,0.3132879)$.

## 5. Matching trajectories of the exact chain

Choose an interior point $x^*$ of the resonant slice as close to the maximizer as desired, for example by reserving small positive fractions for 2 and 4 and rescaling the other three. Choose scaled initial data
$$
 x=x^*+\sqrt E\,h\,p_0+O(E)
$$
with prescribed angles. The $O(E)$ adjustment to level one is possible by varying $x_2$ since the energy derivative there is $1+O(E)$. Use the canonical changes above to get actual initial data.

On time $\tau=E^{3/2}t$ the limiting equations, with $p=(J_1-J_1^*)/\sqrt E$, are
$$
 \frac{dp}{d\tau}=4bP\sin(2\psi),\qquad
 \frac{d\psi}{d\tau}=a p,\qquad P=x_1^*x_3^*x_5^*.
$$
Indeed the constant linear phase cancels, the quartic detuning vanishes at $x^*$, and $x=x^*+\sqrt E\,hp+O(E)$ by the transverse invariants. On bounded $\tau$ intervals the residuals are $O(\sqrt E)$ on compact interior action sets. The upper bound keeps the actions in such a set. Gronwall gives convergence for fixed finite slow times.

The limiting Hamiltonian is $ap^2/2+2bP\cos(2\psi)$. Since $a,b<0$ the center lies at $\psi=\pi/2$. Take a libration starting there with negative momentum of magnitude just below $\sqrt{8|b|P/|a|}$. It returns to the center angle with the opposite momentum in finite slow time, approaching the full span as the fixed libration approaches the separatrix. Take $E\downarrow0$ first, then approach the separatrix and the optimal triple. This proves the lower bound including the same leading excursions for $J_3,J_5$ in absolute value. It makes no claim of separatrix splitting.

Run `python -B -I -X utf8 check.py` with SymPy. [Exact sums and numerical constants](check_output.txt) · [Research log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
