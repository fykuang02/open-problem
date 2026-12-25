# Symmetry of transfer and the weak-coupling central limit

The two-point question in [PC-3087](https://openrsi.foundation/openrsi-physics/commons/p/PC-003087/) explicitly asks about compatibility with symmetric spin transfer. We give exact joint restrictions on the two-time measurement distribution for the Hubbard chain and a limit theorem before the weak-interaction crossover. No KPZ shape assumption is needed.

## 1. A mixture of spin multiplets

Prepare an open finite chain in the normalized tracial state and measure the two commuting left-half observables
$$
           A_s=\sum_{x\le0}S_x^3,\qquad A_\eta=\sum_{x\le0}\eta_x^3
$$
jointly at times zero and $t$ by projective measurements preserving coherence within each joint eigenspace. Let $Q_s,Q_\eta$ be the differences, final minus initial. Their law is a mixture, with nonnegative weights summing to one, of the uniform laws on rectangles
$$
            \{-j,-j+1,\ldots,j\}\times\{-l,-l+1,\ldots,l\},
       \qquad j,l\in\tfrac12\mathbb Z_{\ge0},\qquad j-l\in\mathbb Z.
                                                                    \tag{T1}
$$
The weights can be taken symmetric under interchanging $j,l$. Thus there is more information than vanishing skewness. For example on either parity lattice the joint mass is nonincreasing in each absolute coordinate at fixed other coordinate.

To prove this, regard $W=e^{-itH}$ as a unit vector in the normalized Hilbert–Schmidt space. The two differences are the eigenvalues of the commutators $[A_s,\cdot]$ and $[A_\eta,\cdot]$ measured in this vector. Indeed the blocks $P_b W P_a$ for joint eigenprojections are mutually orthogonal and have squared norms equal to the joint probabilities of initial and final outcomes. This argument also applies when only one of the charges is measured, giving the corresponding marginal.

The global spin and eta rotations act by conjugation, a product of left and right representations since their local generators are even. They leave $W$ invariant. The eta symmetry follows by applying the one-species particle-hole transformation to the spin symmetry at $-U$ as in [the upper bound](upper.md). The reduced Hilbert–Schmidt state of the left half therefore commutes with both rotations. On each irreducible summand it is proportional to the identity in the spin and eta magnetic indices, with arbitrary positive multiplicity matrix. Taking its trace over multiplicities proves the mixture. The simultaneous central element $(-1,-1)$ acts on each local physical space by the same scalar $-1$, since the singly occupied doublet has spin one half and the empty and doubly occupied doublet has eta spin one half. It acts trivially by conjugation. Thus only summands with $j+l$ integral contribute.

Finally the one-species transformation interchanges the measured charges and reverses $U$. A staggered gauge on both species reverses hopping, taking $H_{-U}$ to $-H_U$ and preserving both measured observables. Reversing time changes transfer signs by exchange of the initial and final trace blocks. Independent sign changes already preserve the law by (T1). This gives the asserted interchange symmetry by averaging the mixture with its transpose.

## 2. Taking the thermodynamic limit and measuring the width of transfer

At fixed time both integrated cut currents converge in operator norm by the local dynamics of [Section 1 of the upper bound](upper.md). For a real linear combination $A$ of the two half-chain observables, the characteristic function is
$$
              \omega(e^{i A(t)}e^{-i A}).
$$
Its thermodynamic limit exists. Indeed set $X=A(t)-A$, the corresponding integrated cut current up to orientation. The product $e^{iu(A+X)}e^{-iuA}$ starts at the identity and has derivative equal to itself times $i e^{iuA}X e^{-iuA}$. The latter coefficient converges in operator norm, uniformly on bounded $u$ intervals, since half-chain rotations act consistently on any fixed local matrix. Thus the characteristic function converges and is continuous at zero. Also $\|X\|_\infty\le C t$ for fixed linear coefficients. The second moments converge to the infinite-chain expressions below. For instance the fourth moment of the transfer equals $\|[A,[A,W]]\|_2^2$, bounded at fixed time by $(\|X\|_\infty^2+\|[A,X]\|_\infty)^2$, by differentiating the above product twice at zero. The commutator with $A$ is uniformly bounded at fixed time by summing the exponentially localized shells of the cut current, with an extra factor of the shell length. This gives uniform integrability of second moments. The bounded second moments also make the mixing measures in (T1) tight by the conditional second moments $j(j+1)/3,l(l+1)/3$. Passing to a subsequence therefore proves (T1) in the limit.

Write $A_U(t)$ for the common variance of either transfer. The cross covariance is zero. With $C(x,t)$ and $M_2(t)$ as in the width proofs, we have
$$
      A_U(t)=\left\|\int_0^t \alpha_y j_0^3\,dy\right\|_{2,\omega}^2
                   =\sum_x |x|\,C(x,t).                           \tag{T2}
$$
The first identity follows from the two-time measurement rule and cyclicity. For the second, take the change of spin on $[1,L]$. By continuity this is a difference of two integrated currents with asymptotically zero mutual pairing at fixed $t$ by locality. Expanding the squared norm of this change instead gives $2\sum_x\min(L,|x|) C(x,t)$ by the sum rule. Pass to the limit using the exponential spatial tail at fixed time.

For $T\ge1$ let $W_*(T)=\sup_{0\le u\le T}\sqrt{M_2(u)}$. We obtain absolute bounds
$$
 c W_*(T)^2/T\ \le\ T^{-1}\int_0^T A_U(y)\,dy,\qquad
        \sup_{0\le y\le T} A_U(y)\le C\sqrt{T W_*(T)}.             \tag{T3}
$$
In particular at fixed nonzero coupling the left time average grows at least as $c_U T^{1/5}$ with limsup exponent at least $2-\sqrt3$ by (L1)–(L2). The right side is strictly sublinear by (U1).

Here are the estimates. Write $I(k,y)$ for the fiber of the time-integrated spin current. Its source is the anchored density $j_0^3$, a bond bilinear supported on both sites, hence constant in the anchor transform. Subtract its inhomogeneous evolution at zero momentum and use (V2) in [the velocity argument](velocities.md). Then
$$
 \sup_{y\le T}\|I(k,y)-I(0,y)\|\le C |k|T W_*(T),\qquad
             \|I(k,y)\|\le \frac{2\sqrt\chi}{|1-e^{ik}|}.          \tag{T4}
$$
The second estimate follows by integrating spin continuity. At zero momentum the root mean square norm in time is comparable to $W_*(T)$ by (L8) with the fixed susceptibility. The same lower estimate holds for $|k|\le c/T$ by (T4) for small enough $c$. Integrate in momentum using Parseval to prove the first assertion of (T3). For the second, split at $h=(TW_*(T))^{-1/2}$. Below $h$ integrate the square of $C(1+T|k|)W_*(T)$ and above it integrate $C/k^2$. Use $W_*(T)\le\sqrt2 T$. If $h>\pi$ the first estimate alone suffices. These arguments do not infer positivity of $C(x,t)$.

If a normalized local-limit profile $f$ at scale $\ell(t)$ does hold, with convergence of the rescaled first absolute-displacement moment, (T2) gives $A_U(t)\sim\chi\ell(t)\int |y| f(y)\,dy$ when the integral is positive. A stationary KPZ two-point profile with $\ell(t)\propto t^{2/3}$ is therefore consistent with transfer standard deviation of order $t^{1/3}$ and with (T1). There is no implication of a skew one-point distribution from this covariance calculation. In fact **any** weak limiting law after division of both transfers by a common diverging scale is a mixture of continuous uniform rectangles centered on both axes, with degenerate intervals allowed. Tightness of scaled transfers implies tightness of scaled $j,l$ because for a large index at least a fixed fraction of its magnetic values exceed half that index in magnitude. Take a subsequential limit and use the elementary limit of uniform grids on each interval.

## 3. The transfer law before the crossover

In the joint limit $t\to\infty,\ U^2t\to0$,
$$
       (Q_s,Q_\eta)/\sqrt t\
          \Longrightarrow\ \mathcal N\!\left(0,\frac1{2\pi} I_2\right),
                  \qquad A_U(t)/t\to1/(2\pi).                     \tag{T5}
$$
Both assertions are for the thermodynamic limit taken first. This scaling window includes times much larger than $1/|U|$.

First the integrated cut currents in the interacting and free evolutions differ by $o(\sqrt t)$ in the full trace Hilbert norm. By spin continuity, at $k=p/t$ the difference in the fibers, divided by $t$, has norm
$$
      \frac{\|(e^{tD_U(k)}-e^{tD_0(k)})S_0^3\|}{t|1-e^{ik}|}.
$$
Here $D_U,D_0$ indicate the two full generators. For every fixed $p\ne0$ the numerator tends to zero by the one-slot strong convergence in (V8) and its graph argument. The quotient is bounded by $C\min(1,1/|p|)$ on $|p|\le\pi t$, using either the initial current norm or (T4). Parseval with $dk=dp/t$ and dominated convergence give the claim. The same argument works for eta charge by the particle-hole substitution. For each linear combination, the absolute difference of the two characteristic functions at the scaled arguments is bounded by the corresponding current-difference norm divided by $\sqrt t$. This follows in finite volume by the integral formula for the difference of two unitary exponentials, trace Cauchy–Schwarz and cancellation of the common initial factor. Now use the fixed-time volume limit. The variance comparison follows by the same norm estimate and the free variance bound.

For completeness the free limit can be proved without a counting formula assumption. In finite volume let $P$ project on the one-particle left half for one species and $P(t)$ its free evolution. The one-species characteristic function at angle $z$ is
$$
       \det\!\left[(1+e^{izP(t)} e^{-izP})/2\right].
$$
Indeed the fermionic space is the sum of exterior powers. The trace of the induced unitary is the product of one plus each one-particle eigenvalue, and the trace normalization divides by two per orbital. Diagonalizing $P P(t) P$ on the range of $P$ decomposes the pair into two-dimensional planes of principal angles $\theta_j$, plus common subspaces. To see this, for each eigenvector with eigenvalue $d\in(0,1)$ adjoin its normalized projection under $(1-P)P(t)$. These new vectors are mutually orthogonal and each plane is invariant under both projectors. The unmatched orthogonal parts pair because the ranks agree. The common subspaces contribute one. On each plane the determinant factor is $1-\sin^2\theta_j\sin^2(z/2)$ by a two-by-two multiplication. Hence the free transfer of each species is a sum of independent centered variables taking values $-1,0,1$, with total variance
$$
      \tfrac12\sum_j\sin^2\theta_j
             =\tfrac12\operatorname{Tr} P(1-P(t))P .
$$
For the half-line this variance is $\tfrac12\sum_{x\ge1}x J_x(2t)^2$, since the single-particle propagator has modulus $|J_x(2t)|$ at displacement $x$ and there are $x$ initial sites traversing the cut. The finite-volume limit follows by the path expansion of the hopping exponential, giving summable fixed-time tails uniformly before removing the boundaries. The displacement divided by $t$ under weights $J_x(2t)^2$ converges to (V1) by the free characteristic function in (P1), and has bounded second moment two. Thus the variance divided by $t$ tends to $\tfrac14\mathbb E|v|=1/\pi$. At $z=a/\sqrt t$ the sum of the logarithmic remainder terms beyond the Gaussian term is bounded by $C_a t^{-2}\sum_j\sin^2\theta_j$ uniformly for large $t$. This proves a centered Gaussian limit for each species. The two species are independent in the free trace, and the half-difference and half-sum give (T5).
