# PC-3305. A lower bound on superdiffusive growth under weak second-neighbor exchange

**Partial result.** Use $J=1$ by measuring time in $1/J$ and temperature in $J$. At each fixed $0<\beta<\infty$ there are $g_0,c>0$ and $t_0<\infty$ so that for all $|g|\le g_0$ and $t\ge t_0$ the zero-field infinite-chain correlator of the problem obeys
$$
 \boxed{\quad \mathcal W_g(t):=\left[\frac1t\int_0^t
 \sum_x x^2(C(x,s)-C(x,0))\,ds\right]^{1/2}
 \ \ge\ c\min(t^{3/5},|g|^{-2}).\quad} \tag{1}
$$
At zero coupling use infinity for the second entry. The real Abel integral of the equilibrium total spin-current autocorrelation per site, with damping $1/t$, is at least $c'\min(t^{1/5},|g|^{-4}/t)$. In particular at time $|g|^{-10/3}$ it is at least of order $|g|^{-2/3}$. This excludes a uniform diffusive bound with bounded coefficient on a window containing that scale. It does not locate the crossover, imply a single scaling form, or distinguish the two late-time alternatives at fixed nonzero coupling. The moment is signed and no subtraction of a Drude contribution is made.

[Xiao Huang, #4863](https://github.com/xiaohuang-6/pc-3305-j1j2-spin-transport-bounds/blob/b1c1c99b24868427b6b3ec6ac2c9d079ee8d4f54/proof.md) obtains second-order quasi-conservation and current identities. See also [De Nardis et al.](https://arxiv.org/abs/2102.02219). Here I correct a **vector bilocal** operator with finite current overlap. I use the momentum and two-end estimates of [my PC-10188 submission, §§1–4](https://github.com/fykuang02/PC-10188/blob/99835563bfc97f01529cc59378f6fb6e9178f0be/README.md), denoted by P below. Two issues matter for the longer time scale. The current at each far end must include the perturbation, and the local leakage in the averaged overlap must be paired against an integrated current.

## 1. Uniform thermal inputs

Write $D_g=D_1^{\rm ex}+gD_2^{\rm ex}=i[H,\cdot]$, where $D_l^{\rm ex}$ uses unit exchange of length $l$. Denote evolution by $\alpha_s$ and the equilibrium state by $\omega_g$. With $\mathbf C_{i,j}=\mathbf S_i\times\mathbf S_j$ use
$$
 \mathbf j_x=\mathbf C_{x,x+1}+g(\mathbf C_{x-1,x+1}+\mathbf C_{x,x+2}),
 \qquad D_g\mathbf S_x=\mathbf j_{x-1}-\mathbf j_x .
$$
Use $j=j_0^z$, $I(s)=\int_0^s\alpha_v j\,dv$. For centered observables use
$(A,B)_k=\sum_x e^{ikx}\omega_g(A^\dagger\theta_x B)$ with spatial translate $\theta_x$, and write $W(t)=\sup_{0\le s\le t}\|I(s)\|_0$. The subscript zero indicates momentum. P §1 gives
$$
 \|I(s)\|_0^2=\sum_x x^2(C(x,s)-C(x,0)),\qquad
 W(t)^2\asymp \mathcal W_g(t)^2\asymp t\int_0^\infty e^{-s/t}\operatorname{Re}(j,\alpha_s j)_0\,ds .
 \tag{2}
$$
Only the continuity equation, reflection symmetry, summability at fixed time and the spectral theorem are used. In particular the last comparison follows by comparing $2(1-\operatorname{sinc} x)/x^2$ with $1/(1+x^2)$ above and below, which also controls all earlier sharp-time multipliers.

I detail uniformity in $|g|\le1$ at fixed temperature. We need, for separated left and right intervals at distance $d$,
$$
 |\omega_g(XY)-\omega_g(X)\omega_g(Y)|
 \le C e^{-c\sqrt d}\|X^\dagger\|_{\omega_g}\|Y^\dagger\|_{\omega_g},
 \qquad \|X\|_\omega^2=\omega(X^\dagger X). \tag{3}
$$
Taking adjoints gives the estimate also with both undaggered norms. For clarity here is the boundary reduction, related to the proof of [Bluhm, Capel and Pérez-Hernández, Prop. 8.1](https://arxiv.org/abs/2104.04419). On an open box split into three successive intervals $A,M,B$, remove the two boundary interactions and call the result $H_0$, with state $\omega_0$. The operator $U=e^{\beta H_0}e^{-\beta H}$ and its inverse have uniformly bounded norm, also for $\beta/2$. Hence the Gibbs Hilbert norms for the two states are comparable by the Hilbert–Schmidt formula, including their normalizing factors. With $r$ sites on either side of each boundary, $4r<|M|$, one has $U=U_L U_R+O(C e^{-c r})$ in operator norm with uniformly bounded factors supported in these two neighborhoods.

Indeed differentiate $e^{sH_0}e^{-sH}$, giving left multiplication by the negative of the removed terms evolved with imaginary time $s$ under $H_0$. Each evolved term is bounded with an exponentially small truncation error for $0\le s\le\beta$. In the nested commutators with $l$ interval enlargements there are at most a constant number of choices per enlargement, and $C(l+1)$ choices per other step. The series at fixed $l$ is bounded by $(C\beta)^l e^{C(l+1)\beta}/l!$ after summing the interlacings. Exiting distance $r$ needs at least $(r-O(1))/2$ enlargements. Truncate the differential equation, use disjointness and the bounded-interval Gronwall estimate to get the asserted factorization.

Compute the unnormalized functional $\omega_0(XY U)$ for $X$ on $A$, $Y$ on $B$. The truncation costs at most $C e^{-cr}\|X^\dagger\|_{\omega_0}\|Y^\dagger\|_{\omega_0}$ by product Cauchy–Schwarz. Expand the two truncated factors in matrix units at their boundaries, with total absolute coefficient cost at most $C e^{Cr}$. Factor the two expectations in $M$ using [Kimura and Kuwahara, Theorem 1, Eq. (18)](https://arxiv.org/abs/2403.11431) with an exponential interaction envelope, uniform at fixed range, degree, dimension and strength bound. This costs at most $C e^{Cr-c\sqrt{|M|-2r}}$ times the same two outer norms, by Cauchy–Schwarz on each outer interval. The result factors as a functional of $X$ times one of $Y$. Apply the four estimates with either argument optionally replaced by identity and take the two-by-two determinant. The normalizer $\omega_0(U)$ is bounded above and below by the bounded perturbation inequality for partition functions. Taking $r=\lfloor\delta\sqrt{|M|}\rfloor$ with small $\delta$ proves (3), with short separations covered directly. Pass to the line by one-dimensional Gibbs uniqueness. The state also varies continuously in $g$ on local observables by uniqueness and compactness, since real-time dynamics converges locally and the KMS strip condition passes to limits.

## 2. A cancellation at the near end

Use the smooth cutoff $f_r=\phi(r/R)$ of P, equal to one through $R$, zero from $2R$ onward, with integer $R\ge4$. Put
$$
 Q_R=\sum_{r>0} f_r C_{0,r}^z+2g C_{0,1}^z,\quad
 L=2D_2^{\rm ex} C_{0,1}^z,\qquad
 u_{r+1}=u_{-r}=R(f_r-f_{r+1})\ (r\ge1),\quad u_0=u_1=0 .
$$
In the momentum-zero space the following identity is exact,
$$
 D_g Q_R= F_R+g^2 L,\qquad
 F_R=R^{-1}\sum_s u_s(\mathbf j_0\times\mathbf S_s)^z . \tag{4}
$$
To see the central terms first use formal unit weights in the ordered pair sum. For a bond $(i,k)$ the derivatives at its ends are $-\mathbf C_{i,k}$ and $+\mathbf C_{i,k}$. Terms with an exterior spectator cancel. The same-bond term gives a difference of single spins by the swap identity and telescopes. An interior spectator $i<j<k$ gives $-2\mathbf C_{i,k}\times\mathbf S_j$. Thus length two leaves $-2\mathbf C_{0,2}\times\mathbf S_1$ per translate. The derivative at length one of the added nearest-neighbor density uses
$$
 \mathbf C_{0,1}\times\mathbf S_2-\mathbf S_0\times\mathbf C_{1,2}
 =\mathbf C_{0,2}\times\mathbf S_1
$$
up to the same telescoping, cancelling this term. All these computations are local in relative offsets. For the varying weights only separated sites remain. The continuity equation on the first spin gives $f_{r}-f_{r+1}$ at offset $r+1$, and on the second gives the same difference at $-r$ after exchanging the two disjoint factors. This proves (4), including both length-two contributions to the current.

The four-spin and three-center estimates of P §2 with (3) give $\|Q_R\|_0\le C\sqrt R$ and uniform convergence of $(j,Q_R)_0$ as $R\to\infty$. Indeed isolating either extreme single spin gives summable decay in the two outer gaps, leaving one free gap of order $R$ when the pairs overlap. For disjoint widely separated pairs use clustering between the centered cross products as well. For the overlap, isolation across the larger gap gives summable decay in the diameter of the three centers. At $g=0$ the limit is at least $e^{-\beta}/8$ by the endpoint identity and the singlet-loop argument of P §2. Thus by continuity
$$
 \operatorname{Re}(j,Q_R)_0\ge c_\beta>0 \tag{5}
$$
for all sufficiently large $R$ and uniformly small $|g|$. In particular $W(1)$ is bounded below, using one fixed $R$ in (5) and the uniform bound on $\|D_g Q_R\|_0$ for that $R$.

## 3. Averaging and the time scale

For small fixed $\delta>0$ put $T=\delta R$. The following bounds follow from P §§3–4,
$$
 \left\|T^{-1}\int_0^T\alpha_s F_R\,ds\right\|_0\le C W(R)R^{-3/2},\quad
 \sup_{0\le s\le T}|(j,\alpha_s F_R)_0|\le C e^{-c\sqrt R}. \tag{6}
$$
Here are the range and uniformity details for applying those estimates.

* In the Gibbs Hilbert space take the differences $E_m$ of projections onto successive centered right half-lines as in P §3. Equation (3) suffices for the tail and first moment of a local vector. Each bond derivation has bounded Hilbert norm as an operator by imaginary-time evolution of the bond at $\beta/2$ as above. For $n<m$ cut the **three** edges crossing $(n,n+1)$. In the interaction representation the coefficient of order $a$ of a cut derivation is bounded by $C^{a+1}(a+2)!/a!$ by counting connected bond sequences. It annihilates right-half observables starting at $m$ if $2a+2<m-n$. Thus for small real times P's cut-dynamics Gronwall estimate gives $\|E_n\alpha_s E_m\|\le Ce^{-c|m-n|}$, using adjunction for the other direction. The common-fiber evolution is therefore uniformly Lipschitz in momentum for those times. Iterating its primitive recursion as in P (5) gives $\|I(s)\|_k\le C(1+R|k|)W(R)$ for $0\le s\le R$.
* Truncate the evolving endpoints to radius $R/20$ by finite-range locality for time at most $T$. Separate the two signs of the offsets. In the norm square of a single band the four-center factorization P (8) holds with error $O(e^{-c\sqrt R})$ by (3). An isolated center has zero mean, and the reversed pairing is impossible on one band. The same isolation for three centers gives the overlap in (6). Integrate the current endpoint by parts in time. At the boundary use the primitive bound above with $\sum_s u_s^2=O(R)$, $\sum_s|\Delta u_s|^2=O(1/R)$ and divide by $T$. In the remaining time average the spin derivative is a current difference, replacing $u$ by $\Delta u$ with $\sum_s|\Delta^2u_s|^2=O(R^{-3})$. Parseval as in P §4 gives the first estimate in (6). The bounded range extension only adds a fixed support margin to these separations.

Put $A_R=T^{-1}\int_0^T\alpha_s Q_R\,ds$. Its norm is at most $C\sqrt R$ and the derivative norm is at most $C(W(R)R^{-3/2}+g^2)$. In the overlap the local error can be much smaller than the crude $O(g^2R)$. By stationarity
$$
 \left|(j,\int_0^s\alpha_v L\,dv)_0\right|
 =\left|(\int_{-s}^0\alpha_v j\,dv,L)_0\right|
 \le W(R)\|L\|_0 .
$$
Integrate (4) and use (5)–(6) to get $\operatorname{Re}(j,A_R)_0\ge c_\beta/2-Cg^2 W(R)$. Differentiating $(I(s),\alpha_s A_R)_0$ and integrating to $t\ge R$ now gives
$$
 c t\le C W(t)(\sqrt R+t W(R)R^{-3/2}+t g^2),
$$
absorbing $t g^2 W(R)$ on the right by monotonicity. Set $R=\lceil t^{4/5}\rceil$. Either of the first two terms if dominant forces $W(t)\gtrsim t^{3/5}$, and the last one forces $W(t)\gtrsim |g|^{-2}$. Equation (2) concludes the proof.

## Check

Run `python -IB check.py`. It computes the commutator in the Pauli basis modulo translations with exact rational coefficients, including both signs of $g$ and different cutoff lengths. Smoothness at the band ends is needed only for the estimates, so the identity test uses simpler piecewise cubic weights.
