# PC-10188. A superdiffusive lower bound at arbitrary fixed positive temperature

**Partial result.** Consider the zero-field spin-half nearest-neighbour XXX Gibbs state on the line, with either sign of exchange. Set $|J|=1$ by rescaling time and temperature, and let $0<\beta<\infty$ be fixed. Use the real part of the unsymmetrized correlator in the question. Put
$$
 M(t)=\sum_x x^2\operatorname{Re}\big(C(x,t)-C(x,0)\big),\qquad
 \mathcal W(t)^2=\frac1t\int_0^t M(s)\,ds .
$$
I get $M(t)\ge0$ and, for large $t$,
$$
 \mathcal W(t)\ge c_\beta t^{3/5},\qquad
 \limsup_{t\to\infty}\frac{\log\mathcal W(t)}{\log t}
 \ge\frac{3-\sqrt3}{2}. \tag{1}
$$
The Abel integral of the real uniform spin-current autocorrelation per site at frequency cutoff $\epsilon$ grows at least as $c_\beta\epsilon^{-1/5}$. In particular a single diffusive scale controlling the second moment is impossible. This is a signed moment constraint. It cannot rule out ballistic weight by itself and does not establish a KPZ profile or the value of its scale.

The trial-charge strategy for the infinite-temperature hyperbolic chain appears in [PC-2169](https://github.com/fykuang02/PC-2169). The finite-temperature proof needs three additions: a nonzero edge-overlap identity, a thermal momentum estimate without tracial word orthogonality, and control of the two time-dependent ends under thermal correlations. Compare the [integrable transport bound](https://arxiv.org/abs/1806.03288), [two-point tests](https://arxiv.org/abs/2406.07150) and [soliton-gas analysis](https://arxiv.org/abs/2611.33274).

## 1. Gibbs norms and the current

Write $D=i[H,\cdot]$, $\alpha_s=e^{sD}$, $\omega$ for the Gibbs state. The current and its primitive are
$$
 \mathbf j_x=J\mathbf S_x\times\mathbf S_{x+1},\qquad
 D\mathbf S_x=\mathbf j_{x-1}-\mathbf j_x,\qquad
 \mathbf I_x(t)=\int_0^t\alpha_s\mathbf j_x\,ds .
$$
Write $\theta_x$ for translation. For centered local observables use the per-site inner product at momentum $k$,
$$
 (A,B)_k=\sum_x e^{ikx}\omega(A^\dagger\theta_x B).
$$
This is positive by normalized large-box sums. Center products before using this convention. Denote its seminorm by $\|\cdot\|_k$ and use $\|\cdot\|_2$ for the ordinary Gibbs Hilbert norm $\sqrt{\omega(A^\dagger A)}$. Unless indexed otherwise $j,I$ denote the third component at bond zero. Write $w(s)=\|I(s)\|_0$, $W(t)=\sup_{0\le s\le t}w(s)$.

The Gibbs inputs used below are uniqueness with local convergence in the bulk and exponential uniform clustering for finite open intervals. More precisely use [Bluhm, Capel and Pérez-Hernández, Eqs. (22)–(23), Theorem 6.2 and Proposition 8.1](https://arxiv.org/pdf/2104.04419#page=26), applied with interaction multiplied by $\beta$. The infinite-chain clustering hypothesis there is supplied by Araki’s theorem for translation-invariant finite-range interactions. For two intervals separated by $d$ sites the joint density differs from the product in relative operator norm by $O(e^{-cd})$, uniformly in interval sizes. Use the adjoint order if needed. For observables $X,Y$ supported in the intervals this implies
$$
 |\omega(XY)-\omega(X)\omega(Y)|
 \le C e^{-cd}\|X\|_2\|Y\|_2 . \tag{2}
$$
Write the difference of densities as $(\rho_A\otimes\rho_C)D_0$ with $\|D_0\|_{\rm op}\le Ce^{-cd}$ and pair $D_0^\dagger$ against $X\otimes Y$ by Cauchy–Schwarz in the product state. The estimate passes to the line. In finite volume take the two outer intervals large enough to include the desired supports. In particular an observable on $m$ sites in an interval has $\|A\|_k\le C\sqrt{m+1}\|A\|_{\rm op}$ after centering. Finite-time evolved operators are allowed by telescoping [finite-range locality estimates](https://arxiv.org/abs/math-ph/0603064) over the truncation radius. Time evolution acts unitarily at each momentum.

The continuity equation gives
$$
 |e^{ik}-1|^2\|I(t)\|_k^2
 =2\sum_x e^{ikx}\operatorname{Re}(C(x,0)-C(x,t))
$$
using reflection and stationarity. Total spin conservation makes the right side zero at $k=0$. Divide by $k^2$ and take the limit, justified at each fixed time by exponential tails, to get $w(t)^2=M(t)$. The spectral measure of the current at momentum zero gives
$$
 \mathcal W(t)^2=\int\frac{2(1-\operatorname{sinc}(\lambda t))}{\lambda^2}\,d\mu_j(\lambda)
 \asymp\int\frac{t^2}{1+t^2\lambda^2}\,d\mu_j(\lambda)\asymp W(t)^2 . \tag{3}
$$
Indeed the middle multiplier dominates up to constants every sharp-time multiplier at $s\le t$. The real Abel integral at $\epsilon=1/t$ equals the middle integral divided by $t$.

## 2. An endpoint susceptibility identity

Take $f_r=\phi(r/R)$ for $r\ge1$, with a smooth real cutoff equal to one on $[0,1]$ and zero on $[2,\infty)$. Use the density
$$
 Q_R=J\sum_{r>0}f_r(\mathbf S_0\times\mathbf S_r)^z.
$$
Then
$$
 \|Q_R\|_0\le C\sqrt R,\qquad
 \lim_{R\to\infty}(j,Q_R)_0\ge \tfrac18 e^{-\beta} . \tag{4}
$$
Here and below real parts can be taken in the inequality. For the norm, four single-spin insertions have the following bound. Order their sites with repetitions, and let the three gaps be $a,b,c$. Isolating the leftmost or rightmost spin by clustering costs $C e^{-c_1\max(a,c)}$ since single spins are centered. In a box of length $L$ the two original pairs have lengths at most $2R$. If the middle gap exceeds $2R$, the two pairs are the two clusters, and clustering their cross products, each of zero mean, also gives exponential decay in the middle gap. Summing over positions and dividing by $L$ gives $O(R)$.

For the overlap work first on an open interval $[1,L]$. Use the **uncut** sum $Q=\sum_{i<j}(\mathbf S_i\times\mathbf S_j)^z$ and polarization $P=\sum_x xS_x^z$. Exactly,
$$
 DP=\sum_x j_x^z,\qquad DQ=\tfrac J2(S_1^z-S_L^z).
$$
The second identity follows by canceling equal spectator coefficients for the two ends of every bond. The same-bond commutator is $J(S_x^z-S_{x+1}^z)/2$ by the spin-half swap identity. Stationarity gives $L^{-1}\omega_L((DP)Q)=-L^{-1}\omega_L(P\,DQ)$. Reflection and exponential clustering give
$$
 L^{-1}\omega_L((DP)Q)=\frac J2\sum_{x=1}^L\omega_L(S_1^z S_x^z)+O(L^{-1}).
$$
Multiply the identity by $J$ to match the orientation chosen for $Q_R$. The resulting left side converges to the uncut per-site overlap. Indeed three centered insertions, one on a bond, admit an exponential bound in their diameter by isolation across the larger gap. This is summable uniformly in open boxes. Take the bulk limit first at fixed offsets and then remove the cutoff.

The end susceptibility sum is at least $e^{-\beta}/4$. For $J=-1$ use $\mathbf S_i\cdot\mathbf S_j=P_{ij}/2-1/4$ and expand the exponential in permutations with positive weights. Insertions at the same time give $1/4$ times the probability of a shared permutation cycle, so the diagonal suffices. For $J=1$, write the Gibbs operator up to a scalar as $\exp(\beta\sum_i P_i^{\rm singlet})$. Rotate every second spin by $\pi$ about $y$. Each projector now contracts the two incoming and the two outgoing spin labels separately by equal-label arcs, with coefficient $1/2$. Each closed loop has two color choices and the longitudinal spin has the alternating sign. Thus four times the required sum is the expectation of the number of odd minus even sites on the time slice belonging to the loop through site 1. Orient that loop upward at site 1. Each arc flips both parity and time direction. The signed count is its winding on the space-time cylinder. A simple embedded loop has winding zero or unit magnitude, and at its leftmost slice intersection the sign for a winding loop is its winding sign: successive intersections with the radial cut alternate entrance and exit of the Jordan interior in the annulus. The count is therefore 0 or 1. This argument can also be seen by drawing each projector word with distinct time levels and a slice between levels. If no projector on bond 1 occurs the count is 1. That event has probability given by the partition function with that projector deleted divided by the original one, at least $e^{-\beta}$ by the unit operator norm perturbation of the exponent before multiplication by $\beta$. This proves (4) with the stated orientation.

## 3. Comparing momenta in a thermal state

For $t\ge1$, $0\le s\le t$ and $|k|\le\pi$, I claim
$$
 \|I(s)\|_k\le C(1+t|k|) W(t). \tag{5}
$$
It is important that the right hand side uses the true zero-momentum size. A bound by the time integral of the current norm loses the gain.

Work in the centered Gibbs Hilbert space. Let $P_m$ be the projection onto the closure of centered observables supported on $[m,\infty)$ and $E_m=P_m-P_{m+1}$. Their differences resolve the identity orthogonally. Indeed the union is dense, while for a fixed centered local $A$ to the left, (2) applied to $A^\dagger$ bounds $\|P_m A\|_2$ exponentially in the distance. The Fourier vector
$$
 a(k)=\sum_m e^{-ikm}\theta_{-m} E_m A
$$
is in $E_0$'s range, is Lipschitz for local $A$ and has squared Hilbert norm $(A,A)_k$ by expanding the series. In particular we can compare different momenta in one space.

Here are details ensuring that small-time dynamics in this representation has an operator-norm Lipschitz bound. For some $s_0>0$,
$$
 \|E_n\alpha_s E_m\|_{2\to2}\le Ce^{-c|m-n|},\qquad |s|\le s_0. \tag{6}
$$
First, on the full Gibbs space each single-bond derivation $D_b=i[h_b,\cdot]$ has uniformly bounded operator norm. In finite volume right multiplication is bounded by $\|e^{\beta H/2}h_b e^{-\beta H/2}\|_{\rm op}$ by inserting these factors in the Hilbert–Schmidt norm of $Ah_b e^{-\beta H/2}$. This is uniformly finite for every fixed $\beta$. To see this directly, expand the imaginary-time evolution in nested commutators. A history with $l$ interval enlargements has at most two choices per enlargement and at most $2+l$ choices at every other step. Summing over their positions in the series gives a bound
$$
 \|h_b\|_{\rm op}\sum_{l\ge0}\frac{(2K|\tau|)^l}{l!}
 e^{(2+l)K|\tau|},\qquad K=2\sup_b\|h_b\|_{\rm op},\quad \tau=\beta/2.
$$
Pass the right multiplication inequality to the infinite-volume state on local vectors.

For $n<m$ cut the bond $b=(n,n+1)$, and denote the cut dynamics by $\widetilde\alpha_s$. The map $V_s=\alpha_{-s}\widetilde\alpha_s$ satisfies $V_s'=-B_s V_s$, $B_s=\alpha_{-s}D_b\alpha_s$. In finite boxes expand $B_s$ in iterated commutators of bond derivations. Only connected histories contribute, since disjoint bonds commute as derivations. With $K'$ a fixed thermal constant the coefficient of $s^a$ has norm at most $(K')^{a+1}(a+2)!/a!$ by the same interval growth count. Terms with $a<m-n-1$ annihilate all vectors from observables on $[m,\infty)$, by disjointness. Thus $\|B_s A\|_2\le C e^{-c(m-n)}\|A\|_2$ on those vectors for sufficiently small fixed $s_0$. Using $B_s(V_s A-A)+B_s A$ and Gronwall yields this same bound for $V_s A-A$. By unitarity it bounds the difference of the two evolutions. For local $A$ take the bulk limit, justified by real-time locality. The cut image lies to the right of bond $b$ and subtracting its scalar mean can only decrease this distance for centered $A$. Project with $E_n$ and take closures. For $n>m$ use the adjoint at time $-s$. This proves (6).

Translation invariance now gives fiber operators $U_s(k)=\sum_n e^{-ikn}\theta_{-n}E_n\alpha_s E_0$ on the common space. They are unitary for every $k$ by convolution with the inverse and adjunction, and Lipschitz in operator norm uniformly for small times by (6). Acting on local vectors agrees with the Fourier vector of the evolved observable by absolute summation. Iterate for longer times. The vector $i_s(k)$ for $I(s)$ is uniformly Lipschitz for $0\le s\le s_0$ by integration. In the recursion
$$
 i_{s+h}(k)=i_h(k)+U_h(k)i_s(k)
$$
the distance from the corresponding vector at zero momentum therefore increases by at most $C|k|(1+W(t))$ per step of length $h\le s_0$. Use at most $1+t/s_0$ steps and $W(1)>0$ from (4) and strong continuity to get (5). All spin components obey the same bound by rotation symmetry.

## 4. Moving both ends of the cutoff error

In the zero-momentum space translates are identified. The continuity equation, collecting the four terms away from coincident sites, gives
$$
 DQ_R=\frac J R\sum_r u_r(\mathbf j_0\times\mathbf S_r)^z,\qquad
 u_{r+1}=u_{-r}=R(f_r-f_{r+1})\quad(r\ge1),\quad u_0=u_1=0. \tag{7}
$$
The coincident-end terms are the same-bond commutator of Section 2 and telescope. For example at positive offset $r+1$ the outgoing and incoming terms on the first spin give $-f_{r+1}$ and $f_r$. The two bands have distances between $R$ and $2R+1$. On either band $u$ and its successive differences of order $a$ are bounded by $C_aR^{-a}$, including across the edges.

Take $T=\delta R$ for a sufficiently small fixed $\delta\in(0,1)$. For $0\le s\le T$ the evolved spins, currents and primitives can be truncated to radii $R/20$ around the indicated sites and recentered, with exponentially small error in operator norm and every momentum norm. Indeed the shells from locality have operator errors polynomial in $R$ times $e^{-c(l-vs)}$ at radius $l\ge R/20$. For a product with another factor at distance at most $2R+1$, the centered error in momentum norm is still exponentially small by the interval bound following (2), telescoping both radii. Polynomial factors will be absorbed by decreasing the decay rate.

For coefficients $v$ on just **one** band (or its one-site enlargement) put
$$
 B_v(X,Y)=R^{-1}\sum_r v_r X\,\theta_rY
$$
with centering understood. For the centered variables just described, supported before translation near zero, one has
$$
 \|B_v(X,Y)\|_0^2=
 \int_{-\pi}^{\pi}\frac{dk}{2\pi}\,
 \frac{|\widehat v(k)|^2}{R^2}\|X\|_k^2\|Y\|_{-k}^2 + O(e^{-cR}) \tag{8}
$$
for real bounded $v$. To check this after truncation, the four centers are $0,r,b,b+r'$ with $b$ summed over the line. Beyond $|b|>6R$ the centered product covariance and the proposed factorization are exponentially summable in $|b|$ by (2). In the remaining polynomially many terms connect consecutive centers at gaps less than $R/6$. Distinct groups have support gaps at least $R/15-O(1)$. Repeated clustering factors the ordered expectation over groups with exponential accuracy since distinct groups commute. No group can contain both members of either original pair. A singleton is centered. Two pairs can only be aligned because $r,r'$ have the same sign. Thus the answer to exponential accuracy is
$\omega(X^\dagger\theta_b X)\omega(Y^\dagger\theta_{b+r'-r}Y)$,
also exponentially small if the aligned pairing fails. The disconnected subtraction is exponentially small here as well. Fourier summation proves (8). The same isolation argument for three centers, including the tails, gives $|(j,\alpha_s DQ_R)_0|\le Ce^{-cR}$.

Apply (8) separately on the two bands to $X=I^a(s)$ with $Y$ an evolved spin or current component. The latter momentum norms are uniformly bounded by unitarity. For $v=u$ or $v_r=u_{r+1}-u_r$, respectively $l=0,1$, Parseval and $|k|\le(\pi/2)|e^{ik}-1|$ give
$$
 \int (1+R^2k^2)|\widehat v(k)|^2\,dk\le C R^{1-2l}.
$$
Consequently (5) gives $\|B_v(X,Y)\|_0\le C W(R)R^{-1/2-l}$.

Now put $A_R=T^{-1}\int_0^T\alpha_s Q_R\,ds$. Then
$$
 \|A_R\|_0\le C\sqrt R,\qquad
 \operatorname{Re}(j,A_R)_0\ge c_\beta>0,\qquad
 \|DA_R\|_0\le C W(R)R^{-3/2}. \tag{9}
$$
The overlap follows by integrating the three-center bound and using (4). For the derivative integrate (7) by parts in time with $\alpha_s j^a=d I^a(s)/ds$. The boundary is of the $l=0$ type divided by $T$. In the remaining time average use $D S_r^b=j_{r-1}^b-j_r^b$ and shift the summation index. This gives exactly the $l=1$ type. No statistical independence of the ends at times of order $R$ has been assumed.

## 5. Exponents

Differentiating $(I(s),\alpha_s A_R)_0$ and integrating up to $t$ gives
$$
 c_\beta t\le C W(t)\big(\sqrt R + t W(R)R^{-3/2}\big).
$$
Set $R=\lceil t^{4/5}\rceil$. The first term on the right forces $W(t)\gtrsim t^{3/5}$ if it dominates. Otherwise $W(R)\le W(t)$ forces the same bound. If instead one assumes a limsup exponent below $(3-\sqrt3)/2$, take $a$ strictly between it and this number. Then $W(R)\le CR^a$ and $R=\lceil t^{1/(2-a)}\rceil$ forces an exponent at least $1-1/(4-2a)>a$, a contradiction. Now use (3). All constants can depend on the fixed temperature. This proof takes the thermodynamic limit first. No uniform claim as $T_{\rm physical}\to0$ follows.

## Reproduction

Run `python -IB check.py` with NumPy. It tests the open-chain signs, the endpoint identity before taking the limit, the singlet-loop lower bound and the full finite cutoff commutator. These are algebraic and finite-temperature diagnostics, independent of the asymptotic proof.
