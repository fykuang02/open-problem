# Positive-time spin and energy tails in a power-law Heisenberg chain

**Partial solution of [PC-10565](https://openrsi.foundation/openrsi-physics/commons/p/PC-010565/).** At every fixed real time the two far tails can be computed, including their amplitudes. This also gives absolute convergence of the second moments in the problem for the entire range $\alpha>2$. I do not establish diffusion or determine the long-time core.

## 1. Result and conventions

Let $S^a=\sigma^a/2$, let $\omega$ be normalized product trace and put
$$
 H=J\sum_{i<j}|i-j|^{-\alpha}\mathbf S_i\cdot\mathbf S_j,\quad
 h_i=\tfrac{J}{2}\sum_{j\ne i}|i-j|^{-\alpha}\mathbf S_i\cdot\mathbf S_j.
$$
Use open intervals first. Set $C_q(R,t)=\omega(q_0(t)q_R)$ for $q=S^z,h$, with $A(t)=e^{itH}Ae^{-itH}$. Both means vanish. In the infinite chain, for $R\to+\infty$,
$$
 \begin{aligned}
 R^{2\alpha} C_{S^z}(R,t)&=J^2t^2/16+O(e^{c|t|}R^{-1}),\\
 R^{2\alpha} C_h(R,t)&=3J^2/64+O(e^{c|t|}R^{-1/2}).
 \end{aligned} \tag{1}
$$
Here and below constants may depend on $J,\alpha$. In particular the additive errors tend to zero uniformly for $|t|\le c'\log R$ for sufficiently small $c'>0$. The upper bound $|C_q|\le C e^{c|t|}(1+R)^{-2\alpha}$ holds also on every finite interval with arbitrary locations of the two marked sites.

Consequently, for $t\ne0$, each full profile has finite absolute moment of order $p\ge0$ exactly for $p<2\alpha-1$. Its fourth moment is infinite for $2<\alpha\le5/2$, including logarithmic divergence at equality. The spin tail is created dynamically. The leading energy tail stays at its static value. For example $\sum_{x\ge R}C_{S^z}(x,t)\sim J^2t^2 R^{1-2\alpha}/[16(2\alpha-1)]$ at fixed nonzero $t$. These tails are compatible with a diffusive central scaling limit.

## 2. A two-commutator estimate

Write $f(j)=|j|^{-\alpha}$ for $j\ne0$, $f(0)=0$ and $F(j)=(1+|j|)^{-\alpha}$. Then $F*F\le C F$, by splitting according to which displacement is at least half the total. Also $\sum (1+|j|)F(j)<\infty$. All norm estimates below are uniform in the open interval. The Heisenberg equations are
$$
 \dot S_i^a(t)=J\sum_{d,l} f(i-l) L_d S_i^a(t)\, S_l^d(t),\qquad
 L_d S_i^a=i[T^d,S_i^a],\quad T^d=\sum_j S_j^d.
 \tag{2}
$$
Here $L_d$ is an infinitesimal rotation, a constant matrix on the spin components, and it commutes with evolution. The formula uses only bounded local rotations even in infinite volume.

For $D_i^a(t)=[S_i^a(t),S_R^b]$ take the commutator of (2) and apply the product rule. In vector maximum norm the resulting integral inequality has kernel $C(\delta_0+F)$ and initial data supported at $R$. Iteration, using convolution domination, gives $\|D_i(t)\|\le C e^{c|t|}F(i-R)$. The same bound holds for
$$
 \partial_t^p\partial_s^q [S_i^a(t),S_R^b(s)]
 \tag{3}
$$
for any fixed derivative orders, with constants allowed to depend on them and the exponential evaluated at $|t-s|$. Indeed repeated differentiation of (2) gives finite sums over rooted trees of products of spins with one $f$ per new edge and bounded component coefficients. Commuting the two products costs a sum over one chosen spin on each tree. Sum the branches off the path between those two spins in $\ell^1$, and convolve along the path with the original commutator bound. Time translation gives the stated time difference.

For completeness the infinite-volume dynamics used here exists on single-site observables in norm. Compare nested intervals by Duhamel. Only bonds between the smaller interval and its complement contribute to the difference for an observable evolved in the smaller interval. For a spin at 0 the error at distance $M$ from the boundary is at most
$$
 C e^{c|t|}\sum_{i\ {\rm inside},\,l\ {\rm outside}} F(i)f(i-l)
 \le C'e^{c'|t|}(1+M)^{1-\alpha}.
$$
The last step uses convolution domination. The same argument for a local product uses the commutator product rule. Norm convergence of the fixed time derivatives follows by the summable tree expansions, or by applying evolution to the initial derivatives, which converge in norm. All limits in a fixed bounded time interval are uniform.

The trace identity
$$
 \omega([A,B][C,D])=
 \omega([A,C][B,D]-[A,D][B,C])
 \tag{4}
$$
follows by cyclicity and Jacobi. Both observables in the question are commutators at their **marked site**,
$$
 S_i^z=-i[S_i^x,S_i^y],\qquad
 h_i=\tfrac{i}{4}\sum_a[S_i^a,\dot S_i^a].
 \tag{5}
$$
For the second equality use $\sum_a[S_i^a,[S_i^a,S_i^d]]=2S_i^d$. In (4) each product now costs two factors of $F(R)$ by (3). This proves the asserted finite-interval estimate without a termwise time expansion.

## 3. The leading distant commutator

We work on the infinite line and first fix $s=0$. Define $U^d=[T^d,S_R^b]=[S_R^d,S_R^b]$. Spin conservation implies
$$
 \sum_l D_l^d(t)=U^d.
 \tag{6}
$$
This is an absolutely norm-converging identity by (3), obtained by taking the open-interval limit. Define $Y_i^a(t)=Jt\sum_d (L_d S_i^a(t))U^d$. We claim
$$
 \|R^\alpha D_0^a(t)-Y_0^a(t)\|\le C e^{c|t|}/R.
 \tag{7}
$$
Here the multiplication order matters. We give the details controlling the infinite number of intermediate sites.

Let $I=\{i:|i|\le R/2\}$ and put $Z_i=R^\alpha D_i$ on $I$. In the differentiated version of (2) the terms linear in $Z$ on this interval are
$$
 (\mathcal M Z)_i^a=J\sum_{d,l} f(i-l)
 \left[(L_d Z_i)^a S_l^d(t)+
  (L_d S_i^a(t))\,{\bf1}_{l\in I} Z_l^d\right].
$$
The notation $L_d Z_i$ means applying the same constant component matrix as in (2). The source is $J\sum_d(L_d S_i^a(t))V_i^d$ with
$$
 V_i^d=R^\alpha\sum_{l\notin I} f(i-l)D_l^d(t).
$$
Uniformly for $i\in I$,
$$
 \|V_i^d-U^d\|\le C e^{c|t|}(1+|i|)/R. \tag{8}
$$
For $|i|\le R/4$, on $|l-R|\le R/4$ the mean-value theorem bounds $|R^\alpha f(i-l)-1|$ by $C(|i|+|l-R|)/R$. Apply (3) and its finite first spatial moment. Outside this window the omitted mass in (6) is $O(e^{c|t|}R^{1-\alpha})$, and the factor $R^\alpha f(i-l)$ on $l\notin I$ is bounded since $|i-l|\ge R/4$. For the other $i\in I$ use $R^\alpha (F*F)(i-R)\le C$.

By rotating (2) and differentiating $Y$, one gets
$$
 \dot Y_i=(\mathcal M Y)_i+J\sum_d (L_d S_i(t))U^d+\mathcal E_i.
$$
To see this, a rotation acting on the first spin of (2) differentiates its components, giving the first term of $\mathcal M$ after moving $U$ across $S_l(t)$. This movement costs at most $C|t|e^{c|t|}(F*F)(i-R)$. Rotation of the second spin gives the second term with the sum initially unrestricted. Removing $l\notin I$ costs at most $C|t|\sum_{l\notin I}f(i-l)$. This sum is $O(R^{1-\alpha})$ for $|i|\le R/4$ and bounded elsewhere. Hence $\mathcal E_i$ obeys the right side of (8).

In the norm $\sup_{i\in I}\|Z_i-Y_i\|/(1+|i|)$ the operator $\mathcal M$ is bounded independently of $I$ by the finite first moment of $f$. Both initial values on $I$ are zero. Gronwall's inequality with (8) proves (7), also for negative times by reversing the integration.

For arbitrary times put
$$
 G_{ab}(t,s)=\sum_d [T^d,S_0^a(t)] [T^d,S_R^b(s)].
$$
Time translation in (7) gives
$$
 R^\alpha [S_0^a(t),S_R^b(s)]
    =iJ(t-s)G_{ab}(t,s)+O_{\rm op}(e^{c|t-s|}/R).
 \tag{9}
$$
After one derivative in either time or one in each, the error is $O_{\rm op}(e^{c|t-s|}R^{-1/2})$. Indeed use a centered difference in each required variable with mesh $R^{-1/4}$. The error from (9) is at most a constant times $R^{-1}$ divided by the squared mesh. Taylor truncation costs the square of the mesh by the uniform fourth derivative bounds from (3) and (2).

## 4. Computing the coefficients

In products of the two leading commutators from (9), the two groups at 0 and $R$ can be traced separately with error $O(e^{c(|t|+|s|)}R^{1-\alpha})$. For undifferentiated spins this follows by replacing the two evolutions with disjoint intervals of radius $\lfloor R/3\rfloor$. For first derivatives use (2), omit terms farther than $R/6$ and use the same comparison at every retained site. It suffices to take $s=0$ after differentiation. Equivalently compute leading coefficients on two independent copies of the tracial chain.

Write $u=t-s$ and use tensor products in $G$ for this computation. The one-copy trace is
$$
 \omega([T^d,S^a][T^e,S^c])
   =-\tfrac14(\delta_{de}\delta_{ac}-\delta_{dc}\delta_{ae}).
$$
Thus $\omega^{\otimes 2}(G_{xx}G_{yy}-G_{xy}G_{yx})=1/16$, which with (4), (5), (9) proves the spin formula. For energy the corresponding combination before the factor $(i/4)^2$ is the product of the commutator with its mixed derivative minus the product of its $s$ and $t$ derivatives. Dropping the common $iJ$, for each $a,b$ its trace is
$$
 \omega^{\otimes 2}\big[G^2+u^2(GG_{ts}-G_sG_t)\big].
$$
The two quadratic-in-$u$ terms agree after tracing. Indeed if $G=\sum_d A_d(t)\otimes B_d(s)$ the first has factors $\omega(A_d\dot A_e)\omega(B_d\dot B_e)$, and the second has $\omega(A_d\dot A_e)\omega(\dot B_d B_e)$. These factors vanish here because a single-site spin has zero tracial overlap with any two-site exchange derivative. The linear terms cancel by cyclicity. Finally $\sum_{ab}\omega^{\otimes 2}(G_{ab}^2)=3/4$. The two factors of $i$ in (9) and the two in (5) give the positive coefficient $3J^2/64$.

## 5. Widths in the thermodynamic order of limits

Set $\chi_q=\sum_x C_q(x,0)$, equal to $1/4$ for spin and $3J^2\zeta(2\alpha)/16$ for energy by bond orthogonality. On a length-$L$ open interval put $P=\sum_i i q_i$ and $\chi_L=L^{-1}\omega((\sum_i q_i)^2)$. Expanding the square and using conservation of the total density on both sides gives
$$
 \frac{\omega((P(t)-P)^2)}{L\chi_L}
 =\frac1{L\chi_L}\sum_{i,j}(i-j)^2
   \omega\big((q_i(t)-q_i)q_j\big).
$$
For fixed separation the spatial average converges by the interval comparison and the vanishing fraction of boundary sites. The bound in Section 2 is summable after multiplication by the squared separation. Consequently the right side converges to $\chi_q^{-1}\sum_x x^2(C_q(x,t)-C_q(x,0))$ for every fixed time, uniformly on compact time intervals. The same argument without the squared weight identifies the conserved mass. Thus the finite-volume dipole bounds in [#4087](https://github.com/OpenRSI-Foundation/physics-commons/issues/4087) apply to the actual infinite-chain widths even when $2<\alpha\le3$. The exponential time dependence in the spatial bound precludes inferring the final growth law from it.

## Comparison and reproduction

The problem is motivated by [Anand et al.](https://arxiv.org/pdf/2602.15933). The [proof in #4087](https://github.com/H-Freax/physics-commons-submissions/blob/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-10565/submission/solution.md) establishes the static tail, initial spin curvature, bridge cancellation at each order and finite-volume dipole estimates. The new step is (9) at fixed real time and its use on two time derivatives, which yields (1) and the absolute domination needed for the infinite-volume limit. The [related fit study #4584](https://github.com/OpenRSI-Foundation/physics-commons/issues/4584) addresses a different comparison with an integrable model. The [long-range XY study](https://arxiv.org/abs/1909.01351) concerns a different interaction. No exhaustive priority claim is made.

Run `python -I -B check.py` with NumPy and compare [output.txt](output.txt). It uses two three-site clouds coupled by equal weak cross bonds, an independent finite check of the collective interaction in (9), not a fit to the full chain. It also checks (5) and both finite-volume dipole identities. The project specifies expert review.
