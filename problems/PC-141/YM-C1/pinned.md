# Conditional derivative decay with arbitrary fixed fiber links

This note proves the fiber estimate used in [the entropy proof](entropy-lift.md). We use the local estimates of [Yaolong Shen, #15961](https://github.com/Brandon3555-ops/pc141-ym-c1/tree/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37) and the spatial weighting idea of [Haoran Chen, #14808, §5](https://github.com/Greninja933/pc-141-ym-c1-entropy/blob/553ebe61fcfafae130ece9eaa5eef243c762686f/proof.md). Shen treats the unpinned system. We need all conditional systems left after fixing arbitrary spins, including those with large fixed fields. The essential extra estimates are (2), (5) and the two absorptions of the errors in (5).

## 1. Setup

Use [Shen's setup](https://github.com/Brandon3555-ops/pc141-ym-c1/blob/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37/setup.md) and [path notation](https://github.com/Brandon3555-ops/pc141-ym-c1/blob/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37/path.md). All decimals are exact. Put
$$
 a=.7264,\quad y=.99965,\quad v_1=.30835,\quad v_2=.31205,\quad
 s=a^2,\quad b=9s/4,\quad \rho=y^2,\quad r=\rho/b,\quad c=1.302,\quad \tau=.007.
$$
Fix the base links and any subset of the fiber spins. Write $N(i)$ for the six original neighbors of a free vertex $i$, retaining the frozen neighbors in this notation. The conditional field is $h_i=\sum_{j\in N(i)} a\lambda_{ij}R_{ij}z_j$ with the frozen terms held fixed, $0\le\lambda_{ij}=|a_{ij}|/a\le1$, and $R_{ij}$ orthogonal. A free vertex is a boundary vertex if it has a frozen neighbor, and interior otherwise. Set
$$
 w_i=\sum_{j\in N(i),\,j\ {\rm free}}\lambda_{ij}^2,\qquad
 d'_i=\begin{cases}6-w_i& i\text{ interior},\\0&i\text{ on the boundary}.\end{cases}
$$
Only interior vertices use the deficit $d'_i$. For free vertices assign $e_i=.162$ on the boundary, and $e_i=\theta\bar e_i$ in the interior, where
$$
 \theta=.436,\qquad \bar e_i=\frac16\sum_{j\in N(i)}e_j\quad(i\text{ interior}).
$$
This fixed point is unique in $[0,.162]$ by contraction in the maximum norm. Put
$$
 \delta=.512,\qquad H_i=1-\delta e_i,\qquad H_*=1-.162\delta,\qquad \alpha=\delta(1-\theta),
$$
$$
 L_i=\sum_{j\in N(i),\,j\ {\rm free}}\frac{\lambda_{ij}^2H_j}{6H_i},
 \qquad P_{ij}=\frac{\lambda_{ij}^2 H_j}{6H_iL_i}
 \quad(j\in N(i)\text{ free},\ L_i>0).
$$
Other entries are zero, except that a zero-weight row is replaced by $P_{ii}=1$. Thus $P$ is row stochastic. At an interior vertex, setting all squared weights to one gives $(1-\delta\bar e_i)/(1-\delta\theta\bar e_i)$, and each missing unit costs at least $H_*/6$. Hence
$$
 L_i\le 1-\alpha\bar e_i-H_*d'_i/6
 \le (1-\alpha\bar e_i)(1-H_*d'_i/6).                 \tag{1}
$$
Everywhere $L_i\le w_i/(6H_*)$, so on the boundary $L_i\le 5/(6H_*)<.909$. In particular $0\le L_i\le1$.

Take a positive-weight path of free sites $i_0,\ldots,i_n$ in derivative order. Use Shen's directed product draw $\Pi_{i_m}$ at step $m$, with a ball at $i_m$ and spheres on the rest of its free color, and the normalized outgoing direction as in Shen. Write $X_i=|h_i|^2$, $u_i=X_i q_4(\sqrt{X_i})^2$, $Q_i^2$ for the conditional directional cost, and define
$$
 d_i=L_i Q_i^2,\quad D_n=\prod_{m=1}^n b\,d_{i_m}(z_{m-1}),\quad D_0=1,\quad K_n=(9/4)\rho^n.
$$
Here $z_m$ is the output of step $m$. The direction at a step depends on the preceding history and the previous ball. Each $D_m$ is fixed before drawing $z_m$. As in Shen use $v_{ij}=v_1$ for distinct same-color sites sharing at most one neighbor and $v_2$ otherwise. Count neighbors in the original graph. We claim
$$
 E D_n\le K_n,\qquad E[D_nu_j(z_{n-1})]\le K_n(v_{ij}+e_j-\tau d'_j)
 \quad(i=i_n,\ j\text{ free of its color}).                     \tag{2}
$$
The second assertion is for $n\ge1$. For $n=1,2$ use $u_j\le.47$, $D_1\le b$ and $ED_2\le .9b^2$ by (3) below. Indeed $(9/4)r(v_1-6\tau)>.47$ and $(9/4)r^2(v_1-6\tau)>.9\cdot .47$. These also suffice for the mass estimates since $v_1-6\tau<.47$.

## 2. Conditional estimates

Condition on the history just before the preceding product draw at $\ell\sim i$. In this paragraph $E$ denotes expectation in that draw. We use
$$
 E d_i\le .9,\qquad
 E[d_i X_j]\le\eta E X_j\quad(j\ne i),\qquad
 \eta=.909\text{ or }.926\ \text{in classes one or two}.           \tag{3}
$$
If $w_i\le5$ we also have $E d_i\le r$. Here $j$ is any other free site of the same color.

For $w_i\le5$ the row bound gives the second estimate directly. For $w_i\le4.5$ it even gives $d_i<r$. For $4.5\le w_i\le 5$ use the fixed-shift scalar loss from Chen §4, recomputed at the present cap. Specifically, write $h_i=aH$ with six summands, including the deterministic ones. Write $V$ for the sum of covariance traces and $z=E|H|^2$. With $R=17/3$ and $k=1.015$, the spin checks of Shen give
$$
 2.29\le .53w_i-.09\le V\le R,\qquad
 \operatorname{Var}|H|^2\le 4z+5.94-5V+.46V^2 .
$$
The preceding draw has exactly one free ball. Frozen summands have variance zero and norm at most one. The sum of the six second moments is at most $5+.76$. Thus the six squared distances of the summand means from the total mean sum to at most $4(z-V)+5.76-V$, including any deterministic summands. Add the ball cost $3/17$ and the covariance pair bound $.552(5/6)V^2$. By $1-Q_i^2\ge X_i/(12+kX_i)$ and Cauchy–Schwarz the conditional loss is at least
$$
 \frac{z^2}{kz^2+(12/s+4k)z+k(5.94-5V+.46V^2)}
 \ \ge\ f_0(V)=\frac{V}{12/s+k(1.46V-1+5.94/V)} .
$$
The first ratio increases for $z\ge V$ since $12/s>6k$, and $f_0$ increases. Thus $E d_i\le5(1-f_0(2.29))/(6H_*)<r$.

For $w_i>5$ the vertex is interior. All six inputs are freshly sampled. Their fields may include fixed summands, but only their uniform spin estimates enter [Shen's local loss](https://github.com/Brandon3555-ops/pc141-ym-c1/blob/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37/loss.md). Set
$$
 f(V)=\frac{V}{12/s+k[(17/12)V-1.151+(5.94+.151R)/V]} .
$$
The scalar part gives $E d_i\le (1-H_*d'_i/6)[1-f(3.09-.53d'_i)]\le 1-f(3.09)<.9$. This follows by $0<f'<.045$ and $H_*(1-f(R))/6>.53(.045)$. For the second estimate use Shen's path §4 with $N=5,4$ inputs outside $N(j)$, respectively. They are free even if $j$ is a boundary vertex. The exposed spins fix $X_j$ and the remaining shift is arbitrary. In that argument the upper bound becomes
$$
 (1-H_*d'_i/6)[1-g_N(.53(N-d'_i)-.09)],\qquad
 g_N(x)=\frac{x}{12/s+k[(1+.552(1-1/N))x+(1.5N(.47)+3/17)/x]} .
$$
Its maximum is at $d'_i=0$ by $0<g_N'\le s/12$ and $H_*(1-g_N(.53N-.09))/6>.53s/12$. At zero it is below $\eta$. This proves (3).

## 3. Private inputs near a frozen set

Assume (2) through $n-1$, $n\ge3$, and put $i=i_n,\ell=i_{n-1},k_0=i_{n-2}$. Let $j$ be an **interior** site of the color of $i$, possibly $i$ itself. For each branch $l\in N(j)\setminus\{\ell\}$ select four neighbors of $l$ reachable from $j$ in two steps only through $l$. Delete those belonging to $N(\ell)$. As in Shen's path §2 this leaves at least $N_0=18$ inputs, or $20$ when $j=i$. Indeed the four per branch exist by the checked two-step geometry, and if $\ell\in N(j)$ none of them belongs to $N(\ell)$. Otherwise at most six of the 24 are removed. **Now discard the entire branch** if $l$ is a boundary vertex. Write $I_l$ for the surviving sets, empty on discarded branches. All their elements are free spheres, since $k_0\in N(\ell)$.

Write $J=N(j)\setminus\{\ell\}$ and
$$
 b_{lt}=\lambda_{jl}^2\lambda_{lt}^2,\qquad
 T=\sum_{l\in J}\sum_{t\in I_l} b_{lt},\qquad
 W=\sum_{l\in J}\sum_{t\in I_l} b_{lt}(.75-.838u_t(z_{n-3})).
$$
We have $T\le4w_j$. Every discarded branch loses at most four, and every retained branch loses at most $4(1-\lambda_{jl}^2)+d'_l$ to small weights. Thus
$$
 T\ge N_0-4d'_j-\sum_{l\in J}d'_l-4\#\{l\in J:l\text{ on the boundary}\}.       \tag{4}
$$

Fix the history before $z_{n-2}$, then expose all of $z_{n-2}$ except the retained inputs. The weight $D_{n-1}$ is fixed, as it uses this draw only in $N(\ell)$. The retained sets are independent, and each influences just its own branch among the neighbors of $j$. Let $\mu_l$ be the conditional mean of $\lambda_{jl}R_{jl}z_{n-1,l}$ given $z_{n-2}$, and sum over all $l\in N(j)$. The conditional expectation of $|\sum_l\mu_l|^2$ over the retained inputs is at least $.156^2sW$. In fact for a retained branch project the mean vector function $\lambda_{jl}R_{jl}q_4 h_l$ perpendicular to its average over the retained inputs in a three-plane. The variance dominates the resulting second moment. Use $q_4\ge.156$ and the independent projected input variances, each at least $1-q_t-u_t\ge.75-.838u_t$ before scaling. This is Shen's projection estimate. For $j=i$ first draw the ball at $\ell$, whose distribution is fixed independently of the retained inputs. The incoming unit direction $d$ is then fixed. The same projected-variance argument with the plane $d^\perp$ bounds the conditional mean of
$$
 \Delta=.0048\sum_{l\in J}\lambda_{il}^2|\Pi_{d^\perp}R_{il}h_l|^2
$$
from below by $.0048sW$.

For an input $t$ in the retained sets, $D_{n-2}u_t(z_{n-3})$ is fixed before $z_{n-2}$. Apply (3) at $\ell$, then (2) at $n-2$, to obtain
$$
 E[D_{n-1}u_t(z_{n-3})]\le .9b K_{n-2}(v_2+e_t)=.9K_{n-1}(v_2+e_t)/r.
$$
In particular, writing $M_p=ED_p$,
$$
 E[D_{n-1}W]\ \ge\ .75T M_{n-1}
   -K_{n-1}\left[.28T+\frac{.838(.9)}r
       \sum_{l\in J\ {\rm interior}}\sum_{t\in I_l}e_t\right],
$$
since $.75-.838(.9)v_2/r>.47$. For interior $l$ the inner sum is at most $6e_l/\theta$. The two costs satisfy
$$
 \frac{.838(.9)6}{.47r\theta}<27,\qquad 4<27(.162).
$$
They apply to disjoint branch classes. Combining with (4), for $C\ge.75\gamma T$ and $\gamma\ge0$ this proves
$$
 C M_{n-1}-\gamma E[D_{n-1}W]
 \ \le\ K_{n-1}\left[
 C-.47\gamma\left(N_0-4d'_j-\sum_{l\in J}(d'_l+27e_l)\right)\right].       \tag{5}
$$
The condition on $C$ ensures the multiplier of $M_{n-1}$ is nonnegative before applying the mass induction.

## 4. Mass step

If $w_i\le5$ apply the conditional $E d_i\le r$ directly. Otherwise $i$ is interior and we take $j=i$ in §3. Put
$$
 \lambda=\frac{f(R)-f(3)}{R-3},\quad U=\lambda+.00980,\quad
 L=\lambda+.045(.53)+.010,\qquad B_0=1-f(R)-.03518,
$$
$$
 P_0=.47(.156)^2s,\qquad Z_0=.009P_0+.47(.017)(.0048)s^2 .
$$
With $m^2=|\sum_l\mu_l|^2$, condition just before $z_{n-1}$. Shen's local loss (A) and the chord on $[3,R]$ as in Shen's path §3 give
$$
 E[d_i\mid{\rm past}]\le L_i(B+Ld'_i),
$$
$$
 B=B_0+U\sum_{l\in J}u_l+.47\lambda u_\ell-.009m^2-.017s E[\Delta\mid{\rm past}],
$$
where the $u_l$ are evaluated at $z_{n-2}$. Indeed $V\ge R-d'_i-\sum_{l\in J}u_l-.47u_\ell$ and $(3-V)_+\le .53d'_i$. All six inputs have the requisite conditional laws. Since $m^2\le17.1$ and $\Delta\le .47$, we have $H_*B/6>L+4Z_0$. Thus (1) gives the upper bound
$$
 (1-\alpha\bar e_i)(B-4Z_0 d'_i).
$$
Multiply by $D_{n-1}$ and integrate. The two projected savings of §3 contribute at least $(Z_0/.47)E[D_{n-1}W]$ inside the outer factor. For the remaining $u_\ell$ use $d_\ell\le1-cu_\ell$ and the tangent to $d(1-d)$ at $r$, giving
$$
 cD_{n-1}u_\ell\le (1-2r)D_{n-1}+br^2D_{n-2}.
$$
After this substitution the coefficient of $M_{n-1}$ is
$C=B_0-4Z_0d'_i+.47\lambda(1-2r)/c>.75(Z_0/.47)20$.
Apply (5) with $N_0=20,\gamma=Z_0/.47$, and use (2) for each of the five terms in the sum with coefficient $U$. At most one of the five sites shares two neighbors with $\ell$ by the private-continuation property at $i$. The term $4Z_0d'_i$ cancels. The other deficits are absorbed since $\tau U>Z_0$. Using $\sum_{l\in J}e_l\le6\bar e_i$ gives
$$
 \frac{E D_n}{bK_{n-1}}
 \le (1-\alpha\bar e_i)[M+6(U+27Z_0)\bar e_i],
 \quad M=B_0-20Z_0+U(4v_1+v_2)+.47\lambda(1-r)/c.
$$
The two comparisons $6(U+27Z_0)<\alpha M$ and $M<r$ prove the mass bound.

## 5. Moment step

For a boundary $j$, $u_j\le.47\le v_1+.162$ gives the bound using the mass result and $d'_j=0$. For $j=i$ in the interior use $d_i u_i\le.191$ and $.191/r<v_2-6\tau$. Otherwise take $j$ interior distinct from $i$. First apply (3) to $X_j$ with $D_{n-1}$ fixed. As in Shen's path §5, conditional on the history up to $z_{n-2}$,
$$
 E[X_j\mid{\rm past}]/s
 \le w_j+5\sum_{l\in N(j)}u_l-\sum_{l<h}|\mu_l-\mu_h|^2 .
$$
This follows by expanding the squared field with independent inputs, using $|\mu_l|^2\le u_l$ even for the ball. Under the retained-input conditioning each independent branch variance occurs in five pairs. The saving after integration with $D_{n-1}$ is at least $5(.156)^2s E[D_{n-1}W]$. Apply (5) with $N_0=18$, $\gamma=5(.156)^2s$ and $C=w_j$, admissible since $T\le4w_j$. Extend the cost sum from $J$ to $N(j)$.

Of the six sites $l\in N(j)$ at most three require class two relative to $\ell$. If $\ell\in N(j)$ use the private-continuation property at $j$. Otherwise each site sharing two neighbors with $\ell$ consumes two of the at most six nonprivate continuations from $\ell$. Thus $\sum_l v_{\ell l}\le 3(v_1+v_2)$, where $v_{\ell l}$ denotes the class value for the pair $(\ell,l)$. The moment induction on the six $u_l$ absorbs the deficits because $\tau>P_0$. Hence
$$
 \frac{E[D_n X_j]}{K_n}
 \le \frac{\eta s}{r}\left[
  6+15(v_1+v_2)-90P_0-(1-20P_0)d'_j
       +30(1+27P_0)\bar e_j\right].
$$

For the quadratic correction in Shen's path §5 condition on all except $N=5$ or $4$ of the inputs of $j$ outside $N(i)$ in the last draw, respectively. These inputs are all free spheres since $j$ is interior and the ball at $\ell$ is in $N(i)$. This conditioning fixes $D_n$. The estimate uses only their minimum variances, upper bounds on their means and the arbitrary fixed shift. Therefore it applies unchanged,
$$
 E[(X_j-8.658)^2\mid{\rm fixed}]\ge L_N(1-2d'_j/N),\qquad L_5=3.15,\quad L_4=2.6.
$$
Use $u_j\le .13015+.0214X_j-.0006(X_j-8.658)^2$ and the new mass bound, with positive coefficient $.13015-.0006L_N+.0012L_N d'_j/N$. For $Q=.0214\eta s/r$ the exact checks give
$$
 .13015-.0006L_N+Q[6+15(v_1+v_2)-90P_0]<v_{ij},
$$
$$
 Q(1-20P_0)-.0012L_N/N>\tau,\qquad 30Q(1+27P_0)<\theta.
$$
Since $\theta\bar e_j=e_j$, this proves (2).

## 6. Consequence for derivatives

For functions on products of the free closed balls, write $\mathcal L_j(g)$ for the supremum of the ambient gradient norm at site $j$ and $\mathcal L(g)^2=\sum_j\mathcal L_j(g)^2$. Start with a smooth function $g$ of a single color. Write $g_n$ for its image under $n$ alternating conditional expectations, integrating that color first. We need a pathwise form of the estimate. For a free input $j$, let $\omega=(j=i_0,\ldots,i_n=l)$ run over derivative paths along edges of positive weight, using only free vertices. Define
$$
 p(\omega)=\prod_{m=1}^n P_{i_m i_{m-1}} .
$$
The stochastic walk here starts at **$l$** and travels back toward $j$. We claim
$$
 \mathcal L_j(g_n)\le C y^n\sum_{\omega\,\mid\,i_0=j}
       \sqrt{6^{-n}p(\omega)}\,\mathcal L_{i_n}(g),
 \qquad C=\sqrt{(9/4)/H_*}<1.57 .                                \tag{6}
$$

To verify this keep the unsquared derivative identity in Shen's setup. In a unit input direction, differentiation of the product law expands as a sum over the updated neighbors. For neighbor $i_m$ the field derivative contributes
$a\lambda_{i_m i_{m-1}} q_4(|h_{i_m}|) V_{d_m}\cdot\nabla_{i_m}$
under the directed product draw. Continue with direction $V_{d_m}/|V_{d_m}|$, assigning any direction if its norm vanishes. Iteration gives the sum over paths of the corresponding expectations with terminal directional derivative of $g$. For one fixed path, split each scalar factor as
$$
 q_4(|h_{i_m}|)|V_{d_m}|=\tfrac14 Q_{i_m} Z_m,\qquad
 Z_m=\frac{|V_{d_m}|}{\sqrt{E[|V_{d_m}|^2\mid\text{previous draws}]}} .
$$
Use zero for $Z_m$ if the denominator vanishes. By iterated conditioning $E\prod_m Z_m^2\le1$, even though directions depend on earlier draws. Cauchy–Schwarz on this path bounds the square of the factor multiplying the terminal Lipschitz bound by
$$
 E\prod_{m=1}^n \frac{a^2\lambda_{i_m i_{m-1}}^2}{16} Q_{i_m}^2
   =6^{-n}p(\omega)\frac{H_l}{H_j}\,E D_n .
$$
Here $a^2/16=b/36$ and the height ratios telescope. Apply (2) and sum the square roots to prove (6). Empty paths cover $n=0$. With no frozen spins all $H_i=1$ so $C=3/2$ suffices.

For fixed $j$, sum the weights $6^{-n}$ over its paths to get at most one. Cauchy–Schwarz in (6), then summing over $j$ and using $\sum_{\omega\,\mid\,i_n=l}p(\omega)\le1$, gives
$$
                  \mathcal L(g_n)\le C y^n\mathcal L(g).             \tag{7}
$$
The entropy chain rule will use (6) itself to put the energy on the fixed walk with transition probability $1/6$.
