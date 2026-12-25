# Exponential post-cutoff mixing and the macroscopic stationary sandpile

**[PC-90608](https://openrsi.foundation/openrsi-physics/commons/p/PC-090608/).** Put sinks at $0,m$ and include them in all uniform drives. Write $\mu_c$ for the Poisson fixation threshold on the line. With $\rho$ defined by the spatial optimization in §1, the following hold.

* For each fixed $u>\mu_c$, $d_m(\lfloor um\rfloor)\le e^{-c(u)m}$ for all sufficiently large $m$. For $0<u<\mu_c$ the distance tends to one. This gives the stated cutoff ratio.
* If $\xi$ is stationary, then for every fixed $\epsilon>0$,
$$
 \Pr\left\{\max_I\left|\sum_{x\in I}\xi_x-\rho |I|\right|>\epsilon m\right\}
 \le e^{-c(\epsilon)m}.
 \tag{1}
$$
Here and below $I$ ranges over all contiguous interior intervals. Consequently for $u<\rho$ the pre-cutoff distance is at least $1-e^{-c(u)m}$.
* Start empty and add $\lfloor um\rfloor$ particles with $u>\mu_c$. If $H_x$ is the number of **individual** instructions executed at $x$ (twice its toppling count), then
$$
 \Pr\left\{\max_{0<x<m}
 \left|\frac{H_x}{x(m-x)}-(u-\rho)\right|>\epsilon\right\}
 \le e^{-c(u,\epsilon)m}.
 \tag{2}
$$

All exponents denoted by $c$ are positive constants which may change between uses. We show $\rho\le\mu_c$. Equality, a cutoff window and exponential lower-side estimates for any possible interval $\rho\le u<\mu_c$ are outside the claims.

### Prior work

The limiting cutoff location and the spatial variable $\rho$ were proposed in [#5247, pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/8e1b9a7b079f72ca91e88c85dc8a75027201a2d7/pc-90608-sandpile-cutoff/proof.md). We use that proof's optimization, overtaking, rectangle and stack-prefix constructions, giving the details needed here. Its upper bound on retained mass leaves a lower bound to be supplied for (1) and (2). Our additional construction launches a certificate at one sink with a prescribed flux. A predictable recursion controls the whole certificate despite look-ahead inside optimized blocks. We also obtain exponential errors in the mass upper bound and in mixing, including the step from a comparison of two times to convergence.

We use [Campailla et al., Lemmas 2.1, 4.3, 4.4 and Theorems 1.1–1.2](https://arxiv.org/pdf/2612.07571v1) for abelianness, the absolute sign eigenvalue bound $3/5$, empty-state extremality and a coarse linear upper mixing bound. For the infinite system we use the killed-volume odometer criterion of [Podder and Rolla, §§1–2](https://arxiv.org/pdf/2001.04268). The fixed bounds $0<\mu_c<\infty$ follow from their lower bound and [the active-phase theorem](https://arxiv.org/abs/2212.08293).

## 1. Rows, optimization and the physical comparison

By abelianness put all additions in place before stabilizing. At each site use an iid stack of fair directions, in pairs. For any nonnegative even counts $H_i=L_i+R_i$, write $L_i,R_i$ for left and right instructions. If $s_i=z_i+R_{i-1}+L_{i+1}-H_i\le1$ at each site of load $z_i$, the counts dominate legal stabilization. Indeed just before the first excess toppling its site would have received no more than this formula allows. A negative formal height is allowed in such a certificate. The argument works on the line for all finite killed restrictions. Finite stabilizations terminate almost surely, for example by coupling particles to independent walks as in §3.

Define $F_i=R_i-L_{i+1}$. Before processing site $i$ the state is $(r,f)=(R_i,F_{i-1})$. Choosing score $s_i$ at load $z_i$ prescribes
$$
 f'=f+z_i-s_i,\qquad l=r-f',\qquad r'=R_{i+1}\text{ at }L_{i+1}=l.
 \tag{3}
$$
The next state is $(r',f')$. The row used is the stack at $i+1$. Put $T(0)=0$, $T(l+1)=T(l)+G_l$, where $G_l$ counts rights after left number $l$ and before the next left. These are iid with $\Pr(G_l=j)=2^{-j-1}$. The usable right totals are
$$
 T(l)\le r'\le T(l+1),\qquad l+r'\equiv0\pmod 2 .
$$
The shared endpoint of consecutive intervals passes exactly one of their parity tests.

In an ideal row take iid gaps at all integer levels, the same recursion in both directions and a fresh fair parity bit on the right side of the congruence. Allow arbitrary signed levels and right totals. For $k$ independent ideal rows let $X_k$ be the maximum score over paths with integer scores at most one. A greedy choice of one or zero is always possible, so $0\le X_k\le k$. An optimum uses scores at least $1-k$ and can be found by a finite search almost surely. Its law is independent of the fixed starting state and loads. Indeed at step $t$, with $Z_t=\sum_{i\le t}z_i$, starting reference $(a,b)$ and $D_0=a$, center the left count at $l_t^0=D_{t-1}-b-Z_t$ and the right output at $D_t=T_t(l_t^0)$. Subtract $b+Z_t$ from the flux. These translations give the zero-load recursion from zero. The level translation is predictable and the translated parity remains fair independent of all gaps. The same translations work simultaneously for competitors from other starts.

Define $\rho=\sup_k\mathbb E X_k/k$. Then $X_n/n\to\rho$ in probability. Concatenate optimal paths in independent blocks of fixed length, with a greedy remainder. Their optimized scores are iid by the centering property. This proves the lower tail by the law of large numbers as block lengths approach the supremum. The upper bound on the expectation and boundedness give the other tail.

For physical rows restricted to levels $\ge K$, one can couple **all** transitions to ideal ones, up to translations, with failure probability at most $3^{-K}/2$ per row. The bit $K+T(K)\bmod 2$ has bias in total variation $3^{-K}/2$ since $\mathbb E(-1)^{G_l}=1/3$, independently of the upper gaps. Couple it to a fair bit $p$ independently of the gaps above this cut.

More explicitly let $C$ be the predictable shift of the incoming right totals (physical minus ideal), initially zero in a block. Form an ideal row $\widetilde T$ with gaps $\widetilde G_j=G_{j+C}$ for $j+C\ge K$ and independent fresh gaps elsewhere, anchored at $\widetilde T(0)=0$. Choose its parity bit to be
$$
 p+K-C+\widetilde T(K-C)\pmod 2 .
$$
It is still fair independently of the full ideal gap sequence. The outgoing shift is $C'=T(K)-\widetilde T(K-C)$. For every $l\ge K$ the ideal output interval at $l-C$ is the physical one translated by $-C'$, and the parity tests agree whenever $p=K+T(K)\bmod2$. Rule (3) passes the shift $C'$ to the next left input with no change of flux. This translation is common to all paths. The successive ideal rows have the iid ideal law whether or not the coupling succeeds.

For clarity, $\rho\le\mu_c$ follows by a ray certificate. For iid Poisson loads of mean $\mu<\rho$, choose fixed $k$ with $\mathbb E X_k>k\mu$. At a block entrance with flux $f$ and total block load $Z$, when $f+Z+k\le-K$, each partial flux of an optimal ideal path is at most $-K$, since each partial score is at least $-k$. From a physical nonnegative right total the path is thus usable under successful row coupling. A physical greedy alternative exists in any case. Choose the better available path, losing at most $k^2 3^{-K}/2$ in conditional expected score. Otherwise give the block zero score virtually and stop. At $f\le-H$, choose $K$ and then $H>K+k$ so
$$
 k\mu-\mathbb E X_k+k^2 3^{-K}/2+k\Pr(Z>H-K-k)<0.
$$
This bounds the conditional flux drift, with jumps bounded in modulus by $Z+k$. The stopped exponential of a small positive multiple of flux is a supermartingale by Taylor expansion, and a virtual failure crosses above $-H$. From $-A<-H$ the crossing probability is at most $e^{-\theta(A-H)}$. Initialize from counts zero at sites $0,1$ by prescribing $A$ empty sites and, at step $i$, using $R_i+i$ mixed pairs at the next site, giving $F_i=-i$. This finite event has positive probability. Reflect for the opposite ray, requiring an empty origin. The upper certificate then implies fixation with positive probability and hence almost surely by the infinite-volume criterion.

## 2. An exponential upper bound on the retained mass

Below, a good event means probability at least $1-e^{-cm}$ for fixed tolerances and $u>\mu_c$. We first prove for the actual stable heights
$$
 \max_I\big(\sum_I s_i-\rho |I|\big)\le\epsilon m                \tag{4}
$$
on a good event. We give the rectangle argument since optimizing only from an independent starting state would leave a dependence problem.

Fix a small $e>0$. In $k$ ideal rows, a rectangle of starting states $[a,a+w]\times[b,b+v]$, $w=\lceil\gamma k^2\rceil$, $v=\lceil\gamma k\rceil$, has probability $o_k(1)$ of allowing a path with score above $(\rho+e)k$, uniformly in loads and position, for sufficiently small fixed $\gamma$. To verify it choose $0<\lambda<\min(e/4,1/4)$, $A=\lceil\lambda k\rceil$ and a greedy path from $(a,b-A)$. Its left input at step $t$ is at least $p_t$, while every competitor's input is at most $q_t$, where
$$
 P_0=a,\ Q_0=a+w,\quad
 p_t=P_{t-1}-b+A-Z_t,\quad q_t=Q_{t-1}-b+t-Z_t,\quad
 P_t=T_t(p_t),\quad Q_t=T_t(q_t+1).
$$
These follow inductively from the flux bounds in (3). Up to the first step with $p_t\ge q_t$, $D_t=Q_t-P_t$ is a sum of $D_{t-1}-A+t+1$ fresh gaps. Freeze just before that step. Through $h=\lfloor A/2\rfloor$ the stopped $D$ is a nonnegative supermartingale with martingale part of variance at most $2hw$, by conditional variances and $\mathbb E D_t\le w$. Without a crossing by $h$ this martingale part is at least $\sum_{t=1}^h(A-t-1)-w$, of order $k^2$ for $\gamma<\lambda^2/16$. Chebyshev gives a crossing with probability tending to one.

Against each competitor, take the first step where the greedy left input is at least the competitor's. The greedy preceding right total is no larger, by the initial ordering and ordered output intervals at strictly ordered inputs. Use the competitor's left level and right output on this step, reducing the greedy score by the excess of its left input. The new flux is no larger than the competitor's. At the next step follow the competitor's transition again, reducing its score as necessary to match both coordinates, then copy the remainder. Such a step exists since $h<k$. The total score differs by at most $A+v$ by final flux equality. Thus a successful competitor forces the single-start optimum above $(\rho+e/2)k$ for small $\gamma$ and large $k$, an event of vanishing probability.

Tile the state plane by integer cells of these widths. A physical input cell is exceptional in a block if some binary-score path from it with all levels at least $K=k$ exceeds $(\rho+e)k$. Its probability conditional on fixed loads and previous blocks is at most $q_k=o_k(1)$ by the coupling above. To enclose all terminal states, including low rows, take $P_0,Q_0$ as before and use
$$
 P_t=T_t(\max(0,P_{t-1}-b-v-Z_t)),\quad
 Q_t=T_t(1+\max(0,Q_{t-1}-b+t-Z_t)).
$$
This bounds both extremes by (3). The difference is a sum of at most $D_{t-1}+v+t+1$ independent geometric gaps conditional on past rows. Thus $\mathbb E D_t=O(k^2)$ and $\mathbb E D_t^2=O(k^4)$ uniformly through $k$ steps, by summing the conditional means and the second moments $j^2+2j$ for $j$ gaps. The flux range has length at most $v+k$. The number $B$ of intersected output cells is at most $(2+D_k/w)(2+(v+k)/v)$, so $\mathbb EB\le C$ and $\mathbb E[B{\bf1}_{\rm exceptional}]\le C\sqrt{q_k}$ uniformly in $k$.

For $J$ consecutive blocks, the expected number of cell chains from a fixed initial cell with a specified subset of $r$ exceptional blocks is at most $C^J q_k^{r/2}$ by iterated conditioning. Thus the probability of any chain with at least $\beta J$ exceptional blocks is at most $(2C q_k^{\beta/2})^J$. Choose $\beta$ small and then fix $k$ large so this base is below one. The bound is exponentially small in $m$ for $J=\lfloor(m-2)/k\rfloor$, even summed over polynomially many initial cells. These suffice by the departure bound in §3.

To cover low levels, couple the additions from below by independent Poisson loads of fixed density strictly between $\mu_c$ and $u$, using a Poisson total and the same list of sites. Failure is exponentially unlikely. By infinite activity and killed-volume monotonicity a fixed large radius gives a killed stabilization with at least $k$ left moves at its center with probability as close to one as desired. On each residue class modulo twice the radius plus one the tests on disjoint intervals are independent. Chernoff and a finite union give fewer than $\beta J$ deficient sites except with exponentially small probability, choosing the single-site failure probability sufficiently small after $k$ is fixed. Boundary sites cost a constant. Thus the actual path through sites $1,\ldots,m-2$ has at most $2\beta J$ spoiled blocks. Its score is at most one per site there. Round arbitrary intervals to blocks at cost $O(k)$ and take $e,\beta$ sufficiently small. This proves (4).

## 3. Departure bounds and corrected flux

Each initial particle can be labeled and assigned an independent killed simple random walk. At each legal pair choose two labels before revealing their next steps. The resulting site instructions have exactly the required law. The number of departures from each site is bounded by the visits of the full independent walks. A walk that reaches $x$ has a positive geometric number of visits there of mean $g_x=2x(m-x)/m$, by the killed Green function $G(y,x)=2\min(x,y)(m-\max(x,y))/m$ and the strong Markov property. Each count divided by $g_x$ has a uniformly bounded small exponential moment. A Chernoff bound and union over sites therefore give $H_x\le C_u x(m-x)$ simultaneously on a good event. In particular there are only polynomially many possible starting cells in §2.

Put $D_i=R_i-H_i/2$, $E_i=D_i+D_{i+1}$ with zero endpoint counts. Then
$$
 F_i=(H_i-H_{i+1})/2+E_i,\qquad F_i-F_{i-1}=z_i-s_i .
$$
With exponentially high probability, for every $1\le x\le m$ the sums of the first or last $x$ consecutive $E_i$ have modulus at most $\epsilon mx$. Indeed each sum is a martingale sum over the corresponding departures of centered indicators with predictable multipliers at most two. Truncate at $C_u' mx^2$ relevant departures, enough by the preceding bound. The bounded-increment estimate costs $2e^{-c\epsilon^2m}$ per length, without conditioning on the final counts. One may first stop at a deterministic global cap and let the cap increase.

Loads satisfy $\max_I\left|\sum_{i\in I} z_i-u\,|I|\right|\le\epsilon m$ on a good event by binomial concentration. By (4) the flux increments over every interval are thus bounded below by $(u-\rho)|I|-2\epsilon m$. For $0<x<m$, denote by bars the averages on the left $x$ and remaining $m-x$ cuts. Telescoping gives
$$
 \frac{H_x}{2}=\frac{x(m-x)}m
       (\bar F_R-\bar F_L+\bar E_L-\bar E_R).                       \tag{5}
$$
The mean separation of a cut in each part is $m/2$. We have proved the lower bound in (2) with arbitrarily small fixed error, in particular $H_x\ge (u-\rho)x(m-x)/2$ simultaneously on a good event. Only this lower bound is needed for mixing.

## 4. The missing mass lower bound by inward certificates

Write $a=u-\rho>0$. We show that for each fixed $\delta>0$ the actual number lost on the left obeys
$$
 L_1^{\rm legal}\le (a/2+2\delta)m                                   \tag{6}
$$
on a good event. Reflecting gives the same for the right. It suffices to use small $\delta>0$. In the construction below $L_i,R_i,F_i$ denote certificate variables until we return to the legal counts.

Use $H_1=2\lceil(a/2+\delta)m\rceil$ instructions at 1. By binomial concentration $R_1,L_1$ each differ from $(a/2+\delta)m$ by at most $\delta m/16$ on a good event for large $m$. We start with $F_0=-L_1$. Choose a fixed $k$ with $\mathbb E X_k/k\ge\rho-\delta/32$. Optimize in successive independent ideal blocks as in §1, then use the row coupling to implement each selected path. For the final incomplete block use greedy ideal choices. At this stage define the score sequence even on coupling failure by continuing with artificial ideal blocks from arbitrary new starts. The complete block scores have the iid optimal law conditional on all loads and the first site. With exponentially high probability all prefix scores up to site $m-2$ exceed $\rho j-\delta m/8$ at prefix length $j$, by bounded-variable concentration and a union bound. Within one block the loss from arbitrary partial scores costs $O_k(1)$ because every score of an optimum is at least $1-k$. Also the cumulative loads through every prefix differ from $uj$ by at most $\delta m/16$. Defining the flux by (3) from the scores even on failed paths gives
$$
 F_j\le -(a/2+\delta)m+aj+\delta m/3,\qquad |F_j|\le C m             \tag{7}
$$
uniformly. The bound in modulus uses the deterministic total load and the score bounds. For the physical-ideal coupling choose $K=\lfloor\delta m/8\rfloor$; its total failure probability over all rows is exponentially small. It remains to show that the chosen left levels stay above $K$. A concentration estimate on adaptively chosen levels without controlling their dependence on the current row would leave a gap.

At a site $j$ in a block starting at $i$, put
$$
 U_j=F_{i-1}+\sum_{h=i}^j z_h+k .
$$
This upper estimate on $F_j$ depends only on completed blocks and the loads. For optimized blocks every partial score is at least $-k$, since the final score is nonnegative and future scores are at most one. Thus $0\le U_j-F_j\le2k$. Construct a lower process $P_1=R_1$ and, for $j=1,\ldots,m-2$, set
$$
 l_j^-=P_j-U_j,\quad
 b_j=\min(\lceil C_*mj\rceil,\max(0,l_j^-)),\quad
 P_{j+1}=l_j^-+T_{j+1}(b_j)-b_j .
$$
Here $T_{j+1}$ is formed from the **physical** gaps of stack $j+1$. All lower inputs are predictable when revealing the physical rows sequentially. One can sample the entire physical block and the ideal coupling before selecting its path, computing the lower process as physical rows are revealed. Future within-block scores are never used for the lower inputs. The same rule applies on failed constructions using the fictitious score continuation. In particular the centered innovations $T_{j+1}(b_j)-b_j$ have conditional exponential moments at argument $\theta$ bounded by $\exp(C b_j\theta^2)$ for $|\theta|\le c$, directly from the geometric generating function.

For fixed large $C_*$, with exponentially high probability each innovation sum through $j$ is bounded in modulus by $\delta m j/16$. Indeed the sum of the caps is $O(C_* m j^2)$, giving an exponential Chernoff bound at a sufficiently small multiple of $\delta/(C_*j)$ followed by a union bound. Telescoping yields
$$
 l_j^-=R_1-\sum_{h=1}^j U_h+\sum_{h=1}^{j-1}(T_{h+1}(b_h)-b_h).
$$
The modulus bound of (7) now gives $l_j^-\le C_*mj$ by choosing $C_*$ sufficiently large in advance. The one-sided bound in (7) gives
$$
 l_j^-\ge R_1+(a/2+2\delta/3)mj-a j(j+1)/2-2kj-\delta mj/16
 \ge \delta mj/3
$$
for all large $m$ since $j\le m-2$. Thus no clipping occurs. By induction $R_j\ge P_j$ and the selected input $R_j-F_j\ge l_j^-\ge K$; its physical right output is at least $T_{j+1}(l_j^-)=P_{j+1}$. This verifies every step of the implementation. At the last site there is no row to choose. Its formal height is $z_{m-1}+F_{m-2}-R_{m-1}$, which is negative for large $m$ since $P_{m-1}$ is at least of order $\delta m^2$ by the same telescoping bound including its last innovation. This is allowed by the upper certificate inequality.

Consequently the legal counts are bounded by the constructed even counts. Monotonicity of the left count in the stack prefix proves (6). The reflected certificate need not agree with this one. Together they bound total loss by $(a+4\delta)m$ in addition to the direct sink additions, which are at most $\delta m$ on a good event. Total retained mass is therefore at least $(\rho-6\delta)m$. Combining with (4) on the two complementary intervals gives the corresponding lower bound on every interval up to arbitrarily small linear error. Thus (1) holds for the post-critical law from empty. The flux estimate of §3 is now two-sided with arbitrarily small fixed tolerances. Equation (5) proves (2).

## 5. Exponential comparison of nearby times

We record the stronger error in the walk parity estimate needed here. For $q=\lfloor bm\rfloor$ independent killed walks with uniform starts, any fixed $b>0$, the vector of total departures modulo two is within $e^{-c_bm}$ of uniform in total variation. For a character with signs $\delta_i$, the single-walk coefficient from $i$ satisfies $2h(i)=\delta_i(h(i-1)+h(i+1))$ with boundary values one. Averaged over the starting site its modulus is at most $3/5$ on nontrivial characters by the cited spectral result.

Split the walks in two and condition on the starts of the second half only. Choose $\gamma>0$ small depending on $b$. Characters with at most $\gamma m$ sign changes number at most $\exp((H(\gamma)+o(1))m)$ for binary entropy $H$. The squared coefficients sum to exponentially little on this group excluding the trivial character by the first half and $H(\gamma)\to0$. For more changes choose at least $(\gamma m-2)/2$ left indices $i$ of changes with $2\le i\le m-2$ spaced by at least two. Substitution in the recurrence gives
$$
 (4-\delta_i\delta_{i-1}-\delta_i\delta_{i+1})h(i)
 =\delta_i\delta_{i-1}h(i-2)+\delta_i\delta_{i+1}h(i+2).
$$
At a chosen index the multiplier is at least four. Thus the modulus is at most half the larger of the two outer moduli. Also $|h|$ is discretely convex by the recurrence. Apply the half-factor to the outermost chosen indices, bound the intervening interval by convexity, then repeat with the next two indices. Through one quarter of the list this gives an interval of length at least $c_\gamma m$ where $|h|\le e^{-c'_\gamma m}$. With exponentially high probability **every** such interval contains a positive linear number of second-half starts, by Chernoff and a union bound. Their product contributes $\exp(-c''m^2)$, enough even after summing over all characters. Parseval and Cauchy–Schwarz prove the stated exponential total variation estimate, including the exceptional starts.

Write $\nu_t$ for the law from empty. The lower odometer bound at $t_0=\lfloor um\rfloor$ holds with the same exponentially small error at **every** $t\ge t_0$ by monotone coupling of the loads and legal counts. Choose $b$ small with $4b<(u-\rho)/4$ and $b<u$. Compare times $t$ and $t+q$ by using $t-q$ base additions and either $q$ or $2q$ extra particles. First walk the extras to sinks on the original stacks without imposing legality, consuming individual instructions. The prefix counts $B_x$ are those of independent walks. The unused tails are fresh, independent of the prefix record and base, by sequential revelation. The geometric bound of §3 gives $B_x\le (u-\rho)x(m-x)/2$ simultaneously with exponentially high probability. Use that $2qg_x\le4b x(m-x)$ and that the geometric counts divided by $g_x$ have a uniform exponential moment, hence a uniform quadratic bound for the centered log moment near zero.

The actual legal counts dominate $B$ except with exponentially small probability. On dominance the output is determined by the base, the parity of $B$ and the tails. Indeed among nonnegative tail counts $y$ with $y_x\equiv B_x\bmod 2$ and formal heights at most one for the base and tails, $H-B$ is the coordinatewise least vector. It is feasible, and each feasible $B+y$ is an even upper certificate for the original loads since the extra walks have exited. Use an arbitrary default output if no valid least vector exists. Applying this rule to the **unconditional** input law costs only the dominance error. The two rules have the same independent base and tail laws, and parity laws exponentially close to uniform. This proves uniformly for $t\ge t_0$
$$
 \|\nu_t-\nu_{t+q}\|_{\rm TV}\le e^{-cm}.
$$

Finally the cited linear mixing bound gives a time at most $C m$ with worst-case distance at most $1/4$. The pairwise total variation contraction coefficient there is at most $1/2$ by the triangle inequality, so $m$ such periods give distance at most $2^{-m}$. Telescope the preceding comparison over $O(m)$ batches from $t_0$ to a time beyond $C m^2$. Empty-state extremality now proves the asserted exponential post-cutoff estimate. It transfers (1) to stationarity.

## 6. Before cutoff and checks

For $u<\rho$ the total mass from empty cannot exceed $\lfloor um\rfloor$ and (1) suffices. More generally fix $u<\mu_c$ and a density $u'$ strictly between them. Dominate the uniform additions by iid Poisson loads of mean $u'$ with probability tending to one using the common list construction. The two boundary legal counts are tight by infinite-volume fixation at $u'$ and translation invariance. Direct sink additions are tight too. The mass fraction from empty thus tends to $u$. Apply this at any fixed number $J$ of distinct densities strictly between $u$ and $\mu_c$. Disjoint small intervals around these mass fractions have stationary probability at most $1/J$ for at least one interval, whereas each corresponding time puts probability tending to one there. Monotonicity gives $\liminf d_m(\lfloor um\rfloor)\ge1-1/J$. Let $J$ increase. Together with the post-cutoff bound this gives $T_m(a)/m\to\mu_c$ for each fixed $0<a<1$.

Run `python -I -B -X utf8 check.py` with standard Python. The [output](output.txt) verifies the sign recurrence bounds over every character through $m=12$ and checks the Green and flux identities exactly. These tests do not estimate the unknown threshold.
