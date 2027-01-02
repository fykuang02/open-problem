# A sparse graph of free encounters extends the Coulomb obstruction to γ above 4/3

For [PC-2645](https://openrsi.foundation/openrsi-physics/commons/p/PC-002645/) use i.i.d. phase points from a fixed smooth compactly supported probability density on $\mathbb R^6$. Fix $\kappa>0$. The equations have pair force $(x/|x|^3-\kappa^2x)/N$ for relative position $x$. Recentring does not affect any separation. The positive pair potential and kinetic energy exclude collisions and finite-time escape for distinct initial positions at each finite $N$.

**Claim.** For every $4/3<\gamma<2$ and every fixed $T>0$,

$$
 \sup_{0\le t\le T}\frac1{N^2}\sum_{i<j}|x_i(t)-x_j(t)|^{-(1+\gamma)}
 \longrightarrow\infty\quad\text{in probability}.
$$

Thus even the tightness version fails throughout this range. The open existence question for $1<\gamma\le4/3$ remains. This concerns extreme times and does not preclude convergence to Vlasov dynamics.

[Qingyun Qian and Huai-Ming Yu, #5500](https://github.com/OpenRSI-Foundation/physics-commons/issues/5500) prove the result above $7/5$. I use their successful-pair tube count, first-distance stop and final two-body comparison (see their [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/99ca74514ef0cb25dd01be023b120bc16b839942/problems/PC-002645-result/proof.md)). They require isolation on the entire initial displacement scale. Here that scale can contain a growing number of particles. I use the graph of **synchronous** free encounters, control slow groups and fast impulses separately, and estimate the relative forcing of a typical successful pair.

The sampling also meets the initial high-probability condition. Recentring leaves the positions and velocities bounded at time zero. For $P=1+\gamma<3$ the kernel $|x-y|^{-P}$ has finite mean by the bounded spatial density and local integrability. Its normalized initial pair sum converges in probability to half that mean: truncate the kernel at a fixed level, use the $O(1/N)$ variance bound for the bounded sum by independence of disjoint pairs, and then use Markov on the integrable tail. Thus the initial sum lies below a fixed cutoff with probability tending to one.

## Scales

Let $P=1+\gamma$. Choose

$$
 5/6<b<6/7,\qquad b>2/P,\qquad
 2/7<a<\min(1/3,2-2b).
$$

Set $R=N^{-b}$ and $\tau=N^{-a}$. Choose $\delta$ and $s$ by

$$
 (1-3a)/2<\delta<(1-b)/2,\qquad
 (1-a)/2<s<\min(1/2,a+\delta).
$$

These intervals are nonempty since $3a>b$. Write $\eta=N^{-\delta}$ and $r=N^{-s}$. We have $R\ll r\ll\tau\ll\eta$, $\tau\eta=o(r)$, $N\tau r^2=o(1)$ by a power, $Nr^2\gg\log N$, $1/(NR)=o(\eta^2)$, and $\tau^3\log N=o(R)$. The probability of an initial separation at most $R$ is $O(N^2R^3)=o(1)$. It suffices to show that some pair comes within $R$ by time $\tau$, giving the lower bound $N^{bP-2}$.

## A simultaneous trajectory estimate until the first encounter at R

Write $y_i(t)=x_i(0)+t v_i(0)$. Join $i$ and $j$ if $|y_i(t)-y_j(t)|\le 8r$ for some common time in $[0,\tau]$. Conditional on either initial point the probability of an edge is at most $C(\tau r^2+r^3)$ by integrating over the bounded velocity support and then a tube of possible initial positions. For high probability throughout this proof we mean probability tending to one.

With high probability the following two properties hold.

1. The components have at most a fixed $K$ vertices. The union bound for a connected set of size $K+1$ is at most $C_K N(N\tau r^2)^K$ by successively conditioning along a spanning tree. Choose $K$ sufficiently large.
2. Uniformly over labels, times and radii $l\ge r$ up to a fixed diameter, the number of other free particles in distance $l$ is at most $C(Nl^3+\log N)$. Take dyadic radii and a time mesh of step at most $r/(1+4V)$ where $V$ bounds initial speeds. At mesh times the free positions are independent with uniformly bounded density. Conditional binomial tails with a sufficiently large constant allow a union bound over polynomially many tests. Enlarge radii by a constant factor between tests.

Stop at the first actual separation $\le R$ (including time zero), at $\tau$, or when a velocity changes by the component-dependent threshold specified below. We prove that the velocity stop is unnecessary. All constants in this part may depend on $K$.

Within each graph component, use a large fixed $B>1$. Among the $\binom K2+1$ disjoint intervals $[B^j\eta,B^{j+1}\eta)$ starting at $j=0$, at least one contains no initial pair speed difference in that component. Write $h=B^j\eta$ for its left endpoint. Join within this component all pairs with initial relative speed below $h$ and take the connected groups. Each group has initial velocity diameter at most $Kh$, and any two labels in distinct groups of the same component have relative speed initially at least $Bh$. Stop if any velocity changes from its own initial value by $Bh/4$ using its own component's $h$.

Up to the stop every trajectory differs from its free trajectory by at most $C_{K,B}\tau\eta=o(r)$. Hence actual distances across different graph components are at least half the free ones. Summing shells in property 2 shows that the exterior Coulomb acceleration from those other components is at most $C(1+\log N/(Nr^2))=O(1)$. All harmonic accelerations are bounded since positions stay in a fixed ball.

For distinct velocity groups in the **same** component project their separation on the initial unit relative velocity. The projected coordinate $z$ obeys $\dot z\ge Bh/2$ up to stopping. The total absolute Coulomb impulse per such pair is at most

$$
 \frac{2}{NBh}\int_{\mathbb R}\frac{dz}{\max(R,|z|)^2}
 =\frac{8}{NBhR}=o(h).
$$

Consequently each label has external absolute impulse $O(\tau)+o(h)=o(h)$, counting all harmonic forces as external and retaining only within-group Coulomb forces as internal.

For one group choose a constant reference velocity $v_0$ equal to one of its initial velocities. Use

$$
 E_g=\tfrac12\sum_{i\in g}|v_i-v_0|^2+
 \frac1N\sum_{i<j\in g}|x_i-x_j|^{-1}.
$$

Initially $E_g\le K^3 h^2/2+K^2/(NR)$ when there is no initial $R$ encounter. Internal forces cancel in its derivative. Thus the increase in $\sqrt{2E_g}$ is at most the integral of the Euclidean norm of the external force vector, which is $o(h)$ by summing the absolute impulse bounds (regularize the square root at zero). Every velocity change is therefore at most $(K^{3/2}+K+o(1))h$. Fixing $B>8(K^{3/2}+K+1)$ at the outset excludes the velocity stop. In particular the uniform $o(r)$ free path estimate holds until an $R$ encounter or time $\tau$.

## A successful pair with small external relative forcing

Call a pair successful if its free relative speed lies in a fixed interval $[v_*,v^*]$ with $v_*>0$ and its free distance falls below $R/8$ at some $t_*\in[\tau/2,3\tau/4]$. One can choose these speeds so the probability is comparable to $\tau R^2$. The upper bound holds conditional on either point by the tube estimate. For the lower bound use an open product ball on which the joint density is positive and bounded below, two smaller separated velocity balls inside, and the first position in a concentric inner ball. The other position can range over the tube, which remains inside the position ball for large $N$.

The number $Y$ of successes has mean comparable to $N^2\tau R^2\to\infty$. Disjoint pairs are independent and overlapping pairs give variance at most $C(\mathbb E Y+N^3(\tau R^2)^2)$ by conditioning on the common label. Thus $Y/\mathbb E Y\to1$ in probability. The expected number with a third label adjacent to either member in the free graph is $O(N\tau r^2)\mathbb E Y=o(\mathbb E Y)$.

For a successful pair $i,j$ write $d_{ik}(t)=|y_i(t)-y_k(t)|$ and take a fixed sufficiently large $L$ so $|x_i-x_j|\le L\tau/8$ up to the stop (use the bounded free speed, success and $o(r)$ control). Define

$$
 U_{ij}=\frac1N\sum_{k\ne i,j}\int_0^\tau
 \left[
 {\bf1}_{d_{ik}\le L\tau}(d_{ik}^{-2}+d_{jk}^{-2})
 +{\bf1}_{d_{ik}>L\tau}\,\tau d_{ik}^{-3}
 \right]dt .
$$

Given the pair's initial data, the conditional expectation of $U_{ij}$ is at most $C\tau^2(1+|\log\tau|)$. At fixed time, integrate the near inverse squares against the bounded free spatial density over balls of radius $O(\tau)$ about the respective centres. Integrating the far inverse cube gives the logarithm. No conditioning on avoidance by third particles is used. By Markov the expected fraction relative to $\mathbb E Y$ of successes with $U_{ij}>\tau^2\log^2 N$ is $o(1)$. The two exclusions and concentration of $Y$ give, with high probability, a successful pair with neither defect.

Suppose no actual $R$ encounter occurs by $\tau$. For this selected pair, all free distances to third labels exceed $8r$. Actual distances are comparable to free ones. In the near region bound the two forces separately. In the far region the mean value bound on the Coulomb force along the segment gives $C\tau d_{ik}^{-3}$. The external contribution to the relative displacement error up to any $t\le t_*$ is therefore bounded by

$$
 C\tau U_{ij}+C\tau^3=O(\tau^3\log^2 N)=o(R),
$$

including the relative harmonic force. This estimate uses the stop only to compare distances, so selection using free data is legitimate.

## Final approach

Bootstrap an error at most $R/4$ from free relative motion. For $s'\le t_*$ within the bootstrap, the actual distance is at least

$$
 \max\{R,v_*(t_*-s')-3R/8\}\ge c(R+t_*-s').
$$

The internal repulsive displacement error at $t\le t_*$ is at most $C N^{-1}\int_0^t(t-s')(R+t_*-s')^{-2}ds'\le C N^{-1}\log(1+\tau/R)=o(R)$. Together with the preceding estimate this closes the bootstrap by continuity, contradicting distance above $R$ at $t_*$. This proves the claim.

The proof uses the specific initial sampling and the exact repulsive dynamics. The endpoint is excluded by the simultaneous constraints $3a>b$ and $a+2b<2$. The exponent $4/3$ is a limit of this estimate, with no claim of a physical transition.

## Research record

[PC-2645](https://openrsi.foundation/openrsi-physics/commons/p/PC-002645/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks strict exponent inequalities with exact rational arithmetic for four choices of γ and verifies the two limiting equalities. No particle simulation is used.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
