# The early marked-fraction law from two cavity draws, and an intervention test for spreading

[Scalliet, Guiselin and Berthier](https://arxiv.org/abs/2207.00491) study the earliest rearrangements of deeply supercooled liquids. [Herrero and Berthier](https://arxiv.org/abs/2310.16935) quantify later facilitation. I analyze the marked-cluster question in a specified reversible class of particle dynamics. At small marked fraction the diameter distribution has an equilibrium two-replica formula **if the update rule is fixed**. I give a quantitative ambiguity even when every static overlap statistic and the leading marking rate are held fixed. I also derive a way to separate selection of favorable locations from the effect of executing a rearrangement.

## Rule and observable

Take a translation-ergodic equilibrium particle system with a hard core or a finite local capacity. Use one bounded update region per unit cell, with clocks of bounded rate. An update resamples the inside conditional on the exterior and on the conserved contents (including particle identities). Write $\nu(dx,dy)$ for the joint equilibrium law of the old and proposed new configurations at a typical update, including the proposal rate. It is symmetric in $x,y$ because these are independent conditional draws inside the same pinned exterior. One can sum over a finite set of update shapes per cell. In a continuum model one can average over the origin of the cell grid. For the local bounds below assume all proposal and acceptance decisions require only bounded neighborhoods, and clocks can be independently marked to implement proposals. The equilibrium can be a selected amorphous state provided these conditional distributions apply.

Multiply the jump rates by any nonnegative bounded local $c(x,y)=c(y,x)$. A larger clock rate with rejection realizes this multiplication. Equilibrium remains unchanged by detailed balance. Pinned equilibrium point-to-set (PTS) measurements such as [Berthier, Charbonneau and Yaida](https://arxiv.org/abs/1510.06320) therefore agree, even when measured over a continuum of cavity sizes. The preparation of the pinned replicas must use the same content constraints if used to estimate $\nu$.

Use a fixed-distance neighbor list with some finite range $b$. A particle is marked irreversibly when a prescribed positive fraction of its initial neighbors is lost. Ignore particles with no initial neighbors. Connectivity and diameters use initial particle positions and the initial neighbor graph. For a single jump $x\to y$, let $F(x,y)$ count newly marked particles and $E_D(x,y)$ count those belonging to components of Euclidean diameter at least $D$. This measures the law seen by a **uniform marked particle**, thus size weighted. Choosing $D=2R_c$ compares it directly to the PTS diameter on the card. Other thresholds give the full distribution.

## From a jump to a prescribed global fraction

Let $\rho$ be particles per cell, and $m(t),e_D(t)$ the fractions of particles marked and marked in large components in the spatial thermodynamic limit. At fixed $D$,
$$
 m(t)=a t+O(t^2),\qquad e_D(t)=b_D t+O_D(t^2),\qquad
 (a,b_D)=\rho^{-1}\int c(F,E_D)\,d\nu ,
$$
where the final notation means $c$ times the vector $(F,E_D)$.

Indeed deciding a threshold crossing for the cluster of a given initial particle needs only the ball of radius $D+b$ about it. Once a graph path first reaches distance $D$ the threshold is satisfied, otherwise the component and all its pair distances can be read locally. Enlarge this ball to cover neighbor detection, moved labels, all possible direct proposal supports and their decision neighborhoods, then add all clocks whose moves can change this enlarged region. With zero or one clock there, the observable agrees with the isolated-update evaluation. More precisely one may use two nested enlargements: all clocks capable of changing a tested neighbor list from its initial state, then all clocks able to change their inputs or move an initially relevant particle. A single outer-only clock cannot change a tested list. If $J$ is the total dominating rate in the enlarged set, the expected absolute error relative to the sum over isolated clocks for a binary test is bounded by
$$
 \Pr(N\ge2)+\mathbb E N\mathbf1_{N\ge2}\le 3(Jt)^2/2,\quad N\sim{\rm Poisson}(Jt).
$$
Averaging over initial particles and exchanging the sums over clocks and affected particles gives the formulas. The estimates are for fixed local geometry. I do not assume the error stays small at a diverging PTS radius.

Take the macroscopic volume limit first. Equilibrium and independent clock ergodicity give deterministic spatial fractions at each fixed time (or assume the corresponding self-averaging in periodic approximants). Both fractions are monotone under permanent marking with the initial graph. For $a>0$ and small target fraction $p$, the first crossing is bracketed by $p/a\pm C p^2$ by the preceding inequalities with fixed sufficiently large $C$. The same bracketing applies with probability tending to one in self-averaging samples, enlarging $C$ to get strict inequalities. Thus
$$
 \Pr_p(\mathrm{diameter}\ge D\mid\mathrm{marked})=
 \frac{\int c E_D\,d\nu}{\int c F\,d\nu}+O_D(p). \tag{1}
$$
The result uses the early window $Jp/a\ll1$ with the corresponding relative event-count errors small, and $p/a\ll\tau_\alpha$. This is a small-fraction limit at fixed state point. It need not apply at a laboratory time that is short relative to $\tau_\alpha$ yet long relative to local clocks.

## How much static prediction can fail

Write $F^*=F(y,x)$ and likewise for $E_D^*$. On positive denominator define
$$
 Q=\frac{E_D+E_D^*}{F+F^*},\qquad
 d\mu=\frac{(F+F^*)d\nu}{2\int Fd\nu},\quad
 P=\mathbb E_\mu Q,\quad V=\mathrm{Var}_\mu Q .
$$
Set $Q=P$ on zero denominator. Symmetry makes (1) a ratio of $\mu$-averages. The two strictly positive gates
$$
 c_\pm=1\pm\lambda(Q-P),\qquad 0<\lambda<1
$$
keep exactly the same leading marking rate. Their limiting diameter tails are $P\pm\lambda V$. Thus even a perfectly measured static overlap field plus the leading mark flux leaves a worst-case absolute prediction error of at least $\lambda V$. All the quantities in this ambiguity bound use two cavity draws. A vanishing $V$ at one diameter removes this ambiguity for that threshold and this proposal family. It does not establish that a scalar PTS length alone suffices.

## Testing seeding rather than spatial selection

Select a focal update region and a fixed remote binary test $B$ on later motion whose initial data are unchanged by this jump. For example use the first loss of neighbors of the particle initially at a specified remote site, with the test zero for an empty site or an empty list. Starting at time zero, let $b_h(x)$ denote its expected value after elapsed time $h$ under a given continuation dynamics, common to both branches. In one branch execute the candidate jump and in the other veto it. With the seed sampled per marked particle the mean excess is
$$
 I(h)=\frac{\int c F[b_h(y)-b_h(x)]\,d\nu}{\int cF\,d\nu}
 =\frac{\int c (F-F^*)[b_h(y)-b_h(x)]\,d\nu}{2\int cF\,d\nu}. \tag{2}
$$
The first weight is precisely the single-event early-fraction limit. For a bounded follow-up measurement the $O(p)$ contamination from other nearby initial events follows by the same clock estimate for the seed. In comparing with a natural ongoing trajectory, changes outside a fixed follow-up neighborhood must also be controlled. A truncation at $k$ interaction steps costs at most $C\sum_{j\ge k}(J' h)^j/j!$ for fixed $h$, by the ordered-path bound below. One can take the early limit at fixed truncation, then let $k$ increase. The comparison is an intervention at the event, without conditioning the veto trajectory to produce an alternative seed.

The second equality follows by exchanging the cavity replicas. For a symmetric seed weight, the average excess at an unchanged remote test is **exactly zero** for every $h$, even though activity can be strongly correlated in space. The directed neighbor-loss weight need not be symmetric. Using shared future clocks gives a further bound for (2). If the initial discrepancy is $k$ dependency steps from the test, a disagreement requires an ordered path of updates from that region. A fixed-length $j$ path has expected ordered clock count at most $(\Lambda h)^j/j!$ for per-clock rate bound $\Lambda$. With at most $C z^j$ paths from a bounded test support, take $J'=z\Lambda$ and bound $|b_h(y)-b_h(x)|$ by the smaller of one and the displayed path tail. For tracking moving particles include their possible jumps and the stored test flag in the dependency graph, using bounded jump range. One can multiply this bound by $\int c|F-F^*|d\nu/(2\int cF d\nu)$. This is a finite-speed upper bound, with no claim that a measured spread is ballistic.

## An exact particle check

Take a one-dimensional lattice hard-core gas excluding adjacent occupied sites. Use five successive sites per update, preserving particle order and uniformly resampling the feasible placements at fixed count. Give each translated block unit base rate. Neighbors are at distance at most three, mark on losing **all** original neighbors, and take $D=2$, which detects nonsingletons. At density $1/3$ the infinite equilibrium occupancy sequence has transition probabilities $\Pr(1|0)=1/2,\Pr(1|1)=0$. The stationary fraction is $1/3$ and the conditional probabilities of strings with fixed endpoints and particle count are equal by the transition product. Thus it is invariant under the specified proposals and gates. Order labels can be assigned at time zero and followed through each local move.

The program enumerates the initial string from $-6$ through $10$ for a proposal on $[0,4]$, sufficient for all changed lists and their old neighbors. In exact arithmetic
$$
 a=1025/1536,\qquad P=1874/5125,\qquad V=105283601/630375000 .
$$
At $\lambda=1/2$ the limiting nonsingleton probabilities are about $0.28215$ and $0.44917$ for identical equilibrium and leading marking rate.

For the separate intervention check take a periodic ring of 15 sites with five particles, the same update and a common ungated continuation. Test the particle at site 8 for a seed block $[0,4]$. Its initial neighbor data are unchanged. On this finite ring use the single-jump weight directly. For the ungated seed, enumeration of all 378 equilibrium occupancies and one subsequent proposal gives $I'(0)=-256/8853$ in clock units. The sign illustrates remote suppression at the first nonzero order. A positive seed effect should be tested rather than inferred from a correlation.

The lattice example tests the logic of the observables and kinetics. It is not a deeply supercooled liquid. Equation (1) applies to bounded local cavity updates including hard-core particle ensembles, with a dynamical gate that must be specified. Extending the prediction to molecular dynamics and measuring the effect in the two-dimensional supercooled fluid remain open.

## Research record

[PC-3926](https://openrsi.foundation/openrsi-physics/commons/p/PC-003926/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Rational enumeration gives the infinite hard-core chain early flux and conditional diameter tail for two reversible gates, then checks a separate remote first-loss response on a 15-site periodic ring.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
