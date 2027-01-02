# A volume-exponential relaxation bound for a continuum fluid with singular repulsion

For a reversible soft-particle model I derive a necessary growth rate of a static cavity length for a Vogel–Fulcher–Tammann (VFT) divergence. The argument allows arbitrarily close particles and uses no input on rates in frozen cavities. It is restricted to local overdamped relaxation, not a conclusion about any particular molecular sample.

For context see the [structural relaxation review](https://www.mdpi.com/1099-4300/24/8/1101), the [local excitation review](https://arxiv.org/abs/2603.05209) and the spin-system bounds of [Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018). My earlier [PC-7353 study, #19316](https://github.com/fykuang02/open-problem/tree/28476f50b25c300a538b71dd9af07534771a0345/problems/PC-7353) needs a local spectral input for tagged motion of hard spheres. Here the common intermediate configurations and one-particle detours supply an exponential estimate for a different class of liquids.

## Assumptions and conclusion

Use grand-canonical Gibbs equilibrium on a three-dimensional periodic box, with activity bounded above by $z_*$, inverse temperature in a compact positive interval, and any fixed mixture of marks, with a probability law for a mark. Dynamics conserves particle number and marks, so this is a stationary mixture. Pair interactions are nonnegative, zero beyond $r_0$, finite for $r>0$, and satisfy uniformly in marks
$$
 w(r)\le C r^{-p},\qquad w(r)\ge c r^{-p}\ \text{for }r<r_1,\qquad p>3.
$$
Assume a reversible continuous-time diffusion whose Dirichlet form dominates $D_0\mathbb E\sum_i|\nabla_i g|^2$ for fixed $D_0>0$, with smooth functions a form core. This includes the usual overdamped gradient form defined by closure. Use a bounded centered local structural observable $f$ (e.g. a smoothed cell occupancy after centering), variance one, $\|f\|_\infty\le B$ uniformly.

For a cube of side $R$ containing its support, let $\mathcal G$ fix all exterior coordinates, the particle number and the marks of all particles, including the inside list. Put
$$
 \psi_R=\|\mathbb E[f\mid\mathcal G]\|_2^2,\qquad C(t)=\langle f,P_t f\rangle.
$$
The former is the two-copy plateau with the usual number and composition conservation. Fix $0<\delta<h<1$. For all sufficiently large $R$ and box edges larger than $2(R+2r_0)$,
$$
 \psi_R\le h-\delta\quad\Longrightarrow\quad
 \inf\{t:C(t)\le h\}\le \exp(C_\delta R^3). \tag{1}
$$
All bounds are uniform in the ambient size and temperature in the stated ranges. They pass to any thermodynamic limit in which the fixed-$R$ plateaus and fixed-time correlations converge, allowing half the margin. In this regime $\log\tau_h\gtrsim (T-T_0)^{-1}$ near $T_0>0$ requires the first admissible $R$ (above the fixed minimum size) to grow at least as $(T-T_0)^{-1/3}$, counting absent crossings as infinite.

## Typical endpoints

Write $V=R^3$. Enlarge the cube by $r_0$ on every side. Call an endpoint good if the enlarged cube contains at most $K V$ particles and their mutual potential energy is at most $K V$. The unconditional probability of a bad endpoint can be made smaller than any fixed $\eta>0$ with $K$ independent of $V$. Indeed factorial densities of orders one and two are bounded by $z_*$ and $z_*^2 e^{-\beta w(r)}$ relative to space and mark products. This follows by inserting the specified particles in the grand sum and dropping their other nonnegative interactions. Integrate, using boundedness of $w e^{-\beta w}$ and finite range, then use Markov. Thus on a good endpoint all these particles are mutually separated by
$$
 D=\min(r_1/2,(c/(2KV))^{1/p},a/2)
$$
where $a$ is a fixed small length chosen below. This includes **exterior-exterior** pairs in the buffer.

Condition on $\mathcal G$ and retain particle labels, or assign labels uniformly within each identical-mark class independently of positions. Write $\lambda$ for uniform probability on the cube. The conditional Gibbs density with respect to $\lambda^n$ is $e^{-\beta U}/Z$ where $U$ includes interior pairs and crosses to the exterior. Only exteriors admitting good endpoints are needed. On them $e^{-C_K V}\le Z\le1$. To see the lower bound, place particles sequentially away from the wall by at least $a$ and at distance at least $a$ from all previous placements. Each step retains half the volume or more for large $R$ and small $a$, even when also avoiding two entire prescribed endpoint lists. Indeed $3KV$ balls of radius $a$ exclude at most $4\pi KVa^3$. The total energy of the separated placements is $O_K(V)$: for each particle only a bounded number of other placements lie in range, and the same bound holds for each exterior particle with respect to placements, with wall clearance $a$. This proves the estimate.

## Conditional variance by motion through separated configurations

For good endpoints $x,y$ draw a common intermediate list $z$ by the sequential rule, avoiding both endpoint lists. Its conditional density is at most $2^n$ against $\lambda^n$. Replace $x$ by $z$ one coordinate at a time, and likewise $y$ by $z$. For each move the fixed particles in the enlarged cube are mutually separated by $D$, and have energy $O_K(V)$: the retained original subset contributes at most $KV$, and all interactions with parked centers cost $O_K(V)$ by packing. Both candidate positions of the moving coordinate are at distance at least $D$ from fixed particles.

For fixed other coordinates define $S$ as the positions at distance at least $D/64$ from all those particles, including the exterior buffer. Everywhere on $S$, $U\le C_K V$. Indeed shell packing about the moving center gives
$$
 \sum_j w(|x_i-x_j|)\le C D^{-p}\sum_{l\ge0}2^{(3-p)l}=O_K(V)
$$
using dyadic shells starting at $D/64$. The integrability of this sum is the reason for $p>3$.

The following elementary comparison controls a one-coordinate move. Let $A$ be the positions of clearance at least $D$. Then, for smooth $g$ of this coordinate only,
$$
 \int_{A\times A}|g(u)-g(v)|^2\,d\lambda(u)d\lambda(v)
 \le C h_0^2 J^2\int_S|\nabla g|^2 d\lambda, \tag{2}
$$
where the cube is divided into $J$ equal grid cubes of side $h_0$ between $D/2048$ and $D/1024$. In particular $J=O(V D^{-3})$. To check connectivity, clamp each endpoint into the cube inset by $D/8$, moving by at most $\sqrt3D/8$. Join the clamped points by a segment. Replace its pieces inside balls of radius $D/16$ about fixed centers by circular detours on their boundaries. The balls are disjoint, and any such detour stays within $D/8$ of the segment, hence inside the cube. The resulting path has clearance at least $D/16$. All grid cubes touched are in $S$, and they connect by faces (include incident cubes at edge or vertex contacts). Along a simple chain of at most $J$ cubes the squared difference of their end averages is at most $C J^2 h_0^2\int_S|\nabla g|^2d\lambda$: use Cauchy–Schwarz along the chain, then the ordinary rectangular Poincaré bound on each two-cube union, of probability $2/J$, with overlap at most two. Within-cell fluctuations integrated over the endpoints cost at most $C h_0^2\int_S|\nabla g|^2d\lambda$. This gives (2).

Integrate the squared telescoping sum for $g(x)-g(y)$ over two independent conditional draws restricted to good endpoints and over the parking kernel. The sum costs at most $2n$ times the sum of squared single moves. Relative to independent uniform $x,y,z$ the weight is at most $e^{C_K V}$ by the partition and parking estimates. For a given move retain only the fixed-coordinate separation and energy bounds and the two endpoint clearances. All unused uniform coordinates integrate out. The other $n-1$ coordinates of this hybrid are distinct slots of the uniform product and the two moving endpoints are independent uniform slots. Apply (2). The gradient integral on the safe set costs at most $e^{C_K V}$ times its conditional Gibbs integral because $U\le C_KV$ there and $Z\le1$. Polynomial factors in $n,J$ are absorbed into the exponential. The case $n=0$ has zero conditional variance.

The identity for variance using independent copies now gives, after averaging the exterior, for $\|g\|_\infty\le B$,
$$
 \mathbb E\operatorname{Var}(g\mid\mathcal G)\le
 4B^2\eta + e^{C_K V}\mathcal E(g,g).
$$
Indeed the bad pair probability is at most $2\eta$. The good-pair integral bound extends from the smooth core by form convergence and $L^2$ convergence of both marginals, before bounding bad pairs.

## From the cavity estimate to the time

Apply the bound to $g=P_t f$. The spectral theorem gives $\mathcal E(g,g)\le1/(2et)$ and $\|g\|_2^2=C(2t)\le C(t)$. Split the correlation by projection onto $\mathcal G$:
$$
 C(t)\le \sqrt{\psi_R C(t)}+\sqrt{4 B^2\eta+e^{C_K V}/(2et)} .
$$
If $C(t)\ge h$ the first term leaves a gap at least $\delta/2$. Choose $\eta$ sufficiently small, then $t$ exponentially large in $V$ to prove (1).

This excludes a positive-temperature divergence without the corresponding static growth under the stated hypotheses. The proof does not establish that growth, fix an extrapolation from experimental data, or handle an impenetrable hard core, an attractive molecular potential, a crystallization constraint breaking the conditional Gibbs law, or Newtonian dynamics. Fixed pressure can be followed only along a family satisfying the uniform assumptions.

## Research record

[PC-8257](https://openrsi.foundation/openrsi-physics/commons/p/PC-008257/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks example deterministic volume budgets, mesh clearance, inverse-power scaling and semigroup margins. The comparison theorem is analytical.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
