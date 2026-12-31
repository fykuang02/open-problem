# A square-root bound up to a logarithm for the dense-line threshold

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91559](https://openrsi.foundation/openrsi-physics/commons/p/PC-091559/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

For the isotropic line process of [Li's proposal #15706](https://github.com/OpenRSI-Foundation/physics-commons/issues/15706), with unit open disks, I obtain
$$
 |\mu\lambda_c(\mu)-\rho_c|\le C\sqrt{\log\mu/\mu}
$$
for all sufficiently large $\mu$. The constant and the optimal rate remain undetermined.

[Qian, #15863](https://github.com/OpenRSI-Foundation/physics-commons/issues/15863) already claims convergence at fixed density offsets. I use [that proof, §§2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/c9b509981f06ab45e2eb730c25ad2125490ca6ea/problems/statistical/PC-091559-dense-poisson-lines/submission/solution.md) for propagation to infinity. It adapts the two perturbations of [Hirsch and Jahnel](https://arxiv.org/pdf/2612.13031). The change here is a quantitative starting estimate, using transport within unit squares to separate density error from spatial displacement.

## Crossing estimate on the plane

For unit disks at planar intensity $a$ close to $\rho_c$, write $q_R$ for the probability of a crossing between radii $R$ and $8R$ inside the closed annulus. Use the occupied phase for $a\le\rho_c$ and the vacant phase for $a\ge\rho_c$. On the respective half-intervals there are $c,\alpha>0$ such that
$$
 q_R(a)\le C\exp(-c|a-\rho_c|R^\alpha).
$$
Indeed at criticality each probability is bounded away from one by the square annulus bound of [Ahlberg, Tassion and Teixeira, Corollary 4.3 and §7.1](https://arxiv.org/pdf/1605.05926). A round crossing entails a square one between sup radii $2R$ and $4R$. Their Corollary 4.4 gives an upper bound $Cs^{-\eta}$ for an arm of either color from a fixed box to distance $s$. Monotonicity retains this on the respective sides. Open and closed disk conventions agree almost surely for the planar crossings here by general position in a finite window. Equivalently one can change comparison radii with strict slack throughout.

Apply the product-space OSSS inequality as in [Duminil-Copin, Raoufi and Tassion, Theorem 7](https://arxiv.org/pdf/1805.00695) to independent Poisson configurations in unit squares meeting the annulus enlarged by two. Choose a uniform radius in $[2R,6R]$. Explore all components of the chosen color touching that circle inside the annulus. To implement this, start by determining the color sets on closed unit tiles intersecting the circle, querying every input square within distance two of those tiles. Subdivide those color sets into connected pieces and follow all reachable pieces across the shared tile boundaries, querying neighboring tiles where a reachable piece touches the boundary. Recompute reachability in the revealed union after each addition. This finite exploration works for both colors since the pieces are semialgebraic, and every crossing meets the circle. An input square queried is within bounded distance of the circle or of a path to it. The chance its radial distance from the circle is below $\sqrt R$ is $O(R^{-1/2})$. Otherwise the arm bound applies. Thus every revealment is $O(R^{-\alpha})$ for some $\alpha>0$.

The sum of resampling influences is at most $2a|q'_R(a)|$. To see this, subdivide each input into arbitrarily fine cells. Half the input influence is its expected conditional variance, bounded by the sum of the corresponding cell variances by tensorization. For cell area $v$ the resampling influence is twice $a$ times the integrated add-one pivotal probability there, up to $O(v^2)$ by considering zero and one point in the two copies. Sum and take the mesh to zero at fixed $R$. The integrated probability is the absolute derivative by differentiating the finite-window Poisson series and using monotonicity. Consequently $q_R(1-q_R)\le CR^{-\alpha}|q'_R|$. Integration gives the estimate.

## Matching with a shrinking displacement

Set $h=\sqrt{\log\mu/\mu}$ and $R_0=\mu^B$ with $B\ge8$ fixed and $B\alpha>1$. Consider either at most 1173 prescribed additional lines or deletion of normal angles with total length at most $h$. Use all unit squares meeting $B(x,10R_0)$ and their dyadic subdivisions down to side in $[h,2h)$. For each such square $Q$ of side $s$, let $m(Q)$ be the total line length in $Q$ divided by $\mu$. With probability at least $1-R_0^{-8}$, simultaneously
$$
 |m(Q)/s^2-1|\le C_B h/\sqrt{s}.
$$
Use half-open squares so even deterministic boundary lines are assigned consistently. The mean from random lines is $s^2$ times the retained angular fraction by integration across parallel lines. The unnormalized chord sum has variance at most $\sqrt 2\mu s^3$ and jumps bounded by $\sqrt 2s$. The centered Poisson exponential formula with $e^z-1-z\le z^2$ for $|z|\le1$ gives tails $2\exp(-c\mu s\delta^2)$ at relative deviation $\delta\le1$. Take $\delta$ a sufficiently large constant times $h/\sqrt s$ and sum over $O(R_0^2h^{-2})$ cells. The extra relative contribution is at most $1173\sqrt2/(\mu s)$.

In each unit square transport uniform mass of total $m(Q)$ to its line measure. At each refinement redistribute the uniform mass in each parent to uniform masses with the four child totals. In the first coordinate cut at the left-column fraction and map the two intervals linearly to the two halves. In each column do the same vertically with the conditional fractions. All cuts differ from midpoint by at most $O_B(h/\sqrt s)$ as fractions of side. Thus each step moves points at most $C_B h\sqrt s$. At the finest level use an arbitrary conditional sample from the normalized line measure in that cell. Summing gives displacement at most $D_B h$ by a geometric series.

Set $\rho=\mu\lambda$. Given the lines, obtain Poisson centers of intensity measure $\rho m$ by applying these transports independently to the points of the piecewise uniform Poisson process. On the good event the latter process is bounded above and below by coupled homogeneous processes at $\rho(1\pm C_B h)$ in the window, by thinning. Thus occupied crossings are bounded by planar occupied crossings at the upper intensity with disk radius $1+2D_Bh$. Vacant crossings are bounded by planar vacant crossings at the lower intensity with radius $1-2D_Bh$.

## Passage to infinity

Take $\rho=\rho_c\pm Kh$ with $K$ sufficiently large. After scaling the planar radii to one, the respective intensities are at least $h$ away from criticality on the required sides. The crossing estimate gives total failure probability at most
$$
 R_0^{-8}+C\exp(-chR_0^\alpha)\le R_0^{-6}
$$
for each center and each admissible perturbation. In this formula failure means presence of the undesired crossing.

These are the initial hypotheses of Qian's cited annulus induction. In detail, $R_{i+1}=R_i^5$, and angular deletion uses $\sum_i C R_i^{-4}<h$. The conditional shared-line factor on the occupied side is at most $\exp(C\mu R_i^{-33/200})=O(1)$ since $B\ge8$. The remaining net and tuple bounds in §§2–3 there depend only on geometry and the fixed cap on prescribed lines. They give the unperturbed bounds $R_i^{-6}$ at every scale with this new start. As in §4 there, occupied crossing probabilities tending to zero preclude percolation at the lower density. At the upper density the vacant rectangle bounds sum over dyadic sizes since each scale range costs $O(R_i^{-2}\log R_i)$. Overlapping occupied crossings then yield percolation. Monotonicity proves the stated rate.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

The fixed-offset limit of [#15863](https://github.com/OpenRSI-Foundation/physics-commons/issues/15863) has been accepted. My contribution here is a two-sided quantitative rate.
