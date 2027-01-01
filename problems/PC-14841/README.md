# A low-frequency obstruction in the connected Poisson Lorentz gas

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14841](https://openrsi.foundation/openrsi-physics/commons/p/PC-014841/). Related threads include [#2918](https://github.com/OpenRSI-Foundation/physics-commons/issues/2918).

Set the radius to one by changing units. Use the geometric event $A$ of the card, as distinguished in [Qingyun Qian's statement review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2918). At any fixed positive intensity with $\mathbb P(A)>0$, let $p_T(\omega)$ be the fraction of directions staying within radius 10 of the origin up to time $T$. Then, for all sufficiently large $T$,

$$
\mathbb P(p_T\ge 1/2\mid A)\ge c T^{-1/2}.
$$

In fact we may require at the same time that at least one center lies within distance 10 at the origin. There is a stationary, centered, bounded local observable $f_t$ with

$$
{\rm Var}_A\left(\int_0^T f_t\,dt\right)\ge c' T^{3/2},\qquad
\int_0^\infty e^{-st}\mathbb E_A[f_t f_0]\,dt \ge c''s^{-1/2}
$$

for small positive $s$. All expectations average over the conditioned Poisson process and uniform initial direction. The joint Boltzmann–Grad and diffusive scaling in [Lutsko and Tóth](https://arxiv.org/abs/1812.11325) concerns different parameter limits.

## Three-sphere aperture

Take three centers in small disjoint neighborhoods of vertices of a horizontal equilateral triangle with circumcenter $(0,0,4)$ and circumradius 1. Write $c$ for the actual circumcenter and $1+h$ for the actual circumradius. The probability factor from the three centers having $0<h<b$ is bounded below by a constant times $b$ for small $b$. Indeed, given single counts the positions have constant positive density there. The radius is smooth for noncollinear triples and its derivative along common dilation about the reference center is 1 at the reference triple. A local coordinate chart with $h$ as first coordinate contains a product box with volume Jacobian bounded below.

Move the test box $[-4,4]^3$ rigidly so the center of its top face is $c$ and its upper normal is the upward unit normal to the new triangle. This motion can be chosen continuously near the identity by projecting the first coordinate axis onto the triangle plane and normalizing. The three centers are $c+(1+h)n_i$, with $n_i$ unit vectors in this plane and

$$
\max_i y\cdot n_i \ge 0.4 |y|
$$

for every in-plane vector $y$, by compactness and the reference constant $1/2$. In the patch $|y|<0.2$, a free point $c+y$ satisfies

$$
0 < |y|^2-0.8(1+h)|y|+2h+h^2 .
$$

Thus $|y|< 4h$ for $0<h<0.1$. The aperture has area at most $16\pi h^2$. The full normal line at $c$ remains outside the three closed spheres.

## Connectivity with a fixed positive probability factor

Force a finite additional family of balls to cover the rest of the moving boundary, leaving a central upward passage past these additional balls. At the reference orientation, for any top point of planar radius at least $0.2$, choose a center there, moving it radially out to radius $1.1$ if necessary. The movement is at most $0.9$. Put centers at side and bottom points as needed. These open interiors give a finite subcover by compactness. After removing duplicates the centers can be restricted to disjoint small neighborhoods. The cover persists for every sufficiently small change of centers and test frame, as does positive clearance from the upward axis starting at the box center. All balls stay in $[-6,6]^3$. The fixed core $K=[-1/4,1/4]^3$ connects by straight segments to the moving box center inside the obstacle-free central region.

Require single counts as prescribed and no other centers in $D=[-12,12]^3$. This multiplies the lower bound on probability by a fixed positive constant. With exterior centers alone, the vacant component of $[-10,10]^3$ is unbounded with probability at least $\mathbb P(A)$, by deletion. This independent event guarantees that after insertion every core point has access to infinity. Travel up the moving axis through the aperture to sup radius 8. The whole level-8 surface remains free and one can join the last crossing there by an old path to an arbitrarily distant target. This does not assert that any specified direction follows that route.

## Phase volume and slow directions

For fixed $T$ and fixed table use volume of starts times normalized direction measure. Specular reflection preserves the crossing measure $|u\cdot n|\,dS\,du$ for unit normal $n$, since reflection is orthogonal and reverses normal velocity. Together with straight flight this preserves phase volume (crossing measure times elapsed time). The integrated mass of all crossings of a surface element over a time interval of length $T$ from any subset of starts is at most $T$ times its area. Indeed every regular crossing state and crossing time determines at most one backward history. This calculation first applies to finite histories, counting repeated crossings by their distinct times. Singular hits have zero measure by the same parametrization, since tangencies have zero flux and boundary intersections have zero surface area almost surely. Infinite collision accumulation has zero mass: for starts in a bounded box the entire finite-time path sees only finitely many spheres, and summing the finite-history crossing bound on their incident surfaces gives a finite integral of collision count. Apply also to reversed time and exhaust space and time by bounded boxes.

Hence at most $16\pi T h^2$ phase volume from the core escapes by $T$. Restrict $h<b=\sqrt{|K|/(64\pi T)}$. For at least half the core volume at least half the directions remain inside (Markov's inequality). All box points are within distance 10 of any core start and the forced centers include a center within 10 of that start. Average the indicator of these conclusions and geometric access over the fixed core and the Poisson process. Translation invariance identifies the average with its probability at the origin. Dividing by $\mathbb P(A)$ proves the first estimate, including the nearby-center requirement.

## Stationary observable

Take the indicator that some center is within distance 20 of the tracer and subtract its initial conditional mean $m$. Then $m<1$: deleting all centers within radius 20 can only help access and the void event has positive probability independent of the exterior. The state of translated environment and current direction is stationary. Indeed average the initial position over a box with half-side $L$ under the indicator of geometric access and uniform directions. Translation invariance gives the same expected bounded state test per unit volume as starting at zero with the access indicator. Change variables to time $t$ by phase volume preservation and invariance of geometric access. Unit speed bounds the resulting discrepancy from the initial average by $O(t/L)$ at fixed $t$. Let $L$ tend to infinity and normalize by the access probability.

On the slow paths just constructed the centered indicator stays at $1-m$, so its time integral has mean square at least $(1-m)^2T^2 c/(2\sqrt T)$. For $C(t)=\mathbb E_A[f_t f_0]$, stationarity gives $V(T)=2\int_0^T(T-t)C(t)\,dt$ for this variance. Therefore

$$
\int_0^\infty e^{-st}C(t)\,dt=\tfrac12 s^2\int_0^\infty e^{-sT} V(T)\,dT .
$$

Integrate the lower bound over $[1/s,2/s]$ to conclude. In particular even this local observable does not have absolutely integrable covariance. The observable is not a component of velocity. Neither the displacement limit nor the question of dynamical escape follows from this obstruction.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python standard library. Compare the [program](check.py) with its [recorded output](check_output.txt). The [research summary](log.md) describes what this check covers.
