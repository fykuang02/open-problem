# Simultaneous residence for all eight directions in a connected Poisson cube chamber

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14840](https://openrsi.foundation/openrsi-physics/commons/p/PC-014840/). Related threads include [#2907](https://github.com/OpenRSI-Foundation/physics-commons/issues/2907), [#3344](https://github.com/OpenRSI-Foundation/physics-commons/issues/3344).

Take side one by scaling space and time. Write $A$ for geometric access from the origin to arbitrarily distant points in the open vacant set. Assume $\mathbb P(A)>0$. In one realization run all eight velocities from the same point. For some finite $R$ and all sufficiently large $T$,

$$
\mathbb P\left(\max_{u}\max_{0\le t\le T}|X_u(t)|<R \mid A\right)
  \ \ge\ c_\rho\frac{\log T}{T}.
$$

The constants can be chosen uniformly over the absolute velocity components allowed by the problem. Thus even the minimum over signs of the time to leave this ball has infinite conditional mean. The annealed path law has a corresponding lower bound in Prokhorov distance to each fixed nondegenerate Brownian law.

Qingyun Qian's [fixed argument](https://github.com/QingyunQian/OpenProblemHunter/blob/168c721d3e6ff35f08a7404c53a2a34d4dd41f5c/problems/PC-014840-quenched-wind-tree/submission/proof.md) addresses finite support in the quenched question. The [random wind-tree invariance principle of Lutsko and Tóth](https://arxiv.org/abs/1912.02492) uses a joint scaling of parameters. Here the parameters are fixed. Connectivity throughout this note is geometric, with no assumption that a chosen billiard ray uses the connection.

## A chamber with two random widths

Use the test box $B=[-4,4]^3$, a core $K=[-1/4,1/4]^3$ and the top patch $z=4$, $\max(|x|,|y|)<0.4$. Prescribe one Poisson center in each of four small sup norm neighborhoods of radius $\eta=10^{-3}$ about

$$
(-1/2,0,4),\quad (1/2,0,4),\quad (0,-1/2,4),\quad (0,1/2,4).
$$

Call the actual centers $l,r,b,h$ respectively. Require

$$
0<U=r_x-l_x-1<\eta/2,\qquad 0<V=h_y-b_y-1<\eta/2.
$$

The only free part of the patch is the open rectangle between these edges, of area $UV$. The projections in the other coordinate cover the entire patch. Every vertical line through the rectangle misses all four cubes. Conditional on the counts, the two widths are independent with density at least $3/(8\eta)$ on the indicated intervals by the triangular difference law.

Cover the rest of the box boundary strictly by interiors of finitely many other cubes. For a top point outside the patch, choose a largest absolute horizontal coordinate and move it out to magnitude $0.8$ if smaller, keeping the other coordinates. A cube there covers the point with margin at least $0.1$ and avoids the central vertical tube of horizontal sup radius $0.1$. For side and bottom points put a center at the point itself. The bottom need only avoid the upward tube starting at height zero. Compactness gives a finite cover. Remove repeated centers and take disjoint, sufficiently small open neighborhoods so these properties persist, with obstacles inside $[-6,6]^3$ and disjoint from $K$ and the short access route inside $K$.

In $D=[-12,12]^3$ require these counts (one in each neighborhood) and no other centers. This costs a fixed positive factor independently of the widths and of the exterior, by Poisson independence. With only exterior centers present the inner box $[-10,10]^3$ is free and has positive probability of connection to infinity, at least $\mathbb P(A)$ by deletion. On that exterior event, inserting the chamber preserves access for every core point. Indeed one can move in the core, then straight up through the aperture to the shell of sup radii 7 to 9. To reach any distant exterior target connected before insertion, join the last level-8 crossing on its old path via the connected shell. This proves the conditioning claim without an independence assumption about the infinite cluster.

## Simultaneous estimate

For a fixed such configuration, use unnormalized volume on starting points times uniform sign mass. The mass starting in $K$ that crosses the aperture by $T$ is at most $TUV$. To see this, parametrize crossings by point on the patch, time and crossing velocity. The incident volume element is $|u_z|\,dS\,dt$ with sign weight $1/8$. Unfolding a fixed regular word is a volume isometry and sign permutation. Backward continuation is unique off singularities, so counting even repeated crossings gives the upper bound. Edge or corner encounters have measure zero by unfolding each finite word. Bounded time sees finitely many face coordinates. Successive reflections reversing a given coordinate require distinct parallel levels (that coordinate moves strictly between them), so collisions cannot accumulate.

Consequently the volume of core starts for which *any* sign exits is at most $8TUV$. On $UV<|K|/(16T)$ at least half the core stays inside for all signs. Choose $R=9$ in Euclidean norm. Average over starts in $K$ and over the environment. By translation invariance the left event at a fixed origin intersected with $A$ has probability at least half the probability of the specified chamber and exterior conditions with this width constraint. Divide by $\mathbb P(A)$. For $a=\eta/2$ and $0<q=|K|/(16T)<a^2$, the area in $(0,a)^2$ with $UV<q$ is

$$
q\big(1+\log(a^2/q)\big).
$$

This proves the claim. The argument uses the same core for every sign.

## Path approximation

Let $F_T$ be the closed path ball around zero of radius $R/\sqrt T$ on the unit time interval with the uniform metric. The rescaled annealed process assigns it mass at least $b_T=c_\rho\log(T)/T$. Its $b_T/2$ neighborhood has radius at most $2R/\sqrt T$ eventually. For Brownian motion with any fixed positive coordinate variance, membership forces all increments of that coordinate on the grid of spacing $1/\lfloor T\rfloor$ to be at most $4R/\sqrt T$ in magnitude. Independence bounds this probability by $p^{\lfloor T\rfloor}$ with $p<1$. The Prokhorov distance is thus at least $b_T/2$ eventually. These shrinking events alone cannot disprove weak convergence.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python standard library. Compare the [program](check.py) with its [recorded output](check_output.txt). The [research summary](log.md) describes what this check covers.
