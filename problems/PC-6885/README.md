# A single continuous crossing probe separates thermal Potts tilts at linear order

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-6885](https://openrsi.foundation/openrsi-physics/commons/p/PC-006885/). Related threads include [#7216](https://github.com/OpenRSI-Foundation/physics-commons/issues/7216).

## Result

Take $q=3$ or $4$, the finite FK square $B_n$ with a fixed boundary convention (in particular free) and interior open quads $S_n$. Write $t=\log(p/(1-p))$, $p=1-e^{-\beta}$, $\Delta(n)$ for the critical wired-minus-free central edge probability in a box of radius $n$, $g_n=n^2\Delta(n)$ and
$$
 X_n=(|\omega|-E_c|\omega|)/g_n,\qquad t=t_c+u/g_n.
$$
Write $P_{n,u}$ for the law of $S_n$. On a compact interval $[-M,M]$ there is a single bounded **continuous** crossing statistic $F_M$ in $[0,1]$, such that for all $u<v$ there and large $n$,
$$
 c_M(v-u)\le E_{n,v}F_M-E_{n,u}F_M
 \le \|P_{n,v}-P_{n,u}\|_{\rm TV}\le C_M(v-u). \tag{1}
$$
TV here is the supremum over events. Along each critical joint subsequence of $(S_n,X_n)$, (1) holds also for the entire limiting tilt family. It follows that two distinct thermal labels cannot collapse to the same geometric law on a common joint subsequence. The quad law retains order-one Fisher information in the natural thermal coordinate. Below I give a criterion for uniqueness of the whole family using only **projected** critical derivatives.

I use [Yan Ru Pei, #7216, energy tilting proposition and window estimates](https://doi.org/10.5281/zenodo.25620523), specifically the two inputs
$$
 \sup_n E_c e^{s|X_n|}<\infty\quad(s>0),\qquad
 \inf_{|u|\le M} L(p(t_c+u/g_n))/n\ge b_M>0 .
$$
These are conditional on the mixing inputs discussed there. In particular I use the two-scale lower estimate (H4) for $q=4$ and the indicated preprint input for $q=3$. See also [Pei's follow-up on (H4)](https://peabrane.github.io/files/papers/fk4-mixing-from-the-six-vertex-height.html). I do not independently verify the preprint proofs. The earlier equivalent-measure result allows, in principle, identical limiting geometric laws. Equation (1) gives a quantitative distinction.

## Probe and slopes

Inside the observation square take centered axis-aligned rectangles $Q_s$, $0\le s\le1$, of widths $(2-s/2)\rho$ and heights $(2+s/2)\rho$ with horizontal crossings. Here $\rho>0$ is small depending on $b_M$. Put
$$
 F_M(S)=\int_0^1 {\bf1}_{Q_s\in S}\,ds .
$$
For $s'>s$, any crossing of any sufficiently small quad perturbation of $Q_s$ produces a crossing of $Q_{s'}$, by the strict margins on both axes. The crossed parameters form an upper interval. Under quad-space convergence the indicators converge at all parameters except possibly the threshold and the endpoints. Indeed absence persists by closedness of the individual hit event. For a hit strictly within the upper interval, use the open event of hitting a small neighborhood of a harder crossed quad. These are the topology properties used in the sharpness section of #7216. Integration yields continuity for every configuration, without a boundary-null assumption on any one rectangular crossing.

The key finite estimate comes from [Duminil-Copin and Manolescu, Lemma 5.3, Eq. (5.2) and Remark 5.4](https://arxiv.org/pdf/2011.15090#page=57). For an edge $e$ in a common central subsquare of $Q_s$,
$$
 \operatorname{Cov}_{n,u}({\bf1}_{Q_s\in S_n},\omega_e)
 \ \ge c\,\Delta_{p}(R)\ \ge c'\Delta(n),\qquad R\asymp \rho n .
$$
Here $R$ is an enclosing box radius for the rounded rectangle. Its fixed aspect ratios give uniform bulk distances. We use the rectangle version of the lower bound, detailed below, because the literal regular-quad definition also has an alignment condition. Choose $\rho$ so that the enclosing box with a fixed enlargement is inside $B_n$ and below the window length throughout. The cited remark allows boundary conditions at this distance. The second inequality uses stability below $L(p)$ and critical quasi-multiplicativity as in the inputs of #7216. In particular $\Delta(n)\le C\Delta(R)$ since the remaining two-scale factor is at most one. Rectangles can be taken with edges crossing the specified lines, or with the corresponding lattice rounding, which only changes the margins by $O(1)$ lattice units.

Here are details on alignment. Apply the lower-bound construction for (5.2) on [pp. 58–59](https://arxiv.org/pdf/2011.15090#page=59) using a single fixed regular reference square common to the whole family, centered at the same rounded center and of side comparable to $\rho n$. One can choose its radius $\lfloor\rho n\rfloor$, and restrict $e$ to its central eighth. Place the auxiliary double flower about a point offset horizontally from the center by one third of the radius, with the fixed small annular fractions in that proof. The separation from $e$ and every side is of order the radius. The exploration, probability of the flower and estimates on the two inner petal connections in that proof use no target sides. In the last gluing event $H$ of that proof, require arms to the **furthest** horizontal and vertical target sides, in corridors contained transversely in the **narrowest** rectangle. Concretely, route the four separated petals in cyclic order into four narrow channels in a disk strictly inside the common central region, with the primal pair directed left and right. Continue the horizontal channels in a strip about the flower center and the vertical channels in a vertical strip through it, both of half-width a sufficiently small fixed fraction of $\rho n$. Extend to just beyond the extreme side locations. The four extensions outside the disk are disjoint. This is the same RSW gluing used for $H$, adding a bounded number of bounded-aspect crossings in disjoint buffered channels. The event has uniformly positive conditional probability, and truncating the arms at each target side gives the primal and dual attachments required in that proof for every $s$. Thus the same lower-bound construction works with one set of constants, without taking a fine regularity parameter for the rounded rectangle. In the covariance display one may throughout restrict to this smaller central eighth, still of area comparable to $\rho^2 n^2$.

Differentiation in $u$ sums these covariances over all edges divided by $g_n$. Every other term is nonnegative by positive association. There are at least $c_\rho n^2$ bulk edges, so the derivative is bounded below uniformly in $s$. Integrating proves the first inequality of (1). For all observables in $[0,1]$ the absolute derivative is bounded by $2E_u|X_n|$, uniformly bounded by the exponential moments and $E_c e^{uX_n}\ge1$. This gives the upper bound.

## Limiting information and a uniqueness criterion

For any joint critical subsequential limit $(S,X)$ the limiting laws satisfy
$$
 P_u(dS)=P_0(dS)\,E[e^{uX}\mid S]/E[e^{uX}]
$$
as in #7216. All $u$ on the same subsequence are covered by exponential integrability. The continuous lower test passes to the limit. The upper TV bound passes by testing continuous functions on the compact metric space. The map $u\mapsto P_u$ is real analytic in TV, since the unnormalized vector measure is entire by exponential integrability and the scalar denominator is positive on the real axis. For each $u$ its score is
$$
            E_u[X\mid S]-E_u X.
$$
Differentiating $E_u F_M$ and using Cauchy–Schwarz gives score variance at least $4c_M^2$ in the open interval and by continuity of the derivative also at its ends. The upper bound is the bounded variance of $X$ under the tilt by conditional Jensen. In particular Pinsker gives a quadratic lower relative-entropy bound and the full exponential family's Taylor formula with bounded variance gives the matching upper order by data processing.

For clarity the following are equivalent for this sequence of finite squares.

1. The geometry laws converge weakly for every fixed real $u$ in natural coordinates.
2. They converge on any one set of real parameters with a finite accumulation point.
3. For every $f$ in a fixed countable uniformly dense subset of the real continuous functions and every $k\ge0$ the following numbers converge along the full sequence,
$$
 \left.\frac{d^k}{du^k}\frac{E_c[f(S_n)e^{u X_n}]}{E_c[e^{u X_n}]}\right|_{u=0}.
$$

Indeed the critical pairs are tight and the displayed derivatives pass along each joint subsequence by uniform integrability. The limiting analytic functions are determined either by values on the accumulating set or by their Taylor coefficients at zero. The dense tests then identify the geometric laws. Conversely uniqueness of the geometric family forces all these limiting derivatives to agree. This criterion needs no uniqueness of the law of the invisible part of the energy.

If a bounded sequence of labels has several limit points **within one joint subsequence**, (1) rules out geometric convergence on it. If the whole natural family converges, this gives convergence for a bounded label sequence exactly when the labels converge. This includes the printed powers whenever their corresponding labels $g_n(t_n-t_c)$ are bounded. I have not proved convergence of the critical derivatives or of those labels.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
