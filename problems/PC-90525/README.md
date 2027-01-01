# From a critical FK density to an explicit latent-heat bound

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90525](https://openrsi.foundation/openrsi-physics/commons/p/PC-090525/). I address the quantitative relation between observables in [#3900](https://github.com/OpenRSI-Foundation/physics-commons/issues/3900), keeping the three-state nearest-neighbor cubic model. I take account of the literature correction [#11375](https://github.com/OpenRSI-Foundation/physics-commons/issues/11375). The large-color analysis in [#7151](https://github.com/OpenRSI-Foundation/physics-commons/issues/7151) concerns a different problem and is not used.

Put $p=1-e^{-\beta_c}$, $a=p/(p+3(1-p))$, $b=a(1-p)$, $\theta=\phi^1_p(0\leftrightarrow\infty)$ and normalize the latent heat $\Delta e$ per **site** as in the question. For every integer $R\ge2$ I obtain

$$
\phi^0_p(0\leftrightarrow\infty)=0,\qquad
\theta^2\le\frac{5}{\beta_c R}
       +\frac{3pR}{2}\,b^{-3R}\Delta e .                    \tag{1}
$$

Thus a positive wired density gives the explicit lower bound
$\Delta e\ge \theta^2 b^{3R}/(3pR)$ for $R=\max(2,\lceil10/(\beta_c\theta^2)\rceil)$. The free-density step uses the classical infrared method. The quantitative comparison uses a conditional path experiment that detects even connections made by arbitrarily long exterior detours. In particular (1) requires no finite-cluster tail bound at criticality.

## Path resampling

Use the standard FK spatial Markov property, monotonicity, FKG, Edwards–Sokal correspondence and uniqueness of the infinite cluster in either homogeneous state, as in [Grimmett's Random-Cluster Model](https://www.statslab.cam.ac.uk/~grg1000/books/rcm1-1.pdf). Write $\tau_i(x,y)=\phi^i_p(x\leftrightarrow y)$, and $\delta$ for the wired minus free open probability of a fixed edge. In the question's conventions $\Delta e=3\delta/p$ by the one-sided pressure identities: each satisfied bond is opened with probability $p$ and there are three bonds per site.

For any path of $r\ge1$ distinct edges joining $x,y$ I claim

$$
0\le\tau_1(x,y)-\tau_0(x,y)\le (3/2)r b^{-r}\delta .        \tag{2}
$$

Take a monotone coupling of the two exterior restrictions obtained by deleting the path edges. On the path vertices they induce partitions $\pi_0,\pi_1$ by exterior connectivity, with $\pi_1$ coarser. Wiring at infinity makes no extra identifications almost surely. Indeed after deleting these finitely many edges the exterior still has at most one infinite component, by finite energy (conditioning all deleted edges closed has uniformly positive probability given the exterior) and infinite-cluster uniqueness. Conditional on the exterior, the paths have respective FK laws $\lambda_i$ with those partitions. One only uses these conditional marginals. The full connection event for $x,y$ is computed exactly from the partition and the path edges. Thus the left-hand difference in (2) is at most the probability the partitions differ.

For a strict coarsening, let $k_i(A)$ count the components after identification by $\pi_i$ and insertion of path edge subset $A$, including isolated vertices. The likelihood ratio is $W/\lambda_0(W)$ where $W(A)=3^{k_1(A)-k_0(A)}\le1$. It equals one **before normalization** on the all-open configuration, and is at most $1/3$ before normalization on the empty configuration. Hence

$$
\lambda_1(\mathrm{all})-\lambda_0(\mathrm{all})
\ \ge\ \tfrac23\lambda_0(\mathrm{all})\lambda_0(\varnothing)
\ \ge\ \tfrac23 b^r.
$$

The second step uses the single-edge conditional probabilities $a$ or $p$. The left side is at most the difference of the expected numbers open, by a monotone coupling on the path. The latter difference is nonnegative for every exterior pair and has average $r\delta$. This proves (2). A union bound on disagreements along a predetermined path without conditional resampling would miss exterior connections.

## Free-state infrared bound at criticality

Let $B_R=\{1,\ldots,R\}^3$. The free-state estimate used here is

$$
R^{-6}\sum_{x,y\in B_R}\tau_0(x,y)\le 5/(\beta_c R).       \tag{3}
$$

For clarity, take $\beta<\beta_c$ and first use even periodic boxes. Represent colors by unit vectors forming a regular triangle in two dimensions. Their dot product is $(3\mathbf1_{\rm equal}-1)/2$, so its expectation is FK connectivity. In [Biskup's notes, Theorem 3.3 and Eqs. (3.1)–(3.2)](https://www.math.ucla.edu/~biskup/PDFs/papers/Biskup-Prague-notes.pdf) the normalized interaction has nearest-neighbor weight $1/6$, so the inverse temperature there is $4\beta$. The infrared bound (with slack) gives, at every nonzero wave vector,

$$
\widehat\tau(k)\le \frac{1}{\beta(1-\sum_j\cos k_j/3)}
       \le\frac{3\pi^2}{2\beta |k|^2},\quad k\in[-\pi,\pi)^3 .
$$

The omitted mode divided by the volume tends to zero. For any fixed radius $s$, the probability of reaching beyond that box on a large torus is at most the wired box one-arm probability by the spatial Markov property. Bound the normalized zero mode by this probability plus the ratio of the small and large volumes, then send $s$ to infinity using subcritical nonpercolation. Also, free connectivity inside any fixed finite box is bounded above by torus connectivity, by conditioning outside.

With $w(k)=R^{-3}\sum_{x\in B_R}e^{ikx}$, the averaged free connectivity is therefore bounded above by the integral of $3\pi^2 |w(k)|^2/(2\beta |k|^2)$ in normalized Haar measure. The nonzero-mode Riemann sums converge by the shell count $O(j^2)$ for integer radii $j$ of the momentum indices. Inside $|k|\le\pi/R$ use $|w|\le1$ for an upper bound $3\pi/(4\beta R)$, and outside use $\int |w|^2=R^{-3}$ for $3/(2\beta R)$. The bound persists at $\beta_c$ by continuity for each fixed **free finite box**, then exhaustion by such boxes. This yields (3), avoiding any assumption about periodic phase selection at criticality.

Uniqueness of the infinite cluster and FKG give $\tau_i(x,y)\ge\theta_i^2$ in both states. Thus (3) forces the free density to vanish. In the wired state average (2) over the cube, using $r\le3R$ on shortest paths and zero difference on the diagonal. Substituting (3) and the conversion from $\delta$ gives (1).

The positivity of $\theta$ itself remains unresolved. Equation (1) does not supply a numerical lower bound independent of this unknown quantity.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). These checks concern finite examples or specific inequalities only.
