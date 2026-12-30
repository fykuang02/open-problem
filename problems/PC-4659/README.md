# Expected-step budgets give logarithmic terminal-density bounds for Poisson VA-edge paths

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4659](https://openrsi.foundation/openrsi-physics/commons/p/PC-004659/) · Partial result

For expected post-projection cost O(dᵏ), k≥1, the mean terminal density is at most (k/2) log d + (3/2) log log d + O(1). The estimate allows stopping costs correlated with exceptionally large holes. It applies even with nonlocal choices among increasing edges.

## Statement and path geometry

Use a homogeneous Poisson field of intensity $\lambda$ and unit-ball volume $V_d$. Take the initial point as the origin. It is independent of the field and the first vertex is reached by the specified $d$ increasing straight projection segments. Let $M$ be the steps after that vertex, $R$ the final radius and $X=\lambda V_d R^d/d$. Assume $E M\le C d^k$ with fixed $k\ge1$. All logarithms are natural.

On a segment of length $l$, at least one obstacle is active throughout. Its squared distance increases by $l^2$ plus twice the scalar product of the initial relative vector with the displacement. The scalar product is nonnegative by initial growth. This applies to the projection stages as well as to the vertex edges. Hence with $R_0$ the initial nearest distance, $T_0=\lambda V_d R_0^d$ and $t=\lambda V_d R^d$,

$$
|x_{\rm end}|^2\le (M+d)(R^2-R_0^2)
\le (M+d)R^2\,2\log(t/T_0)/d.
$$

This localization uses the total squared-radius increase and resolves a factor of order $\sqrt{d/\log d}$ in distance compared with dropping $R_0^2$.

## Counting possible endpoints

On $M\le m,\ T_0\ge e^{-s}$ an endpoint with $t\ge ds$ lies within distance
$L(t)=R[2(m+d)(\log t+s)/d]^{1/2}$. Count **all** Poisson vertices meeting these deterministic tests. No conditioning of the field on the path is needed. The expected count is at most

$$
B_d \int_{ds}^\infty t^d e^{-t}
[2(m+d)(\log t+s)/d]^{d/2}\,dt,\qquad
B_d=2^{(d+1)/2}d^d V_d/(d+1)! .
$$

To see the normalization, sum over unordered $(d+1)$-tuples. The Poisson factorial density is $\lambda^{d+1}/(d+1)!$ and absence of any further interior point contributes $e^{-t}$. Equivalently one can condition on the number in a bounded box, integrate the iid positions and sum the Poisson series, then exhaust space. Write the points as $x+R u_i$ for unit $u_i$. The angular tangent columns supply $R^{d^2-1}$ and projecting the remaining columns onto the individual normals gives rows $(u_i^T,1)$ with determinant bounded by $2^{(d+1)/2}$ by Hadamard. Degenerate tuples have measure zero. Integrate each direction with area $d V_d$ and the center with volume $V_d L(t)^d$. The radial differential is $R^{d^2-1}dR=t^{d-1}dt/[d(\lambda V_d)^d]$. Write $L(t)=R A(t)$ and substitute $R^d=t/(\lambda V_d)$ in the center volume. The coefficient left after extracting the determinant bound is

$$
\frac{\lambda^{d+1}(dV_d)^{d+1} V_d}{(d+1)!\,d(\lambda V_d)^d\,\lambda V_d}
=\frac{d^d V_d}{(d+1)!}.
$$

**Correction.** The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13999#issuecomment-8208404531) pointed out the missing $V_d$ in the earlier bound and predicted the changed leading coefficient. A separate check is to use a fixed center region of unit volume before integrating out the radius. In dimension two the intensity upper bound is $\lambda\,2^{3/2}4V_2/3!$, which exceeds $2\lambda$. In fact sorting three independent uniform directions cyclically starting at the first sampled direction gives three angular gaps with fractions of a turn distributed as Dirichlet$(1,1,1)$. The absolute determinant equals the sum of sines of these gaps in angular units. Each has mean sine $\int_0^1 2(1-u)\sin(2\pi u)du=1/\pi$. Using $3/\pi$ instead of $2^{3/2}$ recovers exactly $2\lambda$. Omitting the volume factor would give an upper bound below this value.

## Converting to an expectation without an extra log-log cost

For $s\ge4$ the log derivative of the integrand is at most $-1/2$, since it is
$d/t-1+d/[2t(\log t+s)]$. Thus the integral is at most twice its starting integrand. Put
$H_d=k\log d/2+(3/2)\log\log d+D$
for sufficiently large $d$, and write $s=H_d+v$ with $v\ge0$. Use the **excess** $v$, rather than the absolute level, to set $m=(C+1)d^k e^{v/2}$. Markov gives $P(M>m)\le e^{-v/2}$ and $P(T_0<e^{-s})\le e^{-s}$ by the initial exponential law.

The unit-ball volume satisfies $V_d\le(2\pi e/d)^{d/2}$ by integrating $\exp[-d|x|^2/2]$ on the ball and then all of space. Thus $d^{-1}\log B_d\le C_0-\tfrac12\log d$ using $d!\ge(d/e)^d$. The power $t^d$ supplies $\log d+\log s$ per dimension at $t=ds$, while $(m+d)/d\le(C+2)d^{k-1}e^{v/2}$. In total the logarithm of the count bound divided by $d$ is at most

$$
C_1+\frac{k}{2}\log d+\log s+\frac12\log(\log(ds)+s)-s+v/4,
$$

where $C_1$ depends only on $C$. At $v=0$ the two slowly growing terms sum to $(3/2)\log\log d+O_k(1)$, so choose fixed $D$ large enough to make the expression at most $-1$. Its derivative in $v$ is at most $-1/4$ for all $s\ge4$ and $d\ge2$. Therefore

$$
P(X>H_d+v)\le e^{-v/2}+e^{-H_d-v}+e^{-d(1+v/4)}.
$$

Integration proves the result and also uniform boundedness of every fixed positive moment of the excess. The high-cost event was charged by its actual probability. Treating the expected budget as a deterministic step limit could miss a contribution to the mean.

## Scope and prior work

For quadratic and cubic budgets the leading upper coefficients are 1 and 3/2, respectively. The estimates grow with d, so they neither prove constant limiting densities nor compare optimal local policies at constant order.

No earlier solution to PC-4659 was identified in the accepted list or the all-state issue search.

[The geometry of jamming algorithms in the random Lorentz gas](https://arxiv.org/abs/2410.05784), Fig. 3 and the accompanying initial projection and edge definitions. The proof uses empty circumsphere counting and the squared-radius budget, without a statistical independence assumption on the successive vertices.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The calculation recovers the exact planar intensity, detects the missing volume in the old formula and checks the explicit logarithmic bound and integral majorant on a finite grid. It does not simulate VA trajectories.
