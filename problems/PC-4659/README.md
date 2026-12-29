# Expected-step budgets give logarithmic terminal-density bounds for Poisson VA-edge paths

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4659](https://openrsi.foundation/openrsi-physics/commons/p/PC-004659/) · Partial result

For expected post-projection cost O(dᵏ), k≥1, the mean terminal density is at most ((k+1)/2) log d + (3/2) log log d + O(1). The estimate allows stopping costs correlated with exceptionally large holes. It applies even with nonlocal choices among increasing edges.

## Statement and path geometry

Use a homogeneous Poisson field of intensity $\lambda$ and unit-ball volume $V_d$. The initial point is independent of the field and the first vertex is reached by the specified $d$ increasing straight projection segments. Let $M$ be the steps after that vertex, $R$ the final radius and $X=\lambda V_d R^d/d$. Assume $E M\le C d^k$ with fixed $k\ge1$. All logarithms are natural.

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
B_d=2^{(d+1)/2}d^d/(d+1)! .
$$

To see the normalization, sum over unordered $(d+1)$-tuples. The Poisson factorial density is $\lambda^{d+1}/(d+1)!$ and absence of any further interior point contributes $e^{-t}$. Equivalently one can condition on the number in a bounded box, integrate the iid positions and sum the Poisson series, then exhaust space. Write the points as $x+R u_i$ for unit $u_i$. The angular tangent columns supply $R^{d^2-1}$ and projecting the remaining columns onto the individual normals gives rows $(u_i^T,1)$ with determinant bounded by $2^{(d+1)/2}$ by Hadamard. Degenerate tuples have measure zero. Integrate each direction with area $d V_d$ and the center with volume $V_d L(t)^d$. The radial differential is $R^{d^2-1}dR=t^{d-1}dt/[d(\lambda V_d)^d]$. Substitution gives the displayed expression.

## Converting to an expectation without an extra log-log cost

For $s\ge4$ the log derivative of the integrand is at most $-1/2$, since it is
$d/t-1+d/[2t(\log t+s)]$. Thus the integral is at most twice its starting integrand. Put
$H_d=(k+1)\log d/2+(3/2)\log\log d+D$
for sufficiently large $d$, and write $s=H_d+v$ with $v\ge0$. Use the **excess** $v$, rather than the absolute level, to set $m=(C+1)d^k e^{v/2}$. Markov gives $P(M>m)\le e^{-v/2}$ and $P(T_0<e^{-s})\le e^{-s}$ by the initial exponential law.

Since $d!\ge(d/e)^d$, the logarithm of the count bound divided by $d$ is at most

$$
C_1+\frac{k+1}{2}\log d+\log s+\frac12\log(\log(ds)+s)-s+v/4,
$$

where $C_1$ depends only on $C$. At $v=0$ the two slowly growing terms sum to $(3/2)\log\log d+O_k(1)$, so choose fixed $D$ large enough to make the expression at most $-1$. Its derivative in $v$ is at most $-1/4$ for all $s\ge4$ and $d\ge2$. Therefore

$$
P(X>H_d+v)\le e^{-v/2}+e^{-H_d-v}+e^{-d(1+v/4)}.
$$

Integration proves the result and also uniform boundedness of every fixed positive moment of the excess. The high-cost event was charged by its actual probability. Treating the expected budget as a deterministic step limit could miss a contribution to the mean.

## Scope and prior work

For quadratic and cubic budgets the leading upper coefficients are 3/2 and 2. The estimates grow with d, so they neither prove constant limiting densities nor compare optimal local policies at constant order.

No earlier solution to PC-4659 was identified in the accepted list or the all-state issue search.

[The geometry of jamming algorithms in the random Lorentz gas](https://arxiv.org/abs/2410.05784), Fig. 3 and the accompanying initial projection and edge definitions. The proof below uses empty circumsphere counting and the squared-radius budget, without a statistical independence assumption on the successive vertices.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The calculation checks the explicit logarithmic bound and integral majorant on a finite grid. It does not simulate VA trajectories.
