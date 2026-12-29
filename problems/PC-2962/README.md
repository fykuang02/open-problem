# Second-order pressure crossing for two restricted beach-model phases

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-2962](https://openrsi.foundation/openrsi-physics/commons/p/PC-002962/) · Research extension · Not independently refereed

In the [beach model of Peled and Spinka](https://arxiv.org/abs/2010.03177), write $\tau=4^{-d}$. [Damböck, #10449](https://github.com/OpenRSI-Foundation/physics-commons/issues/10449) claims a leading shift $(1+o(1))\tau$ for the true threshold by contour comparison. Here is a two-defect calculation with a uniform error for **restricted** gases. It does not derive the next term for the true Gibbs threshold or decide positivity in every dimension.

On a cubic torus of side at least 7 take $C$ defects to be spins of magnitude 2, and $P$ defects to be all negative spins, in two separate partition functions. Join defect sites at graph distance one or two. In each gas restrict every connected component to size at most $h$, where $2\le h\le d$. Allowed spins are $\{-2,-1,1,2\}$ of weight $\lambda^{|s|-1}$ and neighboring products must be at least $-1$. Write $p_C,p_P$ for log partition functions per site. Uniformly in volume and cutoff, for large $d$ the unique crossing on $1\le\lambda\le1+2\tau$ satisfies
$$
 \lambda_{\rm res}=1+\tau+\tfrac12(d^2+d+4)\tau^2+O(d^4\tau^3).
$$
The expansion holds also for the thermodynamic restricted pressures.

## Exact activities

Write $b=1+\lambda$, $D=2d+1$, and $V(A)$ for the union of the closed nearest-neighbor stars at sites of $A$. Two components have disjoint stars. For a connected defect set $A$ of size $k\le h$, the relative weights over the pure backgrounds are
$$
 w_C(A)=2\lambda^k\,2^{-|V(A)|},\qquad w_P(A)=b^{-|V(A)|}.
$$
In the first gas a large spin forces the sign on its star, so two intersecting stars have the same sign. In the second gas every negative site has a positive neighbor because $k\le d$. It is forced to be $-1$, and adjacent positive sites are forced to be $+1$. All remaining background choices are unconstrained. This proves the formulas and the exact hard exclusion at component distance at most two. The background pressures are $\log 2,\log b$, and singleton activities are $z_C=\lambda\tau$, $z_P=b^{-D}$.

## Uniform remainder

Distinct stars intersect in at most two sites. Thus $|V(A)|\ge k(2d+2-k)$. In the distance-two graph of degree $\Delta=2d^2+2d$, there are at most $(4\Delta)^{k-1}$ connected sets of size $k$ containing a specified site. Encode a spanning tree by its rooted plane shape and each edge by a direction in this graph. For $3\le k\le d$ the exponent is at least $6d-3+(k-3)(d-3)$. Since $\lambda^d$ is bounded, the sum of activities for $k\ge3$ through any site is $O(d^4\tau^3)$. Size two contributes $O(d^2\tau^2)$ and size one $O(\tau)$. Removing all sizes at least three changes the pressure by at most their summed activities per site, by dropping incompatibilities for these components.

For the remaining gas multiply every activity by $s\in[0,1]$. Differentiating the log partition function gives the sum over components $A$ of $w(A)$ times the probability that no incompatible component is present, including $A$ itself in the incompatible family. For a singleton, the probability that a forbidden singleton appears is $(1+\Delta)sz+O(d^4\tau^2)$. Indeed each singleton occurs with probability at most $sz$ and at least $sz(1-O(d^2\tau))$ by a union bound on all its blockers. Pair intersections have probability at most $(sz)^2$ by deleting both. Forbidden dimers cost at most $O(d^4\tau^2)$ by their through-site bound. For a tested dimer the probability of any obstruction is $O(d^2\tau)$. Integrating from 0 to 1 therefore gives the singleton term, the sum of dimer activities per site, and the subtraction $-(1+\Delta)z^2/2$, with total error $O(d^4\tau^3)$.

## Counting the two types of overlap

There are $2d$ axial sites two steps away with overlap 1. Nearest and diagonal sites together give $2d^2$ with overlap 2. For overlap $j$ the dimer weight divided by $z^2$ is $2^{j-1}$ for $C$ and $b^j$ for $P$. Subtracting the singleton exclusions gives
$$
\begin{aligned}
 p_C &=\log 2+z_C+(d^2-1/2)z_C^2+O(d^4\tau^3),\\
 p_P &=\log b+z_P+[d^2(b^2-1)+d(b-1)-1/2]z_P^2+O(d^4\tau^3).
\end{aligned}
$$
For $u=\lambda-1\in[0,2\tau]$, the difference is
$$
 \frac{u-\tau}{2}-\frac{u^2}{8}
 -\left(\frac D4+1\right)u\tau+
 \left(-\frac{d^2}{4}+\frac d4+\frac38\right)\tau^2+O(d^4\tau^3).
$$
It changes sign across the interval. The activity log derivatives of a component have absolute value bounded by $Dk$, and its probability is at most its weight. Summing the through-site bounds shows that each relative pressure derivative has magnitude $O(d\tau)$. The difference thus increases with slope bounded below by $1/3$ for large $d$. Substituting the stated crossing and using that slope proves the estimate. For fixed $d,h$, existence of the restricted pressure follows by cutting a large box into cubes of side $L$. Delete components within distance two of each seam. Components so removed have total activity bounded by a constant depending on $d,h$ times the seam area, and the others factor by cube. The log error per site is $O_{d,h}(1/L)$, also for periodic seams. The uniform slope inequality passes to this limit by finite differences.

A passage to the unrestricted transition would require a separate control of large competing domains to accuracy $o(d^2\tau^2)$ in the phase comparison. The small-component bound used here covers no such domains.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The exact local checks in small dimensions test color multiplicities and coefficient cancellation, not the accuracy of a large-d approximation there. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
