# Independent occupation rounding excludes all matrix quadratics for the Hubbard chain

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91282](https://openrsi.foundation/openrsi-physics/commons/p/PC-091282/) · [Work summary](log.md) · [Local check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This work awaits review.

## Result

In [the seven-feature model](https://github.com/OpenRSI-Foundation/physics-commons/issues/11283), both requirements cannot hold if the total energy in matrix coordinates has degree at most two on the open chains of one, two and three sites. Arbitrary mixed up/down bilinear terms are covered. The general $C^1$ question is open.

[Yue Ma, #12632](https://github.com/OpenRSI-Foundation/physics-commons/issues/12632) eliminates same-spin quadratic terms under precisely that hypothesis. I rely on the [corrected proof](https://github.com/yuema137/physics-commons-tasks/blob/5bd04e8a401fa148d7342af6fd8d64ff7adb9dc4/results/pc-091282-frozen-orbital/hubbard.md). The comparison of a frozen chord with a relaxed midpoint there does not exclude affinity along frozen paths. The new argument obtains a **common minimizing endpoint** by randomizing the occupations of a relaxed minimizer. [#14852](https://github.com/OpenRSI-Foundation/physics-commons/issues/14852) treats a different, bulk restriction. See [Carrascal et al.](https://arxiv.org/abs/1502.02194) for dimer background.

## Inputs and rounding

Assume both requirements and the polynomial hypothesis. Use the normalization of #12632 subtracting a constant and a multiple of total trace. On the dimer with potentials $(h,-h)$, $0\le h\le1$, its vacuum and quadratic arguments give
$$
 {\cal E}(P,Q)=\operatorname{Tr}[(hZ-aX)(P+Q)]+B(P,Q)
$$
where $X,Y,Z$ are Pauli matrices, $7/8\le a\le9/8$ and $B$ is real bilinear. A common diagonal change of signs makes $a$ positive. Site interchange, spin interchange and simultaneous complex conjugation leave $B$ invariant. The dimer estimates in #12632 give all three computed gaps strictly positive, the one-particle minimum $e=-\sqrt{a^2+h^2}$, the two-particle minimum $E_2<0$ and
$$
 g(1)-g(0)>0.561,\qquad g(h)=E_2(h)-2e(h).
$$
For instance the exact first gap is $D(h)+2\sqrt{1+h^2}$ with $-0.97<D(h)\le D(0)=2-2\sqrt2$, and the middle gap is $4-2\sqrt{1+h^2}-2D(h)$. The last gap equals the first. These bounds survive the required tolerance.

At trace $3/2$ take a relaxed minimizer. Round each occupation eigenvalue independently to a Bernoulli variable of that mean, retaining the eigenvectors. The expected energy equals the original value by separate affinity and independence. At every outcome the energy is at least the minimum for its integer particle count. Extend the affine segment from count one to two to a line. By strict positive gaps this line lies strictly below every other integer minimum. The expected line value equals the original energy. Thus every positive-probability outcome is minimizing at count one or two. The support width of the total count equals the number of strictly fractional occupations. Exactly one is fractional and one is fixed at unity. The two particles cannot occupy one spin block since its energy would be zero. Consequently, after exchanging spins, there is an optimal pair $(P,Q)$ of rank-one projections with $(P,0)$ optimal as well.

## Rigidity over a bias interval

Put $s=\sqrt{a^2+h^2}$. In Bloch coordinates $p,q$ for $P,Q$ we have $p=(u,0,z)$ with $u=a/s$, $z=-h/s$. By the three symmetries, on rank-one pairs
$$
 B(P,Q)=b_0+b p_zq_z+c p_xq_x+d(p_x+q_x)+f p_yq_y .
$$
In particular $b_0=b$ because particles localized on opposite sites have zero interaction by site additivity and the normalization. All coefficients are independent of bias.

For $0<h<1$ away from $s=b$ the unique optimal $q$ for this $p$ equals
$$
 q=(a-d-cu,0,(s-b)z)/D,\qquad
 D^2=(a-d-cu)^2+(s-b)^2(1-u^2).
$$
Stationarity of the first spin against its tangent $(z,0,-u)$ requires $z(cq_x+d)-ubq_z=0$. Substituting gives
$$
 ba-b^2u=c(a-d)-c^2u+dD.
$$
If $d\ne0$, $D^2$ would be a squared affine function of $u$ on an open interval. Its rational expression after $s=a/u$ has a double pole at zero with leading coefficient $a^2$, impossible by polynomial identity. Hence $d=0$ and $c=b$.

Now $q$ equals $p$ or $-p$. For $q=-p$ both the linear and bilinear contributions vanish, contradicting $E_2<0$. Thus $g(h)=2b$ except possibly at one interior point and at the endpoints. Minima are continuous in $h$ by compactness. This contradicts the strict gap drift. No spin restriction has been imposed.

The check verifies the pole and tangent identities, the support-width argument on a finite grid, and numerical margins. The imported reduction from the three chain sizes is an analytical input.
