# PC-8206 · Lifting exceptional Jordan fibers of the open TASEP chain

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

**Partial result.** For [PC-8206](https://openrsi.foundation/openrsi-physics/commons/p/PC-008206/) at either pair of rates I get an injective linear intertwiner for **every complex fugacity for $1\le L\le4$**, including zero. At arbitrary length I obtain it at each fugacity at which the open spectral plane curve is smooth over that fiber, including multiple open roots on the smooth locus. A criterion below also handles isolated ordinary double crossings. The general exceptional fibers for larger lengths remain open.

[Previous work #6821](https://github.com/OpenRSI-Foundation/physics-commons/issues/6821) gave a rational splitting over $\mathbb C(g)$ and polynomial divisibility at every $g$. Divisibility alone does not control the Jordan type at a singular specialization. The present maps can be chosen separately at each point. There is no claim of an everywhere regular right inverse or of positive stochastic maps. The original Bethe-equation issue is discussed in [Prolhac, following (39)](https://arxiv.org/abs/2401.15016).

## 1. Smooth fibers

Use $n=L+1$, $A=2 M_{\rm open}(g)$ and $C=M_{\rm per}(g^2)$, so that $P(X,g)=\det(XI-A)$ uses twice the energy convention in #6821. I use the following results from sections 1–3 of that proof: $P$ is irreducible over $\mathbb C(g)$, divides the ring characteristic polynomial, and the normalization of its curve is the smooth quotient by cyclic relabeling of
$$
 u_j(u_j-1)=z\zeta^j,\qquad
 g=\prod_{j=0}^{n-1}u_j,\qquad X=\sum_{j=0}^{n-1}(u_j-1),\qquad
 \zeta=e^{2\pi i/n}.
$$
Here the parametrization requires the previously derived stationary germ from [Lazarescu and Pasquier](https://arxiv.org/abs/1403.6963). No Bethe completeness assumption is used.

Suppose $P(X,g_0)$ has a root $x$ of multiplicity $k>1$ with $P_g(x,g_0)\ne0$. Locally $g=g(X)$ is analytic and $g(X)-g_0$ vanishes to exactly order $k$. On this branch take any nonzero meromorphic eigenvector of $C(g(X))$ with eigenvalue $X$, obtainable by linear elimination over meromorphic germs. Multiply by a power of $X-x$ so it is analytic and has nonzero value at $x$. Comparing the first $k$ coefficients of its eigenvalue equation gives a Jordan chain of length $k$, since the matrix variation is order $k$. The same argument for $A$ proves its corresponding block has length $k$ too. Simple roots lift by divisibility. Matching the chains gives the injective map $C\Lambda=\Lambda A$ on these primary spaces.

## 2. A criterion for double crossings

For a nonzero $g_0\ne1$, suppose precisely one root is repeated, its multiplicity is two, and the discriminant of $P$ has order two there. The two branches are analytic with distinct slopes: factor off the simple roots and apply the quadratic formula to the remaining pair. Consequently they correspond to distinct points on the normalization above $(x,g_0)$.

The ring then has two independent eigenvectors at $x$. To see this, use the left eigenvector from #6821,
$$
 \psi(y_1,\dots,y_n)=\det[( (u_j-1)/u_j )^i u_j^{y_i}]_{1\le i\le n,\,0\le j<n}
$$
on ordered occupied sites. There are no infinite $z$ over finite $g$ and the exclusions on $g_0$ imply $z\ne0$. Hence the $u_j$ are distinct and avoid zero and one. The eigenvector identity extends from generic points by continuity. At $y_i=i$ the determinant is $\prod_j(u_j-1)$ times a Vandermonde in $w_j=u_j-1$, so normalize by this value. The configurations obtained by increasing just the last $r$ occupied positions by one have normalized coordinates
$$
 \sum_{a=0}^{r} e_a(w_0,\dots,w_{n-1}),\qquad 0\le r\le n.
$$
Indeed each of those rows multiplies by $1+w_j$, and only a suffix can use the extra power without repeating an exponent. The resulting alternant with one missing exponent yields the elementary symmetric polynomial $e_a$, by expansion of the Vandermonde with one additional variable. The coordinates thus recover the multiset of $u_j$. This determines $z$ up to a power of $\zeta$ from $u_j(u_j-1)$ and fixes the labels up to cyclic relabeling. Away from $z=0,\infty$ this gives a unique point of the quotient: even at a quadratic branch point only one square root can vanish, and the labeled curve there is smooth. Thus distinct normalized points give distinct normalized vectors. Left and right geometric multiplicities agree. If the open double root is semisimple, this proves the desired injection for that crossing.

## 3. Exact finite checks for every complex fugacity through length four

Run `python -I -B check.py` with SymPy and NumPy. The file builds column generators from the actual moves. It uses polynomial identities rather than sampling the fugacity. The complete procedure is as follows.

* Compute the same $P$ for the two boundary orders. Factor its discriminant in $g$. The value $g=1$ is regular at these sizes. Every nonzero root of the discriminant has order one or two. A simple discriminant zero is a smooth double-root point: the resultant matrix has corank at most one since the determinant vanishes simply, so the gcd with $P_X$ has degree one. Locally the simple factors split off and the quadratic discriminant vanishes simply, implying $P_g\ne0$ there.
* Let $Q$ be the squarefree product of the nonzero order-two factors. Its degree for $L=1,2,3,4$ is $0,0,1,7$, respectively. For nonconstant $Q$, the penultimate subresultant of $P,P_X$ is linear with invertible leading coefficient modulo $Q$. The resultant vanishes and a linear combination of these polynomials is this nonzero linear subresultant. Thus exactly one double root occurs at each such point. Compute it as $r$ in $\mathbb Q[g]/(Q)$ and check by exact polynomial reduction that $(P(X,g)/(X-r))|_{X=A}=0$ there for both boundary orders. This proves the needed open semisimplicity. Section 2 applies.
* At $g=0$ the ring has only right jumps along a segment, with diagonal still including the blocked tilt-bond loss. Every off-diagonal jump raises the sum of occupied positions by one, over a total range $n^2$. The diagonal is minus the cyclic count of occupied runs in $\{1,\dots,n\}$. Hence $\prod_{j=1}^{n}(C+jI)$ strictly raises this sum and its $(n^2+1)$-st power vanishes. Every Jordan block has size at most $n^2+1$.
* In the open matrix at zero, injection is suppressed, and the matrix is triangular by the sum of particle distances to the exit. The multiplicity at $-r$ equals $\binom{L}{r-1}$. For example when the entry rate is one, $r=2(1-x_1+\#10)+x_L$ equals one plus the number of bit changes in the word $1x_1\cdots x_L$. Reflection with bit exchange gives the other diagonal multiset. Integer kernel dimensions of successive powers give the largest block sizes reported in `output.txt`. Each primary space is cyclic except $L=4,r=3$, where the partition is $(5,1)$.
* For each required largest size $w$, the check verifies that
$$
 (C+rI)^{w-1}\prod_{a\ne r,\ 1\le a\le n}(C+aI)^{n^2+1}
$$
is nonzero by applying it to an explicit deterministic pseudorandom integer vector modulo $1000003$. A nonzero residue certifies a nonzero integer matrix. The modular products use at most 252 summands per row, each bounded in magnitude by $6\cdot1000003$, within signed 64-bit arithmetic. This proves a ring block of length at least $w$. In the sole noncyclic case the algebraic multiplicity in the ring exceeds $n^2+1$ by direct diagonal count, giving a second block as well. Initial portions of ring chains therefore realize all required open chains.

For any test row $b$ and initial column $p$ at these specializations, choose a linear left inverse $F$ of the resulting injection. Then $b e^{t M_{\rm open}}p=b F e^{t M_{\rm per}/2}\Lambda p$ also at singular points. A left inverse need not intertwine on the complement of the image. The result gives a pointwise amplitude transfer without a limiting cancellation prescription.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
