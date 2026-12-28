# Two endpoint improvements for the shift on a ring

[Physics Commons PC-6176](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6176) · Partial result

For the time-dependent two-qubit Hamiltonians of the question, put $R=2L$, $h=1+\log R$ and let $\|\cdot\|_2$ denote **normalized** Frobenius norm. Then

$$
\|U(T)-U_{\rm sh}\|_2<1/8
\quad\Longrightarrow\quad
KT\ \ge\ c_\alpha
\begin{cases}
 L/\sqrt{h},&\alpha=2,\\
 L/\sqrt{1+\log h},&\alpha=5/2 .
\end{cases}
$$

The same obstruction applies to operator-norm approximation. The powers of the respective logarithmic denominators in Qingyun Qian's [#7555](https://github.com/OpenRSI-Foundation/physics-commons/issues/7555) were $3/2$ and $1$. The linear conjecture at these two exponents and on the open interval between them remains unresolved by this argument.

Two facts give the improvement. From a growing commutator output one can read off **both** the old and the new support radii. And at $\alpha=2$ the weighted interior fields for all jumps from one old radius have a joint quadratic moment bound. Estimating each field separately would lose another square root of a logarithm.

## 1. The cut evolution

Use the relative propagator of [#7555, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/8b64c4fbab2d741fb2cf8bf2181eeec51944f73e/problems/PC-006176-result/proof.md). For completeness, by normalized partial traces remove scalars and one-site parts from the pair terms, retaining them in the evolution. The remaining pair interactions have zero partial traces and norm at most $4K d^{-\alpha}$. Assign each a shortest arc, making a fixed choice on ties. Deleting the interactions crossing a specified bond gives $H_0$ and $B=H-H_0$. This also works if some arcs have already been removed.

With $V=U_H(T,T-u)$ and similarly $V_0$, the unitary $W=V_0^\dagger V$ starts at identity and satisfies

$$
\partial_u W=i[H_0,W]-iWB ,
$$

where generators are evaluated at $T-u$. All derivatives may be taken almost everywhere for bounded measurable time dependence. Number sites by their radii from the cut, two per radius $1,\ldots,R$, starting with its endpoints. The radius function $r(x)$ is one-Lipschitz. Let $P_j$ keep Pauli strings supported at radii at most $j$, with $P_0$ the scalar projection. This is normalized partial trace with identities restored, a contraction in operator norm. Set

$$
X_n=(P_n-P_{n-1})W,\quad x_n=\|X_n\|_2,\qquad
M=\sum_{n=1}^R n x_n^2=\sum_{j=0}^{R-1}\|(1-P_j)W\|_2^2 .
$$

We have $\sum_n x_n^2\le1$ and $\|X_n\|_\infty\le2$.

### Cut source

Group $B$ as $\sum_m B_m$ by the largest endpoint radius. Each pair in $B_m$ has length at least $m$, with at most $4m$ possible pairs. Orthogonality gives $\|B_m\|_2^2\le C K^2 m^{1-2\alpha}$. In the derivative of tail $j$, right multiplication by $-iB_m$ has no flux when $j\ge m$, and its exterior-to-exterior contribution always has zero real part by skew-adjointness. For $j<m$, $(P_j W)B_m$ has radius **exactly** $m$ in every surviving string, since the outer site was untouched. Thus the absolute source contribution to $M'$ is at most

$$
2\sum_m m x_m\|B_m\|_2
\le CK \left(\sum_{m\le R}m^{3-2\alpha}\right)^{1/2}.
$$

Here we used $\|P_j W\|_\infty\le1$. The cost is $O(K\sqrt h)$ at two and $O(K)$ at five halves.

## 2. Orthogonality of radial jumps

Consider a transition from radius $n$ to $m>n$ in $[H_0,X_n]$. The scalar sector commutes and one-site terms do not grow support. A pair must touch an inner site $i$ with $r(i)\le n$ and an outer site $v$ with $r(v)=m$. In each nonzero Pauli commutator the factor at $i$ is changed to a **nonidentity** Pauli. Consequently the old maximum remains after stripping the unique new outer site. This also covers strings touching both sites at radius $n$.

Let $Y_{mn}$ project $W$ onto strings whose largest and second-largest **site** radii, counting multiplicities, are $m,n$ respectively. The $Y_{mn}$ for $m>n\ge1$ are mutually orthogonal. Expand the inner-to-outer interactions as

$$
\sum_{v:\ r(v)=m}\sum_{a=1}^3 B_{va}^{(n)}\sigma_v^a,\qquad
 B_{va}^{(n)}=\sum_{i:\ r(i)\le n} b_{vai}.
$$

The $b_{vai}$ are traceless Hermitian one-site matrices of norm at most $4K d(i,v)^{-\alpha}$ by the normalized Pauli coefficient map. Write $g=m-n$. By pairing the upward and downward blocks of the skew-adjoint commutator generator in the derivative of $M$, the coefficient of each upward flux is $2(m-n)$. Its output lies in the $Y_{mn}$ sector. Cauchy–Schwarz over $(m,n)$, $\sum\|Y_{mn}\|_2^2\le1$ and orthogonality at the outer sites therefore bound the entire commutator contribution by

$$
2\left(\sum_{n=1}^{R-1}\sum_{v:\ r(v)>n}\sum_{a=1}^3
 g^2\|[B_{va}^{(n)},X_n]\|_2^2\right)^{1/2},
\qquad g=r(v)-n .
\tag{1}
$$

In particular, no summation of absolute values over distance scales is needed.

## 3. A joint field estimate

For each fixed $n$ put
$T_n=\sum_{v,a}g^2 (B_{va}^{(n)})^2$, with the range of (1). For integer $p=\max(2,\lceil h\rceil)$ we prove

$$
\|T_n\|_p\le C K^2
\begin{cases}
 h,&\alpha=2,\\
 1+\log h,&\alpha=5/2.
\end{cases}
\tag{2}
$$

All Schatten norms use normalized trace. We give the moment argument because distinct fields need not commute.

For rows $l=(v,a)$ and columns $i$ take $A_{li}=g\|b_{vai}\|_\infty$. Let independent $\xi_i$ take $2,-1$ with probabilities $1/3,2/3$. For any set of rows, with both $T_n$ and $A$ restricted to those rows,

$$
{\rm tr}_{\rm norm} T_n^p\ \le\ \mathbb E\|A\xi\|_{\ell^2}^{2p}.
\tag{3}
$$

Expand the ordered products on both sides. A site occurring once kills the normalized trace by tracelessness and the scalar term by centering. Every other trace is bounded in absolute value by the product of the norms, while $\mathbb E\xi_i^k=(2^k+2(-1)^k)/3\ge1$ for every $k\ge2$. This handles odd multiplicities too.

For clarity, (3) implies

$$
\|T_n\|_p\le C(\|A\|_{\rm HS}^2+p\|A\|_{\rm op}^2),
\tag{4}
$$

where the matrix HS norm is the ordinary sum-of-squares norm. Indeed, $\mathbb E e^{u\xi_i}\le e^{9u^2/8}$ by the bounded-variable estimate (the second derivative of the log mgf is a tilted variance $\le9/4$). With a standard Gaussian column vector $Z$ of dimension equal to the number of rows of $A$, integrate first in $\xi$ to get

$$
\mathbb E e^{s\|A\xi\|^2}=
\mathbb E e^{\sqrt{2s}\, Z^\top A\xi}
\le \mathbb E e^{(9s/4)\|A^\top Z\|^2}
\le e^{C s\|A\|_{\rm HS}^2}
$$

for $s=c/\|A\|_{\rm op}^2$ with sufficiently small absolute $c>0$. The last step diagonalizes $AA^\top$ and uses $-\log(1-u)\le2u$ for $0\le u\le1/2$. A zero matrix is trivial. Markov gives an exponential tail past $C\|A\|_{\rm HS}^2$ with scale $1/s$, so integrating its positive excess gives $p$-norm at most $(p!)^{1/p}/s\le p/s$. This proves (4).

Put $k=n-r(i)\ge0$. Since $d(i,v)\ge g+k$,

$$
A_{li}\le4K\, g/(g+k)^\alpha .
$$

There are at most six rows for each $g$ and two columns for each $k$. For $\alpha=2$, $\|A\|_{\rm HS}^2\le CK^2\sum_{g=1}^R 1/g$. Moreover $\|A\|_{\rm op}\le CK$ uniformly. To see this, dominate the kernel by $1/(g+k)$ and use the Schur test with weights $g^{-1/2}$ and $(k+1)^{-1/2}$. Splitting at $k+1=g$ gives weighted row sums $O(g^{-1/2})$ and column sums $O((k+1)^{-1/2})$, by summing powers $-1/2$ below the split and $-3/2$ above. Equation (4) gives the first line of (2).

For $\alpha=5/2$ use $\sum_i A_{li}\le CK g^{-1/2}$ on rows with $g\le p$. Their sum of squared fields costs at most $CK^2(1+\log p)$ even in operator norm. For the remaining rows, $\|A\|_{\rm op}^2\le\|A\|_{\rm HS}^2\le CK^2\sum_{g>p}g^{-2}\le CK^2/p$, enough in (4). This proves (2).

## 4. Integration and obstruction

The square sum under the radical in (1) is bounded by

$$
2\sum_n {\rm tr}_{\rm norm}\big[T_n(X_nX_n^\dagger+X_n^\dagger X_n)\big]
\le 4\max_n\|T_n\|_p\,2^{2/p}\sum_n x_n^{2-2/p}
\le C\max_n\|T_n\|_p.
$$

This uses Hölder, interpolation with $\|X_n\|_\infty\le2$ and $R^{1/p}\le e$. Including the source and integrating from $M(0)=0$ gives $M(T)\le CKT f$ with $f=\sqrt h$ or $\sqrt{1+\log h}$ respectively.

We recall the final obstruction of [#7555](https://github.com/OpenRSI-Foundation/physics-commons/issues/7555). The squared tail past $L$ is at most $M/L$. A polar unitary of the contraction $P_LW$ on the ball, completed on its kernel, is within $\sqrt{M/L}$ of that contraction since $(1-s)^2\le1-s^2$ on $[0,1]$. Hence each cut correction has a ball unitary approximation within $2\sqrt{M/L}$ of $W$. Divide the ring in order into four lengths $A,B,C,D$ of $L$ sites each. Cut first at $D|A$, then at $B|C$. Every arc joining opposite halves crosses a cut, so the twice-cut evolution factorizes. For $KT$ less than a small constant times $L/f$, combining the approximations puts $U$ within $1/2$ of a circuit $(V_{AB}\otimes V_{CD})(W_{DA}\otimes W_{BC})$.

Vectorize against normalized Bell pairs, grouping output $AB$ and reference input $DA$ versus the rest. The circuit has flat Schmidt spectrum of rank $2^{2L}$ because the right layer acts by transpose on references and both layers are local to this partition. Identity has $2L$ crossing pairs. For the shift, $L+1$ images of $DA$ lie in $AB$, giving only $2L-2$ crossing pairs. Projecting onto its smaller Schmidt support bounds the absolute overlap by $1/2$. The distance is at least one, proving the stated obstruction by the triangle inequality.

## Comparison and reproduction

[Yin, Lucas and Stephen, Theorem 1.1 and Conjecture 1.2](https://arxiv.org/pdf/2402.07990) already give linear time for $\alpha\ge4$ and pose the sharper bound. [Chen and Lucas](https://arxiv.org/pdf/2105.09960) develop the Frobenius position method. [Shou et al., Theorem 1.1](https://arxiv.org/pdf/2611.18829) treat local-operator commutators in arbitrary dimension with an arbitrarily small power loss. Qian's #7555 proves the conjectured shift powers below two and above five halves. This note retains the cut construction and changes the flux estimates at the two endpoints.

Run `python -B -I -X utf8 check.py` with standard Python. The finite checks exhaust Pauli growth masks at four and eight sites (including tied radii), and test (3) on noncommuting fields through moment five. They supplement the analytical uniform bounds.
