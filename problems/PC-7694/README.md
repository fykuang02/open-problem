# Shared PEPS boundary factors at arbitrary decay for separately commuting interactions

**Partial result for [PC-7694](https://openrsi.foundation/openrsi-physics/commons/p/PC-007694/).** I prove the four simultaneous relative estimates when each rectangle separately has a commuting interaction with bounded support cardinality. A term may span arbitrarily many lattice spacings. The bases on different rectangles can disagree, and the two selected factors in a product need not commute. The result extends to a weighted support-size condition below.

Use the decomposition and bounds in the question with Hermitian terms indexed by nonempty sets. Scalar contributions, if present, must be included in that decomposition subject to the same bounds or split exactly between compatible ends. Assume the terms commute within each rectangle and have at most $k$ sites. For homogeneity use the intrinsic distance along the common arc to the end changed by extension, with set distance given by the nearest site. More generally assume that the compared supports below lie at distance at least $b$ and there are at most $m$ sites in any such distance shell. Here $b$ is proportional to the overlap width with rounding down and $m$ is fixed. This holds for the intrinsic common-arc distance by counting from its two endpoints. Decrease $b$ if necessary so both central arcs also have at least $b$ sites.

## Four compatible choices

Index the four loops by their two possible left and two possible right ends. Each consists of a left arc $P$, the two common central arcs $Z$, and a right arc $Q$. For a given loop partition its terms into three sums.

* $D$ contains terms hitting both $P$ and $Q$.
* $X$ contains the terms contained in $P\cup Z$, including every central-only term.
* $Y$ contains the remaining terms, contained in $Z\cup Q$ and hitting $Q$.

These three classes are disjoint and exhaustive. Choose $X'$ for each left end by taking $X$ from one of the two loops sharing that end. Do the same for $Y'$ at each right end. Transfer only identical boundary labels. The membership test for the left class uses only $P,Z$, and the right class uses only $Q,Z$. Thus every transferred term has a corresponding index, allowing zero coefficients. Use the same exponential for each occurrence of an end and set
$$
 \sigma=e^{2Y'}e^{2X'} .
$$
Both factors are invertible and have the required allowed supports.

Charge each dropped term to one of its sites in $P$. If its distance to $Q$ along the loop is $s$, the term has diameter at least $s$. At most two sites at each such distance belong to $P$, by walking from the ends of $Q$. Consequently
$$
 \|D\|\le \delta=2\sum_{s\ge b}\Omega_s .
$$
For $X'-X$ and $Y'-Y$ denote the sums of the individual difference norms by $\epsilon_X,\epsilon_Y$. For each set charge the homogeneity estimate to one nearest site. The total of the two term norms being compared at that site is bounded after summation by $2\Omega_0$. Hence
$$
 \epsilon_X,\epsilon_Y\le 2m\Omega_0\sum_{s\ge b}\eta(s).
$$
Neither bound contains the perimeter.

## Relative norm without a global condition number

Write $G=G_0+D$, $G_0=X+Y$. Define
$$
 F_Y(t)=e^{-G_0}e^{tY'}e^{-tY}e^{G_0}
 \quad(0\le t\le2).
$$
Then $F_Y(0)=I$ and differentiation gives
$$
 F'_Y(t)=F_Y(t)e^{tY-G_0}(Y'-Y)e^{G_0-tY}.
$$
Every actual term in $tY-G_0=(t-1)Y-X$ has coefficient of absolute value at most one. When conjugating one difference supported on $S$, all terms missing $S$ cancel because the actual terms commute with each other. The rest have total norm at most $|S|\Omega_0$. Thus the right generator has norm at most $M\epsilon_Y$ with $M=e^{2k\Omega_0}$. By the iterated integral expansion,
$\|F_Y(2)-I\|\le e^{2M\epsilon_Y}-1$.
The analogous estimate holds for $F_X(2)$.

The order of factors matters. Since $X,Y$ commute and the exponents are Hermitian,
$$
 e^{-G}\sigma e^{-G}
 =e^{-D} F_Y(2)F_X(2)^\dagger e^{-D}.
$$
Indeed the adjacent middle factors inside that product reduce to $e^{-2Y}e^{2G_0}e^{-2X}=I$. No commutation with transferred terms was used. Expanding around identity, the error of a product is at most the product of one plus each error, minus one. Hence
$$
 \|e^{-G}\sigma e^{-G}-I\|\le
 a=\exp(2\delta+2M(\epsilon_X+\epsilon_Y))-1.
$$
For $a<1$ the inverse product has error at most $a/(1-a)$ by the Neumann series. This is exactly the inverse sandwich in the question, even for a non-Hermitian product. The direct bound applies to the intersection and the inverse to the other three loops. Both decay at least polynomially for every $\lambda>0$ under the stated tail assumptions.

In fact it suffices to have a finite uniform site sum of $e^{2|S|\Omega_0}\|g_S\|$ in place of bounded cardinality. Charge these weighted norms directly in the homogeneity estimate and omit $M$ outside it. This includes uniformly sublinear cardinality in the diameter by absorbing that weight into exponential decay. The proof leaves the general case of noncommuting terms on a single loop open.

## Reproduction and context

Run python -I -B check.py with NumPy and SciPy. The three-site test rotates the two reference frames separately and drops a bridge. It checks both sandwich orders including noncommutation. For rotation parameter $0.01$ the errors are about $0.01164$ and $0.01165$. This tests the operator estimate, without asserting realizability of these test matrices by a PEPS.

[Kastoryano, Lucia and Pérez-García](https://arxiv.org/abs/1709.07691) give the simultaneous factorization framework, in particular (13)–(15). [Pérez-García and Pérez-Hernández](https://arxiv.org/abs/2004.10516), Theorem 5.7 of the preprint, give a general sufficient decay threshold. Here the extra commutation permits a cost depending on how many sites an interaction touches instead of the length of its enclosing interval.
