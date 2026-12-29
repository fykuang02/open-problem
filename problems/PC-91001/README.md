# Bounded-degree minimal Euler-jet relations have bounded order in the isotropic cubic Ising germ

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91001](https://openrsi.foundation/openrsi-physics/commons/p/PC-091001/) · Partial result for review

## Statement

Write $F$ for the isotropic ordered germ, $\theta=t\partial_t$ and $J_k=\theta^k F$ for $k\ge1$. Fix positive integers $r,d$, a nonnegative integer $h$, and a finite set $M$ of positive integers. Form distinct monomials in $t$ and $J_k(t^m)$, $m\in M$. Use at most $r$ different positive orders across the entire set, degree in $t$ at most $h$, and total response degree at most $d$ in each monomial. Call a set a circuit if it is linearly dependent over constants and every proper subset is independent.

**Theorem.** After canceling monomial factors common to every member, the largest order in any such circuit is bounded in terms of $M,r,d,h$ alone. The same holds over the field generated over $\mathbb C$ by the undifferentiated $F(t^m)$, by the joint separation in §§3–5 of [#8971](https://github.com/OpenRSI-Foundation/physics-commons/issues/8971). Indeed, clearing denominators then separating the powers gives a nonzero constant-coefficient dependence on a subset whenever there is a dependence over that field.

Consequently, for fixed budgets the full monomial family on any choice of at most $r$ distinct orders all above the bound is independent. Otherwise a circuit could be extracted, and after cancellation a derivative must still appear because pure powers of $t$ are independent. No bound on gaps, proportionality of orders, or common shift is required. This assertion does not determine a numerical cutoff.

## A source of fresh variables

Put $J_1=\sum a_n t^n$. The proposal proves $U=e^F\in 1+t^3\mathbb Z[[t]]$, with leading nonconstant coefficient one. For every prime $p>3$, $[t^{3p}]\log U$ has valuation $-1$ at $p$. In the logarithm expansion only powers up to $p$ enter and the last contributes $1/p$ for odd $p$. Thus $a_{3p}\ne0$. Write $n_p$ for the first multiple of $p$ with $a_{n_p}\ne0$, so $p\le n_p\le3p$.

Introduce independent variables $X_p$ indexed by primes and write $X(n)=\prod_p X_p^{v_p(n)}$. Take a finite list of pairs of positive integers $(b_i,q_i)$ with no repetitions. Define

$$
 G_{mi}=\sum_{n\ge1} a_n n^{b_i-1} X(n)^{q_i}t^{mn}.
$$

**Lemma.** The $G_{mi}$ are algebraically independent over $\mathbb C((t))(X_p:p\text{ prime})$ inside $\mathbb C(X_p:p\text{ prime})((t))$.

Suppose a nonzero relation $P$ has minimum total degree. Clear denominators and powers of $t$, so coefficients are polynomials in finitely many $X_p$ with series coefficients regular at zero. Every used variable has nonzero evaluated partial derivative $B_{mi}$ by minimality. Take the smallest used $m_0$ and the smallest order $l$ among its $B_{m_0 i}$. Choose any sufficiently large prime $p$ outside the coefficient variables and larger than $l+3$. Differentiate the identity with respect to $X_p$, coefficientwise. The first possible contribution occurs at $m_0 n_p+l$. As $v_p(n_p)=1$ we get, after removing common nonzero factors,

$$
 \sum_i q_i n_p^{b_i-1} X(n_p)^{q_i}[t^l]B_{m_0 i}=0.
$$

Absent variables contribute zero. The bracket coefficients are independent of $X_p$ for all such primes. Grouping by powers of $X_p$ and removing the common $X(n_p/p)^{q_i}$ within each group gives a polynomial in $n_p$ vanishing for infinitely many distinct values. The exponents $b_i-1$ in each group are distinct. Hence all bracket coefficients vanish, a contradiction. The base field here allows arbitrary fixed low-order responses, but only finitely many auxiliary variables in any one coefficient of $P$.

## From independently varying orders to a ray

Assume the asserted bound fails. Pass to a sequence of reduced circuits with fixed monomial pattern (including all exponents and dilations). This is possible since the number of allowed monomials in named slots is bounded. Order slots by derivative order. By extraction each order is constant or tends to infinity, and at least one tends to infinity. Keep constants fixed and denote the varying tuple by $k\in\mathbb Z^s$.

Every maximal square minor of the coefficient columns of the series in this putative dependence vanishes along the sequence. For a given finite list of rows such a minor is a finite exponential sum
$$
 D(k)=\sum_j c_j\prod_i d_{ji}^{k_i},\qquad d_{ji}\in\mathbb Q_{>0}.
$$
This follows by expanding each jet coefficient $a_n n^{k_i-1}$ and taking finite products.

For clarity, the zero set of one such sum on $\mathbb Z^s$ is a finite union of cosets of subgroups. Partition the nonzero terms at a zero into minimal vanishing subsums. In each block divide by a chosen term and move it to the other side. The remaining character ratios lie in the image of $\mathbb Z^s$, a finite-rank multiplicative group, and the normalized equation is nondegenerate. The [finite-rank unit-equation theorem](https://annals.math.princeton.edu/2002/155-3/p04) gives finitely many ratio vectors. Their inverse images are cosets, as are nonempty intersections, and there are only finitely many partitions. An identically zero sum needs no constraint.

Choose a coset of minimum rank containing infinitely many sequence terms. Every minor vanishes **throughout** it. Otherwise its zero set restricted to the coset is a finite union of proper subcosets. A full-rank subcoset of zeros is impossible here because the characters are positive real. Indeed a finite-index subgroup contains a common multiple of each direction. On a line through a point of that subcoset in any subgroup direction, vanishing at all multiples of that integer implies vanishing on the whole line by Vandermonde independence of distinct positive bases. The remaining subcosets have smaller rank, contradicting minimality. This argument works separately for each minor, including an infinite collection.

Take two sequence terms in this coset, the second strictly larger in every varying coordinate. Their difference $q$ is positive componentwise. From the first tuple $b$ the whole ray $b+qL$ stays in the coset for integers $L\ge0$. All minors vanish on this ray. Each symbolic minor formed by replacing varying jets with $G_{mi}$ specializes to the same numerical minor under $X_p=p^L$. A polynomial in finitely many $X_p$ vanishing for all these substitutions is zero by prime factorization and the Vandermonde argument. So all symbolic minors vanish. Finite column rank then supplies a nonzero dependence over $\mathbb C(X_p:p\text{ prime})$.

Finally group the columns by the powers of the varying jets. There are at least two groups since common factors were canceled. In each group the fixed parts of the monomials are linearly independent by minimality of a circuit in the original sequence. They remain so over the rational function field in the $X_p$, as witnessed by a nonzero finite minor. Thus a nontrivial symbolic dependence gives a nonzero polynomial relation on the $G_{mi}$ over the field in the lemma. This final contradiction proves the theorem.

The argument uses arithmetic of the integral partition function but does not exclude one fixed relation. A hypothetical relation and its successive derivatives need not produce reduced circuits of uniformly bounded complexity.

## Attribution and checks

I use the integral exponential and logarithmic separation of [Zhang and Cui, #8971](https://github.com/OpenRSI-Foundation/physics-commons/issues/8971). [#10808](https://github.com/OpenRSI-Foundation/physics-commons/issues/10808) handles 18 common-shift tests and [#12459](https://github.com/OpenRSI-Foundation/physics-commons/issues/12459) excludes trinomials in two orders. The multivariate independence in [#10813](https://github.com/OpenRSI-Foundation/physics-commons/issues/10813) precedes the isotropic restriction. Here orders can vary independently and degrees can have any fixed bounds.

I use the finite-rank unit-equation theorem of [Evertse, Schlickewei and Schmidt](https://annals.math.princeton.edu/2002/155-3/p04). See the [isotropic question in Section 8.2](https://arxiv.org/abs/2612.38610v1) and the [source of the pressure integrality and separation inputs](https://github.com/DelicateNorman/ising-cold-pressure/blob/5ae6f33d8b97a97c93503098ab7c8fad5ccab5f7/proof.md).

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The program checks spectral-index specialization and the prime-support mechanism on explicit series. It does not supply the noneffective order bound.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
