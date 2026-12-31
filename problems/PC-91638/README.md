# A sector test for three-site supercharges with overlapping nonnormal hopping

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91638](https://openrsi.foundation/openrsi-physics/commons/p/PC-091638/). Related work includes [#15998](https://github.com/OpenRSI-Foundation/physics-commons/issues/15998).

Use the conventions of [Y. Wang, §§1, 9–10](https://arxiv.org/pdf/2612.00956). I extend the tractable alternating-control mechanism of §9 to a family with genuine three-site terms. This includes the alternating-control components, while isolated two-mode blocks in the earlier algorithm may still be treated separately by taking the sumset of degree supports on disjoint components. On an open chain normal-order the input, combine equal terms and delete zeros. Require a partition into controls $X$ and matter $Y$ such that in each cubic
$$
 a_i^\dagger a_j^\dagger a_k
$$
one of $i,j$ is in $X$ and the other in $Y$, with $k\in Y$. Repeated $k=i$ or $k=j$ is allowed. This is a two-colouring problem on the edges $ij$ with some vertices forced into $Y$. The linear terms are unrestricted. The theorem holds with any fixed upper bound $w$ on the window, including $w=3$.

**Claim.** For nilpotent input of this form, deterministic polynomial time suffices to decide exactly which sectors have a zero mode of $H$. The test even works with succinct dyadic exponents. Neither a gap estimate nor normality of any of the matrices used below is required.

## Reduction and sector criterion

Write $c_x^\dagger$ for control creation, and $b^\dagger$ for creation in a possibly unnormalized matter orbital. In the exterior algebra,
$$
 D=b^\dagger+\sum_{x\in X}c_x^\dagger T_x,\qquad
 T_x=t_x I+d\Gamma(A_x),\quad
 d\Gamma(A)=\sum_{i,j\in Y}A_{ij}a_i^\dagger a_j .
$$
Vanishing of $D^2$ separates by the number of control creations. Its two-control part gives $[T_x,T_z]=0$ for distinct controls, hence $[A_x,A_z]=0$ by restricting the matter to one particle. The one-control part gives $A_x b=0$. If $b\ne0$ there is no cohomology. Indeed, take the term of least control degree in a closed vector. It is killed by $b^\dagger$ and is therefore exact under that creation by contraction with $b/\|b\|^2$. Subtract the full differential of this primitive. Iterate in strictly increasing control degree. The argument preserves the specified total degree of the closed vector.

Suppose now $b=0$. List the simultaneous one-particle weights $\lambda=(\lambda_x)_{x\in X}$ of the commuting $A_x$ with multiplicities $m_\lambda$, including weight zero if present. Use generalized eigenspaces throughout. The following is the decision test for degree $r$:
$$
 \begin{split}
 &0\le k_\lambda\le m_\lambda,\qquad k_\lambda\in\mathbb Z,\\
 &t_x+\sum_\lambda k_\lambda\lambda_x=0 \quad(x\in X),\\
 &0\le r-\sum_\lambda k_\lambda\le |X|.
 \end{split} \tag{1}
$$
A zero mode exists if and only if (1) is feasible.

Indeed, split the one-particle space into joint generalized spaces by successively using ordinary primary decomposition, which each remaining matrix preserves. Within a joint space all the shifted commuting nilpotents are simultaneously strictly upper triangular, by a common kernel flag. The exterior algebra is the direct sum over the occupations $k_\lambda$ of tensor products of the corresponding exterior powers. On each such summand $T_x$ is triangular with constant diagonal given by the left side of the second line of (1). These decompositions need not be unitary. A nonzero diagonal for some $x$ gives a contracting homotopy $T_x^{-1}c_x$, by commutation and the canonical anticommutators.

If all diagonals vanish, the matter summand is nonzero and all $T_x$ on it are nilpotent. **Every control degree** from zero to $|X|$ has cohomology. To see this add one control at a time. With the new generator first, vectors in degree $j$ are pairs $(u,v)$ of old degrees $j,j-1$, with differential $(du,Tu-dv)$. Projection to $u$ on cohomology surjects onto the kernel of $T$ in old degree $j$, since $Tu=dv$ is exactly the lift condition. Its kernel is the cokernel of $T$ in old degree $j-1$, by subtracting a primitive of an exact $u$. The induced $T$ is nilpotent. Kernel and cokernel on a nonzero finite-dimensional space are both nonzero. Induction from zero controls proves the assertion. Finally, in each degree harmonic representatives of cohomology are exactly $\ker D\cap\ker D^\dagger$ by finite-dimensional orthogonal projection. This proves (1), even though a nonunitary reduction need not preserve the positive spectrum.

## Local joint weights without a global change of basis

Let $W_x$ be the matter sites within distance $w-1$ of $x$. All rows and columns of $A_x$ outside $W_x$ vanish. Thus any joint generalized space with $\lambda_x\ne0$ lies in $\mathbb C^{W_x}$, since a sufficiently high power of $A_x$ maps that space onto itself. Any nonzero $\lambda_z$ must have $|z-x|\le 2(w-1)$. Moreover, counting multiplicities, at most $2(w-1)$ weights can be nonzero at any one control.

For each possible first nonzero coordinate $x$, list the eigenvalues of each matrix on its own window, adding zero as an allowed label. Use distinct values in lexicographic order of real and imaginary parts. Enumerate the bounded number of tuples with first nonzero coordinate $x$ and all other nonzero entries within $2(w-1)$ of it. Compute $m_\lambda$ as the dimension of the space of vectors supported in $W_x$ satisfying
$$
 (A_z-\lambda_z I)^{2w}v=0
 \qquad (|z-x|\le 2(w-1),\ z\in X).
$$
One can use the full union of the relevant windows in this test. More distant matrices already vanish on the input vector. The power suffices because a local block has size at most $2(w-1)$ with a zero complement. Discard tuples of dimension zero. The dimension for the all-zero weight is $|Y|$ less the sum of all the other dimensions, by the direct decomposition. In particular one need not find a localized basis for this last space.

Process nonzero weights in order of their first coordinates. There are boundedly many at each position. A control constraint at $z$ uses only variables whose first coordinates lie in $[z-2(w-1),z]$. Keep their assignments for this fixed sliding window, plus the running occupation total, checking the constraint as soon as the last variable at $z$ has been assigned. Test the all-zero weight by a final scan of its possible occupations. This gives a polynomial number of states and transitions.

## Exact encoding

All local tables use constant-size polynomial tests, including the determination of the ordered distinct roots of a constant-degree characteristic polynomial, the linear-space dimensions above and the validity of each possible local assignment. For precision, express each such predicate by a fixed first-order formula over the reals in the real and imaginary matrix entries. For root labels, quantify the ordered list, require each entry to be a root and every root to appear. For nullities, test minors. Use real and imaginary parts throughout. Only a fixed number of local matrices and labels occur because $w$ is fixed. By [quantifier elimination for real closed fields](https://encyclopediaofmath.org/wiki/Elimination_of_quantifiers), each table predicate has a fixed Boolean combination of polynomial sign tests. This is a constant-size preprocessing argument for each fixed width, with no global elimination. Include $\sqrt2$ as a variable specified by $u^2=2,u>0$, so the remaining input slots can be taken to be dyadic rational coordinates.

Even binary-encoded exponents cause no expansion problem. Substituting the input sums in a fixed-degree polynomial produces only polynomially many signed dyadics with polynomial-bit numerators and exponents. To test a sign, group terms by exponent of two and split the sorted exponent list at gaps greater than $B+\lceil\log_2(N+1)\rceil+2$ for $N$ terms and numerators of absolute value below $2^B$. Within a block, after a common scaling the bit length is polynomial. The first nonzero block from the high end dominates all lower ones, since its magnitude is at least the power of two at its smallest exponent. This also supplies the initial normal-order zero tests. The algorithm is for exact support, not conditioning of a floating-point calculation.

## A genuinely overlapping family

In the alternating order $y_0,x_1,y_1,\ldots,x_\ell,y_\ell$ let $A_{x_i}$ hop from the even-indexed endpoint of $(y_{i-1},y_i)$ to its odd-indexed endpoint with unit amplitude. Adjacent matrices share a source or target, all products vanish and the nonzero matrices have Jordan blocks. They need not commute with each other's adjoints. At zero linear term all sectors have a zero mode, by (1). The program compares the criterion with exact ranks on these chains and variants with diagonal and linear terms. A triangular example uses a diagonal matrix on a separate mode. The result does not cover arbitrary cubic interactions such as a triangle of all three possible creator pairs.

## Reproduction

Run **python -B -X utf8 check.py** in this directory using the Python 3 standard library. See the [program](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). This test is limited to the specified checks.
