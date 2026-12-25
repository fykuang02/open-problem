# A limitation of the local coding test

One needs to distinguish stability under partial resampling from approximation by a completely independent local construction. In fact [the total variation conclusion (B3)](stability.md) for the **entire** matching window can also be proved unconditionally, using only the exact row law. In particular that conclusion by itself cannot falsify the proposed limit.

More generally let $a$ be the triangular lattice spacing in a fixed open window. Approximate the true matching law $\mu_a$ in that window by any law $\nu_a$ whose restrictions to any two sets of edges at distance greater than $b_a$ are independent. We allow arbitrary variation of its one-edge probabilities. If $b_a\to0$, then
$$
           \|\mu_a-\nu_a\|_{\rm TV}\ \ge\ 1-C(b_a+a).           \tag{R1}
$$
We use only a line segment inside the window. This argument would be insensitive to how curves are connected away from that line.

## A pair of local tests with order-one covariance

The vertical dimer indicators $\eta_j$ along the line have the determinantal projection kernel $P$ in [(W4)](winding.md). In particular
$$
          |P(i,j)|=\frac{|\sin(\pi(i-j)/3)|}{\pi|i-j|}
                     \qquad (i\ne j).
$$
Fix a Lipschitz function $0\le f\le1$ supported in $[0,1]$, equal to one on $[1/4,3/4]$. At integer scale $l$ use weights $f_j=f((j-x)/l)$, and put $X_f=\sum_j f_j(\eta_j-1/3)$. The variance has an absolute upper bound independent of $l,x$ since
$$
        \operatorname{Var}X_f
        =\tfrac12\sum_{i,j}|P(i,j)|^2(f_i-f_j)^2
        \le C l\sum_{u=1}^\infty u^{-2}\min(1,u^2/l^2)\le C .
$$
This identity follows by expanding the two-edge determinants and using $P^2=P$. Let $g$ denote the translated weights with starting point $x+3l$. The quantity
$$
    B(f,g)=\sum_{i,j} f_i g_j |P(i,j)|^2
$$
is bounded above and below by strictly positive constants for all large $l$. In the two plateaus at least a fixed fraction of the pairs have difference nonzero modulo three.

We need **bounded** tests, so take $Y_f=\exp(i\theta X_f)$ with $\theta>0$ small and fixed. For any two weight vectors on disjoint supports $A,B$ the two characteristic functions satisfy
$$
 \frac{\mathbb E Y_fY_g}{\mathbb E Y_f\,\mathbb E Y_g}
 =\det\big(I-
 M_B^{-1} D_g P_{BA} M_A^{-1} D_f P_{AB}\big),                 \tag{R2}
$$
where $D_f=\operatorname{diag}(e^{i\theta f_j}-1)$ and $M_A=I+D_fP_{AA}$, with the analogous notation for $B$. This follows from the determinant expansion for occupations, cancellation of the centering phases and the block determinant identity. For bounded weights, including negative ones, the inverses are uniformly bounded by a Neumann series at small $\theta$.

For the translates above the Hilbert–Schmidt norm of $P_{AB}$ is bounded by a constant. The subtracted matrix in (R2) is therefore $O(\theta^2)$ in trace norm and its trace is $-\theta^2 B(f,g)+O(\theta^3)$ by expanding the diagonal factors and inverses. The expansion of the determinant has remainder $O(\theta^4)$ after the linear term by the exponential series bound in trace norm. Also $\mathbb E Y_f=1+O(\theta^2)$ by the variance bound and centering. We obtain
$$
        |\mathbb E Y_f Y_g-\mathbb E Y_f\,\mathbb E Y_g|
                                  \ge c\theta^2                \tag{R3}
$$
for a sufficiently small fixed $\theta$, uniformly in the length.

## Amplification along the line

Place $m$ such pairs with starting points $x_i$ at steps of $6l$. Use $l=l_0+\lceil 3 b_a/a\rceil$ with $l_0$ a sufficiently large constant. All $2m$ supports are then mutually independent under $\nu_a$ by the hypothesis applied successively to one set and the union of the remaining sets. The segment permits $m\ge c/(b_a+a)$ pairs for small $a$.

For each pair, among $Y_f,Y_g,Y_fY_g$ there is a test whose expectations under the two laws differ by at least $c\theta^2/3$. Otherwise (R3) contradicts factorization under $\nu_a$ by the triangle inequality and the unit bound. Rotate its complex phase and take its real part to obtain a real test $Z_i$ bounded by one with a positive expectation gap in the same direction for every pair.

The variance of $\sum_i Z_i$ is $O(m)$ under both laws. For the true law this follows from (R2) applied to weights on the union of the two intervals of a pair, also allowing conjugates. The squared Hilbert–Schmidt norm between the supports of pairs $i,j$ is $O(|i-j|^{-2})$ by their separation and the kernel bound. Hence the off-diagonal covariances are summable by (R2) and the trace norm bound. Under the approximating law the assertion follows from independence. Threshold the sum halfway between its two means. Each error probability is $O(m^{-1})$ by Chebyshev's inequality. This gives (R1), and also applies to the spin law by converting pairs of spins into matching indicators at a loss of $O(a)$ in the dependence range.
