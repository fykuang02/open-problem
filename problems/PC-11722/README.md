# Quadratic energy polynomials have exactly the linear asymptotic cost

For [PC-11722](https://openrsi.foundation/openrsi-physics/commons/p/PC-011722/) I obtain
$$
 \lim_{M\to\infty}M^2\lambda_2(M)
 =\lim_{M\to\infty}M^2\lambda_1(M)
 =\frac{2\pi^2 g^2}{1+g^2+h^2}.
$$
The proof works at all fixed $g\ne0$, $h$ real, including the specified mixed fields. Even the leading constant is unchanged. As a result, degree two cannot improve the bounded-ratio question over degree one. If the unrestricted cost is $o(M^{-2})$, then every successful fixed degree is at least three. The unrestricted decay and the cubic and higher cases remain open here.

## 1. The current identifies all discrete gradients

Use normalized Hilbert–Schmidt inner products, so distinct Pauli strings are orthonormal. This does not change the quotient. Label the $M-1$ allowed bonds by $1,\ldots,M-1$ and use the densities $h_i$ in the question. Write $U\circ V=(UV+VU)/2$ and center products by removing their identity part. A general trial vector has the form
$$
 A=\sum_i a_i h_i+\sum_{i,l} b_{il} (h_i\circ h_l)_{\rm centered},
 \qquad b_{il}=b_{li}.
$$
Take real coefficients and extend them by zero off the bond set. Put $d_i=a_i-a_{i-1}$ and $D_{il}=b_{il}-b_{i-1,l}$, so $i=1,\ldots,M$ for the differences.

Define $J_i=Y_i(Z_{i-1}-Z_{i+1})$. Direct commutation gives $[h_{i-1},h_i]=igJ_i$, hence
$$
 R:=\frac{[H,A]}{ig}=\sum_i d_i J_i+2\sum_{i,l}D_{il}\,J_i\circ h_l.      \tag{1}
$$
The exterior neighbors $0,M+1$ are included. Products in (1) retain precisely one $Y$, always at $i$. Indeed the terms in $h_l$ involving $i$ anticommute with each constituent of $J_i$ and vanish under symmetrization. A transverse letter at a neighboring $Z$ likewise vanishes.

The following individual Pauli coefficients of $R$ are useful:

* $Y_iZ_{i-1}$ has coefficient $d_i$. Canceling the neighbor in a two-$Z$ bond would leave a site at distance two, or require the forbidden bond through $i$.
* For $l\notin\{i-1,i\}$ use the marker $s=i-1$ if $l>i$ and $s=i+1$ otherwise. The string $Y_i Z_s Z_l Z_{l+1}$ has coefficient $2(i-s)D_{il}$. Its opposite-side marker and its adjacent two-$Z$ pair fix the assignment, even for the closest allowed bond.
* The strings $Y_i X_{i-1} Z_{i+1}$ and $Y_i X_{i+1} Z_{i-1}$ have coefficients $-g(D_{i,i-2}+D_{i,i-1})$ and $g(D_{i,i}+D_{i,i+1})$, respectively.

These disjoint tests recover the omitted near entries using the already tested outer entries. Squaring and using $(u-v)^2\le2u^2+2v^2$ gives a constant independent of $M$ with
$$
             \sum_i d_i^2+\sum_{i,l} D_{il}^2\le C_g\|R\|^2.                \tag{2}
$$
This also proves independence of the trial columns. The zero extension removes all constant null arrays.

## 2. A compactness reduction

Set $\chi=1+g^2+h^2$. The linear subspace is diagonalized by the Dirichlet sine modes. Indeed
$$
 \left\|\sum a_i h_i\right\|^2
 =\sum_i a_i^2+\frac{\chi-1}{4}\sum_i(a_i+a_{i-1})^2,\qquad
 \left\|\sum d_iJ_i\right\|^2=2\sum_i d_i^2.
$$
The quotient is minimized by the first sine, and equals
$$
 \lambda_1(M)=\frac{4g^2(1-\cos(\pi/M))}
 {1+\frac{\chi-1}{2}(1+\cos(\pi/M))}.
$$
This gives the required upper bound.

Normalize minimizers of the quadratic space to $\|A\|=1$. By (2) and the upper bound,
$\sum d_i^2+\sum D_{il}^2=O(M^{-2})$. Dirichlet Poincaré on each zero-ended line bounds $\sum a_i^2+\sum b_{il}^2=O(1)$. Symmetry also controls differences in the second coordinate.

On the mesh $1/M$, interpolate the node values $\sqrt M a_i$ on the unit interval and $M b_{il}$ on the unit square, including the zero boundary. Along any subsequence one can extract a further subsequence with strong $L^2$ limits $f$ and $B$ in $H^1_0$ of the respective domains, with $B$ symmetric. Here and below limits are taken on such a subsequence. Explicitly, the linear and piecewise bilinear interpolants have bounded $H^1$ norms by the difference estimates. For example the horizontal derivative is linear interpolation in the vertical variable of $M^2D_{il}$ and its squared integral is at most $M^2\sum D_{il}^2$. Compact embedding gives the claimed convergence. Replacing interpolants by step functions using one corner per mesh cell changes the $L^2$ norm of their difference by $O(M^{-1})$, by the same estimates. The step arrays $M^{3/2}d_i$ and $M^2D_{il}$ converge weakly to $f'$ and $\partial_1 B$, respectively, by summation by parts against smooth tests and boundedness. Fixed lattice shifts of the step arrays have the same limits, extending by zero. In particular, for every fixed $c$,
$$
                  \sum_{|i-l|\le c} b_{il}^2=o(1).                          \tag{3}
$$
This follows from the strong convergence and vanishing area of the diagonal strip. An analogous statement about the gradient energy is neither needed nor assumed.

## 3. The denominator

The synthesis map from the coefficient arrays to the centered operator has uniformly bounded norm. Each column expands into boundedly many bounded Pauli coefficients. Conversely any nonidentity string can occur in only boundedly many columns. For touching bonds, all sites lie within a fixed distance of any surviving site. For disjoint bonds, each contributes at least one visible letter. This finite overlap proves the bound by Cauchy–Schwarz.

By (3) one can delete $|i-l|\le6$ in the quadratic part at cost $o(1)$ in norm. In the remaining pairs the two Pauli clusters are separated. They are orthogonal to linear columns. A nonzero inner product of two surviving product columns requires pairwise matching of the clusters, either directly or after interchange. Consequently their Gram form on symmetric coefficients is twice the tensor square of the linear Gram matrix, restricted to those pairs. The linear Gram matrix has diagonal $1+(\chi-1)/2$ and nearest off-diagonals $(\chi-1)/4$. Restoring the deleted pairs in this bounded Gram form costs $o(1)$. Fixed shifts of the coefficient functions have identical strong limits, so
$$
                   1=\chi\|f\|_2^2+2\chi^2\|B\|_2^2.                      \tag{4}
$$

## 4. A sharp lower bound from separated strings

Use the two linear current strings at each $i$. For $|i-l|>6$, take both neighboring markers $Z_{i\pm1}$ alongside $Y_i$, testing separately the distant letters $Z_l Z_{l+1}$, $X_l$ and $Z_l$. All are distinct from the linear strings and each other. Their coefficients, up to the marker sign, are $2D_{il}$, $g(D_{il}+D_{i,l-1})$ and $h(D_{il}+D_{i,l-1})$. Thus
$$
 \|R\|^2\ge 2\sum_i d_i^2+
 8\sum_{|i-l|>6}\left[D_{il}^2+\frac{\chi-1}{4}
                       (D_{il}+D_{i,l-1})^2\right].
$$
One may take $1\le i,l\le M$ in the last sum. Excluding a fixed number of diagonals preserves the weak limits of the bounded step derivatives: their pairing with a fixed $L^2$ function over the shrinking strip goes to zero. Weak lower semicontinuity now yields
$$
 \liminf M^2\|[H,A]\|^2\ge
 2g^2\|f'\|_2^2+8g^2\chi\|\partial_1 B\|_2^2
 \ge 2g^2\pi^2\big(\|f\|_2^2+4\chi\|B\|_2^2\big).
$$
The last step is the Dirichlet inequality along each interval. Comparison with (4) proves the result, since the lower bound is at least $2g^2\pi^2/\chi$ and the sine achieves that limit. Equality also forces $B=0$ and $f$ a first sine up to normalization and sign. Thus even sequences attaining the asymptotically optimal leading coefficient have vanishing quadratic part in norm.

## Context and checks

[Slowest local operators in quantum spin chains](https://arxiv.org/pdf/1410.4186) studies nonlinear energy spaces numerically. [Local vs. translationally-invariant slowest operators](https://arxiv.org/abs/2302.07995) discusses the distinction between the two variational classes. The conclusion above concerns the block-local problem. It does not extrapolate the finite-size cubic exponent.

Run `python -I -B check.py` with NumPy and SciPy. The [output](output.txt) gives linear and quadratic finite-section eigenvalues scaled by $M^2$. The script builds Pauli expansions, tests the coefficient extraction and compares the linear eigenvalue to the explicit expression. The limiting argument uses no finite-size fit.
