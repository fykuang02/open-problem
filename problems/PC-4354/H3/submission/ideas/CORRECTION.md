# Additional local operators in the middle H3 interval

The reference is the [official H3 proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling/Solution.lean) with operator conventions as in [the accompanying integer replay](../algebra/verify.py). These corrections change the ordinary positivity part of its certificate. They leave the ground-state Gram matrices and the commutator identities intact.

The middle interval has $1\le\mu\le9/4$. Write $u=(\mu-1)/(5/4)$ and let $k=0,1$ index the ordinary Gram factors called Ulo and Uhi in the source. Their respective weights are $u$ and $1-u$. Thus digit zero is active at the **upper** endpoint. Denote the two ordinary nonnegative Gram sums by $P_0$ and $P_1$. Their units here are before multiplication by the interval width code $L=20$.

## Positivity and extension

For either digit use the same real orthogonal representation $Y$ of the square group as the original factor columns. For $g=0,\dots,7$ the geometrical map is rotation by $g\bmod4$ quarter turns after reflection $x\mapsto-x$ if $g\ge4$. The action $R_g$ on operators also changes the sign of down-spin generators for odd $g$. The expectation is invariant under $R_g$. With a row vector regarded as a column $U_a$, write $O_a$ for the corresponding operator. The positive ordinary form is
$$
P_k=\sum_{a,b,g}U_a^T Y(g) U_b\,\omega(O_a^\dagger R_g O_b)
=\frac18\sum_i\omega(V_i^\dagger V_i),
\quad
V_i=\sum_{a,g}(Y(g)U_a)_i R_g O_a .
$$
Indeed expanding both factors and grouping by relative group element gives eight equal contributions. The entries of $Y(g)$ are signed permutations. Its action is implemented in the function transform of the [factor decoder](../algebra/factors.py). The first four blocks have characters $1,(-1)^{\lfloor g/4\rfloor},(-1)^g,(-1)^{g+\lfloor g/4\rfloor}$. On the last pair of blocks the coordinate pair is swapped for odd $g$, then its two coordinates are multiplied by signs given by bits $g$ of 156 and 198, respectively, with a set bit denoting a negative sign. This is the same representation checked by the original ordinary Gram calculation.

For $0\le y\le x\le2$ use four additional operators at $(x,y)$, ordered first by $x$, then $y$, then by their order here.
$$
Z_j \in \left(
c_\uparrow,\quad
c_\uparrow n_\downarrow,\quad
c_\downarrow^\dagger,\quad
n_\uparrow c_\downarrow^\dagger
\right).
$$
There are 24 rows. The group projections include all displacements in the square $[-2,2]^2$. Coincidences with an original operator are allowed since a sum of squares requires no independence.

At each node $u=j_0/N$, $N=100000$, take the two integer matrices $X$ from [corrections.json](corrections.json), one per digit, and append the rows $X_j/D$ to the corresponding original factor, with $D=2^{21}$. For each digit this replaces $P_k$ by $P_k+\Delta_k\ge0$, where
$$
D^2\Delta_k=
2D\sum_{a,j,g}U_a^T Y(g)X_j\,\omega(O_a^\dagger R_g Z_j)
+\sum_{a,j,g}X_a^T Y(g) X_j\,\omega(Z_a^\dagger R_g Z_j).
$$
The two cross terms agree by taking adjoints, replacing $g$ by $g^{-1}$ and using invariance and reality. All expectations in this identity are real. It follows that
$$
uP_0+(1-u)P_1\ge -u\Delta_0-(1-u)\Delta_1 .
\tag{1}
$$

## Integer calculation and use of the result

[delta.py](delta.py) expands the right side of (1) multiplied by $ND^2$. It uses the direct fermionic product and symmetry rules in [verify.py](../algebra/verify.py). Matrix products are computed by signed integer limbs in radix $2^{21}$. Each dot product has at most 514 terms, one factor has magnitude below $2^{29}$ and the other below $2^{21}$. Therefore the sum of absolute values is below $2^{60}$. Recombination uses Python integers. All matrix entries and limits of the split are checked. After expanding every hole projector as $1-n$, the verifier retains the five coefficients
$$
a,b,c,d,f
$$
on the identity, single-spin density, pairWord, hopWord and docWord in order. The absolute sum of all other coefficients bounds the magnitude of their contribution because every monomial has norm at most one. Replacing $f$ by $-d$ costs at most $|d+f|$ more. Subtracting these two errors from $a$ gives $a'$.

Thus the row in [drows.json](drows.json) with terminal $[a',b,c,d,-d]$ gives the following **lower** bound, with $p=\omega(\mathrm{pairWord})$, $h=\omega(\mathrm{hopWord})$ and $D_0=\omega(\mathrm{docWord})$.
$$
uP_0+(1-u)P_1\ge
\frac{a'+(7/16)b+c p+d(h-D_0)}{ND^2}.
\tag{2}
$$
The error entry is informational. It is already deducted in the first coefficient. Add the divided row to the weighted terminal row of the middle cell after dividing the original inequality by $L=20$. The original residual bound is still required. For a given state the left side of (2) is affine in $u$, and both separate appended positivity identities are valid in that state at **every** node. They use only positivity, symmetry and the specified density. Consequently the chord between two divided rows is valid between their nodes without imposing the wrong field in any ground-state test. If the trial energy cap used subsequently depends on $\mu$, its product with the interpolated coefficient must also be bounded.

Run with the pinned H03-Solution.lean and NumPy. The path may refer to the file itself or its enclosing directory.

~~~text
python -I -B ideas/delta.py PATH_TO_H03_SOLUTION
~~~

## How the rows were found

If many of the original $V_i$ nearly annihilate the state, their cross expectations with translated one-site operators are small. For trial moment values define $F_{ri}=\omega(Z_r^\dagger V_i)$ on the full square of translated probes and let $\Gamma_{rs}=\omega(Z_r^\dagger Z_s)$. For fixed values with $\Gamma$ invertible, completing the square suggests coefficients $-\Gamma^{-1}F$. In the search an approximate covariance was held fixed while varying the moments, using the energy and desired pair constraints to fix two coordinates. A least-squares calculation with a correction for the quadratic penalty selected the rows. They were restricted to the orbit representatives above with the stabilizer multiplicity divided out, then rounded to integers. The proof uses only the resulting matrices. It requires no invertibility of the physical covariance and no optimality of a numerical solution.
