# PC-90733 · A volume-uniform pointwise lower bound for attractive Hubbard pairs

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090733/) · [Community statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/5722)

On the even square tori of the question with unit hopping, $N_\uparrow=N_\downarrow=L^2/4$ and attraction $U>0$, write $r$ for the graph distance from $x$ to $y$. For each $\beta_*>0$ there is a finite $C=C(U,\beta_*)$ such that
$$
\Gamma_{L,\beta,U}(y-x)\ \ge\
\exp[-C r\log(2+r)]\qquad (r\ge1,\ \beta_*\le\beta\le\infty).
\tag{1}
$$
The same bound passes to the fixed-distance lower limit. The constant does not stay controlled at zero attraction. The tail is summable, so this does **not** prove any of the requested milestones, which require long-range order or a nonsummable power. It rules out exact nodes and arbitrarily fast tails such as a Gaussian, uniformly down to zero temperature.

The mechanism is to turn a small pair correlation into smallness of one-spin matrix elements with many prescribed density measurements, then use their imaginary-time derivatives to transport one endpoint to a nearest neighbor. We give the quantitative continuation step because qualitative positivity in each finite box would not suffice.

## 1. A strictly positive reference bond

Use the real occupation bases of the two fixed-number spin sectors. Let $A=c_x^\dagger c_y$ in one sector. Even bilinears act independently, and
$$
F^2=\langle A\otimes A\rangle=\Gamma(y-x)/2
$$
by the fermionic signs and reality. Below, angular brackets without a subscript use the full Gibbs state. Write $H=D-T$ where $D$ is the centered interaction and $T$ the sum of both orientations and both spins on all nearest-neighbor bonds, with positive hopping coefficient in $T$.

Let $V=L^2$. The function $\log\operatorname{Tr} e^{-\beta(D-t T)}$ is convex in $t$. At $t=1$ it is bounded below by the log partition function keeping only a perfect matching of horizontal bonds. Indeed, conjugate by independent common signs on the two spins at each dimer and average. Every other hop disappears and convexity gives the bound.

On the matching, choose the orbital ordering within each spin to make each dimer adjacent. Every allowed hop then has positive matrix element in $T$. Set $a=\beta_*$. For any occupation state with unequal **up** occupations on one dimer, its diagonal heat kernel on the dimer at time $a$ is at least the atomic diagonal times $1+c$, $c=a^2 e^{-aU}/2$. Keep the zero-hop path and the two-hop up return, whose intermediate interaction increase is at most $U$. All omitted terms in the time-ordered expansion are nonnegative. Repeating this for $\lfloor\beta/a\rfloor$ time slices with returns to the same state and retaining the atomic path on the remainder multiplies these gains. Fixed total spin populations are preserved.

Under the atomic canonical weight, the up set alone is uniform by site permutations. The expected number of mismatched dimers is
$$
\frac V2\,\frac{2(V/4)(3V/4)}{V(V-1)}\ge 3V/16 .
$$
Jensen's inequality and the secant slope from zero to one therefore give
$$
\langle T\rangle\ge \frac{3V}{32a}\log(1+c).
$$
By symmetry every oriented one-spin nearest-neighbor expectation equals $\langle T\rangle/(8V)\ge b_0>0$. This is uniform for $\beta\ge a$.

## 2. Inserting density projections at a controlled cost

Drop an additive constant and write
$$
H=-T-\lambda\sum_{i,p}J_{i,p},\qquad
\lambda=U/2,\qquad J_{i,p}=p_i\otimes p_i,\quad p_i=n_i\ \text{or}\ 1-n_i .
$$
The ordered Dyson expansion in the jumps $J$ is a positive measure $d\mu$ on marked time lists (including the empty list), with weight $\lambda^m$ times ordered Lebesgue measure and a sum over marks. Each path contributes $K\otimes K$ to the heat kernel with $K$ the one-spin product of free propagators and projections. In particular
$$
Z=\int(\operatorname{Tr}K)^2\,d\mu,\qquad
ZF^2=\int(\operatorname{Tr} A K)^2\,d\mu.
$$

Set $B=A\otimes 1$. Prescribe a jump label for each of $k$ disjoint time intervals of equal length $h$ on the thermal circle, avoiding the cut at zero where $B$ sits. Let $W(t_1,\ldots,t_k)$ be the normalized full Gibbs time-ordered correlation with these jumps and $B$. Then
$$
\frac1{h^k}\int_{\rm box}|W(t)|\,dt
\le F\left(1+\frac1{\lambda h}\right)^{k/2}.
\tag{2}
$$
To see this, integrate against any real multiplier bounded by one. Expanding all other jumps marks one existing jump of the prescribed label per interval, at cost $\lambda^{-k}$. The marked sum of multipliers is bounded in absolute value by $\prod_j N_j$, with $N_j$ the matching count. Cauchy–Schwarz using the two squares above leaves the second moment of that product under $(\operatorname{Tr}K)^2d\mu/Z$. Expand $N_j^2=N_j(N_j-1)+N_j$. Marking distinct jumps converts every joint factorial moment to full Gibbs insertions. Each normalized trace is at most one in modulus by Schatten Hölder on the heat factors and the contraction norms of the projections. The moment is thus bounded by $[(\lambda h)^2+\lambda h]^k$. Taking the multiplier to be the sign proves (2).

## 3. From ordered times to words at zero

The following consequence of (2) will be used with a fixed positive tolerance parameter $B_0$. For any word of $k\ge1$ factors on the two sides of $B$, each factor a $J$ or $[H,J]$, its Gibbs expectation has modulus at most
$$
F\exp[C_1 k\log(2+k)]+e^{-B_0 k}.
\tag{3}
$$
Constants may depend on $U,a,B_0$ only. The same bound with no error and factor one holds for the empty word by the two squares.

For the proof, keep the specified ordering. Give the factors to the left positive times in decreasing order and the factors to the right negative times in decreasing order. Negative times designate the end of the thermal period, by cyclicity. Use $J(t)=e^{tH}Je^{-tH}$. As analytic functions of the times the ordered product with $B$ gives $W$ on the ordered box, and the desired word is the Taylor coefficient at zero with each exponent zero or one.

There exists $R>0$ independent of volume and temperature such that $\|\operatorname{ad}_H^m J\|\le m! R^{-m}$. Indeed the sum of norms of terms meeting a given site is bounded by a constant $D_0$. Starting at one site, a nonzero sequence of commutators can add at most one site per step by even locality. At step $j$ the norm sum costs at most $2jD_0$. Thus every coefficient of the product of total degree $m$ has modulus at most $R^{-m}$. Truncate at total degree $D=4k$ on $|t_j|\le\rho<R/4$. The uniform remainder is at most
$$
2^{k+1}(2\rho/R)^{4k+1}
$$
by counting multi-indices. Also take $\rho<\min(a/4,1)$. Choose the intervals in the prescribed order within $[-\rho,\rho]$, each of length $h=\rho/(2k)$.

For clarity, a coefficient of total order at most $k$ of this polynomial is bounded by
$$
C_2^k k^{4k}\rho^{-k}
\quad\text{times its mean absolute value on the box.}
$$
In coordinates $u=t/\rho$ use the orthonormal shifted Legendre products for the uniform probability on the box. For a univariate factor of degree $m$ the supremum there is at most $\sqrt{2m+1}$. Its coefficient sum in $u$ is at most $(C_3 k)^m$ by the three-term recurrence and the affine substitution, whose coefficients are $O(k)$. Both bounds equal one at degree zero. Multiply over factors, use the total degree bound and at most $2^{5k}$ products, and rescale the requested coefficient. This proves the estimate.

Take $\rho=c_1(2+k)^{-3}$. After multiplication by the coefficient bound, the remainder is at most $e^{-B_0 k}$ by choosing $c_1$ small enough, since $k^{4k}\rho^{3k}\le c_1^{3k}$. The contribution from (2) is at most the first term of (3). This proves (3) with no dependence on the length of the thermal circle beyond the lower bound.

## 4. Moving the endpoint

At each site $N_i=n_{i\uparrow}+n_{i\downarrow}=1+J_{i,n}-J_{i,1-n}$. For adjacent sites the spin-summed hopping $T_{ij}$ is, up to sign, $[N_i,[H,N_j]]$. Thus it is a fixed linear combination of words with exactly two factors as in (3). Its eigenvalues belong to $\{-2,-1,0,1,2\}$. The unitary $\exp(i\pi T_{ij}/2)$ is a polynomial of degree at most four by interpolation. It swaps the two orbital labels of each spin up to a phase on the corresponding fields. The adjoint works in the same way.

Use $r-1$ such swaps along a shortest path to move $y$ adjacent to $x$ without touching $x$. Conjugating $B$ gives the reference oriented bond up to a phase. The expansion has word length at most $16(r-1)$ and coefficient absolute sum at most $C_4^r$ for a fixed constant. To make the tolerance in (3) uniform even for short words, take the truncation degree $4K$, interval width $\rho/(2K)$ and $\rho=c_1(2+K)^{-3}$ with $K=16r$ for every $k\le K$. All bounds hold with $K$ replacing $k$ on the right, since the same counting estimates are upper bounds. The empty word uses Cauchy–Schwarz directly.

Choose $B_0$ large enough that $C_4^r e^{-16 B_0 r}<b_0/2$ for all $r\ge1$. The reference lower bound now gives $F\ge (b_0/2) C_4^{-r}\exp[-C_1 K\log(2+K)]$. This proves (1) after adjusting the constant. For each fixed box take $\beta\to\infty$ to obtain the normalized ground projection as well.

## Scope and checks

[Paiva et al.](https://arxiv.org/abs/cond-mat/0403397) study pairing numerically. [Koma and Tasaki](https://arxiv.org/abs/cond-mat/9709068) prove power-law upper bounds. Our argument spends a factor growing with path length at each continuation step and supplies no inverse-power floor. The neighboring questions [#7734](https://github.com/OpenRSI-Foundation/physics-commons/issues/7734) and [#6391](https://github.com/OpenRSI-Foundation/physics-commons/issues/6391) concern respectively three-dimensional antiferromagnetism and a bilayer ground state.

[Matrix checks](check.py) use a small periodic graph outside the square convention to exercise the sign, derivative and swap identities in a canonical trace. Run `python -B -I -X utf8 check.py` with a single BLAS thread and compare [the record](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
