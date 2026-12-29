# H5 · Ordered subspaces in every crystal momentum sector

Use the notation and hypotheses of [DISTANCE.md](DISTANCE.md). The
translation group $G=(\mathbb Z/M\mathbb Z)^2$ acts by **plaquette**
translations $U_z$, including the signs from the permutation of fermion
modes. Take the induced exterior-algebra representation, so these are
real unitaries with the exact group law. For each allowed momentum
$k\in (2\pi/M)G$ let

$$
 \Pi_k=\frac1V\sum_{z\in G}e^{-ik\cdot z}U_z .
$$

For all sufficiently small fixed $s$ and all sufficiently large even
$M$, **each** $\operatorname{ran}\Pi_k$ contains a subspace
$\mathcal L_k$ with both exact spin counts $N_0$, dimension at least
$\exp(bV/m)$, and spectral support in $[E_0,E_0+C\epsilon V]$.
Every complex unit vector in this subspace satisfies (1) and (2) of
[DISTANCE.md](DISTANCE.md) simultaneously throughout
$|t|\le\tau\ell/s^2$. The positive constants and volume threshold are
uniform in $k$. For $k=-k$ modulo $2\pi$ the subspace can have a real
orthonormal basis. The assertion applies separately at each momentum.
It does not assert either bound for superpositions between distinct
momenta.

## 1. Three rows and three columns

Use the aligned translation invariant input $\rho_0$ and the box
construction of [DISTANCE.md, Section 2](DISTANCE.md). Keep the reserved
vertical strip of width $\lceil p M\rceil$ with $p=16D/m$, and reserve
three horizontal rows as well. Tile the remaining rectangle by the same
$m\times m$ boxes. The fraction outside boxes now satisfies

$$
 p\le f\le p+(2m+4)/M\le2p
$$

for all large $M$ at fixed $s$. Choose three consecutive columns inside
the strip. Call the row and column index sets $I$ and $J$, respectively.
The union of the selected rows and columns has $r=6M-9$ plaquettes.
On these plaquettes impose pure local states as follows.

| Location | Local state |
| --- | --- |
| Row in $I$, column outside $J$ | $g_2$ |
| Row outside $I$, column in $J$ | $g_4$ |
| Row in $I$, column in $J$ | vacuum |

Denote by $F$ the product of these $r$ local rank-one projections with
identity elsewhere. The three labels have different charges, hence are
orthogonal. Each projection is even.

For any two distinct translates of this pattern, **at least three**
plaquettes are constrained in both and carry different labels. Indeed,
if the row sets differ, take a row in the first set but outside the
second. At the three columns of the second pattern, the second label is
$g_4$ and the first is $g_2$ or vacuum. If the row sets agree, the
column sets differ because a consecutive triple in a sufficiently large
cyclic group has no nontrivial shift fixing it. At a column in the first
set but outside the second, the three selected rows have labels vacuum
and $g_2$. Thus for $F_z=U_z F U_z^\dagger$,

$$
 F_z O F_{z'}=0\qquad(z\ne z')
 \tag{1}
$$

whenever $O$ is supported on at most two plaquettes. At least one
disagreement lies outside the support, where both local projections
commute with $O$. This argument uses support in the fermionic algebra
and works in any occupation ordering.

## 2. Repair the counts away from the pattern

Take the product state $\omega$ of the specified pure labels, reduced
states of $\rho_0$ on the boxes, and the single-plaquette mixture
$\sigma=P_i/2$ on all other plaquettes. Thus $F\omega F=\omega$.
The two groups of nonvacuum labels have equal size $3(M-3)$, so the
total count on the pattern is

$$
 n_F=9(M-3)=3r/2-27/2
$$

for each spin. By [DISTANCE.md, Sections 1–2](DISTANCE.md),

$$
 \begin{aligned}
 \|\omega\|&\le 2^{-16DV/m+r},\\
 |\langle N_\sigma\rangle_\omega-N_0|&\le DV/m^2+27/2,\qquad
 \operatorname{Var}_\omega(N_\sigma)=O(m^2V),\\
 \langle H\rangle_\omega&\le E_0+O(\epsilon V)+O(1).
 \end{aligned}
$$

In the energy estimate, the nine vacuum cells have bounded total
$K_i$ cost, all other labels have zero $K_i$ cost, and the shift in
the total chemical potential term from the labels is bounded. All
hopping cuts are already counted in $O(fV+V/m)$ cut terms, each of
original expectation $O(s^2)$.

For an operator $O$ write
$\overline O=V^{-1}\sum_z U_z^\dagger O U_z$. As in Section 2 of
[DISTANCE.md](DISTANCE.md), the translation **averages of the tests**
have lower bound $\gamma=u^2/16$ in $\omega$ for

$$
 O=\operatorname{Re}(D_i^\dagger D_j)
 \quad(d_\infty(i,j)\ge m),\qquad
 O=D(w)^\dagger D(w)
 \quad(w_i\ge0,\ \textstyle\sum_i w_i=1).
 \tag{2}
$$

Indeed every label has zero one-point expectation of $D_i$, as does
$\sigma$. The chance that the two separated sites land in different
boxes is at least $1-2f$ under a uniform translation, and the translated
mean of each $D_i$ is $(1-f)\alpha$. Cauchy–Schwarz in the translation
mixture gives the weighted bound. We keep $\omega$ itself supported
on $F$ for the next step.

Dephase both total counts and condition on
$|n_\sigma-N_0|\le 2DV/m^2$ for each spin. The constant offset $27/2$
is less than $DV/(2m^2)$ for all large $M$ at fixed $s$. Chebyshev's
inequality gives discarded mass $o(1)$. The energy per plaquette and
all the averaged tests in (2) change by $o(1)$ uniformly, since they
preserve both counts and have bounded norms.

On each retained sector use the normalized addition or removal maps of
[DISTANCE.md, Section 3](DISTANCE.md), restricted to the $4(V-r)$
modes of the chosen spin outside the labels. The target there is
$N_0-n_F$ per spin. The denominator is the current count on that
complement for removal, or its current number of vacancies for addition.
Either is at least $V$ in the direction used for large $M$, since
$r=O(M)$. The maps are trace preserving on the indicated input sector
and preserve support on $F$. In the expectation estimate by commuting
a test past a single mode, the complement number operator acts as a
scalar on the input. The test need not preserve the complement count.
Thus a bounded even test on at most two plaquettes costs $O(1/V)$ per step,
as do the averaged tests and $H/V$ by summing their local terms. Each
step multiplies the operator norm of positive inputs by at most four.

The repaired state $\omega_*$ therefore has both exact counts, support
on $F$, energy at most $E_0+C_2\epsilon V$ and both averaged bounds
at least $3\gamma/4$ for sufficiently small $s$ and large $M$. Its
norm satisfies

$$
 \|\omega_*\|\le
 (1+o(1))(4V+1)^2\,4^{4DV/m^2}\,2^{-16DV/m+r}.
 \tag{3}
$$

Here $4DV/m^2$ bounds the total number of repair steps on any branch,
and the polynomial counts all possible incoming sectors.

## 3. Exact momentum and spectral projection

With $O=I$ in (1), different translates have orthogonal supports.
Hence $\operatorname{Tr}(\omega_*\Pi_k)=1/V$ for every $k$. The
normalized state $\omega_k=V\Pi_k\omega_*\Pi_k$ satisfies

$$
 \operatorname{Tr}(\omega_k O)
    =\operatorname{Tr}(\omega_* \overline O)
 \tag{4}
$$

for every sum of terms supported on at most two plaquettes. Expand
both copies of $\Pi_k$ with opposite phases using self-adjointness.
The terms with different translates vanish by (1), while each matching
pair has phase one. This proves (4) for $H$ and every test in (2),
including any weighted test by expansion into pair summands.

Now project onto the exact canonical spectral interval
$[E_0,E_0+C\epsilon V]$ and renormalize as in
[DISTANCE.md, Section 3](DISTANCE.md). The spectral projection commutes
with $\Pi_k$ and preserves the counts. The energy estimate gives a
discarded mass at most $C_2/C$. For sufficiently large fixed $C$, the
trace norm estimate retains both bounds at least $\gamma/2$ uniformly
in $k$ and the tests. For self-conjugate $k$, average with the complex
conjugate as well. Only then is $\Pi_k$ real, and in these sectors the
averaging preserves the support and the expectations of the real tests.
Call the resulting state $\rho_k$. Since momentum projection multiplies
the norm by at most $V$ and energy projection by at most
$(1-C_2/C)^{-1}$, (3) gives

$$
 \|\rho_k\|\le \exp(-8DV/m)
 \tag{5}
$$

for small $s$ and all large $M$ at fixed $s$. In fact
$16\log 2-4(\log 4)/m>9$ for large $m$, and $r=O(M)=o(V/m)$ at fixed
$s$. No locality of the spectral projection is required. Equation (4)
was applied before that projection.

## 4. Simultaneous control in the subspace

Any vector in a fixed momentum sector has a translation invariant
density matrix, also after time evolution. For the projected tests
it suffices to control the $V$ Hermitian observables

$$
 A_d=V^{-1}\sum_i \operatorname{Re}(D_i^\dagger D_{i+d}),
 \qquad d\in G ,
$$

including $d=0$. In particular, the expectation of the weighted test
is exactly $\sum_{i,j}w_i w_j\langle A_{j-i}\rangle$.

We construct a subspace in the joint momentum, count and energy range
on which every unit vector has

$$
 \left|\langle A_d\rangle-\operatorname{Tr}(\rho_k A_d)\right|
 \le\gamma/8\qquad(d\in G).
 \tag{6}
$$

Use the successive exclusions of [DISTANCE.md, Section 5](DISTANCE.md)
with these $V$ tests alone. After choosing a vector $\xi$, exclude
its span and the projections of $A_d\xi$ to the joint range. Work over
the complex field, or over the reals when $k=-k$ since all these
projections and tests can then be taken real. Before
$\lfloor\exp(2DV/m)\rfloor$ choices the total excluded mass in $\rho_k$
is bounded by $(1+V)\exp(2DV/m)\|\rho_k\|=o(1)$ by (5). The normalized
remaining compression has expectations within $\gamma/16$ of those
in $\rho_k$ and norm at most $2\exp(-8DV/m)$.

In its orthonormal eigenbasis, superpose the eigenvectors with
coefficients the square roots of their eigenvalues times independent
random signs. The mean of each expectation is that of the compression,
and its variance is at most $4 R^4\exp(-8DV/m)$ by the sign calculation
in [DISTANCE.md, Section 5](DISTANCE.md). This works also for a complex
eigenbasis because each unordered off-diagonal pair contributes twice
the real part of its matrix element times its coefficient. Chebyshev's
inequality and a union bound give one vector within $\gamma/16$ of all
the compressed expectations. This proves (6) for each chosen vector.
All cross matrix elements vanish by the exclusions, proving (6) for
every complex unit vector in the span. We can take $b=D$.

The projected tests (2) now have expectation at least $3\gamma/8$
in each such vector. The absolute derivative estimate (9) of
[DISTANCE.md](DISTANCE.md) applies to every $A_d$ for the entire
evolution. Using translation invariance of each evolved vector state
and the weighted formula above, both projected bounds stay at least
$\gamma/4$ on $|t|\le\tau\ell/s^2$ for a uniform $\tau>0$. The same
invariance and (4) of [DISTANCE.md](DISTANCE.md) give $q_i=O(s^2)$
at every site and time. Returning to the physical $B_i$ costs at most
$O(s)$ in each lower bound by [DISTANCE.md, Section 4](DISTANCE.md),
including the one-sided diagonal estimate. This proves the assertion,
for example with $c=\gamma/8$.
