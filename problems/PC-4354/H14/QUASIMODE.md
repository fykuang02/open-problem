# H14 · Each vertex in a shrinking total-energy interval

We use the exact spin counts, $V=L^2$, $6\mid L$ and the **unperturbed**
Hamiltonian $H$ of [the main note](README.md). Let $\mathsf Q^{\rm raw}$ be
the Hermitian annular observable before normal subtraction, and let
$\mathsf C_L$ be the positive charge observable of
[Section 3 of DISTANCE.md](DISTANCE.md). Its expectation tends to zero
exactly when condition (5) there holds, by positivity and summability.
Throughout, $P,Q$ denote expectations with the normal subtraction included
in $Q$. Its difference from $Q^{\rm raw}$ is uniformly $O(1/V)$.

## 1. Result

Let $L\ll w_L\ll V$ and $L^{-1/2}\ll\tau_L\ll 1$, where $a_L\ll b_L$
means $a_L/b_L\to0$. For **each** of the three vertices
$$
 (m^2,m^2),\qquad (0,c_-m^2),\qquad (0,c_+m^2)
$$
there exist unit vectors $\psi_L$ with the prescribed counts,
$\langle\mathsf C_L\rangle\to0$ and $(P,Q)$ tending to that vertex, with
spectral support in an interval
$$
 I_L\subset [E_0(L),E_0(L)+w_L],\qquad |I_L|\le 2\tau_L .
$$
In particular, with $\bar E_L=\langle H\rangle_{\psi_L}$,
$$
 \|(H-\bar E_L)\psi_L\|\le\tau_L .
$$
This is an absolute error in **total energy**. The interval can depend on
the vertex. We do not infer a common shrinking interval for the entire
triangle. The excess per site tends to zero. The proof gives no vanishing upper bound on the total energy excess of the center. Section 5 gives a separate conditional result for
exact eigenvectors.

## 2. Local double commutators

For $A=\mathsf P,\mathsf Q^{\rm raw},\mathsf R,\mathsf C_L$ one has
$$
 \|[A,[H,A]]\|\le K_A/V,\qquad
 K_{\mathsf P}=K_{\mathsf Q^{\rm raw}}=K_{\mathsf R}=3584,\qquad
 K_{\mathsf C_L}=6144. \tag{1}
$$
Here $\mathsf R$ is the positive weighted sum of nonzero grid pair modes
from the main note. These bounds hold before compression to any energy
interval.

Write $A$ as a sum of even terms, each on at most $s$ sites. The sum of
their norms for terms touching a given site is bounded by $b/V$.
For the three pair observables we may take $s=b=4$. To see this, expand
each $\Delta_x^\dagger\Delta_y$ into 16 products of two normalized bond
singlets, with absolute coefficients $1/16$. Each product has norm at
most one by the bond norm in [verify_local.py](verify_local.py). The
absolute coefficients, including the averaging factors, have total mass
one or less and are translation invariant. Counting site incidences gives
the claimed bound even for coincident endpoints. For $\mathsf R$ one may
keep all grid indices separately, since their weights sum to one. For
$\mathsf C_L$ use terms $n_xn_y$ of norm at most four in the analogous
expansion, giving $s=2$, $b=8$.

The onsite terms of $H$ have total norm sum $4V$ and support size $u=1$.
The hopping terms, grouped by undirected bond and summed over spins, have
total norm sum at most $4V$ and $u=2$. For a particular term of $H$, the
first commutator only uses terms of $A$ meeting that support, of combined
norm at most $ub/V$. The union then has at most $s+u-1$ sites, so the
second commutator uses combined norm at most $(s+u-1)b/V$. This relies on
commutation of disjoint even operators. Including both factors of two
from the commutators, each group contributes at most
$$
 16u(s+u-1)b^2/V .
$$
For pairs the two numerators are $1024$ and $2560$. For charge the onsite
terms commute and the hopping numerator is $6144$. This proves (1).

## 3. Energy localization at small cost

Fix $W>0$. Let $\Pi$ project onto $[E_0,E_0+W]$ at the prescribed counts.
Write $H_\Pi,A_\Pi$ for the restrictions of the compressions to its range.
Then
$$
 \|[H_\Pi,A_\Pi]\|\le\sqrt{2K_A W/V}. \tag{2}
$$
Indeed, for any unit $\psi$ in the range, the function
$g(t)=\langle\psi,e^{-itA}(H-E_0)e^{itA}\psi\rangle$ is nonnegative
because $A$ preserves both counts. Also $g(0)\le W$ and
$|g''(t)|\le K_A/V$ by (1). Thus $W+tg'(0)+K_A t^2/(2V)$ is nonnegative
for all real $t$. Its discriminant gives the bound on $|g'(0)|$. Since
$\Pi$ commutes with $H$, this derivative is the expectation of the
Hermitian $i[H_\Pi,A_\Pi]$, yielding (2). The second derivative here uses
the original operators, so no estimate on a compressed double commutator
is presumed.

On this range take the real filter
$$
 f(s)=\tfrac{\sqrt{15}}4(1-s^2)_+,\qquad
 F_x=\tau^{-1/2} f((H_\Pi-x)/\tau),\qquad \tau>0 .
$$
Its squared $L^2$ norm is one and that of its weak derivative is $5/2$.
The zeros at $\pm1$ remove boundary terms. The spectral theorem gives
$\int_{\mathbb R}F_x^2\,dx=I$. We claim
$$
 \left\|\int_{\mathbb R} F_x A_\Pi F_x\,dx-A_\Pi\right\|
 \le \frac{\sqrt{5K_A W/V}}{\tau}. \tag{3}
$$
For the unitary Fourier transform with kernel
$(2\pi)^{-1/2}e^{-its}$, the integral before subtraction equals
$$
 \int_{\mathbb R}|\widehat f(t)|^2
 e^{itH_\Pi/\tau} A_\Pi e^{-itH_\Pi/\tau}\,dt .
$$
Indeed in any energy matrix entry the scalar multiplier is the
autocorrelation of $f$ at the energy difference divided by $\tau$, by
Plancherel. Differentiating the conjugation bounds the norm of its
change by $|t|\|[H_\Pi,A_\Pi]\|/\tau$. Cauchy–Schwarz and Plancherel give
$\int |t|\,|\widehat f(t)|^2dt\le\|f\|_2\|f'\|_2=\sqrt{5/2}$. Combining
with (2) gives (3).

## 4. Selecting a pure branch

Put $W_L=\sqrt{L\min(w_L,V\tau_L^2)}$. Then $L\ll W_L\ll w_L$ and
$W_L\ll V\tau_L^2$. Use the pure vector $\phi_L$ for the desired vertex in
the window of width $W_L$ from [DISTANCE.md](DISTANCE.md). The outcomes
$x$ with probability measure $\|F_x\phi_L\|^2 dx$ give normalized vectors
$F_x\phi_L/\|F_x\phi_L\|$ wherever this norm is nonzero. They are pure
and supported in the intersection of the original window with
$[x-\tau_L,x+\tau_L]$. By (3) the averaged expectations of
$\mathsf P,\mathsf Q^{\rm raw},\mathsf C_L$ change by $o(1)$.

Let $\epsilon_L$ be the resulting mean charge expectation. Discard
outcomes with charge expectation above $\sqrt{\epsilon_L}+1/L$. Their
probability is at most $\sqrt{\epsilon_L}=o(1)$, so conditional means of
the bounded observables on the retained set have the same limits. Every
sequence of retained vectors satisfies the charge condition and lies in
a window with vanishing energy density excess. All its cluster points for
$(P,Q)$ belong to the triangle of [DISTANCE.md](DISTANCE.md).

For the three vertices in the order of Section 1 use the scores
$$
 P,\qquad P-Q^{\rm raw},\qquad Q^{\rm raw}-P .
$$
Each corresponding limiting linear functional has a unique maximizing
point in the triangle, since $c_-<0<c_+$, with a singleton if $m=0$.
For each $L$ choose a retained outcome whose score is at least its
conditional mean minus $1/L$. Every cluster point must then maximize
the limiting functional. This proves convergence to the desired vertex.
The energy variance is no larger than the second moment about the
interval midpoint, proving the stated residual bound.

## 5. A sufficient condition for exact eigenvectors

Write $\mathcal D_H(A)=\sum_\lambda P_\lambda A P_\lambda$ for dephasing
in the exact-count sector, keeping entire degenerate energy eigenspaces.
For each of $A=\mathsf P,\mathsf Q^{\rm raw},\mathsf C_L$, assume
$$
 \sup_{I\subset [E_0,E_0+w_L],\, |I|\le 2\tau_L}
 \|\Pi_I(A-\mathcal D_H(A))\Pi_I\|\longrightarrow0 , \tag{4}
$$
where $\Pi_I$ is the spectral projector of $H$ on the interval $I$.
This controls the full operator made of all blocks between distinct
energies in the interval. Small individual entries alone do not suffice.

Under (4) the three vertices are attainable separately by **exact
eigenvectors** of $H$ in the stated window. Indeed resolve each vector
from Section 4 into its nonzero $P_\lambda$ components and normalize them
with probabilities given by their squared norms. The averaged changes
in the three expectations are $o(1)$ by (4). The same charge cutoff and
choice of score select one component converging to the vertex.

Condition (4) is unproved for this Hubbard model. The residual estimate
alone allows coherent contributions from many nearby levels. Even (4)
does not identify the selected eigenvalue with $E_0(L)$.

## 6. Extension to deterministic inhomogeneous profiles

The pure construction of [PROFILES, Section 4](PROFILES.md) and [PROFILE_RECOVERY, Section 5](PROFILE_RECOVERY.md) gives a stronger statement. **Every single admissible profile**, including an inhomogeneous one, is realizable in the shrinking interval of Section 1 in the following sense. For all fixed pair and charge indices simultaneously, the mode-weight operators $O_{L,s}$ converge in mean square on the selected vectors to the corresponding profile weights $v_s$ of (P1). This gives (P2) as well. There is no assertion here about shrinking intervals for convex mixtures of distinct profiles.

To see this, start in the window of width $W_L$ from Section 4 with the pure vectors of vanishing mean-square errors. In Section 2 the same incidence calculation applies to each $O_{L,s}$ and $O_{L,s}^2$. For the square of a pair weight use a product of four local pair operators with support on at most 20 sites and total absolute coefficient mass one. The squared charge weight has terms on at most four sites with norm at most 16. Both expansions are translation invariant in absolute weights. Thus the support and incidence parameters $20,64$ suffice uniformly for both powers and both families, giving a common numerator $16(20+2\cdot21)64^2=4063232$. The estimate (3) therefore changes the mean of
$$
 \sum_{s\ge1}2^{-s}(O_{L,s}-v_s I)^2
$$
by $o(1)$, since $|v_s|\le4$ and $\sqrt{W_L/V}/\tau_L\to0$. This positive sum has initial expectation tending to zero by the individual mean-square limits and summable domination. Choose an outcome with expectation at most the filtered mean plus $1/L$. Every fixed squared error tends to zero on that branch, which has the required spectral support. The argument filters the compressions of the original squares and first powers separately.

## Verification

Run `python -I -B -S -O verify_quasimode.py` with Python 3.10 or newer.
The checks cover finite incidence counts, commutator constants, filter
integrals and the scalar autocorrelation polynomial. The spectral and
limiting arguments are analytic.
