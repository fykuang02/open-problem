# The dominant projected channel of the interacting normal-state vertex

This statement concerns the original repulsive Hubbard Gibbs state,
at a specified positive-temperature scale. It uses no identification
of the Gibbs state with a BCS minimizer.

## 1. Observable and limit

Use the conventions and the fully amputated **connected** four-point
function $\Gamma_U$ of [AMPUTATION.md](AMPUTATION.md). This vertex
includes particle-particle reducible diagrams. At fixed $T>0,U>0$
in the convergence region specified below,
first take the thermodynamic limit, with the chemical potential chosen
to give spin-summed density $7/8$. Take external momenta on the
**free zero-temperature** curve $F$ of [SPECTRUM.md](SPECTRUM.md).
This is a prescribed probe surface, independent of $U,T$.
For $k,k'\in F$, set

$$
 A_{U,T}(k,k')=\tfrac14\sum_{a,b=\pm1}
 \Gamma_U((k,a\pi T),(k',b\pi T)),\qquad
 J_{U,T}=\tfrac12(A_{U,T}+A_{U,T}^*) .
$$

Here the adjoint interchanges the two arguments and conjugates.
Use $J$ as an integral operator with the one-spin measure $d\sigma$.
The projection tests even frequency dependence on the lowest pair
of Matsubara frequencies. It retains every spatial representation.
The same conclusion holds using only the two terms $a=-b$ with
weight $1/2$ each in $A$.

**Theorem.** There exists $c>0$ such that as $T\downarrow0$ with
$0<U\le cT^{3/2}$, at exact
mean density $7/8$, the smallest eigenvalue of $J_{U,T}$ is simple,
of $B_{1g}$ symmetry, and equals
$$
 -\kappa U^2+o(U^2),\qquad 0.007577<\kappa<0.009059 .
$$
The distance to the rest of the spectrum exceeds $0.00368\,U^2$
eventually. Its unit eigenfunction converges up to phase in
$L^2(F,d\sigma)$ to the eigenfunction certified in SPECTRUM.
The same assertions hold for the compression to functions orthogonal
to constants. The joint limit includes, for example, $T=U^{1/2}$.
This is a statement about an attractive channel of a specified normal
vertex. Its temperature range does not extend to the exponentially
small pairing scale. It implies neither a transition nor ground-state
order.

We give the estimates behind the joint limit. For background on
fermionic truncated expectations and determinant bounds see
[Pedra and Salmhofer](https://arxiv.org/abs/0707.2810) and
[Salmhofer](https://arxiv.org/abs/0809.3517). The coarse bounds needed
here are proved below.

## 2. An integrable free contraction

Let $\beta=1/T\ge1$. All constants are uniform in torus size and for
$\mu$ in a fixed small compact interval around $\mu_*=\mu_f(0)$,
away from the band edges and the van Hove level. For the free
contraction $g$ define
$$
 D=\max\left(1,\beta,\int_0^\beta\sum_x|g(t,x)|\,dt\right).
 \qquad D\le C\beta^{3/2}.
 \tag{1}
$$

Prove the upper bound first on the infinite lattice. For
$0<t\le\beta/2$ the momentum multiplier, up to sign, is
$h_t(k)=e^{-t\xi_k}/(1+e^{-\beta\xi_k})$.
For $\xi\ge0$ the absolute values of its first two scalar
$\xi$ derivatives of orders $j=1,2$ are bounded by
$C(t^j e^{-t\xi}+\beta^j e^{-\beta\xi/2})$. For $\xi<0$ use
$e^{(\beta-t)\xi}/(1+e^{\beta\xi})$ to get
$C\beta^j e^{-\beta|\xi|/2}$. The function itself is bounded by
$e^{-t|\xi|}$. By regularity of the energy levels in a fixed
neighborhood and the exponential tail elsewhere, the $L^2$ norm of
$e^{-b|\xi|}$ is $O((1+b)^{-1/2})$ for $b\ge0$.
Using bounded dispersion derivatives gives
$$
 \|h_t\|_2\le C(1+t)^{-1/2},\qquad
 \|\Delta_k h_t\|_2\le C\beta^{3/2}.
$$
By Cauchy-Schwarz with Fourier weights $1+|x|^2/\beta^2$ and
Parseval, the absolute Fourier sum is at most
$C\beta(\|h_t\|_2+\beta^{-2}\|\Delta_k h_t\|_2)$, since the sum
of the inverse squared weights in two dimensions is $O(\beta^2)$.
Integrating gives (1). On the other half of the time interval exchange
$\xi$ and $-\xi$ and use $\beta-t$. The finite-torus contractions
are spatial periodizations of these absolutely summable coefficients
by discrete Fourier inversion. This proves the same bound there.
At fixed $\beta$ all these spatial tails are summable uniformly in
$\mu,t$, for example by using higher derivatives. Coincident-time
contractions use the indicated one-sided order and have magnitude at
most one.

## 3. Connected graph bound with external factors removed

At order $n\ge1$ there are $n$ integrated on-site vertices and
$r=2$ or $4$ individual external fields. Expand by the free
time-ordered Wick rule as in [AMPUTATION.md](AMPUTATION.md).
Only connected contraction graphs remain when each individual
external field is regarded as a vertex. To see this, vacuum components
cancel against the partition function. Each remaining component must
contain equal numbers of external annihilations and creations of
each spin since every on-site vertex is balanced. For $r=4$ the
only disconnected possibility left is the two separate same-spin
propagators with their own insertions. Their product is exactly the
disconnected subtraction including its sign and the binomial choices
of insertion labels. For $r=2$ there is only one component.
This explains why using individual external vertices gives the same
coefficients as the grouped cumulants in AMPUTATION.

Here are details of the tree estimate. In the free determinant
multiply each contraction between distinct vertex labels $i,j$ by
a symmetric indeterminate $w_{ij}$ and leave contractions within
one vertex unchanged. The sum of connected monomials at unit
weights equals
$$
 \sum_{\mathcal T}\int_{[0,1]^{\mathcal T}}
       \left(\prod_{e\in\mathcal T}\partial_{w_e}\right)
       \det C(w)\big|_{w=w^{\mathcal T}(t)}\,dt ,
 \tag{2}
$$
up to the fixed exterior ordering sign. The sum is over spanning
trees on the $n+r$ labels, with $w_{ii}=1$ and $w_{ij}$ the minimum
of the edge variables on the path from $i$ to $j$. For a proof
apply the right hand side to a graph monomial, labeling parallel
edges distinctly. A derivative selects a particular edge for each
tree edge. Give every graph edge an independent uniform priority in
$[0,1]$. A selected tree is the descending-priority spanning tree
precisely when every unused nonloop edge has priority below the
minimum on its tree path, apart from null ties. Conditional on the
tree priorities this probability is the remaining product of $w$'s.
Sum over trees. Connected graphs have probability one of producing
one tree, disconnected ones give zero. Loops have factor one.
This proves (2) directly, including multiplicities.

Every term after the derivatives is a product of tree contractions
and a minor of the interpolated matrix, with a sign. Each edge has
at most 16 choices of fields, with choices reusing a field absent.
The minor has modulus at most one. In fact the interpolation matrix
is a Gram matrix of real unit vectors, since it is the integral
over $b\in[0,1]$ of the matrices indicating membership in the same
component of the tree with edges $t_e\ge b$. Represent the fields
by linear combinations of independent replicas of the free system
with these unit coefficients. The interpolated contractions are
exactly the replicated contractions. The remaining determinant
minor is, up to sign, a time-ordered free moment of the remaining
fields. Move imaginary-time evolution into the adjacent Gibbs
exponentials. Each remaining Schrödinger field has norm at most
one by the CAR. For the ordered trace, apply Schatten Hölder to
these fields interleaved with Gibbs
exponentials $e^{-s_j H_0}$ with $s_j\ge0$ and $\sum s_j=\beta$.
The exponents $\beta/s_j$ on the Gibbs factors and infinity on the
fields give at most the partition function before normalization.
This applies also with equal-time ordered factors. The replicated
Hamiltonian here is the sum of the identical free Hamiltonians.
In particular no estimate by the number of Wick pairings is needed.

Each external field is a leaf and must attach to an interaction
vertex. For $n\ge1$ an external-external edge would disconnect it
from the interactions. No external label remains in the minor or
any other factor of that tree term. Thus the external integrations
can be performed **before** taking absolute values. Each gives
exactly its free Fourier propagator up to a sign and a phase at the
attachment point. Time differences use antiperiodicity and an odd
Matsubara frequency. Wick signs are those of a fixed label ordering
with time ordering inside the contractions. In particular a change
of ordering of the integration times gives no additional sign outside
these contractions. For the two-point function use its equivalent
two-leg transform with both legs integrated and divided by $\beta V$,
by translation invariance.

The remaining tree on the $n$ interaction vertices contributes at
most $D^{n-1}$ after integration. Integrate from its leaves, using
(1), and cancel the last $\beta V$ against Fourier normalization.
The number of labeled trees is at most $(n+r)^{n+r-1}$ by orienting
toward one fixed root and specifying parents. Including $1/n!$
and the field choices gives a bound $C^n$ on the combinatorial
factor since $r\le4$. We have proved
$$
 |[U^n]C_U/D_0|\le C^n D^{n-1},\qquad
 \left|[U^n]\frac{G_U-g}{g^2}\right|\le C^n D^{n-1}\quad(n\ge1).
 \tag{3}
$$
The first left side denotes the coefficient of $C_U/D_0$.
Neither estimate divides a bound on a coordinate function by a
small external propagator.

## 4. Convergence, thermodynamic limit and remainder

At finite volume the Gibbs quantities are analytic near zero, and
the connected series just bounded agree there by Duhamel expansion.
Along the real interval of series convergence this agreement
continues by analyticity since the real partition function is positive.
As $|g(K)|\le\beta/\pi$, the ratios $G_U/g$ differ from one by
$O(|U|\beta)$ for $|U|D$ sufficiently small, also for the complex
series in that disk. Consequently $-\Gamma_U=(C_U/D_0)/(D_U/D_0)$
has a convergent expansion, with $\Gamma_U/U$ bounded on a circle
of radius $c/D$ for a small fixed $c$. Cauchy's coefficient estimate
and a geometric sum, with the first two coefficients from
[AMPUTATION.md](AMPUTATION.md), yield
$$
 \Gamma_U(K,K')=U+U^2\left[\chi_{\beta,V}(k+k',i(\omega+\omega'))
          -\Pi_{\beta,V}(0)\right]+O(U^3\beta^3)
 \tag{4}
$$
whenever $|U|\beta^{3/2}$ is sufficiently small. In the Cauchy
argument one may use the common upper bound $C\beta^{3/2}$ for $D$.

For clarity, the infinite-volume limit of this expansion at fixed
$\beta$ does not need a selection of finite momenta at a specified
rate. For each tree use one interaction as spatial origin and the
$n-1$ other spatial variables as tree differences, using shortest
lifts on the torus. The external phases have zero total momentum.
The root time can be kept and averaged. The sum over configurations
with at least one long difference tends uniformly to zero as that
cutoff grows, by (1) and the fixed-$\beta$ periodized tail bound,
with the determinant minor bounded by one. With all differences
bounded, contractions converge to their infinite-lattice versions
and phases converge for any sequence of external grid momenta with
the prescribed limit. The integrations over time and tree parameters
are over compact sets, with null coincidence sets handled by the
ordering convention. This proves coefficient convergence and
continuity in limiting momenta and $\mu$. The uniform convergent
series and the nonzero propagator ratios give the same properties
for the vertex. In (4) sums become normalized torus integrals.

The density can be fixed without analytically re-expanding $\mu$.
In the same region the finite-volume densities converge uniformly
on a compact regular $\mu$ interval to a continuous density. Indeed
use the expansion of a local density insertion, with one additional
two-field vertex at a fixed space-time point. Apply (2), now with
the two fields grouped at that point, to its connected expansion.
The same minor bound and the $n$ tree edges give $C^nD^n$ after
integrating all other vertices and dividing by $n!$. The same spatial
tail proof applies. The pressure converges by tiling as in ARCS §6.
Integrating its finite-volume derivative now identifies the continuous
density with its derivative on that interval. At $U,T\to0$ the pressure
differs uniformly from the zero-temperature free pressure by at most
$|U|+2T\log2$. Its supporting slopes are densities. By comparing
difference quotients at two fixed regular endpoints on either side
of $\mu_*$, all chemical potentials giving $7/8$ are eventually
between the endpoints and such a choice exists. Shrinking the
interval shows $\mu\to\mu_*$. This argument applies along any
sequence of the allowed $U,T$, regardless of uniqueness of $\mu$.

## 5. A sharper remainder by centering and keeping a loop momentum

Equation (4) suffices if $U/T^3\to0$. Here we prove the stronger
range of the theorem. At each fixed $\beta,\mu,U$ choose $\mu'$ by
$$
 \mu'+Uq'=\mu,\qquad
 q'=\int f_T(\epsilon(k)-\mu')\,dk .
$$
The left side is strictly increasing in $\mu'$ with range the
real line. At finite volume use the corresponding discrete average.
The solutions converge by uniform convergence on compact intervals
at fixed temperature, and $|\mu'-\mu|\le U$.
Write the same Hamiltonian as the free one at $\mu'$ plus
$U\sum_x(n_{x\uparrow}-q')(n_{x\downarrow}-q')-UV(q')^2$.
The last constant has no effect on normalized correlations.
Expand in a new coupling with $\mu',q'$ held fixed and evaluate
at $U$ only after estimation. In this section $g,D_0$ use $\mu'$.

The bounds (3) persist with a new constant. Expand the centered
vertices into four monomials before the tree estimate. Each coefficient
has modulus at most one, constant vertices drop out of connected
terms, and the number of choices costs at most $4^n$. External
leaves still factor. The thermodynamic limit follows as in §4.
Equivalently, in the graph expansion the only surviving terms have
the full quartic vertices with every same-vertex contraction excluded.
In fact a self-contraction is necessarily within one spin density,
whose adjacent fields contract to $q'$. This cancels the corresponding
subtraction by inclusion-exclusion, with the external connectivity
of the other fields unchanged. Consequently the correction to the
two-point function has no first-order term, and the first two
coefficients of $C_U/D_0$ are $-1$ and $\Pi_{\beta}(0)-\chi_{\beta}$
in the notation of (4) at $\mu'$. The self-contracted leg terms of
AMPUTATION §4 are absent.

We now bound the thermodynamic coefficients **also** by
$$
 (C n)^n\beta^{n-2}\log(2\beta)\qquad(n\ge2)
 \tag{5}
$$
for both $C_U/D_0$ and $(G_U-g)/g^2$. This second estimate alone
is not a convergence estimate for the series. Use the individual
connected Wick contractions without self-contractions. There are
at most $(2n+r/2)!/n!\le(Cn)^n$ including the expansion divisor.
After removal of the external leaves the internal graph on $n$
vertices is connected with $2n-r/2$ edges, more than $n-1$.
Fix a spanning tree and one edge outside it. The latter joins two
distinct vertices, even if it is parallel to a tree edge.

Keep the time integrals and expand only in spatial Fourier modes.
At fixed times each line has momentum multiplier of modulus at most
one. Each non-tree momentum is free, and tree momenta are determined
uniquely by Kirchhoff conservation by eliminating leaves. On the
finite torus the $n$ site sums give $V^n$, one $V$ cancels the root
normalization, and $1/V$ per internal line leaves precisely the
normalized averages over the free momenta. Overall momentum already
balances. Passing to the thermodynamic limit at fixed order and
$\beta$ turns these averages into integrals. Equivalently, at fixed
times off the null coincidence sets the multipliers are continuous
in the momenta and bounded by one, so the limit follows by Riemann
sums and dominated convergence.

Bound all lines except the chosen non-tree line by one **after**
imposing conservation. Its momentum is independently integrated.
For its time separation $t$ modulo $\beta$, the resulting bound is
$$
 \int e^{-\min(t,\beta-t)|\epsilon(p)-\mu'|}\,dp
 \le C/(1+\min(t,\beta-t))
$$
by the bounded density of states near $\mu'$. Integration of one
endpoint time costs $O(\log(2\beta))$, with the other $n-1$ time
integrals costing $\beta^{n-1}$ before cancellation of the root
factor $\beta$. This proves (5).

Take $m=\lceil\log\beta\rceil$ and $\beta$ large. Through order $m$,
use (5) for the four-point series from $n=3$ onward, dividing by
$U^2$, and for the two-point series from $n=2$ onward, multiplying
by $|g|\le\beta$ and dividing by $U$. Both majorants start at
$O(U\beta\log(2\beta))=o(1)$, and their successive ratios are
bounded by $C'(m+1)U\beta=o(1)$. For $n>m$ use (3) and choose
$c$ so small that $C U\beta^{3/2}\le e^{-4}$ with the constants
of that geometric estimate included. After the same divisions the
two tails are bounded by $C'\beta^{3/2}e^{-4(m-1)}$ and
$C'\beta e^{-4m}$ respectively. In particular the bound does not
require a lower bound on $U$. Therefore $G_U/g=1+o(U)$ and
$$
 \Gamma_U=U+U^2\big[\chi_{\beta,\mu'}(k+k',i(\omega+\omega'))
      -\Pi_{\beta,\mu'}(0)\big]+o(U^2).
 \tag{6}
$$
Here the free bubbles are thermodynamic, $\mu'\to\mu_*$, and the
error is uniform in the external momenta. Division by the four leg
ratios changes the expression by $o(U^2)$ since the uncorrected
expression is $O(U)$ by the elementary $O(\beta)$ bubble bounds.

## 6. Nonzero transfer frequency

For $\omega+\omega'=0$ the bubble in (6) converges uniformly in
$q$ to $\chi(q)$ by [ARCS.md, §2](ARCS.md). For
$|\omega+\omega'|=2\pi T$ we only need convergence in
$L^2(F\times F,d\sigma\,d\sigma')$ after $q=k+k'$.
In fact the difference from the static bubble tends to zero at
each fixed nonzero transfer $q$ modulo $2\pi$. By the real form of
[AMPUTATION.md, §3](AMPUTATION.md), the difference is the integral of
$$
 \frac{(2\pi T)^2}{(\epsilon(p+q)-\epsilon(p))^2+(2\pi T)^2}
$$
against the positive measure
$$
 w_T((1-u)\epsilon(p)+u\epsilon(p+q)-\mu')\,dp\,du,\quad
 0\le u\le1,\qquad w_T=-f_T',
$$
with normalized momentum measure.

For all but finitely many $u$ the interpolating band at $\mu_*$
is regular. Indeed its amplitudes are given by (2) of ARCS with
variable $|1-2u|$, so the exceptional levels at the band edge and
saddle have the finite-root property proved there. The slice
measures at regular $u$ converge weakly to coarea measure at that
level by local smooth energy coordinates and the exponentially
small tail of $w_T$. Their masses are nonnegative and the integral
of the masses converges to the integral of the limiting masses by
the static result. Thus the mass functions converge in $L^1(du)$,
by applying dominated convergence to their minimum with the limit.
This also proves weak convergence of the full measures by testing
a continuous function slice by slice, using the normalized slice
integrals where the limiting mass is positive.

The limiting measure gives no mass to
$\epsilon(p+q)=\epsilon(p)$. On this set both energies must equal
$\mu_*$. The intersection $F\cap(F-q)$ is finite for $q\ne0$.
Indeed $F$ is a connected regular real-analytic oval by the octant
parametrization. Infinitely many intersection points would make the
analytic restriction $\epsilon(\cdot+q)-\mu_*$ vanish on the curve,
so translation by $q$ would preserve the curve. Its two coordinate
projections are proper closed arcs of positive length strictly less
than $2\pi$, each with trivial translation stabilizer. This forces
$q=0$. Finite sets have zero regular slice measure. Restrict first
to a closed strip where the energy difference has modulus at most
$\eta$, and bound the complement by $(2\pi T/\eta)^2$ times the total
mass. Weak convergence followed by $\eta\downarrow0$ proves the claim.
At $q=0$ the nonstatic bubble vanishes, but the corresponding graph
$k'=-k$ has product measure zero. The static bubble is uniformly
bounded and dominates the nonstatic one, so dominated convergence
gives the asserted $L^2$ limit.

## 7. Channel selection

The kernel error bound in (6) also bounds its operator norm up to the
finite surface mass. The convergence in Section 6 bounds the other
error in Hilbert-Schmidt norm. With $\mathbf1\otimes\mathbf1$ the
constant kernel and $\Pi_\beta(0)$ the thermodynamic free bubble at
the shifted $\mu'$, we therefore have
$$
 U^{-2}J_{U,T}
   = (U^{-1}-\Pi_\beta(0))\,\mathbf1\otimes\mathbf1 + K + o(1)
$$
in operator norm for $0<U\le cT^{3/2}$. The coefficient of the constant
kernel is positive eventually since $0\le\Pi_\beta(0)\le\beta/4$.
The first two terms have the same isolated lowest eigenvector as
$K$, with gap exceeding $0.003683$ by [SPECTRUM.md](SPECTRUM.md).
A self-adjoint norm error $\delta$ moves each of the first two
min-max values by at most $\delta$. The orthogonal component of a
unit lowest eigenvector relative to the unperturbed lowest line
has squared norm at most $2\delta/0.003683$ by the Rayleigh bound.
The exact kernel commutes with the square symmetries by invariance
of the finite tori and the limit. Its simple lowest line must therefore
have the same character as the line with which it has nonzero overlap.
The compression respects these symmetries as well. This proves the
theorem.
