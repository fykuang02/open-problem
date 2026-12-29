# The scalar Cooper contribution and the remaining kernel

Use [SHELLS.md](SHELLS.md), including its convention for the
propagators and its reliance on B Part I. This note analyzes the
order-two contractions of running endpoints. We work in infinite
volume. The constants below can depend on the fixed scale ratio
and on the constants in B, never on $U,T$. Write $\ell(q)=
1+\log^+(1/\operatorname{dist}(q,2\pi\mathbb Z^2))$, allowing
infinity at zero, and set
$$
       H(k,k')=\ell(k+k')+\ell(k-k').
$$
The estimate we need is in mean square, so these majorants may
be infinite on the indicated null sets.

## 1. Two shell estimates

For $h_*\le r\le b\le0$ put $s=\gamma^r$, $t=\gamma^b$.
From SHELLS §1,
$$
 \int |g_r(P)g_b(P-X)|\,d\lambda(P) \le C s/t .
$$
The same holds with the lines exchanged. If the spatial part $q$
of $X$ is at distance $>C_1 t^{1/3}$ from zero on the torus, the
right side improves by $t^{1/3}$, for a sufficiently large $C_1$.
Indeed the finer shell has radial width $Cs$. Both projected
momenta are within $Ct$ of the **same** oval $\Sigma_{r+1}$,
since summing (5.3) of B for the intervening uncut dispersions
gives a difference $O(t)$ and the normal velocity is bounded below.
On that oval consider two points with difference $q$ up to $O(t)$
and a reciprocal vector. If their polar angles are separated by
at least $t^{1/3}$ modulo $\pi$, B Lemma 6.1(2) bounds the possible
first angles by intervals of total length $O(t^{2/3})$. Indeed
$t\ll(t^{1/3})^2$, and the second point may be reflected.
Angles within $t^{1/3}$ in the same direction contradict the
distance assumption. For almost opposite directions twice the
first point is specified up to $O(t^{1/3})$ and one of boundedly
many translates, sufficient for a length $O(t^{1/3})$.
For large $t$ increase constants. The original estimate counts
the time frequency with mass $Cs$ and the first spatial strip
with area $Cs$, so the angular improvement applies directly.

Consequently
$$
 \sum_{i,j=h_*}^1\int |g_i(P) g_j(P-X)|\,d\lambda(P)
                   \le C\ell(q) .                             \tag{1}
$$
For each larger width sum the smaller by the geometric ratio.
There are $O(\ell(q))$ larger widths where the improvement is
unavailable. The UV-IR terms are bounded by $Cs$ at finer
width $s$, the UV-UV term by Cauchy-Schwarz. The estimate is
independent of the temporal component of $X$. For $q$ bounded
away from zero the part involving an arbitrarily deep shell tends
to zero uniformly, by summability of these majorants.

For the pair contraction at zero total label allow either order
of $h_*\le r,b\le1$ and let
$$
 dP_{rb}(P)=g_r(P)g_b(-P)\,d\lambda(P).
$$
These possibly complex measures vanish for $|b-r|>1$. Each has
bounded variation and its spatial marginal in absolute value has
mass $\le Cx$ in **any** ball of radius $0<x<1$. In the infrared
this follows from $|g_r g_b|\le C/s^2$, frequency mass $Cs$, and
area $\le Cs x$ in the intersection of a ball with the finer
strip. For $x<s$ use the ball area. UV terms obey it also by
the uniform UV bound and square integrability. In particular
$$
 \sup_k\int \ell(k\pm p)^m\,d|P_{rb}|(P)\le C_m                \tag{2}
$$
for every fixed positive integer $m$, by dyadic annuli.

## 2. Which contractions occur

Write $V_j$ in the pair orientation of SHELLS, with up-spin
outgoing label $K$, down-spin outgoing $-K$, up-spin incoming
$K'$ and down-spin incoming $-K'$. At scale $r$ two quartics
leave four external legs by joining them with two lines, or
with one joining line and one self-contraction. If both lines
join the vertices, the two same-orientation external legs can
be together (particle-particle) or split (particle-hole).
For a pair of scales $r\le b\le0$ of the two joining lines,
both endpoints are taken at scale $b$. For $r=b$ this is the
two-vertex cumulant. For $r<b$ one contraction at $b$ produces
a six-field term which is closed at $r$. There can be no
intervening contraction without leaving fewer than four fields
at the end. There is no restriction on the external momenta
because of the reserved-slot recursion. With $b=1$ the same
rule holds for the leading UV six-field term, using the bare
interaction at both ends. Two UV lines occur already in the
quartic UV initial condition. Higher UV terms have been included
in the error in SHELLS §2.

Here are the multiplicity and sign details. In a quartic kernel
evaluate the coefficient of the ordered four independent variables
$\bar u\,\bar d\,d\,u$, with the legs in outgoing and incoming
pair order. Thus all antisymmetric slot choices are included once.
For two co-oriented external legs at each vertex, spin conservation
forces one line per spin. Labeling the vertex with the outgoing
pair cancels $1/2!$. The product of the two internal contractions
of $d\,u\,\bar u\,\bar d$ has positive sign (nested pairs), and
the second cumulant in the action carries a minus. At unequal
scales either spin may run at the higher scale. Expansion of the
single connecting contraction followed by the remaining one gives
exactly these two assignments, with the same Wick signs as simultaneous
contraction. Thus the pair term at $r$ is
$$
 -\sum_{b=r}^{1}\int V_b(K,P)V_b(P,K')\,
           [dP_{rb}(P)+{\bf1}_{b>r}\,dP_{br}(P)] .             \tag{3}
$$
Here $V_1=U$ for the order-two UV terms. Include $r=1$ for the
initial condition. The other two arrangements have transfers
$K-K'$ and $K+K'$. Their spin sums involve boundedly many
products of two quartic coefficients. With both endpoints bare,
the direct particle-hole term vanishes: the two remaining fields
at one vertex have the opposite spin to those at the other.
In the crossed term the spin lines join in opposite directions,
with value $-U^2 g_i(P)g_j(P-K-K')$ after the ordered external
permutation, as in [AMPUTATION.md](AMPUTATION.md), §§3–4.
These combinatorics also follow by expanding the covariance as
a sum of independently colored covariances in the two-vertex Wick
calculation. At different scales the first joining line must be the
higher one to give a connected six-field term. No one-half
factor is left.

For a joining line and a self-contraction the joining line
carries one external label up to sign. Its scale $b$ must
be at least the loop scale $r$, as a self-contraction alone
at an earlier shell would instead make an absorbed two-point
term. The sum in absolute value costs at most $C U^2$ uniformly:
there are at most two choices of $b$ for that external label,
and $\int|g_r|\,d\lambda\le C\gamma^r$ for $r\le0$.
For the all-UV term use the prescribed equal-time tadpole, not
the absolute frequency integral. Replacing running endpoints by
bare ones costs $C N U^3$ by SHELLS §2. With bare endpoints the
signed loop integral gains another $\gamma^r$ by SHELLS §1, so
the result is bounded by $C U^2(w(K)+w(K'))$, including any UV
connector. These bounds apply also to partial sums over shells.

In particular no use of an absolute $L^1$ Matsubara bound on
$g_1$ is implicit in the two-vertex computation. The double
connection of UV lines is the Fourier transform of a product
of two $L^2$ covariances. Truncate both frequency sums first,
then pass to the limit by Plancherel and Cauchy-Schwarz.
The self-contraction instead uses B §4's ordered $0^-$ value.

## 3. Constant subtraction before summing the pair terms

Set $a_1=U$ and define real numbers, for $r=1,0,\ldots,h_*$, by
$$
 a_{r-1}=a_r-\sum_{b=r}^1 a_b^2
              \int(dP_{rb}+{\bf1}_{b>r}dP_{br}) .
$$
The symmetrized integral is real by conjugation. By (2) and
adjacency, for $UN$ sufficiently small $|a_r-U|\le CNU^2$ and
$U/2\le a_r\le2U$ by induction. Put $a=a_{h_*-1}$.

We claim that for all scales in the recursion
$$
 |V_j(K,K')-a_j|\le C U^2 H(k,k') .                            \tag{4}
$$
Indeed all non-pair terms accumulated to any stage are bounded by
$C_0 U^2 H$: use (1), the uniform $O(U)$ endpoint estimate,
the one-line bound, and the $O(N U^3)$ remainder. Given (4)
at stages already computed with constant $D$, the difference of
the products in (3) and $a_b^2$ is at most
$C D U^3[H(k,p)+H(p,k')]$ by telescoping with uniform endpoint
bounds. By (2) the accumulated difference is bounded by $C_1 D N U^3$.
Choose $D=2C_0$ and $UN$ small. This proves (4) and, in particular,
the total error made by replacing (3) by the scalar recursion is
$O(N U^3)$. Merely replacing both factors by $U$ without first
subtracting the running scalar would not give this estimate.

For the two particle-hole contributions use (1) again, now replacing
each endpoint by its bare value at error $O(NU^2)$ per endpoint
and keeping the other $O(U)$. Define
$$
 g_{\rm sum}=\sum_{j=h_*}^1 g_j,\qquad
 B_T(X)=-\int g_{\rm sum}(P)g_{\rm sum}(P-X)\,d\lambda(P).
$$
Combining (1)–(4) with the leg ratios in SHELLS (1) gives
$$
 \left|U^{-2}(\Gamma(K,K')-a)-B_T(K+K')\right|
 \le C[NU H(k,k')+ w(K)+w(K')] .                              \tag{5}
$$
It is enough to use this away from the two spatial diagonals.
The left side is a finite function at each fixed $U,T$.
In particular the right side makes no pointwise assertion of
smallness on a forward-scattering diagonal.

## 4. Limit of the crossed term

If $X=(q_X,\Omega_X)$ tends to $(q,0)$ with $q\ne0$ modulo the
reciprocal lattice, then $B_T(X)\to\chi_{\mu_*,0}(q)$.
Indeed, the contribution involving deep shells tends to zero
uniformly by §1. For any fixed finite set of the higher shells
the multipliers converge to their free counterparts on compact
frequency ranges by B (5.3)–(5.4) and the definitions of the
cutoffs. They are smooth away from their omitted inner region
and vanish there. UV tails of the products are uniformly
integrable by the $1/(1+|\omega|)$ bound with bounded transfer.
Hence the finite-shell Matsubara sums converge to the continuum
frequency integrals, as do the corresponding free sums. Apply
the same tail bound (1) to the free system, using transfer
$(q_X,0)$ instead. The two limits coincide. The free static
answer converges to the specified value by [ARCS.md](ARCS.md)
§2. This proves convergence along every such sequence and
therefore uniformly on compact spatial sets avoiding zero
when the transfer frequency goes to zero. Formula (1) also gives
$|B_T(X)|\le C\ell(q_X)$.
