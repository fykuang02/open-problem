# A residue proof of the box law

Use unit exchange and $z_j=\exp(-2\pi\mathrm i j/N)$ on the
Haldane–Shastry ring. Write
$$
 \begin{aligned}
  X_m^a&=\sum_j z_j^m S_j^a,\qquad
  W_{ij}=(z_i+z_j)/(z_i-z_j),\\
  g_{ij}&=4z_i z_j/(z_i-z_j)^2,\qquad
  G=\sum_{i<j}g_{ij}\mathbf S_i\cdot\mathbf S_j,\\
  Q^3&=\mathrm i\sum_{i<j}W_{ij}(\mathbf S_i\times\mathbf S_j)^3,
     \qquad
  M_n(N,m)=\frac2N\tau_N\big(X_{-m}^-(-\operatorname{ad}_G)^n X_m^+\big).
 \end{aligned}
$$
Here $\tau_N$ is normalized trace and the physical Hamiltonian is
$-(\pi/N)^2G$. We give the joint polynomial degree bound directly
on the roots without the differential deformation of the moments
or a count of flows. For the zero-field size degree we use a
mode commutator and the [one-spin velocity law](law.md). We use labels (L1)–(L5) from that calculation and (B7) from [the finite-ring calculation](longest.md).

## 1. Eliminating one root at a time

For every $n$ there is a single polynomial in the two variables
$N,m$ of total degree at most $2n$ giving $M_n(N,m)$ on the full
domain $1\le m<N$.

To see this, expand the nested commutator into Pauli letters and
group terms according to their equality pattern of site labels.
Each bond must touch the current support to give a nonzero term.
Keep all labels ever used, including any erased letter. The graph
of these $n$ bonds on the labels is connected. The final probe
cannot introduce a new site since it would have zero trace there.
Thus the site sum in each pattern runs over injective assignments
of graph vertices to roots, weighted by the product of $n$ edge
factors $g(z_i/z_j)=4(z_i/z_j)/(z_i/z_j-1)^2$ and a phase
$(z_s/z_b)^m$ from the input at $s$ and probe at $b$. All other
coefficients are independent of $m,N$. One can use the ordered
bond sum with a prefactor $1/2$ to avoid any ordering constraint
on the site labels. By common rotation fix $z_b=1$, canceling
the normalization $1/N$. If $s=b$ the phase is one.

Eliminate vertices other than $b$ one at a time, leaving $s$
until last if distinct. Every current edge factor has the form
of an iterated Euler derivative of $g(x)$, regular and vanishing
at both zero and infinity. Give it budget $2+d$ for $d$ derivatives,
an upper bound for its pole order at one. Initial total budget is
$2n$. For the vertex to eliminate write its root as $z$. Omit
the phase from the remaining product and use the kernel
$$
                    \frac{N z^{a-1}}{z^N-1}\,dz,\qquad
        a=N\ \text{for an ordinary vertex},\qquad
        a=m\ \text{for the phase vertex}.
$$
Its residue at a root is that root to the power $a$. There is
no pole at zero. At infinity the kernel coefficient is $O(1/z)$
and at least one incident edge vanishes there by connectivity.
The desired sum over unoccupied roots is therefore minus the sum
of the residues at the occupied roots. This also holds when
there are no unoccupied roots.

At an occupied root $z_j$ put $z=z_j e^u$. The kernel becomes
$$
 z_j^a\,\frac{N e^{au}}{e^{Nu}-1}\,du .
$$
The factor $z_j^a$ equals one under our elimination order.
The coefficient of $u^{l-1}$ in the fraction is a polynomial
of degree at most $l$ in $N,m$ by the Taylor series of
$v/(e^v-1)$. The edges joining the removed vertex to $j$
are Laurent series with total pole order at most their summed
budget $d_0$. Their coefficients are constants. Taylor expansion
of the other incident edges to total order $h$ adds exactly $h$
Euler derivatives, with signs depending on orientation.
Taking a residue requires $l+h\le d_0$. Thus the degree of
the scalar polynomial coefficient plus the budget of surviving
edges never increases. This includes a merger with a vertex
not adjacent to the one removed, in which case $d_0=0$.
Contraction preserves connectivity, deleting loops and keeping
all parallel edges. Iterating to the one remaining vertex proves
the assertion. Injective sums on more than $N$ vertices cause no
exception, since the elimination formula is applied conditionally
on each injective assignment of the remaining vertices.

This degree argument holds verbatim for **centered longitudinal**
modes in a homogeneous product state proportional to
$\exp(h X_0^3)$, with their equal-time variance in the normalization.
Each local spin at the two external insertions is replaced by
$S_j^3-\omega_h(S_j^3)1$ so neither can act as a lone new probe.
The local trace coefficients then depend on $h$ only.

## 2. The degree in size at zero field

At the roots one has $[G,Q^3]=0$. Directly, the three-site terms
cancel by the addition identity in the proof of (L3), and the
one-site coefficient is proportional to $\sum_{j\ne i}g_{ij}W_{ij}$,
zero by pairing opposite displacements. Spin rotations give the
same statement for the other axes.

For an integer $m\ge1$ we have exactly
$$
 [G,X_m^+]=2m[Q^3,X_m^+]+2m X_m^3 X_0^+
      +4\sum_{a=1}^{m-1}(m-a)X_{m-a}^3 X_a^+ - m^2 X_m^+ .       \tag{Dg1}
$$
Indeed for the coefficient of $S_i^3S_j^+$, $i\ne j$, the
difference after removing the first term follows from
$$
  \frac{4x(x^m-1)}{(x-1)^2}
        -2m\frac{x+1}{x-1}
    = 2m+4\sum_{a=1}^{m-1}(m-a)x^a,\qquad x=z_j/z_i .
$$
The diagonal terms added in forming the products give $m^2 X_m^+$
since $S^3 S^+=S^+/2$. Rotations of (Dg1) suffice for all axes.

Write $Y_a^b=X_a^b/\sqrt N$. On the tracial spaces of words with
at most a fixed number of occupied sites both left multiplication
by $Y_a^b$ and $N^{-1}\operatorname{ad}_{Q^b}$ have bounded norm,
increasing the number of occupied sites by at most one. For the
former this is the insertion, deletion and unchanged-site count
in the proof of (B7). For the latter use (L5) since the square
sum of the bond coefficients at one site is $O(N^2)$.

For fixed $m,n$ we claim
$$
 \left\|
    \left(\frac{\operatorname{ad}_G}{N}\right)^nY_m^+
    -\left(\frac{2m\operatorname{ad}_{Q^3}}{N}\right)^nY_m^+
 \right\|_2=O_{m,n}(N^{-1/2}).                                 \tag{Dg2}
$$
Indeed (Dg1) divided by $N\sqrt N$ gives the first step, the
products having coefficients $O_m(N^{-1/2})$ in normalized modes.
For induction commute $\operatorname{ad}_G$ through every
$\operatorname{ad}_{Q^b}$, and use Leibniz's rule on products
of modes. This produces a bounded number of terms at fixed $m,n$
involving only normalized modes with indices at most $m$ and
normalized commutators. To see the norm bound without requiring
multiplication by a general trace-$L^2$ vector, first express each
term as a string of operations of left multiplication by normalized
modes and normalized commutators, applied to the identity.
Commuting $N^{-1}\operatorname{ad}_G$ through such an expression
uses (Dg1) at a left multiplier. Left multiplication by a commutator
$[Q^b,Y]$ is itself the commutator of $\operatorname{ad}_{Q^b}$
with left multiplication by $Y$. Thus one stays in this class
with length bounded in terms of $n$ only. Every term involving
the error part of (Dg1) retains at least one factor $N^{-1/2}$,
whereas the pure first term iterates as displayed. This proves (Dg2).

It follows that $M_n(N,m)=O_{m,n}(N^n)$ at every fixed positive
integer $m$. Since the function is already polynomial in both
variables, each coefficient of $N^j$ with $j>n$ vanishes at all
positive $m$ and hence identically.

In addition the normalized commutator on the right of (Dg2) has
limiting moments given by the uniform law on $[-m,m]$. Indeed
$(\pi/N)Q^3$ is the ring velocity generator in (L4). The same
limiting moments hold in $Y_m^+$ as in $Y_0^+$ because at fixed
bond cutoff and fixed moment only finitely many displacement
phases occur and they tend to one. Removing the cutoff costs
$O_n(\text{cutoff}^{-1/2})$ uniformly in $N$ by (L5).
Using (L1) and the factor $2m/\pi$, for even $n$ the coefficient
of $N^n$ in $M_n$ is therefore $m^n/(n+1)$.

## 3. Extracting all wave numbers

The degree-$2n$ part is divisible by $m^n$ by the size bound.
Reflection $m\mapsto N-m$ is a polynomial identity on the
two independent positive integers $m,N-m$. Thus the same part
is divisible by $(N-m)^n$. For even $n$ it must be
$[m(N-m)]^n/(n+1)$, using the coefficient just computed.
Odd moments vanish by isotropy, reflection and the tracial
pairing. Restoring the energy units gives precisely the moments
of the uniform law of half-width $J q(2\pi-q)/4$ at every
$q=\lim 2\pi m/N$. The limiting law is moment determinate and
the bounded higher even moments give tightness and passage
of moments as in [the all-momentum argument](all_q.md).
