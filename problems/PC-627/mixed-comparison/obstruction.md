# A discrete test of what the comparison inequalities can prove

Can one combine the spatial Gram inequality, the cross-product
envelope, the two-point response identity, detailed balance and
regularity in the level to close the comparison? Here is a test that
keeps all of those features. **These arrays do not define an
Ising model.** In particular it fails a spin identity specified in §4.
The example concerns the sufficiency of the listed hypotheses only.

## 1. A common positive two-point profile with a changing length scale

Let $k$ be the uniform probability on the six unit lattice neighbours
in $\mathbb Z^3$. Its Fourier transform is
$a(\theta)=\sum_i\cos\theta_i/3$, and integrals in Fourier space use
normalized Haar measure. Start with
$$
 \widehat G_0(\theta)=\frac{c_\eta}{\eta+1-a(\theta)},\qquad
 c_\eta^{-1}=\int\frac{d\theta}{\eta+1-a(\theta)},\quad
 S=\sum_x G_0(x)=c_\eta/\eta.
$$
Take $\eta>0$ sufficiently small. The constant $c_\eta$ stays between
positive constants since $1-a\asymp|\theta|^2$ on the centered Fourier
cube. The geometric series in $a/(1+\eta)$ gives a strictly positive
summable row, with $G_0(0)=1$.

Use the following evolution in an auxiliary parameter $u$, starting
at $G_0$,
$$
 \dot G=k*G*G-C\delta_0,\qquad C=(k*G*G)(0),\qquad
 s=\sum_x G(x),\quad \dot s=s^2-C.                               \tag{1}
$$
The right side is locally Lipschitz in $\ell^1$. Positive iteration
in the integral equation, freezing the value at zero, preserves
nonnegativity. The row increases off zero, is invariant under signed
permutations and $G(0)=1$. Since $0\le C\le s^2/6$ by the maximum
of $k$, every $s\in[S,\infty)$ is reached before blowup. There is
no earlier obstruction, since the norm is $s$. Use $s$ henceforth to
index the common row.

We check that even **positive definiteness** is retained. Write
$f=\widehat G(\theta)$ and work up to a possible first zero of $f$.
Before it $0<f\le s$ and
$$
 \dot f=af^2-C,\qquad
 \frac{d}{du}\left(\frac1f-\frac1s\right)
        =1-a+C(f^{-2}-s^{-2})\ge 0 .
$$
The initial difference is $(1-a)/c_\eta$. Consequently
$f\le C_1/(s^{-1}+|\theta|^2)$ and
$C\le\int f^2\le C_2\sqrt s$ by radial integration, with constants
independent of small $\eta$. If $a\le0$, $f$ is nonincreasing and
initially bounded there. For either sign $\dot f\ge-C_3-C$.
The total possible decrease is at most
$$
 \frac65\int_S^\infty(C_3+C_2\sqrt s)\frac{ds}{s^2}
       =O(S^{-1/2}).
$$
The initial minimum is bounded away from zero. This prevents a
first zero, and proves the Fourier bound throughout. In particular
$0<G(x)\le1$. For a neighbour $h$, $1-G(h)=\int f(1-\cos(\theta\cdot h))$
is uniformly bounded below by a positive constant.

The profile even has a spatial mass cutoff at distances growing as
a power. For $r\ge1$,
$$
 \sum_{\|x\|_\infty\le r}G(x)\le C_4 r^2 .                      \tag{2}
$$
Indeed majorize the indicator by a constant times
$|B|^{-1}\mathbf1_B*\mathbf1_B$ for the centered lattice cube of
radius $\lceil 2r\rceil$. In the Fourier pairing, on $|\theta|\le1/r$
use $|\widehat{\mathbf1_B}|^2/|B|\le |B|$ and $f\lesssim|\theta|^{-2}$.
On its complement use $f\lesssim r^2$ and Parseval. This yields (2).

## 2. Two responses and the same forward displacement law

Choose $0\le d\le1/2$. Define an inverse level and two arrays by
$$
 b'_d(s)=\frac{s^d}{2(s^2-C)},\qquad
 P(x,y)=G(x)(k*G)(y)+G(y)(k*G)(x),\qquad
 R_d(x,y)=s^{-d}P(x,y)\mathbf1_{\{x\ne y\}}.
$$
The additive constant in $b_d$ is arbitrary. $P$ is the cross
product for a symmetrized central bond with $J_i=1/3$. Both $P$
and $P-R_d$ are entrywise nonnegative and nondecreasing. In
particular [Persistent (1)–(2)](persistent.md) hold. Also
$$
 m_d=\sum R_d=2s^{-d}(s^2-C)=1/b'_d(s),\qquad
 \sum_x R_d(x,x+w)=m_d\,\partial_s G(w).                       \tag{3}
$$
The last identity uses (1) and includes $w=0$. For every signed
finitely supported vector $h$ with $\sum G h=0$,
$$
 h^\top R_d h=-s^{-d}\sum_x P(x,x)h(x)^2\le0 .
$$
Thus the centered Gram argument of
[Domination §1](../thermal-weight/domination.md) applies with
$p=G/s$, including its marginal and joint bounds, and the whole
normalized joint law $R_d/m_d$ is independent of $d$.
One can also replace $k$ by a point mass at a specific unit neighbour
in the definition of the cross product. The same quadratic inequality
holds using either root for centering, and averaging these six arrays
recovers $R_d$.

Take $\mathcal A_d=m_d/(2s^2)=s^{-d}(1-C/s^2)$. Both
$g_d(t)=t\mathcal A_d(t^2)\gtrsim1$ and $|g_d'(t)|\lesssim1$ hold.
Indeed $0\le dC/ds\le2$ by differentiating the convolution, since
$\partial_s G$ is a probability and $k*G\le1$.
At all off-diagonal pairs the ratio $R_0/R_d=s^d$ is exact. In
particular this separation is present at distant pairs. By (2) and
$R_d\le s^{-d}P$, cutting out either site or the displacement
within $s^{1/4}$ of zero costs only $O(s^{-1/2})$ of the mass.
For the displacement use (2) also on translated cubes, by the
same Fourier majorant with a phase of modulus one.

## 3. Completing the nearest rows to a reversible chain

Here is an explicit artificial completion, to isolate what detailed
balance contributes. For $h$ in the set $E$ of six neighbours define
the transition to $w\ne0$ by
$$
 P_h(w)=\frac{(G*G)(w-h)+(G*G)(w+h)}{2(s^2-C)}.
$$
This is the displacement of the normalized individual array above,
and the average over $h\in E$ equals $\partial_s G(w)$. The missing
term at zero in the numerator is $2C$ by symmetry. On nonzero sites
use weights $A(h)=\mathcal A_d$ for $h\in E$, $A(w)=1$ otherwise.
The submatrix on $E$ is symmetric. Set
$P_w(h)=\mathcal A_d P_h(w)$ for $w\notin E$ and $h\in E$.
These entries have sum at most $6s/(s^2-C)<1$ for large $S$ since
$G\le1$. On the remaining sites put any symmetric nonnegative
completion with those residual row sums. Explicitly, for residuals
$r_w$ use $P_w(z)=r_w r_z k_*(z-w)/2$ off the diagonal there, with
any even strictly positive probability $k_*$, and fill the diagonal.
This gives nonnegative rows of sum one and detailed balance with $A$.
Only the nearest rows have been prescribed by spatial responses.

For $h\in E$ the return sum is
$$
 \sum_w P_w(h)=\mathcal A_d+
          (1-\mathcal A_d)\sum_{w\in E}P_h(w)\asymp\mathcal A_d,
$$
since the extra sum is $O(1/s)$. Thus the synthetic reverse width
using the average of these sums over the three positive axes and
the ordinary width using $\mathcal A_d$ both obey
$$
 W_d^{\rm rev}\asymp W_d\asymp
 \int_S^\infty \frac{s^d\,ds}{M^2+s^2}\asymp M^{d-1}.
$$
One may start at $S$ or add a bounded positive reciprocal profile
below $S$, changing the width by $O(M^{-2})$. In particular two
different $d$ have different log-width slopes. The integrated signed
mean tends to $(d_A-d_B)/2$ by applying the exact integral identity
[Law (2)](../critical-comparison/law.md) to the ordinary widths and
then taking their log asymptotics.

## 4. Where a spin proof must use more information

The individual oriented bond array at its own endpoints would give
$s^{-d}(1+G(h)^2)$. For genuine spins its value must equal
$1-G(h)^2$. For $d>0$ these even have different limits, since the
latter is bounded below by §1. Only the **centered** Gram inequality
was used. For example for the individual oriented bond and
$v=\delta_0-\delta_h$ the uncentered quadratic form
$v^\top(P-R_d)v=-2(1-G(h))^2+2s^{-d}(1+G(h)^2)$ is negative
at large levels for $d>0$, violating the full signed-field bound.
The artificial arrays also lack a
joint construction from a single Gibbs state and no random-current
interpretation is asserted for their completed rows. Thus the
example supplies **no counterexample to universality**. It shows
why a proof using just those spatial inequalities, the forward
identity and reversibility would fail even for a common evolving
two-point function. Transmitting local spin identities to the
distant response remains a substantive extra step.
