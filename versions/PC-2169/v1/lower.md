# A two-end estimate for the hyperbolic chain

The notation is local to this proof. Units are $J=1$, lattice spacing one. Fix
$0<\kappa<\infty$ and write
$$
 h_a=\sinh^2\kappa/\sinh^2(\kappa a),\quad
 \tau=\tanh\kappa,\quad S^u=\sigma^u/2,\quad
 B_{ij}=\mathbf S_i\times\mathbf S_j,\quad
 H=\sum_{i<j}h_{j-i}\mathbf S_i\cdot\mathbf S_j .
$$
Use $L=[H,\cdot]$, $\alpha_t=e^{itL}$, the product tracial state $\omega$,
and the current across the cut just to the right of $x$,
$$
 \mathbf j_x=\sum_{i\le x<j}h_{j-i}B_{ij},\qquad
 \partial_t\mathbf S_x(t)=\mathbf j_{x-1}(t)-\mathbf j_x(t).
$$
The zero-momentum vector of $j_0^z$ is denoted by $\mathcal J$.
For a centered density $X$ let $X(k)$ be its vector in the anchored Pauli
string fiber with Fourier factor $e^{-ikx}$ for anchor $x$. In particular
$$
 \|X(k)\|^2=\sum_{u\in\mathbb Z} e^{iku}\omega(X^*\,\theta_u X),
$$
where $\theta_u$ translates to the right. With the above Fourier convention,
expand the right side by matching an anchor of $X$ at $y+u$ against one at
$y$ to verify the sign. All estimates below also work with reversed momentum.
For products use centering before taking the norm. A formal sum over translates
in a zero-momentum formula means its per-site Hilbert vector. In particular
$$
 \mathcal J=\sum_{i\in\mathbb Z,\ a\ge1} a h_a B_{i,i+a}^z ,
 \quad
 \mathbf I_x(t)=\int_0^t\mathbf j_x(s)\,ds,\quad
 w(t)=\|I_0^z(t)(0)\|,\quad W(t)=\sup_{0\le s\le t} w(s).
$$
In every such pair sum $i$ runs over the entire line and only the distance
$a$ is restricted to be positive. Bounds for one component apply to each by
rotation invariance. Constants can depend on $\kappa$ except where expressly
stated.

The estimate proved below is
$$
 t\le C W(t)\left(\sqrt R+\frac{tW(R)}{R^{3/2}}\right)
 \qquad(t\ge1,\ R\ge R_0).                                      \tag{Y1}
$$
It gives **unconditionally**
$$
 W(t)\ \gtrsim\ t^{3/5},\qquad
 \limsup_{t\to\infty}\frac{\log W(t)}{\log t}
 \ \ge\ \frac{3-\sqrt3}{2}.
$$
The same bounds hold for the root mean square of $w$ up to $t$, as well
as for its Abel analogue. [The Drude argument](drude.md) separately rules out a ballistic part. The powers here concern a running maximum and two mean squares. They do not fix the exact exponent or give the same polynomial lower bound at each sharp time.

## 1. Frequency and locality conventions

Use [Section 1 of the Drude argument](drude.md) for the trace-space dynamics, its Fourier fibers, the common operator domain and the bounded estimate $\|L(k)-L(0)\|\le C|k|$. Here $\tau$ denotes the scalar range parameter above, and $\omega$ denotes the trace. For a per-site vector, time evolution means the unitary group of $L(0)$.

We use the tracial propagation bound (D4) in the companion Drude
argument. If $X$ is one component of $\mathbf S_0$ or
$\mathbf j_0$, and $\mathbb E_l$ is tracial conditional expectation
on $[-l,l]$, then
$$
 \|(1-\mathbb E_l)\alpha_s(X)\|_2\le C e^{v|s|-\mu l}.
                                                               \tag{Y2}
$$
The interaction has finite exponential norm for sufficiently small
$\mu>0$. The current at time zero has an exponentially decaying
operator-norm shell expansion since there are $a$ bonds of length
$a$ crossing the cut. Summing the local bound over those shells
after decreasing $\mu$ gives (Y2). For a centered operator supported
in an interval of length $b$, the norm in any fiber is at most
$\sqrt{2b+1}$ times its tracial $L^2$ norm by product factorization.
Consequently (Y2) with an adjusted exponent applies also to the
fiber norm of the remainder, by shell expansion. This justifies
continuity in momentum as well.

Write $I(k,s)=I_0^u(s)(k)$ and $j(k)=j_0^u(k)$ for one component.
The initial current obeys $\|j(k)-j(0)\|\le C|k|$ by summing bond lengths
and the distances of their anchors. The integrated current solves
$\partial_s I(k,s)=iL(k)I(k,s)+j(k)$ with zero initial value.
Variation of constants, with $D=L(k)-L(0)$, gives
$$
 I(k,s)-I(0,s)=
 \int_0^s e^{i(s-u)L(k)}
     [j(k)-j(0)+iD I(0,u)]\,du .
$$
Since $W(1)>0$ by the nonzero current and strong continuity,
$$
  \sup_{0\le s\le T}\|I(k,s)\|\le C W(T)(1+|k|T),
       \qquad T\ge1,\quad |k|\le\pi .                          \tag{Y3}
$$
In the same range $\|j_0^u(s)(k)\|$ and $\|S_0^u(s)(k)\|$ are bounded
uniformly by fiber unitarity. The source term in the difference formula
is essential to get (Y3) in place of a bound of order $|k|T^2$.

## 2. The cut-off charge and its exact commutator

Take a smooth real function $\phi$ on $[0,\infty)$ equal to one up to
one and zero from two onwards, decreasing between. Write $G=-\phi'$.
Define
$$
 f_a=\tau[\coth(\kappa a)-1+\phi(a/R)],\qquad
 Q_R=\sum_{i<j} f_{j-i} B_{ij}^z .
$$
This is the zero-momentum vector of an exponentially localized density
for each finite $R$. Hilbert orthogonality of Pauli strings yields
$$
 \|Q_R\|^2=\tfrac18\sum_{a\ge1} f_a^2,\qquad
 (\mathcal J,Q_R)=\tfrac18\sum_{a\ge1} a h_a f_a\ge\tfrac18 .
                                                               \tag{Y4}
$$
Indeed $h_1=f_1=1$ for $R\ge1$. Since
$0\le\tau(\coth(\kappa a)-1)\le 1/a$, one has
$\|Q_R\|\le C(1+\tau\sqrt R)$ with absolute constant.

For $i<j<k$ use $a=j-i$, $b=k-j$, $c=a+b$, and write
$T_i=S_i^z(\mathbf S_j\cdot\mathbf S_k)$ and cyclic permutations for
$T_j,T_k$. A single-bond computation gives
$$
 i[\mathbf S_i\cdot\mathbf S_j,B_{ik}^z]=T_i-T_j,\qquad
 i[\mathbf S_i\cdot\mathbf S_j,B_{ij}^z]=(S_i^z-S_j^z)/2 .
$$
The latter term telescopes in the zero fiber. Contributions to
$iLQ_R$ on three sites have the form
$$
 A(T_i-T_j)+B(T_j-T_k)+C(T_i-T_k),
 \quad
 A=h_a(f_c-f_b),\quad B=h_b(f_c-f_a),\quad C=h_c(f_a+f_b).
$$
The uncut coefficient $\tau\coth(\kappa a)$ gives $A=B=-C$ by the
addition formulas for hyperbolic sine. With $\phi_a=\phi(a/R)$ the
remaining coefficient is exactly
$$
 A+C=\tau\{h_a(\phi_c-\phi_b)+h_c(\phi_a+\phi_b-2)\},            \tag{Y5}
$$
and $B+C$ is obtained by interchanging $a,b$. For distinct sites,
$T_i-T_j=-(B_{ij}\times\mathbf S_k)^z$.
The analogous identity for $T_j-T_k$ uses the spectator $i$.
Every component of these differences is a three-site Pauli string.
Distinct ordered distance pairs are therefore orthogonal.

For clarity, the cutoff error obeys the uniform estimate
$$
                 \|LQ_R\|\le C\tau/\sqrt R.                     \tag{Y6}
$$
For the first term of (Y5), use $|\phi_c-\phi_b|\le C a/R$ with
$b\le2R$ and $\sum a^2h_a^2\le\sum a^{-2}$ since $h_a\le a^{-2}$.
For the second term use $\sum_{c>R} c h_c^2=O(R^{-2})$.
These estimates also prove absolute convergence of the squared
coefficients independently of the small-$\kappa$ limit.

For fixed $\kappa$ there is a more useful expansion
$$
 iLQ_R=\tau B_R+E_R,\qquad \|E_R\|\le C_\kappa R^{-3/2},\qquad
 B_R=\frac1R\sum_{x,n}G(|n-x|/R)(\mathbf j_x\times\mathbf S_n)^z .
                                                               \tag{Y7}
$$
Products on the right have the order shown. To verify (Y7), first
discard bonds of length at least $R/4$ in $B_R$, with exponentially
small norm error. For example, the centered norm of one monomial
of diameter $D$ is at most $C\sqrt{1+D}$ times the product of the
operator norms. There are $O(R)$ spectator offsets and $a$ placements
at each cut for bonds of length $a$. The discarded error is bounded
by a polynomial times an exponential. In (Y5) the $h_c$ term has
exponentially small norm since $c>R$ whenever its cutoff factor
is nonzero. Large $a$ in its first term likewise cost exponentially
little by the preceding squared-coefficient bounds. For a short
bond $(i,j)$ and spectator $k>j$, compare
$$
 h_a(\phi_b-\phi_{a+b})
   = h_a\int_0^a G((b+u)/R)\,\frac{du}{R}
 \quad\text{with}\quad
 \frac{h_a}{R}\sum_{x=i}^{j-1}G((k-x)/R).
$$
The difference is bounded by $C a h_a/R^2$ and only $O(R)$
values of $b$ contribute. A spectator to the left uses the other
endpoint Riemann sum with the same bound. Squaring and summing
over the triples gives $O(R^{-3})$, as claimed.

## 3. A factorization estimate for separated products

Choose $T=\epsilon R$ with a fixed $\epsilon>0$ small enough that
the remainder in (Y2) at $l=\lfloor R/12\rfloor$ is exponentially
small uniformly for $0\le s\le T$. Increase $R_0$ so $T\ge1$.
In products below take $X,Y$ to be components at the origin of
$\mathbf I(s)$, $\mathbf j(s)$, or $\mathbf S(s)$, and consider
$$
 \mathcal B_u(X,Y)=\frac1R\sum_{x,r}u_r\,\theta_x(X)\theta_{x+r}(Y).
$$
Split offsets into the positive and negative groups before taking
norms. In each group $R-1\le|r|\le2R+1$. All weights are bounded.
One can replace both entries with their centered truncations at
radius $l$ with norm error $O(e^{-cR})$, uniformly in time. Indeed
expand each product simultaneously in truncation radii $b$ from
$l$ to infinity. In its increment from radius $b$ to $b+1$ put
the changing factor in trace $L^2$ and the other in operator
norm. The latter is at most $C(1+T)$ by contractivity of
conditional expectation. The former has the bound
$C(1+T)e^{vT-\mu b}$ by (Y2). Centering is an $L^2$ contraction.
Passing to a fiber costs at most $C\sqrt{1+R+b}$ by the support
length of the product. The sum over $b\ge l$ is exponentially
small and there are only $O(R)$ offsets with prefactor $1/R$.

For such truncated entries the following identity is exact for
one group of offsets, with $U(k)=\sum_r u_r e^{ikr}$:
$$
 \|\mathcal B_u(X,Y)\|^2=
 \frac1{R^2}\int_{-\pi}^{\pi}|U(k)|^2
             \|X(k)\|^2\|Y(-k)\|^2\,\frac{dk}{2\pi}.             \tag{Y8}
$$
For real weights the sign of $k$ in the last two factors may
equivalently be reversed after integration. In the product of
the terms at offsets $r,r'$ and relative translation $b$, the
four centers are $0,r,b,b+r'$. A center isolated from the other
three by distances exceeding $2l$ gives zero expectation. Since
each of the original pairs has separation greater than $4l$,
the only remaining possibility is two disjoint pairs. The crossed
pairing is impossible since the offsets have the same sign.
The expectation then factors as
$\omega(X^*\theta_b X)\omega(Y^*\theta_{b+r'-r}Y)$.
Summing proves (Y8) for the real weights used here. Replacing
the truncated fiber norms on its right by the full ones incurs
only exponentially small errors by the same shell estimate.

Take $g_r=G(|r|/R)$ and $\Delta g_r=g_{r+1}-g_r$.
For either half of the offsets, Parseval and first and second
finite differences give
$$
 \int_{-\pi}^{\pi}|U(k)|^2(1+R|k|)^2\frac{dk}{2\pi}
       \le C R^{1-2a},\qquad
    u=g\ (a=0),\quad u=\Delta g\ (a=1).                         \tag{Y9}
$$
Indeed $|k|\le(\pi/2)|e^{ik}-1|$ on this interval and the
differences of order $j$ are bounded by $C_j/R^j$ on $O(R)$
sites. Splitting the halves creates no jump near zero.
Combining (Y3), (Y8), (Y9) for the two groups separately gives,
uniformly for $s\le T$ and components $u,v$,
$$
 \begin{split}
 \|\mathcal B_g(I^u(s),S^v(s))\|&\le C R^{-1/2}W(T),\\
 \|\mathcal B_{\Delta g}(I^u(s),j^v(s))\|&\le C R^{-3/2}W(T).
 \end{split}                                                   \tag{Y10}
$$
This argument uses no spatial decorrelation hypothesis on the
current within its light cone.

## 4. Averaging and the variational inequality

Let $A_R=T^{-1}\int_0^T\alpha_s Q_R\,ds$. By (Y4),
$\|A_R\|\le C\sqrt R$. For $s\le T$,
$(\mathcal J,\alpha_s B_R)=O(e^{-cR})$. To see this truncate the
three respective entries at radius $l$ as before. No translate
of the current at time zero can touch both ends at distance
at least $R$, so at least one centered operator is isolated.
Consequently (Y4) and (Y7) give
$$
  |(\mathcal J,A_R)|\ge \tfrac18-C T R^{-3/2}-C T e^{-cR}
                          \ge\tfrac1{16}
                                                               \tag{Y11}
$$
for all sufficiently large $R$.

Use the product rule, integrate the first current in time, and
use the continuity equation on the spectator. In the notation
of (Y7) the result is
$$
 \begin{split}
 \int_0^T\alpha_s B_R\,ds
  ={}&\frac1R\sum_{x,n}g_{n-x}
          (\mathbf I_x(T)\times\mathbf S_n(T))^z\\
   &-\int_0^T\frac1R\sum_{x,n}\Delta g_{n-x}
          (\mathbf I_x(s)\times\mathbf j_n(s))^z ds .
 \end{split}
$$
Indeed the term involving $j_{n-1}$ shifts the weight to
$g_{n+1-x}$. Products need no commutation at coincident support.
All identities are of centered densities, and for finite $R,T$
the exponentially localized expansions justify the integrations.
It follows from (Y7) and (Y10) that
$$
 \|LA_R\|\le C\left[\frac{W(T)}{T\sqrt R}
                        +\frac{W(T)}{R^{3/2}}+\frac1{R^{3/2}}\right]
                 \le C \frac{W(R)}{R^{3/2}} .                   \tag{Y12}
$$

For any $A$ in the domain of $L$ one has
$$
 t|(\mathcal J,A)|
  \le w(t)\|A\| + \|LA\|\int_0^t w(s)\,ds.                      \tag{Y13}
$$
This follows by writing the left side as the absolute value of
$\int_0^t(\alpha_s\mathcal J,\alpha_s A)\,ds$ and integrating
by parts on the first factor. Substituting (Y11) and (Y12)
proves (Y1).

## 5. Consequences and limitations

Put $R=t^{4/5}$ in (Y1). Since $W(R)\le W(t)$, one gets
$1\le C(y+y^2)$ with $y=t^{-3/5}W(t)$. If
$W(t)=O(t^\beta)$, $0\le\beta\le1$, choose instead
$R=t^{1/(2-\beta)}$ to get
$W(t)\gtrsim t^{1-1/(4-2\beta)}$. This proves the claimed
limsup exponent bound by taking $\beta$ down to that limsup
when it is less than one. In particular a genuine power law for
the root mean square width must have exponent at least
$(3-\sqrt3)/2$.

For the spectral measure $\mu$ of $\mathcal J$ under $L(0)$,
$$
 \frac1t\int_0^t w(s)^2 ds
  =\int\frac{2(1-\sin(\lambda t)/(\lambda t))}{\lambda^2}\,d\mu(\lambda)
  \asymp \int\frac{t^2}{1+t^2\lambda^2}\,d\mu(\lambda)
  \asymp W(t)^2 .                                               \tag{Y14}
$$
Use continuous values at zero and the uniform inequality
$|(\exp(i\lambda s)-1)/\lambda|^2\le C t^2/(1+t^2\lambda^2)$
for $0\le s\le t$. Thus the Abel current integral
$\int_0^\infty e^{-s/t}(\mathcal J,\alpha_s\mathcal J)\,ds$
is $\gtrsim t^{1/5}$ in the tracial state. The current correlation
is real and even. By (D1) in [the Drude proof](drude.md), the entire estimate concerns spectral weight away from the atom at zero. No absolute continuity assumption is needed.

The usual second moment is exactly $w(t)^2$ in unnormalized spin
units. In fact $\|S^z(t)(k)-S^z(0)(k)\|^2=|e^{ik}-1|^2\|I(k,t)\|^2$ by continuity. The left side equals
$2\sum_x(1-\cos kx)\omega(S_x^z(t)S_0^z)$ since the total spin
is conserved and the tracial correlations are real. Divide by
$k^2$ and pass to the limit using (Y2) for each fixed $t$.
Divide by susceptibility $1/4$ for the normalized second
moment. No positivity of the individual two-point values is
assumed. A lower bound on a time average alone need not give
a pointwise lower bound of the same order because a sharp-time
spectral multiplier has zeros.

## 6. Uniform small-$\kappa$ statements from the unaveraged trial

The constants in (Y4), (Y6) are absolute. With
$R=\max(1,t)$, (Y13) gives
$$
 W(t)\ge \frac{c t}{1+\tau\sqrt t}\quad (t\ge1),\qquad
 \int_0^\infty e^{-s/t}(\mathcal J,\alpha_s\mathcal J)\,ds
       \ge \frac{c t}{1+\tau^2 t}.
$$
The second follows from (Y14). This argument takes the
thermodynamic limit at each positive $\kappa$.

A pointwise statement holds through the crossover window. For
$0<\kappa\le1$, set $b_a=\tau(\coth(\kappa a)-1)$ and $p_a=a h_a$.
Then $\sum_a(b_a-p_a)^2\le C\kappa$. For $a\le1/\kappa$ compare
each to $1/a$, using the bounded Taylor remainders on $[0,1]$
of $x\coth x$, $(x/\sinh x)^2$, $\tanh x/x$ and
$(\sinh x/x)^2$ to get error $O(\kappa)$ per coefficient.
On the tail both are bounded by $1/a$. Therefore
$$
 \|\alpha_t\mathcal J-\mathcal J\|
 \le 2\|\mathcal J-Q_R\|+t\|LQ_R\|
 \le C(\sqrt\kappa+\tau\sqrt R+t\tau/\sqrt R).
$$
Take $R=\max(1,t)$ and square. For $t\ge0$ this gives
$$
 0\le \|\mathcal J\|^2-(\mathcal J,\alpha_t\mathcal J)
       \le C(\kappa+\kappa^2 t).
$$
In particular the correlation stays bounded below by a positive
constant for $\kappa$ sufficiently small and $0\le t\le c/\kappa^2$.
For $\kappa\to0$ and $\kappa^2 t\to0$ it converges uniformly on
$[0,t]$ to $\sum_{a\ge1} a^{-2}/8=\pi^2/48$ by dominated convergence.
This last assertion identifies a near-ballistic interval and is
complemented by the [matching upper bound on the threshold time](uniform.md).

## 7. A superdiffusive lower bound uniform in the interaction range

The preceding argument gives, with absolute constants and $t\ge1$,
$$
 W(t)\ge c\min\{t,\ \max(\tau^{-1}\sqrt t,\,
                           \tau^{-7/10}t^{3/5})\}.              \tag{Y15}
$$
The second superdiffusive estimate improves over the first bound of
Section 6 at $t\gtrsim\tau^{-3}$. Here are the additional details.

The key improvement in propagation is orthogonality of the ranges
of the blocks moving the leftmost occupied point strictly to the
left by distinct positive distances $u$. Indeed this movement
must add a new site. The old leftmost site is still occupied,
since a nonzero Pauli commutator with one endpoint outside the
support cannot remove the other endpoint. Thus the first two
occupied positions in the output have gap exactly $u$. The same
argument works on finite intervals for the full shift-$u$ operators
with all initial anchors, and after reflection for the right end.
The opposite shifts are adjoints. Hence the bound (D2) may be summed
in quadrature for the negative shifts and again for the positive
shifts, using adjoints in the latter case.

There are absolute $C,c>0$ with
$$
 h_a\le C a^{-2}e^{-c\tau a},\qquad
 H_u=\sum_{a\ge u} h_a\le C u^{-1}e^{-c\tau u/2}.
$$
For $\kappa\le1$ this follows from the boundedness of
$(x/\sinh x)^2e^x$ on $x\ge0$, and for $\kappa\ge1$ use
$h_a\le C e^{-2\kappa(a-1)}$. With $\eta=c\tau/8$ and a possible
adjustment of $c$, the improved bounds give
$$
 \begin{split}
 \|L(k)-L(0)\| &\le C |k|(\sum_{u\ge1}u^2H_u^2)^{1/2}
                \le C |k|/\sqrt\tau,\\
 b_\eta &\le C(\sum_{u\ge1}(e^{\eta u}-1)^2H_u^2)^{1/2}
                \le C \sqrt\tau .
 \end{split}
$$
The second bound is the one in (D4). The cut current has
$\|j(k)\|\le C$ and
$\|j(k)-j(0)\|\le C|k|(\sum_{a\ge1}a^4 h_a^2)^{1/2}\le C|k|/\sqrt\tau$ by orthogonality of distance-$a$ words.
The lower bound $W(1)\ge c>0$ is uniform, since
$\|\mathcal J\|\ge1/\sqrt8$ and $\|L(0)\mathcal J\|\le C$
by the two-occupied-site sector bound from the proof of (D2)
and $\sum_a h_a\le\sum_a a^{-2}$. Thus (Y3) becomes
$C W(T)(1+|k|T/\sqrt\tau)$.

Now take $R\ge C_0\tau^{-2}$ and $T=\epsilon\sqrt\tau\, R$,
with absolute small $\epsilon$ and sufficiently large $C_0$.
In (Y2) at radii $l\ge R/12-1$, the current bound follows by
splitting the initial bonds at length $l/2$, using (D4) on
the shorter ones and summing the longer ones directly. This
costs at most a fixed polynomial in $1/\tau$ in front of an
exponential $e^{-c'\tau l}$ with an absolute $c'>0$. The shell
estimates of Sections 3 and 4 retain only fixed polynomial
losses in $R,1/\tau$ multiplying $e^{-c''\tau R}$, as do the
discarded long bonds in (Y7). All are smaller than any fixed
inverse power of $R$, uniformly since $\tau R\ge\sqrt{C_0R}$.
The Riemann sum error in (Y7) is at most $C\tau R^{-3/2}$
by $\sum a^2 h_a^2\le C$. The modified (Y3) is sufficient for
(Y9) since $T/\sqrt\tau=\epsilon R$. Thus (Y10) holds with an
absolute constant and (Y11) remains true uniformly, while
$$
 \|LA_R\|\le C\sqrt\tau\, W(T)R^{-3/2}.
$$
Plugging into (Y13) gives
$$
 t\le C W(t)\big(1+\tau\sqrt R+
                         t\sqrt\tau\, W(T)R^{-3/2}\big).
$$
For $t\ge C_1\tau^{-3}$ with $C_1$ sufficiently large take
$R=t^{4/5}\tau^{-3/5}$. Then $T\le t$, $R\ge C_0\tau^{-2}$
and $\tau\sqrt R\ge1$. It follows that
$1\le C(y+y^2)$ for $y=\tau^{7/10}t^{-3/5}W(t)$.
For smaller $t$ the bound of Section 6 suffices, after changing
the constant. This proves (Y15).
