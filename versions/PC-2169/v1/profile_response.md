# The first profile correction in the crossover regime

Use the spin normalization, Fourier sign and $J=1$ of [the one-spin proof](velocity.md). Write $s=\sqrt2 S_0^+$, so $\|s\|=1$. Let $\nu$ be the uniform probability measure on $[-\pi/2,\pi/2]$ from [the velocity law](law.md). A pair $v,w$ without other qualifications has product law $\nu\otimes\nu$. The microscopic generator at fixed macroscopic momentum $p$ is
$$
          G_t=itL_\kappa(p/t).
$$
For fixed $p\in\mathbb R$, $u\ge0$, put $C_t(u,p)=(s,e^{uG_t}s)$. We obtain the expansion
$$
 \begin{aligned}
 C_t(u,p)&=\int e^{ipuv}\,d\nu(v)+\lambda^2 C_2(u,p)+o(\lambda^2),\\
 C_2(u,p)&=-\frac12\int_0^u
     \mathbb E\frac{(e^{ip(u-a)v}-e^{ip(u-a)w})
                    (e^{ipav}-e^{ipaw})}{|v-w|}\,da .             \tag{C1}
 \end{aligned}
$$
The meaning is the following nested limit, which does not assume existence of a crossover function at fixed positive $\lambda$. For each $\lambda>0$ take the limit superior of the absolute error as $t\to\infty$ and $\kappa\sqrt t\to\lambda$. That limit superior divided by $\lambda^2$ tends to zero as $\lambda\downarrow0$. The quotient in the integral is bounded near $v=w$ and extends by zero. In particular
$$
                    C_2(u,p)=\frac{\pi u^3}{36}\,p^2+O_u(p^4)
$$
by $\mathbb E|v-w|=\pi/3$ and reflection symmetry. This last statement expands the coefficient function only.

We use the one-spin cyclic space, its ordered products and a graph approximation in which the velocity polynomial has fixed finite degree at the first limit. Two applications of Duhamel's identity make the only required two-slot evolution one at $\kappa\sqrt t\to0$. In particular no self-adjointness assumption about an infinite interacting hierarchy enters (C1).

## 1. The evaluation action of the three microscopic generators

Use normalized Cartesian spin slots $e_b=2S_0^b$, $1\le b\le3$. Define the Hermitian matrices $T^a e_b=i\sum_c\epsilon_{abc}e_c$, the spin-one commutator representation. There is an isometric one-slot space
$$
        \mathcal V=L^2(\nu)\otimes\mathbb C^3\ \subset\ \mathcal K
$$
in the anchored zero fiber. Its constant vectors are the normalized spins, and the three operators $D_*^a=[\mathcal J_*^a,\cdot]$ of the inverse-square point act on it by multiplication by $v T^a$. Here $\mathcal J_*^a$ has coefficients $1/r$ as in (V1).

Indeed the trace proof of (L4) applies jointly to all three components. The same derivation on the parameters gives the same commutator equation (L3) for each component by rotations, so polynomial words in all components and total spins have constant trace. The estimates and passage to the line in (L5)–(L6) are unchanged for any fixed finite word of commutators, including mixed components. In the separated-field evaluation, dropping the two-body terms leaves the same velocity $v_j$ multiplying $T^a$ at each site $j$ for every component $a$. Thus every matrix element between normalized spin slots of every word in the three generators is the integral of the corresponding word in $vT^a$. Applying this to the Gram matrices proves the isometry on polynomial-generated vectors. These include all polynomial spin slots since a positive or negative eigenvector of $T^3$ gives every power of $v$ and these vectors can be rotated to span the three spin directions at each degree. Density and closure prove the assertion. The zero-fiber vector of the left-anchored inverse-square current of component $a$ is $v e_a/2$, by $D_*^3 S^+=\mathcal J_*^+$ and spin rotation.

## 2. Products at fixed total momentum

We spell out the finite-degree limit used below. Use ordered macroscopic positions with one translation removed. In the $n$-slot space the amplitudes are tensors in $\mathcal V^{\otimes n}$ on $x_1<\cdots<x_n$ with simultaneous translation phase
$$
           F(x_1+a,\ldots,x_n+a)=e^{ipa}F(x_1,\ldots,x_n).
$$
Use Lebesgue measure in the $n-1$ gaps, or equivalently fix $x_1=0$. Take a Hilbert direct sum over $n\ge1$. This removes the factorial of an unordered presentation. Initially use bounded smooth profiles of compact support in the gaps away from all coincidences, with finite-word spin-slot approximants. The same construction works for slots anywhere in $\mathcal K$. Sample the gaps at integer positions divided by $t$, with factor $t^{-(n-1)/2}$. Multiply the translated word representatives at the ordered positions and pass to the $p/t$ fiber. Equivalently use the first center at zero, taking its translates with the indicated phase. For fixed finite anchored shapes and separated profiles this is asymptotically isometric by the lattice Riemann sum. Each resulting word decomposes uniquely into its separated clusters. For two finite lists of lifts, fixed diameters and sufficiently large $t$, distinct cluster counts are orthogonal and like clusters pair in order. The inner products of all such lists converge by the same argument.

A microscopic family represents a limiting vector if it is approximable in these norms by finite lists as in [the two-slot proof](area.md), Section 4. In particular a finite collection of represented vectors has convergent Gram matrix. Discontinuous bounded profiles off a null set of positions may be sampled directly when Riemann integrable with compact support. Cutting out a neighborhood of the diagonals and then approximating by smooth functions gives the same representatives for fixed finite shapes by counting lattice points. In the convergence of expressions below the total microscopic degree is always bounded at a fixed polynomial degree. Every limiting slot needed then has an approximation by finite words of bounded degree. This follows initially from the size bound for the microscopic commutators in (V1) and is preserved by each of the finite operations below.

For a finite list in charge $+1$ we will need the one-slot vector $s=(e_1+i e_2)/\sqrt2$, constant in $v$, and the two slots $s$ and $e_3$. In the latter case the position of the positive slot can be set to zero, with the position $r$ of the neutral slot running over both signs. This is an isometric reparametrization of the two corresponding ordered charge sectors. The velocity variables are $v$ of the positive slot and $w$ of the neutral slot. The free anti-self-adjoint generator in these coordinates is
$$
        G_1=ipv,\qquad G_2=ipv+(w-v)\partial_r .                  \tag{C2}
$$
The free two-slot unitary is $e^{ipv a}b(r+(w-v)a,v,w)$ on an amplitude $b$.

We will use that this unitary is the microscopic strong limit on these two slots for $\kappa\sqrt t\to0$. This is a direct variant of (A4)–(A9). To see all changes, include a total momentum $p/t$ by taking the fiber of the product with its first factor at zero. The momentum $k$ of the relative Fourier weight now gives the two factors at $(p-k)/t,k/t$ in (A5), since a shift of the first anchor by $a$ contributes $e^{-ipa/t}$. All phase estimates in (A4) are unchanged. The two charges are distinct, so the exchanged pairing still vanishes. Polynomial velocity slots $v^m e_b$ are realized by rotating linear combinations of (V6), with the sign $(-1)^m$ inserted if using $s^-$, so both slots have physical generators $i(p-k)v$ and $ikw$. For a neutral slot the approximants may be projected to charge zero, since the microscopic generator preserves this charge. The limiting generator is precisely (C2) by relative Fourier inversion. Products with compact relative frequency support and polynomial velocity factors form a core by boundedness of the velocities and spectral truncation in the relative frequency. The lifted graph convergence and polygonal evolution argument (A8)–(A9) apply verbatim. The lifts used there represent the same gap-space vectors, by truncating the fixed-degree one-slot limiting vectors first to finite-word shapes in (A4), and then using the Riemann sum for the resulting smooth separation weights. This proves the indicated free-limit assertion for every represented pair family by density.

## 3. Actions with a fixed number of slots

Let $\phi$ be the cutoff of the finite-range $Q(t)$ in (V4), equal to one near zero and zero beyond two. Let $D_t=[Q(t),\cdot]$ at $p/t$, and put
$$
                      R_t=[G_t,D_t].
$$
For the limit $t\to\infty$, $\kappa\sqrt t\to\lambda$ with $0<\lambda\le1$, these actions on fixed-degree separated profiles converge to
$$
              D_\lambda=D_0+\lambda C,\qquad
              R_\lambda=\lambda B .                             \tag{C3}
$$
Here $D_0=\sum_j v_j T_j^3$ on $n$ slots, and $C,B$ each have just a raising and a lowering part between neighboring slot counts. Both are symmetric there, with each lowering block the adjoint of the raising block. On an old slot at $x$ of velocity $v$ the raising rule of $C$ is to insert a slot at $y$ with new velocity $w$ and apply
$$
          \frac12\operatorname{sgn}(y-x)\phi(|y-x|)
                         \sum_{a,b}\epsilon_{3ab} T_x^a\otimes e_b.
 \tag{C4}
$$
The new slot is inserted in its position in the ordered list. Sum over the choices of old slot and insertion. This means the output is evaluated as a function of all the positions, with the input evaluated on those preceding the insertion, using the simultaneous translation phase if the first position changes. For $B$ the rule is the same with the scalar $\operatorname{sgn}(y-x)\phi(|y-x|)$ replaced by
$$
                            (w-v)\phi'(|y-x|).                    \tag{C5}
$$
This is differentiation away from collisions by the free transport of the two coordinates. The derivative of the discontinuous sign at zero is excluded.

We give the convergence argument in some detail. All operator-norm errors below are on fixed bounded-size microscopic sectors. The estimates for commutators with two- and three-site sums in Section 1 of [the velocity proof](velocity.md) apply. Writing $\tau=\tanh\kappa$, the difference between the kernel of $Q(t)$ and the sum of $1/r$ and $\tau\phi(r/t)$ tends to zero in the one-offset square norm. Indeed $\tau(\coth(\kappa r)-1)\phi(r/t)\to1/r$ pointwise and is bounded by $1/r$. The $1/r$ commutator can first be cut to any fixed microscopic range with arbitrarily small sector error. A fixed-range commutator acts on each separated cluster individually, giving the zero-momentum one-slot commutator in the limit. Any shift of a cluster anchor is bounded at fixed range and has vanishing effect on the smooth macroscopic profile and phase. The square-sum bound then removes the cutoff. This gives $D_0$.

For $R_t=\operatorname{ad}_{it[H,Q(t)]}$ the relevant three-site operator, up to a sector error tending to zero, has the following approximation. Write $\mathcal J_{x,M}^a=\sum_{l=1}^M l^{-1} C_{x,x+l}^a$ for the truncated inverse-square current. First take $t\to\infty$ and then $M\to\infty$. The approximating operator before the commutator is
$$
  \frac{\lambda}{\sqrt t}
       \sum_{x,y}[-\phi'(|y-x|/t)]
                  (\boldsymbol{\mathcal J}_{x,M}\times S_y)^3 .   \tag{C6}
$$
For a verification use the triple coefficients of Section 3 of the velocity proof. For $a,b\ge1$, $c=a+b$, the first coefficient before multiplying by $t$ is
$$
      h_a w_b(\phi_c-\phi_b)
         +h_c\big[w_a(\phi_a-\phi_c)+w_b(\phi_b-\phi_c)\big],
 \qquad w_a=\tau\coth(\kappa a),\quad \phi_a=\phi(a/t).
$$
It multiplies $-(C_{ij}\times S_k)^3$ at positions $i<j<k$ with gaps $a,b$. The other coefficient interchanges the gaps and multiplies $-(C_{jk}\times S_i)^3$. The $h_c$ terms after multiplying by $t$ have square sum at most $C t^2\sum_{c>t}c^{-4}(1+c\kappa^2)=o(1)$. The part $a\ge t/2$ of the first term has square sum $O(t^{-1}(1+t\kappa^2))$ by the same estimates as in (V4). For $M<a<t/2$ it is bounded in squared norm after multiplication by $t$ by
$$
       C t(\kappa+1/t)^2\sum_{a>M}a^2 h_a^2 \le C/M .
$$
For fixed $a$ the nonzero differences involve $t/2\le b\le 2t$. Here $\sqrt t\, w_b\to\lambda$ uniformly, $a h_a\to1/a$, and $t(\phi_c-\phi_b)=a\phi'(b/t)+O_a(t^{-1})$. Changing the anchoring of the large distance by $a$ is immaterial. These limits prove (C6) in the two-offset square norm and hence on bounded-size sectors.

We explain once the passage from such macroscopic commutators to the insertion and its adjoint. Use finite-word shapes in separated profiles and fixed microscopic ranges. The acting operator comprises pairs of fixed local factors with a bounded macroscopic weight of compact support times $t^{-1/2}$. One local factor must overlap an input cluster. If the other is far from every cluster it inserts its own zero-fiber vector, and the overlapping factor acts by its translation-summed commutator on the given cluster. Summing over the bounded relative displacements that overlap gives that local commutator, since microscopic shifts of the weight, profile and phase vanish in the Riemann sum away from the diagonals. The inserted position has the extra normalization $t^{-1/2}$. Nonzero commutators on the overlapping cluster have zero trace, so it does not disappear. The contribution with the two acting centers within a fixed microscopic distance is negligible by the fixed-sector square bound. Positions of the new center within $\delta t$ of any old cluster have norm $O(\sqrt\delta)$ for the insertion part by counting, at fixed input shapes and bounded profile. One may thus restrict first to macroscopically separated output centers and then remove the additional restriction.

When both factors hit different old clusters the coefficient still has the extra $t^{-1/2}$. If both clusters survive this part tends to zero by counting, with only boundedly many microscopic offsets per cluster. If one disappears, a free sum over its position remains. For each assignment of surviving shapes and fixed surviving positions, this gives precisely a Riemann sum with measure $1/t$, since the lower slot count removes another factor $t^{-1/2}$ from the normalization. It converges in norm by bounded compact supports and Riemann integration. Both clusters cannot disappear in a commutator, since the coefficient of the identity on their union is zero. The limiting contraction is the adjoint of the insertion, by pairing against finite separated test profiles and microscopic symmetry of the commutators. These counts work also for the signed weight in (C4), which is smooth on separated positions. If the first cluster disappears, its position is summed relative to the new first center with the indicated momentum phase. The count and the adjoint argument are unchanged.

The $1/2$ in (C4) is the normalization of the inserted spin. In (C6) the current at an old slot acts by $v T^a$ and a new current contributes $w e_a/2$ as $M\to\infty$. Exchanging the two factors in the cross product reverses the sign. Hence (C6) gives $(v-w)[-\phi'(|y-x|)]$ times the tensor factor, as in (C5). A one-slot commutator with a finite-range current converges to the corresponding $D_*^a$ on any bounded-size sector, by the square bound. Together with Section 1 this proves (C3)–(C5). The estimates just used imply strong convergence on each fixed bounded-size represented family of the required types, by finite-shape approximation. Indeed the microscopic operators are uniformly bounded on that sector, and all the limiting velocity polynomials and their products have finite degree representatives. For an adjoint contraction the local slot action uses the same spin or current commutator on the retained cluster and a pairing with the spin or current of the removed cluster. Thus the entire limiting action preserves the indicated velocity-slot spaces.

On $n$ slots $\|D_0\|\le C n$, and the two off-diagonal operators on this sector have norm at most $C(n+1)^{3/2}$. To verify the latter bounds, choose the old interacting slot in at most $n$ ways. For each slot the extra position has a bounded integration interval and the spin and velocity matrices are bounded. Summing squares over the disjoint possible ordered positions of the inserted slot costs only the integral over that interval. Forgetting which slot was inserted costs at most $\sqrt{n+1}$ by Cauchy-Schwarz. This proves the raising estimate, and the lowering estimate follows by adjoints.

### The two particular blocks

On the single positive slot write $F(v)$ for an amplitude multiplying $s$. Put $d=v-w$ and
$$
                 c(r)=-\frac i2\operatorname{sgn}(r)
                            \phi(|r|)e^{ipr}.
$$
On the ordered pair with positive slot first in the charge convention of (C2), the raising parts are
$$
            C_{21}F=c(r)F(w),\qquad
            B_{21}F=(G_2 C_{21}-C_{21}G_1)_{\rm reg}F.            \tag{C7}
$$
The subscript denotes differentiation on the two open half-lines. Indeed $[C_{ij}^3,S_i^+]=i S_i^3 S_j^+$, so the old slot becomes neutral and the inserted slot positive. The phase of the old position gives $e^{ipr}$, while its displacement to the new position is $-r$. Formula (C5) now gives the second equality. On this charge pair $D_0$ multiplies by $v$ and on the single positive slot also by $v$ of that slot. The relevant lowering blocks in (C7) are $C_{12}=C_{21}^\dagger$, $B_{12}=B_{21}^\dagger$. All adjoints in this note use the trace Hilbert norm, which in the displayed two-slot coordinates is $L^2(dr\,d\nu(v)d\nu(w))$.

## 4. Polynomial trajectories and their defects

At fixed $n$ the vector $D_t^n s$ represents $X_n=D_\lambda^n s$, and its $G_t$ image represents $Y_n$ determined by
$$
        X_0=s,\quad Y_0=ipv\,s,\qquad
        X_{n+1}=D_\lambda X_n,\qquad
        Y_{n+1}=D_\lambda Y_n+\lambda B X_n .                   \tag{C8}
$$
Indeed $G_t s$ converges to the stated one-slot vector by (V5), whose domination is independent of $\kappa\sqrt t$ as long as $\kappa\to0$. The other assertions follow by the commutator identity and Section 3 on each fixed finite number of occupied sites. The commutators are taken first on finite ranges and then by bounded-size sector convergence. In particular $G_t$ itself is not being applied to a mere norm approximation.

For $0<\lambda<e^{-1}$ choose $N=\lceil|\log\lambda|\rceil$ and let
$$
 \begin{aligned}
       X_t(a)&=\sum_{n=0}^N (ipa)^n D_t^n s/n!,\\
       h_t(a)&=(\partial_a-G_t) X_t(a).
 \end{aligned}
$$
At the first limit the two families are represented by
$$
          X(a)=\sum_{n=0}^N(ipa)^n X_n/n!,\qquad
          h(a)=\partial_a X(a)-\sum_{n=0}^N(ipa)^nY_n/n! .
$$
All these limits hold uniformly for bounded $a$ at fixed $\lambda$, in the sense of uniform approximation by finite lists, since the coefficients are fixed polynomials in $a$. The vectors $X_n,Y_n$ are polynomials in $\lambda$ of degree at most $n$. In $X,h$, one may retain powers through two and replace their coefficient sums by the corresponding infinite series, with norm error $o(\lambda^2)$ uniformly for bounded $a$.

Here are bounds justifying that step. A coefficient of power $r$ in (C8) uses at most $r+1$ slots at every intermediate step and contains $r$ off-diagonal factors. Its norm is bounded by
$$
       C_p^{\,n+1}(n+1)\binom nr(r+1)^{n+r/2}
$$
using the sector bounds and allowing the marked $B$ factor in $Y_n$. After multiplying by the exponential series coefficients and including a possible time derivative, the absolute sum in $n\ge r$ is bounded by
$$
       C^{r+1}(r+1)^{3r/2}/r! .
$$
Indeed $(n+1)^2$ can be absorbed in a fixed exponential in $n+1$ and the sum in $n-r$ then contributes at most $e^{C(r+1)}$. The constants here can depend on the bounded time interval and on $p$. For $3\le r\le N$ the resulting sum with the factors $\lambda^r$ is $O((C\lambda\sqrt{N+1})^3)=o(\lambda^2)$. For $r\le2$ the discarded factorial tails at $N$ are smaller than any fixed power of $\lambda$. These estimates do not assert convergence of the infinite series at any fixed positive $\lambda$.

Use $F_a(v)=e^{ipav}$, viewed also as a one-slot amplitude. By (C7)–(C8), the order-zero term of $X$ is $F_a$, and the order-one term is the two-slot amplitude
$$
                 b_a(r,v,w)=c(r)\frac{F_a(v)-F_a(w)}{v-w}.
 \tag{C9}
$$
Indeed in $X_n$ the single insertion produces $c(r)\sum_{j=0}^{n-1}v^j w^{n-1-j}$. Quotients at equal velocities use continuous extensions. The order-zero term of $h$ vanishes. Its order-one term is
$$
                         H_a=(\partial_a-G_2)_{\rm reg} b_a .       \tag{C10}
$$
To verify this, induct on (C8) using (C7) away from $r=0$. Multiplication by $v$ commutes with both free generators. On the two open half-lines the order-one term of $Y_n$ therefore equals $G_2$ applied to that of $X_n$.

We need just the **single-slot** part at order two. If $P_a$ denotes this part of $X$, then that of $h$ is
$$
                           (\partial_a-G_1) P_a .                 \tag{C11}
$$
In fact integration by parts on the two half-lines gives
$$
        C_{12}(G_2 b)_{\rm reg}+ B_{12} b=G_1 C_{12} b
$$
for a piecewise smooth compactly supported $b$ with $b(0+)+b(0-)=0$. The endpoint terms cancel because $c(0+)=-c(0-)$. Every order-one pair in $X_n$ has exactly this property. Using (C8) and the just-proved order-one identity for $Y_n$ thus gives the order-two single-slot assertion by induction. No higher slot can feed a single slot in two off-diagonal operations starting from one. The coefficient series at the indicated orders and their regular derivatives converge by the same factorial bounds, or directly by (C9). In particular $P_0=0$.

## 5. Propagation of the defect and scalar response

Put $U_t(a)=e^{aG_t}$. The exact identity
$$
       U_t(a)s=X_t(a)-\int_0^a U_t(a-b)h_t(b)\,db                \tag{C12}
$$
holds for either sign of $a$. Since the first-order defect is a two-slot profile, only the free limit of Section 2 is needed for it. In the nested limits the first-order correction of $U_t(a)s$ to $F_a$ is
$$
         o_a=b_a-\int_0^a e^{(a-b)G_2} H_b\,db .                 \tag{C13}
$$
Here the letter $o_a$ denotes an amplitude. The error after division by $\lambda$ tends to zero in the represented-vector sense. For clarity, for the $F_a$ subtraction one can take any fixed microscopic one-slot lifts of the profiles with the required accuracy at the first limit, for instance the corresponding fixed vectors in the anchored space, which is common to all momenta.

We detail the limit order in (C13). At each fixed $\lambda$ the family $h_t(b)/\lambda$ is represented by $h(b)/\lambda$, which approaches $H_b$ in norm as $\lambda\downarrow0$, uniformly on the bounded interval. For each accuracy approximate $H_b$ uniformly by a finite list of separated two-slot profiles with continuous scalar coefficients, using continuity in $b$ and compactness of the interval. The error against the lifted list at the first limit is bounded by the limiting approximation error plus $\sup_b\|h(b)/\lambda-H_b\|$. By unitarity the same error bound times the interval length holds in the integral. For the finite list the free limit applies in the nested sense as well. Indeed if its error against any fixed finite-list approximation of the free evolution stayed too large in the nested limit, one could choose $\lambda_j\downarrow0$, $t_j\to\infty$ and $|\kappa_j\sqrt{t_j}-\lambda_j|<1/j$ still violating that bound. This contradicts the simultaneous free limit of Section 2, uniform on bounded time intervals. The same approximation argument applies to $(X_t(a)-F_a)/\lambda$ by (C9). These facts prove (C13) and allow inner products of the first-order corrections with $h_t(b)/\lambda$. They use no bounds uniform in a growing microscopic degree before the first limit.

The amplitude (C13) is explicit. For $d=v-w\ne0$, transport on the two open half-lines and the jump of $b_a$ give
$$
 o_a(r,v,w)=
 \begin{cases}
 -i\,\operatorname{sgn}(d)\,e^{ipv r/d}
           \dfrac{F_{a-r/d}(v)-F_{a-r/d}(w)}{d},
                     &0<r/d<a,\\[2mm]
 +i\,\operatorname{sgn}(d)\,e^{ipv r/d}
           \dfrac{F_{a-r/d}(v)-F_{a-r/d}(w)}{d},
                     &a<r/d<0,\\[2mm]
 0,&\text{otherwise}.
 \end{cases}                                                     \tag{C14}
$$
To check this integrate the derivative of $e^{(a-b)G_2} b_b$ along the free characteristic from $b=0$ to $b=a$. Away from zero the derivative is the integrand of (C13). If the separation crosses zero, the jump is $-i[F_b(v)-F_b(w)]/d$ from negative to positive and its negative in the reverse direction. The crossing time is $a-r/d$. This gives (C14). In particular
$$
            \|o_a\|^2=\mathbb E\frac{2}{|v-w|}
                 \int_0^{|a|}\big[1-\cos(p(v-w)b)\big]\,db .
$$
There is no dependence on the auxiliary cutoff in this amplitude.

Finally take the inner product of (C12) at $u\ge0$ with the initial vector, putting the remaining propagator on the first factor of the inner product,
$$
       C_t(u,p)=(s,X_t(u))-\int_0^u(U_t(a-u)s,h_t(a))\,da .
$$
In the integral the single-slot order-zero term pairs with the single-slot part of $h$ in (C11). It contributes exactly $(s,P_u)$ at order two by integration of $(F_{a-u},P_a)$, canceling the same term from the endpoint. The remaining contribution at order two is
$$
                   -\int_0^u(o_{a-u},H_a)\,da .
$$
Indeed the one-slot and two-slot subspaces are orthogonal, and the first-order correction in (C13) multiplied by the first-order defect is sufficient because the order-zero defect vanishes. All remaining errors are $o(\lambda^2)$ by the uniform estimates above.

Using (C10) and integrating by parts in time and on the two open half-lines leaves only the boundary expression
$$
 \int_0^u \mathbb E\left[(w-v)
     \big(\overline{o_{a-u}(0-)} b_a(0-)
                       -\overline{o_{a-u}(0+)} b_a(0+)\big)\right] da .
$$
Indeed $o_{a-u}$ solves the free equation on each side, is continuous at the propagating edge of its support since $F_0(v)-F_0(w)=0$, and the time endpoints vanish by $b_0=o_0=0$. These integrations can be made at each fixed $v\ne w$, then integrated in velocities. The amplitudes are bounded on the time interval by the elementary divided-difference estimate, and $G_2$ involves $(w-v)\partial_r$, which compensates the narrow support for nearly coincident velocities. Substituting $b_a(0\pm)=\mp i[F_a(v)-F_a(w)]/(2d)$ and (C14) gives precisely (C1).

The argument yields a response coefficient around the inverse-square limit. For a fixed nonzero $\lambda$ the commutator and defect construction on finite products still has the norm limits in (C3) and (C8). Passing to a full interacting propagator would require control beyond these finite-degree statements, in particular control of successive transitions through collision surfaces. No KPZ scaling limit is inferred here.
