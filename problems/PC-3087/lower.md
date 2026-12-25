# A time-averaged superdiffusive width bound for the Hubbard chain

## 1. Model and results

We take the thermodynamic limit first, using the normalized product trace $\omega$ and hopping one. With $d_{x\sigma}=n_{x\sigma}-1/2$ the Hamiltonian on the line is
$$
  H=H_0+U V,\qquad
  H_0=-\sum_{x,\sigma}(c^\dagger_{x\sigma}c_{x+1,\sigma}
                            +c^\dagger_{x+1,\sigma}c_{x\sigma}),
  \qquad V=\sum_x d_{x\uparrow}d_{x\downarrow}.
$$
Use $D=i[H,\cdot]$, $\alpha_t=e^{tD}$ and the spin matrices $\tau^a=\sigma^a/2$. For the two-component column $c_x$ put
$$
    S_x^a=c_x^\dagger\tau^a c_x,\qquad
    j_x^a=-i(c_x^\dagger\tau^a c_{x+1}
                         -c_{x+1}^\dagger\tau^a c_x),\qquad
    D S_x^a=j_{x-1}^a-j_x^a .
$$
The last equality follows from the canonical anticommutation relations and the on-site spin symmetry. We treat $q_x=S_x^3$. Let
$$
 \chi=\omega(q_0^2)=1/8,\quad C(x,t)=\omega(q_0\alpha_t q_x),\quad
 M_2(t)=\chi^{-1}\sum_x x^2 C(x,t),\quad
 \mathcal W(t)=\left(\frac1t\int_0^t M_2(y)\,dy\right)^{1/2}.
$$
We prove $M_2(t)\ge0$ and, with absolute $c>0$ for every real $U$ and $t>0$,
$$
    \mathcal W(t)\ \ge\
       c\max\left\{\frac{t}{1+\sqrt t},\
                    \frac{t}{(1+U^2 t)^{2/5}}\right\}.
                                                                    \tag{L1}
$$
For every fixed $U\ne0$ this gives growth at least $c_U t^{3/5}$ at large times. Also
$$
             \limsup_{t\to\infty}\frac{\log\mathcal W(t)}{\log t}
                      \ge \frac{3-\sqrt3}{2}.                      \tag{L2}
$$
The bounds hold for the running maximum of $\sqrt{M_2}$ as well. There is a sharp-time estimate at weak coupling. For the uniform current correlation
$$
    K(t)=\chi^{-1}\sum_x\omega(j_0^3\alpha_t j_x^3)
$$
we have
$$
  0\le 2-K(t)\le C U^2\min(t,t^2),\qquad
  0\le 2-M_2(t)/t^2\le C U^2\min(t,t^2).                           \tag{L3}
$$
In particular an order-one drop of either observable from its free value requires a time at least of order $U^{-2}$ for small $|U|$. The bounds use no assumption of positivity of $C(x,t)$ term by term. Moment bounds alone do not imply a local profile limit.

Spin rotations give all three spin components. The substitution $c_{x\downarrow}\mapsto(-1)^x c_{x\downarrow}^\dagger$ with the other species unchanged preserves the trace and hopping, takes $U$ to $-U$ and maps $S_x^3$ to $\eta_x^3=(n_{x\uparrow}+n_{x\downarrow}-1)/2$. Thus the results apply also to this density and its rotated eta components with the conventional staggering. In fact the longitudinal response is unchanged by reversing $U$. The transformation $c_{x\sigma}\mapsto(-1)^x c_{x\sigma}$ takes $H(U)$ to $-H(-U)$ while preserving the density. The correlation is even in time by stationarity, traciality and reflection.

## 2. Uniform locality and momentum estimates

We give the norm conventions and propagation estimates to track the constants in $U$. Centered local observables have the Hilbert norm $\|X\|_{2,\omega}^2=\omega(X^\dagger X)$. Use an orthonormal one-site basis consisting of the identity and centered elements of definite fermion parity. Products of centered basis elements in increasing site order, together with the identity, are orthonormal by the product trace. In a pairing, local parities must match and corresponding factors from the adjoint word and the second word can be paired from the inside without any sign.

In the complement of the identity group coefficients by the leftmost occupied site $x$, and recenter each word at zero to obtain shape vectors $X_x$. Define
$$
      X(k)=\sum_x e^{-ikx}X_x,\qquad
      \langle X(k),Y(k)\rangle
             =\sum_x e^{ikx}\omega(X^\dagger\theta_xY),             \tag{L4}
$$
where $\theta_x$ translates to the right. This follows by matching shapes. For support of length $m$, $\|X(k)\|\le\sqrt m\|X\|_{2,\omega}$. Formal sums over all simultaneous translations denote zero-momentum vectors, with norm $\|\cdot\|$ in this fiber. Products are centered before using the fiber.

The local dynamics on an interval $I$ enlarged by $l$ sites on both sides differs from the full dynamics of an operator supported on $I$ by at most
$$
               2\|X\|_\infty e^{v|t|-l}                            \tag{L5}
$$
in operator norm, for an absolute $v$. To prove this in any larger finite interval first evolve inside $I$. Duhamel's formula uses one of the two boundary hopping bonds for the next commutator. Enlarge the interval by that bond and repeat. The internal evolutions include the on-site interactions and preserve operator norm. The sum of the two boundary commutator norm bounds is an absolute constant $C$ since the exterior terms are even and disjoint terms commute. The remainder after $n$ enlargements is at most $(C|t|)^n\|X\|_\infty/n!$. Comparing histories that reach distance $l$ proves (L5) and gives the infinite-volume limit. Telescoping over truncation radii justifies (L4) for evolved local observables, with continuous dependence on $k$. It also gives absolute convergence of the spatial correlation moments at fixed time. The current is supported on a single bond with bounded norm independently of $U$.

Evolution in each fiber is the unitary group $e^{itL(k)}$ for the fiber of $[H,\cdot]$. In particular
$$
                       \|L(k)-L(0)\|\le C|k|                      \tag{L6}
$$
with an absolute constant. Here are domain details. A single bond commutator cannot erase both of its sites, since its conditional trace on that pair vanishes. An on-site commutator cannot erase its site. Thus the left endpoint of a word can change by at most one, and a movement to the left uses only the boundary hopping bond. The latter block has norm bounded independently of $U$ by the commutator norm on the trace Hilbert space. The opposite block is its translated adjoint. After folding the shapes into a fiber only these two blocks have phases $e^{\pm ik}$, proving (L6) initially on finite words. For each fixed $U$ the absolute column sums of the commutator matrix on a word of at most $m$ occupied sites are bounded by $C_U(m+1)$ by listing bonds and on-site terms meeting the word. By symmetry the row sums obey the same bound, also after folding with phases. The number of occupied sites increases by at most one, so the power bounds on that sector are $C_U^n(m+n)!/m!$ by the row and column sum estimate. Finite words form a dense set of analytic vectors, giving self-adjoint closures and a common domain by the bounded difference. The fiber evolution agrees with the local dynamics first at small times by the commutator series, then for all times by the group property on the direct integral, and at every $k$ by (L5)–(L6) and continuity. For the small-time operator-norm series one may count bonds meeting the growing support interval instead of occupied sites, yielding the same factorial estimate with the initial interval length in place of $m$. None of the $U$-dependent common-domain estimates enter the quantitative bounds below.

Suppress the component index for a single spin current and define
$$
   I_x(t)=\int_0^t\alpha_y j_x\,dy,\quad I(k,t)=I_0(t)(k),\quad
   \mathcal J=j_0(0),\quad w(t)=\|I(0,t)\|,\quad
   W(t)=\sup_{0\le y\le t}w(y).
$$
Here $j_0(0)$ means the zero-momentum vector of the initial current. Spin invariance gives the same $w,W$ in each component. The two sites of $j_0$ carry odd factors separately, so the initial shape vector $j_0(k)$ is independent of $k$. Its norm squared is $1/4$ by taking the trace over the two spin species. Variation of constants in the inhomogeneous equation $\partial_t I(k,t)=iL(k)I(k,t)+j_0(k)$ gives
$$
     \sup_{0\le y\le T}\|I(k,y)\|\le W(T)(1+C T|k|).               \tag{L7}
$$
Indeed the difference from $I(0,y)$ is $\int_0^y e^{i(y-v)L(k)} i(L(k)-L(0)) I(0,v)\,dv$.

The continuity equation and (L4) imply
$$
   |e^{ik}-1|^2\|I(k,t)\|^2
       =\|(\alpha_t q_0)(k)-q_0(k)\|^2
       =2\sum_x(1-\cos kx)\,C(x,t).
$$
For the last equality use conservation at $k=0$ and reality of the correlation. Divide by $k^2$ and take $k\to0$ using (L5). Consequently
$$
     \chi M_2(t)=w(t)^2,\qquad
     M_2(t)=2\int_0^t(t-y)K(y)\,dy,\qquad
     \mathcal W(t)\asymp W(t).                                    \tag{L8}
$$
The second identity follows by expanding the squared norm and using stationarity. For the last use the spectral measure of $\mathcal J$ under $L(0)$. The multiplier for the average of $w(y)^2$ is $2(1-\sin(\lambda t)/(\lambda t))/\lambda^2$, comparable to $t^2/(1+\lambda^2t^2)$ and dominating up to constants the sharp-time multipliers $|(e^{i\lambda y}-1)/\lambda|^2$ for $0\le y\le t$. The converse follows by the definition of $W$.

For a test vector $A$ in the domain of $L(0)$, integrate the pairing $\langle\alpha_y\mathcal J,\alpha_y A\rangle$ over $[0,t]$, using the zero-fiber group, and integrate by parts on the first factor. This gives
$$
        t|\langle\mathcal J,A\rangle|
            \le w(t)\|A\|+t W(t)\|D A\|.                           \tag{L9}
$$

## 3. The spin Yangian with a smooth cutoff

Use vector notation for the spin and its current, reserving $\mathcal J$ for the third component. Let $C_{ij}^a=(\mathbf S_i\times\mathbf S_j)^a$. Write $h_x$ for the hopping bond of $H_0$ and $v_x=d_{x\uparrow}d_{x\downarrow}$. The two-site identity needed is
$$
          i[h_x,C_{x,x+1}^3]=-i[v_x+v_{x+1},j_x^3].               \tag{L10}
$$
For a direct check use the Fock creation order $x\uparrow,x\downarrow,(x+1)\uparrow,(x+1)\downarrow$. Let $T,S$ be respectively the symmetric and antisymmetric normalized combinations of $|\uparrow,\downarrow\rangle,|\downarrow,\uparrow\rangle$, and $F$ the symmetric normalized combination of $|\uparrow\downarrow,0\rangle,|0,\uparrow\downarrow\rangle$. On these vectors $h_x S=-2F$, $j_x^3 T=iF$, $C_{x,x+1}^3 T=iS/2$, with the reverse entries fixed by Hermiticity. These are the only nonzero entries of the three operators in the two-particle sector. The potential $v_x+v_{x+1}$ is $1/2$ on $F$ and $-1/2$ on $T,S$. Both sides of (L10) are $|F\rangle\langle T|+|T\rangle\langle F|$. In the other number sectors the cross product vanishes and the potential is scalar.

The uniform current commutes with $H_0$ in the zero fiber since the corresponding one-particle matrices are polynomials in the shift with commuting spin coefficients. Also $V$ commutes with every spin. Let $\phi$ be smooth on $[0,\infty)$, equal to one up to one and zero beyond two. For $R\ge2$ put
$$
     f_r=\phi(r/R),\qquad Q_R=\mathcal J+
                    U\sum_{i<j} f_{j-i} C_{ij}^3 .
$$
The pair terms are orthogonal for distinct separations, and orthogonal to the current because the latter is odd on each of its two sites. Thus
$$
    \langle\mathcal J,Q_R\rangle=1/4,\qquad
    \|Q_R-\mathcal J\|^2=\frac{U^2}{32}\sum_{r\ge1} f_r^2 .        \tag{L11}
$$
Here $\omega((C_{ij}^3)^2)=2\chi^2=1/32$.

Define $u_{r+1}=u_{-r}=f_r-f_{r+1}$ for $r\ge1$, with $u_0=u_1=0$. Then
$$
             D Q_R=U B_R,\qquad
     B_R=\sum_{x,n}u_{n-x}(\mathbf j_x\times\mathbf S_n)^3,
                      \qquad \|B_R\|\le C R^{-1/2}.                \tag{L12}
$$
Indeed (L10) cancels every same-bond term. For a spectator $n>x+1$ the two current contributions at $x,x+1$ have combined coefficient $f_{n-x-1}-f_{n-x}$. For $n<x$ the spectator is on the left and interchanging the cross product gives $f_{x-n}-f_{x+1-n}$. The disjoint operators are even, so there is no extra sign. The weights have magnitude $O(1/R)$ on $O(R)$ offsets and distinct offsets give distinct shapes with an odd bond and one even site. This proves the bound.

For $t\ge1$ take $R=\max(2,t)$. By (L9)–(L12),
$$
   W(t)\ge\frac{c t}{1+|U|\sqrt t},\qquad
   \|\alpha_t\mathcal J-\mathcal J\|
         \le 2\|Q_R-\mathcal J\|+t\|D Q_R\|\le C|U|\sqrt t .
                                                                    \tag{L13}
$$
For $0<t<1$ the current difference is at most $C|U|t$ by direct differentiation using (L10) and free-current conservation. The current pairing is real by traciality and self-adjointness of the current density. Its loss from the initial value is half the squared norm of the difference. This proves (L3) by (L8).

## 4. A second test for large interaction

We give a uniform estimate at strong coupling by using a local scalar conserved quantity. For each spin species define
$$
  j_{x\sigma}^{(b)}
      =-i(c_{x\sigma}^\dagger c_{x+b,\sigma}
                      -c_{x+b,\sigma}^\dagger c_{x\sigma}),
  \qquad
  T_{xy,\sigma}=c_{x\sigma}^\dagger c_{y\sigma}
                      +c_{y\sigma}^\dagger c_{x\sigma}.
$$
Thus $j_x^3=\sum_\sigma e_\sigma j_{x\sigma}^{(1)}/2$ with $e_\uparrow=1$, $e_\downarrow=-1$. Let $\bar\sigma$ be the opposite species. The centered density
$$
    k_x=\frac1{1+|U|}\sum_\sigma
     \left(j_{x\sigma}^{(2)}-
            U j_{x\sigma}^{(1)}
             (d_{x\bar\sigma}+d_{x+1,\bar\sigma})\right)             \tag{L14}
$$
has a continuity equation $D k_x=l_{x-1}-l_x$ with a centered fixed-range $l$ and $\|k_x\|_\infty+\|l_x\|_\infty\le C$ uniformly in $U$.

Here is the verification. Use $D_0=i[H_0,\cdot]$ and $D_V=i[V,\cdot]$. Suppressing $\sigma$ and denoting the opposite species by a prime gives
$$
 \begin{aligned}
    D_0 j_x^{(1)}&=2(d_x-d_{x+1})+T_{x,x+2}-T_{x-1,x+1},\\
    D_0 d_x&=j_{x-1}^{(1)}-j_x^{(1)},\\
    D_V j_x^{(b)}&=(d_x'-d_{x+b}')T_{x,x+b}.
 \end{aligned}
$$
These follow by direct commutation of the bilinears. In particular the $U^2$ term in $Dk_x$ vanishes at each $x$ since $(d_x')^2=1/4$. The sum of $D_0 j_x^{(2)}$ is zero by free-current conservation at that range. In the derivative of $\sum_{x,\sigma}j_{x\sigma}^{(1)}(d_{x\bar\sigma}+d_{x+1,\bar\sigma})$ the two-density terms telescope after summing the species. The products of two currents cancel by interchanging the species and shifting $x$. The remaining terms are the sum of $T_{x,x+2}(d_x'-d_{x+2}')$, precisely the sum of $D_Vj_x^{(2)}$. Thus the uniform vector of $Dk_x$ vanishes. Every surviving term of $Dk_x$ has bounded range and uniformly bounded coefficient. In its finite word expansion the coefficients of each shape sum to zero over the allowed translates. Taking partial sums within each such finite list constructs the desired local $l$ with the asserted bound.

Use the test
$$
              P_R=\sum_{x,n}\phi(|n-x|/R)\,k_x S_n^3 .
$$
For $R$ larger than an absolute constant,
$$
      \|P_R\|\le C\sqrt R,\qquad
      \|D P_R\|\le C/\sqrt R,\qquad
      \langle\mathcal J,P_R\rangle=\frac{U}{8(1+|U|)}.              \tag{L15}
$$
For the first bound, nearby offsets have bounded norm by locality, and at all other offsets the factors are separated and centered. Expanding in word shapes, the positions of the two supports determine the offset up to bounded multiplicity. For the second, use both continuity equations and shift the indices to place a first difference on the weight. Only separated products of bounded-range centered factors occur, with $O(R)$ offsets of size $O(1/R)$. For the overlap, a diagonal spin insertion cannot undo any hopping. Hence the only contribution is from the nearest-neighbor term in (L14) with the same bond and same species as the initial current. One has $\omega((j_{x\sigma}^{(1)})^2)=1/2$ and $\sum_n\omega((d_{x\bar\sigma}+d_{x+1,\bar\sigma})S_n^3)=e_{\bar\sigma}/4$. Only the two bond sites contribute, both with cutoff one. This gives (L15).

For $|U|\ge1$ take $R=R_0+t$ in (L15) and use (L9). For $|U|\le1$ use the first bound of (L13), or the same argument with (L11)–(L12) and $R=R_0+t$ at short times. In both cases
$$
                  W(t)\ge c\,t/(1+\sqrt t)                         \tag{L16}
$$
uniformly in $U$ and $t>0$.

## 5. Products of separated endpoint fields

Take $T=\delta R$ with $\delta>0$ an absolute small constant. Use $X,Y$ at the origin chosen from components of the current, integrated current and spin, at times up to $T$. Each is centered. For real weights $a_r$ with $\sum|a_r|\le C$ define
$$
     \mathcal B(a;X,Y)=\sum_{x,r} a_r(\theta_x X)(\theta_{x+r}Y).
$$
Suppose for now that all offsets have one sign and $R-2\le |r|\le 2R+2$. Up to an additive $O(e^{-cR})$ the squared norm is
$$
      \|\mathcal B(a;X,Y)\|^2=
        \int_{-\pi}^{\pi}\left|\sum_r a_r e^{ikr}\right|^2
                 \|X(k)\|^2\|Y(-k)\|^2\,\frac{dk}{2\pi}.            \tag{L17}
$$
To check this, replace each field by its evolution or time integral in the interval of radius $l=\lfloor R/12\rfloor$ about its center. The errors are exponentially small by (L5) with sufficiently small $\delta$. More explicitly, telescope the product over consecutive radii $b,b+1$ from $l$ to infinity. One factor has operator norm at most $C(1+T)e^{vT-b}$ and the other at most $C(1+T)$. After centering, the fiber norm costs at most a further $C\sqrt{1+R+b}$. Summation gives an exponential bound, also for the individual fibers on the right. Fixed polynomial factors from passing to squared norms can be absorbed by decreasing $c$. None of these constants depends on $U$.

For the truncated terms, the four centers in a pairing are $0,r,y,y+r'$. An isolated factor with disjoint support gives zero. Since $|r|,|r'|>4l$, the only possibility is two matched pairs. Crossing the pairs would require opposite signs of $r,r'$. Thus the expectation factors into
$$
            \omega(X^\dagger\theta_y X)
                   \,\omega(Y^\dagger\theta_{y+r'-r}Y).
$$
All operators here are even. Conversely the factored expression vanishes unless both pairs can meet. Summing by (L4) gives (L17).

For $a_r=u_r$ or $\Delta u_r=u_{r+1}-u_r$ of (L12), split into the two signs before applying (L17). In either half the integral of $|\sum_r a_r e^{ikr}|^2(1+R|k|)^2$ is at most $C/R$ for $u$ and $C/R^3$ for $\Delta u$, by Parseval and $|k|\le(\pi/2)|e^{ik}-1|$. In fact differences of order $b=0,1,2$ of $u$ have size $C_b R^{-1-b}$ at $O(R)$ offsets. Splitting the signs does not introduce a jump near zero.

Using (L7), unitarity of the single-time field fibers and (L16) to absorb exponentially small errors gives, for $0\le y\le T$, $T\ge1$ and any components,
$$
 \begin{aligned}
   \|\mathcal B(u;I_0(y),\alpha_y S_0)\|
          &\le C R^{-1/2}W(T),\\
   \|\mathcal B(\Delta u;I_0(y),\alpha_y j_0)\|
          &\le C R^{-3/2}W(T).
 \end{aligned}                                                      \tag{L18}
$$
The integrated-current notation here specifies the time argument while the subscript denotes the cut. The weights in $B_R$ of (L12) allow us to apply (L18) to each component product of the cross product.

## 6. Averaging the spin Yangian and choosing the scale

Let $A_R=T^{-1}\int_0^T\alpha_y Q_R\,dy$ with the preceding $T=\delta R$. For
$$
                         R\ge C_0\log(2+|U|)                        \tag{L19}
$$
with sufficiently large absolute $C_0$, we have
$$
 \begin{aligned}
     \|A_R\|&\le C(1+|U|\sqrt R),\\
     |\langle\mathcal J,A_R\rangle|&\ge 1/8,\\
     \|D A_R\|&\le C |U| W(R)/R^{3/2}.
 \end{aligned}                                                      \tag{L20}
$$
The first estimate is immediate from (L11). For the second, $\langle\mathcal J,\alpha_y B_R\rangle=O(e^{-cR})$ for $y\le T$. Indeed truncation as in (L17) leaves the initial current unable to meet both separated regions, so one centered factor is isolated. Integrating (L12) gives an overlap loss at most $C|U|T e^{-cR}$, less than $1/8$ by (L19).

For the last estimate, integrate the current factor of each term of $B_R$ in time. The product rule and the continuity equation on the spectator give
$$
 \begin{aligned}
  \int_0^T\alpha_y B_R\,dy
   ={}&\sum_{x,n} u_{n-x}
             (\mathbf I_x(T)\times\alpha_T\mathbf S_n)^3\\
     &-\int_0^T\sum_{x,n} \Delta u_{n-x}
             (\mathbf I_x(y)\times\alpha_y\mathbf j_n)^3\,dy .
 \end{aligned}
$$
The difference arises from shifting $j_{n-1}$ to $j_n$. The product order is unchanged, and (L5) justifies integration in the centered fibers. Use (L18), multiply by $|U|/T$ and apply (L12) to obtain (L20). Consequently
$$
   t\le C\left[w(t)(1+|U|\sqrt R)
                 +t W(t)|U|\,W(R)R^{-3/2}\right]                  \tag{L21}
$$
for all $t>0$ and $R$ satisfying (L19), by (L9).

We already know the first part of (L1) by (L16). To prove its second part, bounded times follow from (L16), and $U^2t\le1$ at $t\ge1$ follows from (L13). For $U^2t\ge1$, $t\ge1$ choose
$$
            R=t^{4/5}|U|^{-2/5}\le t,\qquad
            |U|\sqrt R=(U^2t)^{2/5}.
$$
If (L19) holds, $W(R)\le W(t)$ gives $1\le C(z+z^2)$ with $z=(U^2t)^{2/5}W(t)/t$, as required. If (L19) fails, then $t/|U|^8$ is bounded by an absolute constant. Indeed $t< C |U|^{1/2}\log(2+|U|)^{5/4}$, and combining this with $t\ge U^{-2}$ also bounds $|U|$ away from zero. In that case
$$
           \frac{t}{(U^2t)^{2/5}}
                 =\sqrt t\, (t/|U|^8)^{1/10}\le C\sqrt t ,
$$
so (L16) suffices. This proves (L1).

At fixed $U\ne0$, if $W(t)\le C_{\beta,U}t^\beta$ for $t\ge1$ with $\beta<1$, take $R=t^{1/(2-\beta)}$ in (L21) at large $t$. We obtain $W(t)\ge c_{\beta,U} t^{1-1/(4-2\beta)}$. Taking $\beta$ down to the limsup exponent $b$ when $b<1$ yields $b\ge1-1/(4-2b)$, proving (L2). The spectral comparison in (L8) also gives
$$
     \int_0^\infty e^{-y/t} K(y)\,dy
                \ \gtrsim\ \frac{t}{(1+U^2t)^{4/5}},
$$
by the multiplier $t/(1+t^2\lambda^2)$ of the Abel integral. In particular the divergence at fixed coupling is at least of order $t^{1/5}$.

## 7. A sharp-time corollary of the upper and lower arguments

This section alone uses the [uniform power upper bound](upper.md), with $0<\gamma<1/2$. There is an absolute $c>0$ such that at every $t>0$, for $U\ne0$ and $M_U=1+U^{-2}$,
$$
  \sqrt{M_2(t)}\ \ge\ c t\max\left\{
     (1+t)^{-(1-\gamma)},\
     (1+U^2)^{-(1+\gamma)/(1+2\gamma)}
        (1+t/M_U)^{-(1-\gamma)/(1+2\gamma)}\right\}.              \tag{L22}
$$
Thus at fixed finite nonzero $U$, even the sharp-time root width grows at least as $c_U t^{3\gamma/(1+2\gamma)}$ at large times. The exponent here is weaker than the one for time averages.

Indeed (U1) and (L8) give $W(y)\le C y(1+y/M_U)^{-\gamma}$ by monotonicity of the right side. Put $a=|U|\sqrt{M_U}=\sqrt{1+U^2}$ and take
$$
  R=C_1 M_U a^{1/(1/2+\gamma)}
                      (1+t/M_U)^{(1-\gamma)/(1/2+\gamma)}
$$
in (L21). This satisfies (L19) for sufficiently large absolute $C_1$. Using $W(t)\le C M_U(1+t/M_U)^{1-\gamma}$ and $W(R)\le C M_U^\gamma R^{1-\gamma}$ gives
$$
          |U| W(t) W(R) R^{-3/2}\le C C_1^{-1/2-\gamma}.
$$
Choose $C_1$ large enough to absorb this term. The resulting lower bound $w(t)\ge ct/(1+|U|\sqrt R)$ gives the second entry of (L22). It implies the first as well for $|U|\le1$. If $|U|\ge1$ then $W(t)\le C(1+t)^{1-\gamma}$ uniformly. In (L9) with (L15) take $R=C_2(1+t)^{2-2\gamma}$. A sufficiently large absolute $C_2$ again absorbs the term with $W(t)$, yielding the first entry for this range.
