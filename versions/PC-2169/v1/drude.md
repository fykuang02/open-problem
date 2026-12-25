# The vanishing spin Drude weight at every fixed positive range parameter

We take the thermodynamic limit first throughout. The state is the product of normalized one-site traces $\tau$, the exchange is
$$
 H_\Lambda=\sum_{i<j\in\Lambda} h_{j-i}\, S_i\cdot S_j,
 \qquad h_r=J\frac{\sinh^2\kappa}{\sinh^2(\kappa r)},\qquad
 J>0,\quad 0<\kappa<\infty,
$$
on intervals with open ends. We can set $J=1$ by measuring time in units of $J^{-1}$. Write $S^a=\sigma^a/2$ for Pauli matrices divided by two, $\chi=\tau((S^a)^2)=1/4$, and
$C_{ij}=S_i\times S_j$. The spin current in direction $a$ in a translation sum has representative
$$
               j^a=\sum_{r\ge1} r h_r C_{0,r}^a .
$$
Indeed $i[H,S_i^a]=\sum_{r\ge1}h_r(C_{i-r,i}^a-C_{i,i+r}^a)$. A cut current includes each bond crossing the cut once, so its translation sum has the same representative.

**Theorem.** The zero-frequency atom of the infinite-temperature spin-current spectral measure per site is zero. Equivalently, for each $a$,
$$
 \lim_{T\to\infty}\frac1T\int_0^T
        \sum_{x\in\mathbb Z}\tau\!\left(j^a\,\alpha_t(\mathsf T_x j^a)\right) dt=0 ,
 \tag{D1}
$$
where $\alpha_t$ is Heisenberg time evolution and $\mathsf T_x$ denotes spatial translation by $x$. This also forces a persistent part defined via Abel averaging, or via a pointwise limit if it exists, to vanish.

The proof has two ingredients. A bounded change of the Liouvillian with momentum gives an exact ballistic-scale limit of spin fluctuations on the entire conserved subspace. A finite-interval Yangian identity preserves their ordered antisymmetric area in correlations with bulk probes. The resulting identity for two independent draws from a single velocity distribution forces that distribution to be a point mass. Its mean is zero. We make no completeness assumption on conserved charges.

## 1. Moving the left endpoint of a Pauli word

In the trace Hilbert space with $\langle A,B\rangle=\tau(A^\dagger B)$ let $\mathcal H$ be the orthogonal complement of the identity. It has an orthonormal basis of finite nonempty Pauli words, including arbitrary gaps. Let $\mathcal K$ have the basis of these words with leftmost occupied site zero. Identifying each word by its shape and leftmost site gives
$$
 \mathcal H=\ell^2(\mathbb Z,\mathcal K),\qquad
       \widehat A(k)=\sum_x e^{-ikx} A_x,\qquad -\pi\le k<\pi .
$$
Here $A_x\in\mathcal K$ are coefficient vectors and the inverse Fourier measure is $dk/(2\pi)$. For centered finite observables $A,B$ the inner product per site of translation sums is
$$
 \sum_x \tau(A^\dagger\mathsf T_x B)=\langle\widehat A(0),\widehat B(0)\rangle .
$$
The same identity holds when both sequences of shape vectors are absolutely summable.

On finite words define $\mathcal L=[H,\cdot]$, with only the bonds meeting the support acting, and use the same symbol for its self-adjoint closure. Here and below the commutator series on any finite word is absolutely convergent. We record the domain details. The operator is symmetric by traciality. A commutator with a two-site interaction maps the sector of exactly $b$ occupied sites into sectors of sizes $b-1,b,b+1$. Indeed the partial trace over the pair of a pair commutator vanishes. The norm on the entire $b$-site sector is at most $C(b+1)$, by the row and column sum bound in the Pauli basis. For a word the sum of absolute outgoing entries is bounded by a fixed constant times the sum of $|h_r|$ over bonds meeting its support. Symmetry gives the incoming bound for every possible target. This also holds for finite interval truncations. By closure, each fixed finite collection of size sectors lies in the domain, using approximation by finite linear combinations of words. On the first $b$ sectors the same norm bound holds with an enlarged constant, by the three-block bandwidth. Thus a vector $A$ supported in sizes $\le b$ has
$$
                   \|\mathcal L^n A\|_2\le
         C^n\frac{(b+n)!}{b!}\|A\|_2 .
$$
The closure is self-adjoint by the analytic vector theorem applied to this dense set of analytic vectors. Finite-volume commutator operators on the full trace space converge on the finite-word core, hence their unitaries converge strongly at each fixed time. One can also see the last claim by the uniform power-series bound for small times, inductive strong convergence of powers between bounded size sectors and composition. On local observables $e^{it\mathcal L}$ is therefore the trace-space Heisenberg dynamics, denoted by $\alpha_t$. We extend it by the identity on constants. In particular it preserves products of bounded local observables and their tracial norms. These properties follow by passing to the trace-normed limits of the finite-volume evolutions, whose operator norms stay fixed.

Let $B_u$ be the off-diagonal block from leftmost site $0$ to $u$, with both shapes referred to zero. For $u<0$ a shift to $u$ requires a bond from $u$ to a site $\ge0$. Each bond commutator has norm $\le 2\|S_i\cdot S_j\|_\infty |h_{j-i}|$. Positive shifts obey the same estimate by adjoints and translation. Hence
$$
                  \|B_u\|\le C\sum_{r\ge |u|}|h_r|,
             \qquad u\ne0.                                      \tag{D2}
$$
This estimate also holds for individual off-diagonal blocks on any open finite interval, uniformly in the initial leftmost site. Reflection gives the rightmost-site version.

The sum of the off-diagonal blocks, acting on all translates, is bounded self-adjoint. Subtracting it preserves self-adjointness and the finite-word core. The remaining diagonal operator is the direct sum of copies of a self-adjoint operator $D$ on $\mathcal K$. Indeed projection onto each leftmost-site summand commutes on the core and hence reduces the closure. The Fourier fibers of $\mathcal L$ are consequently
$$
 L(k)=D+\sum_{u\ne0} e^{-iku}B_u,\quad
 \operatorname{Dom} L(k)=\operatorname{Dom}D,\qquad
 \|L(k)-L(0)-kL'(0)\|\le C k^2.                               \tag{D3}
$$
In particular $L'(0)$ is bounded self-adjoint. These are statements about bounded differences on a common domain.

For use with moving boundaries we give a propagation estimate. Write $X$ for the leftmost or rightmost site of a nonempty word and take $0<\eta<2\kappa$. In an open finite interval conjugating $\mathcal L_\Lambda$ by $e^{\pm\eta X}$ changes it by a bounded operator of norm at most
$$
       b_\eta=C\sum_{u\ne0}(e^{\eta |u|}-1)\sum_{r\ge |u|}|h_r|<\infty
$$
by (D2) and the block row and column sum bound. The conjugated unitary thus has norm at most $e^{b_\eta|t|}$ by Duhamel's formula. If $A$ is centered and supported in an interval $I$, then
$$
 \left\|\big(1-\mathbb E_{I^{+l}}\big)\alpha_t^\Lambda A\right\|_2
          \le 2e^{b_\eta|t|-\eta l}\|A\|_2.                    \tag{D4}
$$
Here $I^{+l}$ enlarges by $l$ sites at each end, $\mathbb E$ is partial normalized trace over its complement, and $\alpha^\Lambda$ is the open evolution. Indeed a word outside the enlarged interval must violate a left or right endpoint bound. This passes to infinite volume for each fixed $I,t,l$. It implies absolute summability of the leftmost-site coefficients at fixed time for local observables and for $j^a$ by exponential decay of its terms. For example, for a bond of length $r$ one can sum (D4) beyond the original support and bound the $r+1$ remaining positions individually. Thus at fixed time the per-site correlation in (D1) is
$\langle j^a,e^{itL(0)}j^a\rangle_{\mathcal K}$, since both sides of the Fourier evolution are continuous at zero by (D3) and absolute summability. Here and henceforth a vector already anchored at zero also denotes its element of $\mathcal K$.

A second consequence will be used at growing times. Fix $A_0>0$ and let $I_N=[-A_0 N,A_0N]\cap\mathbb Z$, $\Lambda_N=[-RN,RN]\cap\mathbb Z$. For $R$ sufficiently large depending on $A_0,\eta,b_\eta$ and $|t|\le N$, a centered $A$ supported in $I_N$ satisfies
$$
        \|\alpha_t A-\alpha_t^{\Lambda_N}A\|_2
                     \le C e^{-\epsilon N}\|A\|_2 .              \tag{D5}
$$
Indeed in the Duhamel comparison only bonds crossing the boundary of $\Lambda_N$ act on $\alpha_s^{\Lambda_N}A$. Their summed commutator norm is bounded by $C\sum_r r|h_r|$. Use (D4) with $l=\lfloor (R-A_0)N/2\rfloor$ to discard the tail. The remaining word supports have distance at least $l-O(1)$ from the exterior, and the sum of crossing norms with such lengths is exponentially small. This proves (D5) after time integration, absorbing a polynomial in $N$. The comparison may first be done in any larger interval. Passing that interval to infinity at fixed $N$ gives the displayed bound.

## 2. Exact linear propagation on the ballistic scale

Let $P$ be the orthogonal projection onto $\mathcal C=\ker L(0)$ and let
$$
                   V=P L'(0) P\big|_{\mathcal C}.
$$
This is a bounded self-adjoint operator. For $s^a=S_0^a\in\mathcal K$ the microscopic continuity equation reads
$$
          iL(k)s^a=\sum_{r\ge1} h_r(e^{ikr}-1) C_{0,r}^a .
$$
Hence
$$
   s^a\in\mathcal C,\qquad L'(0)s^a=j^a,\qquad
            Vs^a=Pj^a,\qquad \langle s^a,Vs^a\rangle=0 .           \tag{D6}
$$
The last equality uses orthogonality of one-site and two-site words.

For each $p\in\mathbb R$ and $w\in\mathcal C$ we have the strong limit
$$
              e^{-iN L(p/N)}w\ \longrightarrow\ e^{-ipV}w .
 \tag{D7}
$$
No isolation of zero in the spectrum is needed. By (D3) it suffices to replace $N L(p/N)$ by $G_N=N L(0)+p L'(0)$. Write $u(t)=e^{-itpV}w$ and $g(t)=p(1-P)L'(0)u(t)$. These paths are continuously differentiable. Also $u(t)\in\mathcal C\subset\operatorname{Dom} L(0)$. By Duhamel it suffices to show
$$
                    \int_0^1 e^{-i(1-t)G_N}g(t)\,dt\to0 .
$$
For $\rho>0$ put $z(t)=(L(0)+i\rho)^{-1}g(t)$. Replacing $g(t)$ by $L(0)z(t)$ in the integral makes an error tending to zero uniformly in $N$ as $\rho\downarrow0$, by the spectral theorem on $\mathcal C^\perp$ and dominated convergence in $t$. At fixed $\rho$, write $L(0)z=N^{-1}(G_N-pL'(0))z$ and integrate the $G_N$ term by parts. The resulting norm is bounded by
$$
 N^{-1}\left(2\sup_t\|z(t)\|+\sup_t\|z'(t)\|
                  +|p|\,\|L'(0)\|\sup_t\|z(t)\|\right).
$$
Here $z(t)$ is continuously differentiable in the graph norm. This proves (D7), taking $N\to\infty$ first.

For a smooth compactly supported scalar $f$ put
$$
              F_N^a(f)=N^{-1/2}\sum_x f(x/N) S_x^a.
$$
We need a precise version of (D7) allowing products even though vectors in $\mathcal C$ may be very nonlocal. For a test profile $b\in C_c^\infty(\mathbb R,\mathcal K)$ taking values in the span of finitely many finite words define
$$
             [b]_N=N^{-1/2}\sum_x \mathsf T_x b(x/N).
$$
The bracket uses the actual anchored words as local observables. For the continuum profile
$$
   B_f^a(x)=\int f(x-v)\,dE_V(v)s^a,\qquad
   \widehat B_f^a(p)=\widehat f(p)e^{-ipV}s^a,                   \tag{D8}
$$
where $E_V$ is the spectral resolution and $\widehat f(p)=\int e^{-ipx}f(x)\,dx$, one has
$$
       \lim_{N\to\infty}
       \|\alpha_{-N}F_N^a(f)-[b]_N\|_2
                   =\|B_f^a-b\|_{L^2(\mathbb R,\mathcal K)} .     \tag{D9}
$$
Indeed for a lattice vector $A$ embed it isometrically in momentum space with measure $dp/(2\pi)$ by
$$
           {\bf1}_{[-\pi N,\pi N)}(p) N^{-1/2}\widehat A(p/N).
$$
For $[b]_N$ these are Riemann sums tending to $\widehat b$ in $L^2$. They converge locally uniformly, and their norms converge to the norm of $\widehat b$ by real-space Riemann sums and Plancherel, which gives strong convergence. The same holds initially for $F_N^a(f)$. Applying the unitary multiplier in (D7) to the latter profiles gives strong convergence to $\widehat B_f^a$ by dominated convergence on the limiting profile. This proves (D9). In particular the evolved fields admit arbitrarily close asymptotic trace $L^2$ approximations by these finite-word profiles, by density. We do not require any higher norm of the projection $P$.

Spin rotations act on each site by conjugation, preserve the anchored spaces and commute with all $L(k)$, hence with $P,V$ and its spectral projections on $\mathcal C$. Consequently
$$
      \langle s^a,dE_V(v)s^b\rangle=\chi\,\delta_{ab}\,d\mu(v) ,
 \tag{D10}
$$
for a single probability measure $\mu$ supported in $[-\|V\|,\|V\|]$. Rotations by $\pi$ about coordinate axes kill the off-diagonal entries and rotations exchanging axes identify the diagonal ones.

## 3. The ordered area of the spins

Define for any interval $\Lambda$
$$
 Y_\Lambda=\sum_{i<j\in\Lambda} w_{j-i} C_{ij}^3,\qquad
 w_r=\coth(\kappa r),\qquad
 Z_\Lambda=\sum_{i<j\in\Lambda} C_{ij}^3 .
$$
This is the bilocal symmetry of the hyperbolic chain, see [the source notes](sources.md). The positive constant limit of $w_r$ at large distance has been normalized to one. The finite-interval identity is
$$
     i[H_\Lambda,Y_\Lambda]
       =\frac12\sum_{i<j\in\Lambda}
                 h_{j-i}w_{j-i}(S_i^3-S_j^3).                   \tag{D11}
$$
To check the same-bond term, let $P_{ij}$ swap the two sites. Then $S_i\cdot S_j=P_{ij}/2-1/4$ and $i[S_i\cdot S_j,S_i]=-C_{ij}$. A second commutator gives $i[S_i\cdot S_j,C_{ij}]=(S_i-S_j)/2$. For $i<j<k$ write $a=j-i$, $b=k-j$. The three triple products
$$
           C_{ij}\times S_k,\quad C_{jk}\times S_i,\quad
           C_{ki}\times S_j
$$
in the commutator have respective coefficients
$$
          h_a(w_b-w_{a+b}),\quad
          h_b(w_a-w_{a+b}),\quad
          h_{a+b}(w_a+w_b).
$$
All equal $J\sinh^2\kappa/(\sinh(\kappa a)\sinh(\kappa b)\sinh(\kappa(a+b)))$ by addition formulas, and the triple products sum to zero. Operators at the three distinct sites commute with each other. This proves (D11).

The coefficient of $S_i^3$ in (D11) is exponentially small in the distance from $i$ to the nearer end. Indeed the sums over the two sides cancel up to that distance. Thus (D11) has bounded norm and can be approximated by terms within $l$ sites of the ends with operator norm error $O(e^{-\epsilon l})$. Also
$$
             \|Y_\Lambda-Z_\Lambda\|_2^2
             =2\chi^2\sum_{i<j\in\Lambda}(w_{j-i}-1)^2
                        =O(|\Lambda|) .                           \tag{D12}
$$
Here and in propagation estimates constants can depend on the fixed $\kappa$. The nonzero long-distance limit of the kernel in (D11) is crucial.

Let $f,g$ be real smooth scalar functions supported in $[-A_0,A_0]$ and put $B_N=F_N^1(f)F_N^2(g)$. This observable is centered by orthogonality, supported in $I_N$ of Section 1 and has bounded trace $L^2$ norm independently of $N$. Indeed each $F_N^a$ has bounded trace $L^4$ norm by expansion over site indices, where no index may occur just once. Choose $R$ large enough for (D5), with $R>A_0+\|V\|+1$. We obtain
$$
 \lim_{N\to\infty}
  \tau\left(\frac{Z_{\Lambda_N}}N
                \big(\alpha_{-N}B_N-B_N\big)\right)=0.            \tag{D13}
$$
First take $Y_{\Lambda_N}$ and finite-interval time evolution. Move the evolution to the Yangian operator using the trace, differentiate and move it back in the resulting integral. At times $0\le t\le N$ the integrand before division by $N$ is
$$
       \tau\!\left(i[H_{\Lambda_N},Y_{\Lambda_N}]
                             \alpha^{\Lambda_N}_{-t} B_N\right).
$$
By (D4) the second factor can be restricted to $I_N^{+l}$ at exponentially small trace $L^2$ cost, with $l=\lfloor (R-A_0)N/2\rfloor$. By (D11) the first can be restricted to within $\lfloor l/2\rfloor$ sites of the ends at exponentially small cost, remaining traceless. The resulting disjoint supports give zero. This proves (D13) with finite evolution and $Y$. Equation (D12) permits the replacement by $Z$ since $R$ is fixed. Finally (D5) gives infinite evolution since $\|Z_{\Lambda_N}/N\|_2=O_R(1)$. This argument never evolves a boundary term for times long enough to reach the bulk probes.

## 4. Taking products and identifying the velocity measure

For two test profiles $b,c$ as in (D9), set $b_a(x)=\langle s^a,b(x)\rangle$, $c_a(y)=\langle s^a,c(y)\rangle$. The relevant bilinear form is
$$
 \mathfrak A_R(b,c)=
 \int_{[-R,R]^2}\operatorname{sgn}(y-x)
     \big(b_1(x)c_2(y)-b_2(x)c_1(y)\big)\,dx\,dy .
$$
It is continuous for the two profile $L^2$ norms by Cauchy-Schwarz on this bounded interval. The exact product trace gives
$$
           \lim_{N\to\infty}\tau\left(
                 \frac{Z_{\Lambda_N}}N [b]_N[c]_N\right)
                         =\mathfrak A_R(b,c).                    \tag{D14}
$$
Here are details of the counting, to control possible noncommuting terms. For each pair of profiles use a fixed common upper bound on word diameters. Expand in the four factors consisting of single spins at $i<j$ and two translated centered words, with prefactor $N^{-2}$. Connect factors whose supporting intervals intersect. A singleton component gives zero by the product trace. Connected quadruples give $O(N)$ terms for each choice of word shapes, since all locations are within a fixed distance of one another, so their total tends to zero. In the remaining two-pair case the two spins cannot pair with each other. A spin at $i$ can pair with a translated word only for a one-site word anchored at $i$, by orthogonality. The two possible pairings give
$$
 \int_{-R\le x<y\le R}
  \left(b_1(x)c_2(y)-b_2(x)c_1(y)+
        b_2(y)c_1(x)-b_1(y)c_2(x)\right)dx\,dy ,
$$
which equals the displayed form. The exchange of factors from different components is legitimate because they have disjoint support.

For passage to the evolved fields, the fourth norms needed are
$$
 \sup_N\|Z_{\Lambda_N}/N\|_4<\infty,\qquad
 \sup_N\|[b]_N\|_4<\infty\quad\text{for each fixed test profile }b .
$$
Here $\|X\|_p=\tau(|X|^p)^{1/p}$. In the first fourth power every contributing assignment of the eight spin indices uses at most four distinct sites, giving $O_R(N^4)$ terms before normalization. The second follows by the same component counting as above for four translated centered words with possibly different shapes and adjoints. At most two components contribute and hence at most $O_b(N^2)$ choices before normalization.

Write $X_N=\alpha_{-N}F_N^1(f)$, $Y_N'=\alpha_{-N}F_N^2(g)$, $B=B_f^1$, $C=B_g^2$ and $Z_N'=Z_{\Lambda_N}/N$. By tracial Hölder,
$$
\begin{aligned}
 &\left|\tau(Z_N' X_N Y_N')-\tau(Z_N'[b]_N[c]_N)\right|\\
 &\ \le \|Z_N'\|_4\left(
      \|X_N-[b]_N\|_2\,\|Y_N'\|_4+
      \|[b]_N\|_4\,\|Y_N'-[c]_N\|_2\right).
\end{aligned}
$$
The fourth norm of $Y_N'$ is uniformly bounded by trace preservation. In the limit superior the first error is bounded by a fixed constant times $\|B-b\|_{L^2}$. For each fixed $b$ the second is bounded by a finite constant depending on $b$ times $\|C-c\|_{L^2}$, by (D9). First choose $b$ close to $B$, then $c$ close enough to $C$ for this $b$. By (D14) and continuity of the form this gives
$$
              \lim_N \tau(Z_N'\alpha_{-N}B_N)
                      =\mathfrak A_R(B_f^1,B_g^2).
$$
This sequential approximation needs no uniform fourth-norm bound for the finite-word approximants to conserved vectors.

By (D8) and (D10), the spin components of the two profiles are
$$
 \langle s^a,B_f^1(x)\rangle
    =\chi\,\delta_{a1}\int f(x-v)\,d\mu(v),\qquad
 \langle s^a,B_g^2(y)\rangle
    =\chi\,\delta_{a2}\int g(y-w)\,d\mu(w).
$$
They vanish outside $[-R,R]$ by the choice of $R$. Applying (D13) and (D14) also to the initial fields, dividing by $\chi^2$ and changing variables gives the identity
$$
 \int_{\mathbb R^2} f(x)g(y)\operatorname{sgn}(y-x)\,dx\,dy
   =
 \int_{\mathbb R^2} f(x)g(y)
       \iint\operatorname{sgn}(y+w-x-v)\,d\mu(v)d\mu(w)\,dx\,dy .
 \tag{D15}
$$
In particular choose nonnegative smooth $f,g$, each of integral one, with supports in $(-\delta,0)$ and $(0,\delta)$ respectively. The left side is one. The right side is at most $1-2(\mu\otimes\mu)\{v-w>2\delta\}$. Since $\delta>0$ is arbitrary, independent draws from $\mu$ agree almost surely by symmetry. Thus $\mu$ is a point mass, necessarily at zero by (D6).

Finally the atom in (D1) is exactly
$$
            \|Pj^a\|^2=\|Vs^a\|^2=\chi\int v^2\,d\mu(v)=0
$$
by (D6), (D10) and the spectral theorem for $L(0)$. This proves the theorem. It also gives $\|\int_0^T e^{itL(0)}j^a\,dt\|=o(T)$, without fixing a subballistic exponent.

## 5. Role of the range parameter

The proof uses exponential decay for bounded endpoint motion and an almost conserved operator with a nonzero constant tail on ordered spin pairs. The factor $w_r=\coth(\kappa r)$ supplies precisely this tail. Its size relative to the nearest-pair coefficient is $\tanh\kappa$. At the inverse-square endpoint the corresponding normalization $w_1=1$ gives the kernel $1/r$, which is square summable and has zero tail limit. The ordered-area identity above then has no nonzero macroscopic coefficient. The endpoint bounds (D2) also cease to be summable by this estimate. Thus no interchange of the large-time and small-$\kappa$ limits is used.
