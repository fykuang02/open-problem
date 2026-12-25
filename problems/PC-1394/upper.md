# A strict power upper bound for spin spreading in the graded swap chain

Use the notation and hypotheses of the width lower bound. Thus $D=i[H,\cdot]$, $H=g\sum_x P_{x,x+1}$, $X^{ab}=E^{ab}-\delta_{ab}p_a$, $z_a=\epsilon_a p_a$ and $\epsilon_a=(-1)^{|a|}$. The two distinguished colors have the same parity $\epsilon=\epsilon_+=\epsilon_-$ and probability $p>0$. Every other color has the opposite parity. Set
$$
     s=(E^{++}-E^{--})/2,\qquad A=E^{+-},\qquad B=E^{-+}.
$$
We use superscripts on $Y,j$ linearly, so $j_x^A=j_x^{+-}$, $j_x^s=(j_x^{++}-j_x^{--})/2$. Sums over simultaneous translations are vectors in the centered zero-momentum product-state Hilbert space, with norm $\|\cdot\|$. We show there is $\gamma>0$ such that
$$
       \left\|\int_0^t\alpha_u\mathcal J^s\,du\right\|
                         \le C(1+t)^{1-\gamma},\qquad t\ge0.       \tag{U1}
$$
In particular the root mean square width at a sharp time obeys the same bound up to a constant by the current identity in the lower bound proof. All constants are allowed to depend on the fixed probabilities, exchange and number of colors. We make no claim of a sharp exponent.

The argument uses a local primitive with three slots. The third slot must include coincidences with the first two. At these coincidences a one-site projection is subtracted from the primitive. Its derivative cancels every long-range part of the coefficient of the desired current. In the remaining products the two doublet diagonal labels occur only in their difference. Thus no ballistic scalar current appears. A current changing parity can be treated by a separate two-slot primitive at the first step where it is active.

## 1. Algebra and the class of words

The centered expansion of the bilinear is
$$
 \begin{aligned}
 Y_{ij}^{ab}&=Y_{ij}^{ab,\circ}+i(z_b-z_a)(X_i^{ab}-X_j^{ab}),\\
 Y_{ij}^{ab,\circ}
      &=i\sum_c\epsilon_c(X_i^{ac}X_j^{cb}-X_j^{ac}X_i^{cb}).
 \end{aligned}                                                     \tag{U2}
$$
The even spin labels have no linear part. More specifically, in the given order of factors,
$$
 Y_{ij}^A=i\left[2\epsilon(s_i A_j-A_i s_j)
      +\sum_{c\ne +,-}\epsilon_c
              (X_i^{+c}X_j^{c-}-X_j^{+c}X_i^{c-})\right].           \tag{U3}
$$
For $x,x+1$ distinct from $y$ define
$$
 \begin{aligned}
 \Xi_{x,y}^A
 &=i\sum_c\epsilon_c(j_x^{+c}X_y^{c-}-X_y^{+c}j_x^{c-})\\
 &=i\left[2\epsilon(j_x^s A_y-j_x^A s_y)
       +\sum_{c\ne +,-}\epsilon_c
               (j_x^{+c}X_y^{c-}-X_y^{+c}j_x^{c-})\right].
 \end{aligned}                                                     \tag{U4}
$$
In particular neither the spectator nor the current has a doublet scalar component in (U3) or (U4). These formulas do not interchange two odd factors.

Use the following one-site labels for spectators, each divided by its one-site product-state norm,
$$
        s,\quad (A+B)/2,\quad (A-B)/(2i),\quad
        E^{ab}\quad (|a|\ne |b|).                                  \tag{U5}
$$
Current labels use the same list without normalization. The first three labels are conjugate under rotations in the doublet. These are even on-site rotations preserving the product state and the Hamiltonian. Thus a local identity for the current of $s$ can be rotated to the other two spin currents, then expanded in (U5) with fixed bounded coefficients. Only the newly introduced factors are rotated. A derivative on a spectator acts by the continuity equation for its own label, with the normalization included in the coefficient.

We record the estimates needed for the iteration. Let $f$ be smooth and invariant under a common translation in $m$ real coordinates, with compact support modulo translation. Set
$$
 \begin{aligned}
 |f|_*&=\sup_{\xi\in[0,1]^m}
     \left(\sum_{n\in\mathbb Z^m/\mathbb Z{\bf1}}|f(n+\xi)|^2\right)^{1/2},\\
 N_\sigma(f)&=\sum_{q\ge0}\frac{\sigma^q}{(q!)^2}
       \sum_{b_1,\ldots,b_q=1}^m|\partial_{b_1}\cdots\partial_{b_q}f|_* .
 \end{aligned}                                                     \tag{U6}
$$
Any coordinate may be anchored. Arbitrary real shifts give the same supremum by reindexing. We use
$$
 \begin{aligned}
 \sum_b N_{\sigma/2}(\partial_b f)&\le C\sigma^{-1}N_\sigma(f),\\
 \sum_{b,c}|\partial_b\partial_c f|_*&\le4\sigma^{-2}N_\sigma(f),\\
 N_\sigma\!\left(h(x_1,x_2,x_3)
                 f((x_1+x_2+x_3)/3,\mathbf y)\right)&\le
                      N_\sigma(h)N_\sigma(f).
 \end{aligned}                                                     \tag{U7}
$$
The first two follow by comparing series coefficients, using $\sup_q (q+1)^2 2^{-q}<\infty$. In the last formula $h$ is translation invariant. Anchor $x_1$, sum first over the old coordinates $\mathbf y$ with the mean held fixed and then over the two new offsets. When differentiating $f$ through the mean the three coefficients $1/3$ sum to one. The binomial factor in the product rule is absorbed since $\binom qj(j!)^2((q-j)!)^2\le(q!)^2$.

Choose $R$ large and set $H_1=R^{1/2}$ and $H_0=R^{1/4}$. A node has $m$ slots, a scale $d\le R$, exactly one current and $m-1$ spectators from (U5). Its weight $f$ as above is supported in a fixed spatial order with every gap at least $\max(d,H_0)$. Denote its vector by $\mathcal B(f)$, the sum over all positions weighted by $f$ of the product in the prescribed order. A current at $x$ acts on $x,x+1$. Put $M=N_{\rho d}(f)$ for a small constant $\rho>0$ fixed below. For $m=1$ the weight may be constant and is subject to no gap conditions. A node is active when $d\ge H_1$.

Uniformly in $m$,
$$
                       \|\mathcal B(f)\|\le C|f|_* .               \tag{U8}
$$
Indeed the one-site centered homogeneous words in the lower bound proof are orthonormal, including the graded signs. The current expands into a fixed list of centered words with one or two occupied sites. For each term in this list the occupied positions determine the slot positions up to translation since their order and the current index are fixed. The other factors have norm one. The same estimate holds when one slot is expanded into a cluster within the old gap with at most four occupied sites, at the cost of a fixed bound on multiplicities. In using this rule below each named new center must be visible in the output, up to a shift by one lattice spacing. Sorting the at most four sites has bounded multiplicity and reordering odd factors only gives signs. If a center is lost by contraction, we first sum its coefficient explicitly. At fixed new offsets the norm over the old coordinates is bounded by $|\cdot|_*$ with the replaced slot held at any real shift. An additional spectator made into a current by differentiation has a fixed index in each such estimate, and the sum over indices is controlled by (U7).

## 2. Spin replacement with coincident slots

Take an active node with spin current $j^s$ in the distinguished slot, called slot $q$. Write the arguments of $f$ as $(x,\mathbf y)$, with the position of this slot first, and retain the prescribed order for products. We give all formulas with the old spectators suppressed. They occupy disjoint regions and are inserted in their original order, with all old coordinates summed.

Choose an even smooth cutoff $\theta$ equal to one up to distance one, vanishing beyond distance two, with $|\theta^{(n)}|\le C^{n+1}(n!)^2$. One construction on $[1,2]$ uses the decreasing normalized integral of $g_0(x-1)g_0(2-x)$, with $g_0(v)={\bf1}_{v>0}e^{-1/v}$. The derivative estimates follow from Cauchy's formula on the circle of radius $v/2$ at $v>0$, bounding $n!(2/v)^n e^{-c/v}$ and then using the product rule. For $H_0\ll\ell\le d/100$ put
$$
 \begin{aligned}
 \Phi(u,v)&=\theta(u)\theta(v)\theta(v-u),&
 \Psi&=-(\partial_1+\partial_2)\Phi,\\
 G(i,j,k)&=\Phi((j-i)/\ell,(k-i)/\ell)
                f((i+j+k)/3,\mathbf y).
 \end{aligned}                                                     \tag{U9}
$$
Thus $G$ is symmetric in the three new sites. Define
$$
 \begin{aligned}
 T&=\sum_{i<j,\ k\in\mathbb Z}G(i,j,k)Y_{ij}^A B_k,\\
 H_x'&=\sum_{y\ne x}\operatorname{sgn}(y-x)G(x,y,y),\\
 P_\ell(f)&=\frac1{4i\epsilon p}
                \left(T-2i\epsilon p\sum_x H_x's_x\right).
 \end{aligned}                                                     \tag{U10}
$$
Primes on $H_x'$ distinguish this coefficient from the Hamiltonian. The subtraction is exactly the one-site projection of $T$ in the three-slot region. Indeed if $k=i$ the one-site part of $Y_{ij}^A B_i$ is $-2i\epsilon p s_j$ by (U3) and $\omega(AB)=p$. If $k=j$ it is $2i\epsilon p s_i$. All other terms at coincidence have two centered sites. For $k\notin\{i,j\}$ the three sites are centered. No scalar part occurs. We obtain
$$
                         \|P_\ell(f)\|\le C\ell M                 \tag{U11}
$$
by counting $O(\ell^2)$ relative triples and $O(\ell)$ relative pairs after subtraction. In particular derivatives on old spectators will only see these two- and three-site terms.

### 2.1. The exact derivative in the new region

Write $\Delta G(x,y,z)=G(x+1,y,z)-G(x,y,z)$. The derivative of $T$ on the new factors is exactly the sum of
$$
 \begin{aligned}
 T_1&=2g\sum_{i,k}[G(i,i+1,k)-G(i-1,i,k)] A_i B_k,\\
 T_2&=\sum_{x,y,k\,:\ y\notin\{x,x+1\}}
      \operatorname{sgn}(y-x)\,\Delta G(x,y,k)\,\Xi_{x,y}^A B_k,\\
 T_3&=\sum_{x,i<j}\Delta G(x,i,j)\,Y_{ij}^A j_x^B.
 \end{aligned}                                                     \tag{U12}
$$
The first line follows from $i[gP_{i,i+1},Y_{i,i+1}^A]=2g(A_i-A_{i+1})$, with the second endpoint reindexed. For a bond touching exactly one endpoint of $Y^A$, collect the possibilities $x$ and $x+1$ for that endpoint by continuity in (U3). The common sign for the two terms is $\operatorname{sgn}(y-x)$ with $y$ the other endpoint. Differentiating $B_k$ gives the last line by continuity and symmetry of $G$. This uses the ordinary derivation rule for an even Hamiltonian and is valid also at coincidence.

At $k=y$ in $T_2$ the conditional mean over $y$ of $\Xi_{x,y}^A B_y$ is $2i\epsilon p j_x^s$ by (U4). After subtracting the derivative of the one-site term of (U10), the resulting coefficient of $2i\epsilon p j_x^s$ is
$$
 \begin{aligned}
 &\sum_{y\notin\{x,x+1\}}\operatorname{sgn}(y-x)
                    \Delta G(x,y,y)-(H_{x+1}'-H_x')\\
 &\hspace{30mm}=G(x+1,x,x)+G(x,x+1,x+1)\\
 &\hspace{30mm}=f(x+1/3,\mathbf y)+f(x+2/3,\mathbf y).
 \end{aligned}                                                     \tag{U13}
$$
For the first equality expand the two omitted endpoints in $H_{x+1}'-H_x'$. This also shows the importance of using all $k$ in (U10). After division by $4i\epsilon p$ the contribution differs from $\mathcal B(f)$ by at most $CM/d$ by (U7), (U8) and integration of a first derivative.

We detail every other coincidence in (U12). The sum of the scalar projections over the whole new region is zero for fixed old positions. Indeed the derivative on that region uses bonds disjoint from all old factors and the product state is stationary on each bond. Equivalently one can apply the projection off the new-region scalar to each line of (U12) before estimating it. The projection here just removes fully contracted local terms. For the one-slot translation sum this argument is an identity bond by bond on each local summand, so the projected scalar is never used as a per-site vector.

* In $T_1$ the coefficient is $O_*(M/\ell)$ over the old positions at each fixed $k-i$, by (U7), (U9) and the mean value formula. There are $O(\ell)$ offsets and for $k=i$ only the centered part of $A_iB_i$ remains.
* In $T_2$ at $k=y$ after (U13) the site $y$ is centered and the current has at least one occupied site of its bond. At $k=x$ or $x+1$ the new bond cannot disappear. A spin current has two centered factors and multiplying one of them by $B_k$ leaves the other centered. An odd current multiplied by an even $B_k$ is still odd and has zero expectation on the bond. The remaining site $y$ is centered.
* In $T_3$ if exactly one endpoint of $Y^A$ belongs to the current bond, its other endpoint is centered and the current bond retains at least one centered factor because $j^B$ has two. If both endpoints belong to the bond, only a fixed finite list of centered one- and two-site words remains after scalar projection.

In all these cases there are $O(\ell)$ or fewer offsets, each with coefficient $O_*(M/\ell)$. Thus the total norm error is bounded by $CM/\sqrt\ell$. This estimate uses that each old spectator is normalized and each new cluster has bounded multiplicity as in (U8). In particular it never sums an unobserved distant position as if its distinct values were orthogonal.

### 2.2. The separated terms

For the remaining distinct centers in $T_2,T_3$ use $x$ for the current and $y,z$ for the other two new positions. Their operator factors are
$$
 \operatorname{sgn}(y-x)\Xi_{x,y}^A B_z,
       \qquad {\bf1}_{y<z}Y_{yz}^A j_x^B,                          \tag{U14}
$$
respectively. Put $a=(y-x)/\ell$, $b=(z-x)/\ell$, $w=(x+y+z)/3$. The common weight before the prefactor of (U10) is
$$
 \Delta G(x,y,z)=\ell^{-1}\Psi(a,b)f(w,\mathbf y)
       +\tfrac13\Phi(a,b)\partial_q f(w,\mathbf y)
                       +O_*(M/\ell^2).                            \tag{U15}
$$
The bound follows by two differentiations and (U7) with $\ell\le d/100$. There are $O(\ell^2)$ pairs of offsets, so the norm cost of the last term is $CM/\ell$. Expanding (U14) by (U3), (U4) gives precisely one current and two spectators from the allowed list after normalization, including possible changes of parity. One-site parts of odd currents are allowed throughout the norm estimates.

For each old spectator slot $b'\ne q$ the derivative replaces its label $Z$ at $y_{b'}$ by the corresponding current (including the spectator normalization in the coefficient) and $f$ by its forward difference in slot $b'$. This is an exact reindexing of the continuity equation. The old order is unchanged and the new region stays separated from this bond. Use the subtracted expression in (U10) for this calculation. Its terms with $k=i,j$ have two centered sites as proved above. Their total cost summed over $b'$ is at most
$$
             C\sqrt\ell\sum_{b'\ne q}|\partial_{b'}f|_*
                   \le C\sqrt\ell M/d .
$$
For the triples of distinct sites replace the old forward difference by $\partial_{b'}f$ at norm cost $C\ell M/d^2$ summed over $b'$ by (U7). This leaves, with the same prefactor and old spectator normalization, the cluster
$$
      {\bf1}_{x<y}Y_{xy}^A B_z\,
            \Phi(a,b)\partial_{b'} f(w,\mathbf y),                 \tag{U16}
$$
where the only current is now at the old spectator slot $b'$. In particular there is no loss proportional to the number of old spins. Reordering the fresh sites into spatial order contributes only signs constant on each order. For an odd differentiated spectator its current has the same parity and is kept at its original slot.

## 3. The two-slot replacement for odd currents

For an active node with current $j^{ab}$ of odd parity take $\ell=d/100$ and
$$
 \begin{aligned}
 \delta_{ab}'&=z_b-z_a\ne0,\qquad
 F(i,j)=\theta((j-i)/\ell)f((i+j)/2,\mathbf y),\\
 P^{ab}(f)&=\frac1{2i\delta_{ab}'}\sum_{i<j} F(i,j)Y_{ij}^{ab,\circ}.
 \end{aligned}                                                     \tag{U17}
$$
As before the old slots are restored in their prescribed order, with the replaced slot now occupied by the cluster. We claim
$$
       \|P^{ab}(f)\|\le C\sqrt d\,M,\qquad
       \|D P^{ab}(f)-\mathcal B(f)\|\le C d^{-1/2}M .              \tag{U18}
$$
The first bound follows from the two centered sites. On the same bond use (U2) and the continuity equation on that bond alone to get
$$
 i[gP_{x,x+1},Y_{x,x+1}^{ab,\circ}]
      =2g(X_x^{ab}-X_{x+1}^{ab})+2i\delta_{ab}' j_x^{ab}.
$$
After multiplication by $F(x,x+1)$ and summation in $x$, the first term is bounded by $CM/d$ by shifting one endpoint. After the prefactor the second gives the current with weight $f(x+1/2,\mathbf y)$, differing from the desired result by $CM/d$ in norm. A bond touching just one of the two cluster sites gives the sum over $x,y$ with $y\notin\{x,x+1\}$ of
$$
 \operatorname{sgn}(y-x)[F(x+1,y)-F(x,y)]\,
 i\sum_c\epsilon_c(j_x^{ac}X_y^{cb}-X_y^{ac}j_x^{cb})
$$
before the prefactor. Here intermediate diagonal or scalar labels need no further treatment. The remote site is centered and the current has a centered expansion on the bond. The $O(d)$ offsets have coefficients $O_*(M/d)$, giving $CM/\sqrt d$ in norm. Finally old spectator derivatives cost at most $C\sqrt d\sum_{b'\ne q}|\partial_{b'}f|_*\le CM/\sqrt d$. This proves (U18). In particular this branch has no children.

## 4. Smooth separation of the three new slots

For the spin replacement split the weights in (U14)–(U16) into smooth pieces away from coincidences. For three positions $x,y,z$ let $\delta$ and $\mathcal D$ denote their minimum and maximum pairwise distances. Use
$$
 \zeta_u=\prod_{\{v,w\}\subset\{x,y,z\}}
                 [1-\theta((v-w)/u)],\qquad
 \Lambda_{\ell,n}=\zeta_{u_n}-\zeta_{2u_n},\quad
       u_n=2^{-n}\ell,\quad n\ge0,\quad u_n\ge H_0.               \tag{U19}
$$
Each weight is supported on $u_n\le\delta\le4u_n$. On $\mathcal D\le2\ell$ their sum is $\zeta_{u_*}$ with $H_0\le u_*<2H_0$ by telescoping. The piece omitted has $\delta\le4H_0$, with $O(\ell H_0)$ offset pairs. By (U15), (U7) and orthogonality as in (U8) the cost of dropping it in (U14) is at most $C\sqrt{H_0/\ell}\,M$. For (U16) the corresponding bound after summing old indices is $C\sqrt{H_0\ell}\,M/d$. These estimates only concern distinct centers with the current bond disjoint from the other sites. Extra terms arising at coincidence have already been treated in Section 2.1. Taylor remainders in (U15) were estimated on the original distinct-site expressions, including the possible range $2\ell+1$ of the forward difference. The leading smooth weights have $\mathcal D\le2\ell$ exactly.

Multiply the leading terms of (U14)–(U16) by (U19), sort into the six orders and normalize fresh one-site labels by (U5). Each ordered piece is smooth across the order boundary because it vanishes on a neighborhood of every coincidence. Sorting creates no restriction involving the old coordinates beyond those in $f$, since all three sites are within $2\ell$ of the old mean and each old gap was at least $d$. These products thus give child nodes of $m+2$ slots. The derivative identity now reads
$$
       D P_\ell(f)=\mathcal B(f)+\sum_\nu \mathcal B(f_{\nu,\ell})
                     +E_\ell(f),\qquad
       \|E_\ell(f)\|\le C\sqrt{H_0/\ell}\,M .                      \tag{U20}
$$
Only fixed finite label expansions occur in constructing a child, since all unchanged spectators already have unit norm. Constants in Sections 2–4 can depend on fixed $\rho$.

## 5. A contraction without a slot-count factor

Choose $K\ge1$ and $0<\varepsilon_0\le1/100$ fixed independently of $R$. Define
$$
       \lambda=\varepsilon_0\,16^{1-K},\qquad
       \ell_j=16^j\lambda d\quad(0\le j<K),\qquad
       d_n=2^{-n}\lambda d .
$$
All $\ell_j\ge\lambda H_1\gg H_0$ for sufficiently large $R$. Average (U20) over these $K$ scales. For a given order, choice of labels, derivative slot and type of term, combine the weights at common $n$ **before** taking norms, giving a zero weight at a scale where $2^{-n}\ell_j<H_0$. Declare the child scale to be $d_n$. All actual gaps are at least $d_n$ and at least $H_0$, even when only some of the scales contribute.

We prove that with $\rho>0$ sufficiently small, uniformly in $K,\varepsilon_0,n,m$,
$$
       \sum_{\nu:\ d_\nu=d_n} N_{\rho d_n}(f_\nu)
             \le C_0(K^{-1/2}+\varepsilon_0)\,2^{-n/2} M .         \tag{U21}
$$
The derivatives of order $r$ of the three-coordinate factor from $\ell_j^{-1}\Psi$ in (U15), including its smooth gap factor, order restriction and sign, are bounded by
$$
             \ell_j^{-1} C^{r+1}(r!)^2(2^{-n}\ell_j)^{-r}.
$$
This follows from the cutoff bounds and the product rule. The extra derivative for $\Psi$ costs a polynomial in $r+1$ absorbed by the exponential. The factors from $\Phi$ in (U15), (U16) have the same bound without $\ell_j^{-1}$. For every shifted lattice, after anchoring one of the new coordinates, the support of these derivatives has at most $C\ell_j(2^{-n}\ell_j)$ offset pairs because $\mathcal D\le 2\ell_j$ and $\delta\le4\cdot2^{-n}\ell_j$, with $2^{-n}\ell_j\ge H_0$. For the $\Psi$ term there is also the constraint $\ell_j\le\mathcal D\le2\ell_j$. These supports are disjoint as $j$ varies, so the $|\cdot|_*$ bound after averaging gains $K^{-1/2}$ by summing squares. The other terms use the triangle inequality and $\ell_j\le\varepsilon_0d$. Thus the derivative bounds in $|\cdot|_*$ for the averaged kernels are
$$
      C^{r+1}(r!)^2d_n^{-r}2^{-n/2}
           \begin{cases}
              K^{-1/2}&\text{for the term multiplying } f,\\
              \varepsilon_0d&\text{for the terms multiplying a derivative of } f .
           \end{cases}
$$
There are only $3^r$ derivative choices for a new kernel, so taking $\rho>0$ small makes the series in (U6) converge geometrically for these kernels at $\sigma=\rho d_n$. Every old factor is evaluated at the same mean at every scale. Apply the product bound in (U7), with $\rho d_n\le\rho d/2$. Summing the norms of derivatives of $f$ over all slot choices costs at most $C M/d$ by (U7). All other choices, including the six orders, have bounded multiplicity. This gives (U21).

Fix $K$ sufficiently large and $\varepsilon_0$ sufficiently small that the sum of the coefficients in (U21) over $n\ge0$ is less than $1/4$. By continuity choose $0<\beta<1/4$ such that
$$
    C_0(K^{-1/2}+\varepsilon_0)\lambda^{-\beta}
             \sum_{n\ge0}2^{-n(1/2-\beta)}\le1/2.
$$
Writing $P(f)$ for the averaged spin primitive or the odd primitive (U17), we have now proved for every active node
$$
 \begin{aligned}
    D P(f)&=\mathcal B(f)+\sum_\nu\mathcal B(f_\nu)+E(f),\\
    \|P(f)\|&\le Cd M,\qquad
        \|E(f)\|\le C R^{-1/8} M,\\
    \sum_\nu (d/d_\nu)^\beta N_{\rho d_\nu}(f_\nu)&\le M/2.
 \end{aligned}                                                     \tag{U22}
$$
The error estimate for spin uses $H_0=R^{1/4}$ and $\ell_j\ge\lambda R^{1/2}$. For odd labels use (U18) and the empty child sum. In both cases the primitive is a finite combination of centered words modulo translations.

## 6. Iteration and integration

Start with one slot, $j^s$, $f=1$, $d=R$, so the desired current is $\mathcal J^s$. Iterate (U22) on active nodes and stop when $d<H_1$. Each child has scale at most $\lambda d$ and only finitely many choices occur in (U19), so the tree is finite. At generation $h$ the sum of $(R/d)^\beta N_{\rho d}(f)$ over nodes is at most $2^{-h}$. In particular the sum of all $M$ is at most two. The sum over stopped nodes alone is at most $2(H_1/R)^\beta$.

Solve (U22) for each parent vector and substitute recursively. The alternating sum of primitives $P_R^{\rm tot}$ therefore satisfies, by (U8), (U22),
$$
      \|P_R^{\rm tot}\|\le C R,\qquad
      \|\mathcal J^s-DP_R^{\rm tot}\|
             \le C(R^{-1/8}+R^{-\beta/2})\le C'R^{-\beta/2}.
$$
Unitarity and the fundamental theorem of calculus on the finite-word core give an integrated current bound $C(R+t R^{-\beta/2})$. Taking $R=t^{1/(1+\beta/2)}$ for large $t$ proves (U1) with $\gamma=\beta/(2+\beta)>0$. A fixed constant suffices for bounded times. This excludes a spin Drude atom for each fixed filling covered here and leaves the sharp scaling and profile open.
