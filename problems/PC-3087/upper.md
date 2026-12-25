# Uniform subballistic power bound for the Hubbard spin and charge responses

## 1. Hamiltonian, response and bound

Use hopping one and the symmetric chemical potential on the integer line,
$$
 H=H_0+U V,\qquad
 H_0=-\sum_{x,\sigma}(c^\dagger_{x\sigma}c_{x+1,\sigma}
                        +c^\dagger_{x+1,\sigma}c_{x\sigma}),\qquad
 V=\sum_x(n_{x\uparrow}-1/2)(n_{x\downarrow}-1/2).
$$
Here the two spin species satisfy the canonical anticommutation relations. Write $\omega$ for the normalized trace at infinite temperature, $D=i[H,\cdot]$ and $\alpha_t=e^{tD}$. Let $\tau^a=\sigma^a/2$ be the spin matrices, $c_x$ the two-component annihilator, and
$$
     T_{xy}^a=c_x^\dagger\tau^a c_y,\qquad S_x^a=T_{xx}^a,\qquad
     j_x^a=-i(T_{x,x+1}^a-T_{x+1,x}^a).
$$
For $q_x=S_x^a$ or $q_x=\eta_x^3=(n_{x\uparrow}+n_{x\downarrow}-1)/2$, set
$$
  C(x,t)=\omega(q_0\alpha_t q_x),\qquad
  \chi=\omega(q_0^2)=1/8,\qquad
  M_2(t)=\chi^{-1}\sum_x x^2 C(x,t).
$$
There are absolute $C_*,\gamma>0$, independent of the interaction $U\ne0$, such that
$$
       0\le \sqrt{M_2(t)}
          \le C_* |t|\left(1+\frac{|t|}{1+U^{-2}}\right)^{-\gamma}.
                                                                    \tag{U1}
$$
This proves a strict power improvement over ballistic transport at every fixed nonzero interaction and uniformly as $tU^2\to\infty$ at weak interaction. It does not specify the sharp power or the long-time profile.

We give the argument in the spin sector. The on-site particle-hole substitution on the second species
$$
     c_{x\downarrow}\mapsto(-1)^x c_{x\downarrow}^\dagger,\qquad
     c_{x\uparrow}\mapsto c_{x\uparrow}
$$
is a trace-preserving automorphism preserving $H_0$, reversing $V$, and taking $S_x^3$ to $\eta_x^3$. Hence the charge assertion follows at $-U$. The same transformation takes the transverse spin components to the transverse staggered eta generators, so (U1) also applies in that convention.

### 1.1. Operator space and current identity

We include the finite-time and norm conventions. A local basis consists of the identity and centered orthonormal one-site matrices of definite fermion parity, with scalar product $\omega(X^\dagger Y)$. Products of the centered basis matrices on distinct sites in increasing order are orthonormal. Indeed in a pairing different single-site parities give zero, and matching factors from the adjoint of the first product and the second product can be paired without a sign, starting with the innermost factors. The trace factors over the sites on the resulting even products. This can also be obtained with the usual parity strings in an ordered tensor representation.

For centered local $X,Y$ the per-site pairing is
$$
          \langle X,Y\rangle=\sum_{z\in\mathbb Z}
                     \omega(X^\dagger\theta_zY),                   \tag{U2}
$$
with $\theta_z$ translation. Modulo null vectors the completed space has the word shapes up to simultaneous translation as an orthonormal basis. We write $\|\cdot\|$ for its norm and use a formal sum over translates to denote a vector there. On support of length $m$ the norm is at most $\sqrt m\|X\|_{2,\omega}$ by Cauchy–Schwarz on the possible translates of each word.

For completeness, local dynamics can be constructed by expanding at the boundary of the current support interval. Use the unitary evolution inside that interval between successive commutators with the two exterior hopping bonds, enlarging the interval by one site at each such commutator. All on-site terms are internal. The remainder after $n$ enlargements in finite volume has operator norm at most $\|X\|_\infty(C|t|)^n/n!$ by Duhamel's formula, since only the boundary bonds are used for enlargements and they are even. In particular the evolution on an interval enlarged by $r$ sites on each side agrees with the infinite-volume evolution up to $C\|X\|_\infty e^{C'|t|-r}$ in operator norm. These estimates give absolute convergence of the spatial correlation moments at fixed time and justify differentiating them, by using the estimates also for local derivatives. Telescoping the interval truncations and using the preceding $\sqrt m$ bound gives continuous dynamics on (U2). It is unitary there by translation invariance, trace preservation and the inverse evolution. For finite words $\int_0^t\alpha_u D X\,du=\alpha_t X-X$ follows from the local identity and the same bounds.

Direct commutation gives $D S_x^a=j_{x-1}^a-j_x^a$. Thus for the spin probe,
$$
      \chi M_2(t)
         =\left\|\int_0^t\alpha_u\mathcal J^a\,du\right\|^2,
               \qquad \mathcal J^a=\sum_x j_x^a .                 \tag{U3}
$$
Indeed differentiating twice and moving one derivative to $S_0^a$ by stationarity gives the spatial second difference of $\omega(j_0^a\alpha_t j_x^a)$. Summing with $x^2$ gives twice its spatial sum. The initial moment and its first derivative vanish by the product trace and continuity equation. The squared norm has the same second derivative and initial data by unitarity and trace cyclicity. In particular the response need not be assumed positive. The uniform linear upper bound follows already from (U3) and the fixed norm of the current. In the remainder we work at $t>0$.

## 2. Local cancellation

For vector-valued operators the cross product always preserves the indicated order of factors. Write
$$
      C_{ij}=S_i\times S_j,\qquad A_x=S_x\times j_x-j_x\times S_{x+1},
      \qquad K_x=T_{x,x+2}+T_{x+2,x}-2S_{x+1}.
$$
Then
$$
                       D j_x=K_x-K_{x-1}-U A_x .                  \tag{U4}
$$
In fact the identity
$$
  [H_0,T_{ij}]=-T_{i-1,j}-T_{i+1,j}+T_{i,j-1}+T_{i,j+1}
$$
gives the first two terms. For the last, put $y=x+1$, $e_\uparrow=1$, $e_\downarrow=-1$ and let $\bar\sigma$ denote the other spin. We have
$$
 i[V,j_x^3]=\tfrac12\sum_\sigma e_\sigma
   (n_{x,\bar\sigma}-n_{y,\bar\sigma})
      (c_{x\sigma}^\dagger c_{y\sigma}
                 +c_{y\sigma}^\dagger c_{x\sigma})=-A_x^3 .
$$
For a direct check use $S^\pm=S^1\pm iS^2$ and similarly $j^\pm$. The anticommutation relations give
$$
 i(S_x^+j_x^- -j_x^+S_y^-)
     =(n_{y\downarrow}-n_{x\downarrow})c_{x\uparrow}^\dagger c_{y\uparrow}
      +(n_{x\uparrow}-n_{y\uparrow})c_{y\downarrow}^\dagger c_{x\downarrow}.
$$
Subtract its spin-reversed expression and divide by two to get $A_x^3$. Spin rotations give (U4) in all components.

When differentiating $\sum_{i<j} C_{ij}$, the terms at a common bond $x,x+1$ are exactly $A_x$ and the separated terms cancel formally. In the proof we use only finite smooth cutoffs. The bond term in (U4) will cancel the differentiated area even locally inside a product with many other spins. The residual current from a three-slot product comes instead from a single-site trace contraction.

## 3. Weights and separated products

Let $f$ be a smooth function of $m$ real positions, invariant under simultaneous translation and compactly supported in relative coordinates. Put
$$
 \begin{aligned}
 |f|_*&=\sup_{\xi\in[0,1]^m}
  \left(\sum_{n\in\mathbb Z^m/\mathbb Z{\bf1}}|f(n+\xi)|^2\right)^{1/2},\\
 N_\sigma(f)&=\sum_{r\ge0}\frac{\sigma^r}{(r!)^2}
    \sum_{b_1,\ldots,b_r=1}^m
       |\partial_{b_1}\cdots\partial_{b_r} f|_* .
 \end{aligned}                                                     \tag{U5}
$$
Any coordinate can be held fixed in the sums. Arbitrary real shifts give the same supremum by reindexing. We use
$$
 \begin{aligned}
     \sum_b N_{\sigma/2}(\partial_b f)&\le C\sigma^{-1}N_\sigma(f),\\
     \sum_{b,c}|\partial_b\partial_c f|_*&\le4\sigma^{-2}N_\sigma(f),\\
     N_\sigma\big(h(x,y,z) f((x+y+z)/3,\mathbf y)\big)
                              &\le N_\sigma(h)N_\sigma(f).
 \end{aligned}                                                     \tag{U6}
$$
The first two bounds follow by coefficient comparison, using $\sup_r(r+1)^2 2^{-r}<\infty$. In the third, $h$ is translation invariant. Anchor $x$, sum the squares over the old coordinates $\mathbf y$ with the mean held fixed and then over the two offsets of the new triple. When differentiating through the mean the three coefficients $1/3$ sum to one. In the product rule $\binom rj(j!)^2((r-j)!)^2\le(r!)^2$, which proves (U6) without a factor depending on $m$.

Use a large dimensionless parameter $N$ and put
$$
        M_U=1+U^{-2},\qquad
        R=M_U N,\quad H_1=M_U N^{1/2},\quad H_0=M_U N^{1/4}.
$$
A node has scale $d\le R$ and an ordered list of $m$ slots, with one current at slot $q$ and normalized spins $\widehat S^a=S^a/\sqrt\chi$ at every other slot. Its weight $f$ is supported in the chosen spatial order with all gaps at least $\max(d,H_0)$. The associated vector is
$$
       \mathcal B(f)=\sum_{\mathbf x} f(\mathbf x)
                     j_{x_q}^{a_q}\prod_{b\ne q}\widehat S_{x_b}^{a_b}.
$$
Write $M=N_{\rho d}(f)$ with a small fixed $\rho>0$. For $m=1$ gap conditions are empty and $f$ is constant. A node is active if $d\ge H_1$. We have
$$
                         \|\mathcal B(f)\|\le C |f|_* .            \tag{U7}
$$
Each current expands into a fixed finite list of words with a centered odd matrix on each of its two sites, and the other slots have norm one. Their order and the current index determine the positions from the occupied sites up to translation. We will use the same estimate for clusters replacing a slot when the other slots stay outside its gap. At most four occupied sites need be assigned in the cluster, up to bounded shifts of the named positions, so the multiplicity is bounded by a fixed constant. In each use every named center must be visible in the output up to a bounded shift. When a contraction removes a center we sum its coefficient explicitly first. For fixed relative offsets of the cluster, sums of squares over the old positions are bounded by (U5) with the replaced slot held at any shifted position. When one old spectator is differentiated the corresponding index is fixed in this argument and summed afterwards using (U6).

## 4. A local replacement

Take an active node, writing $f(u,\mathbf y)$ with the old current argument first. By a cyclic rotation take the current to have component one. Old normalized spectators are suppressed in the next formulas. They are summed over their positions $\mathbf y$ and appear in all terms. Choose a smooth even $\theta$ equal to one on $[-1,1]$ and zero outside $[-2,2]$ with $|\theta^{(n)}|\le C^{n+1}(n!)^2$. One construction on $[1,2]$ uses the normalized decreasing integral of $g(v-1)g(2-v)$ with $g(x)={\bf1}_{x>0}e^{-1/x}$. The derivative bounds follow by Cauchy's formula at radius $x/2$ applied to $e^{-1/x}$, giving $n!(2/x)^n e^{-c/x}$, and then the product rule. For $H_0\ll\ell\le d/100$ put
$$
 \begin{aligned}
 \Phi(u,v)&=\theta(u)\theta(v)\theta(v-u),\qquad
       \Psi=-(\partial_1+\partial_2)\Phi,\\
 G(i,j,k)&=\Phi((j-i)/\ell,(k-i)/\ell)
                         f((i+j+k)/3,\mathbf y),\\
 F(i,k)&=G(i,i+1,k),\qquad
 B_x=\sum_{y\ne x}\operatorname{sgn}(y-x)G(x,y,y).
 \end{aligned}                                                     \tag{U8}
$$
The kernel $G$ is symmetric in its three displayed positions. Define
$$
 P_\ell(f)=\frac1{2\chi}\left[
  \sum_{i<j,\ k\in\mathbb Z} G(i,j,k) C_{ij}^3 S_k^2
       -\chi\sum_x B_x S_x^1
       +U^{-1}\sum_{i,k} F(i,k) j_i^3 S_k^2\right].               \tag{U9}
$$
The superscript $2$ on $S_k^2$ always denotes the second component. All values of $k$ are included. In the area term the one-site part at $k=j$ is $\chi S_i^1$, and at $k=i$ it is $-\chi S_j^1$. The displayed subtraction is precisely their sum. The remaining area terms have either three centered factors or two centered factors if $k$ is an endpoint. The current times spin in the last term always retains both current sites since they are odd and the spin is even. Consequently
$$
               \|P_\ell(f)\|\le C(\ell+|U|^{-1}\sqrt\ell)M
                                      \le C'\ell M,                 \tag{U10}
$$
by counting $O(\ell^2)$ relative area triples and $O(\ell)$ relative pairs or current-spin positions, and using $\ell\ge M_U$.

### 4.1. The derivative and its principal term

First let $D$ act only in the new region. Write $\Delta G(x,y,z)=G(x+1,y,z)-G(x,y,z)$. Before the prefactor $1/(2\chi)$, the area derivative gives
$$
 \begin{aligned}
 &\sum_{x,k}F(x,k) A_x^3 S_k^2 ,\\
 &\sum_{x,y,k:\ y\notin\{x,x+1\}}
      \operatorname{sgn}(y-x)\Delta G(x,y,k)(j_x\times S_y)^3 S_k^2,\\
 &\sum_{x,i<j}\Delta G(x,i,j) C_{ij}^3 j_x^2 .
 \end{aligned}                                                     \tag{U11}
$$
For the first line the two differentiated area endpoints on the common bond yield $S_x\times j_x-j_x\times S_{x+1}$ in that order. For the second line the remaining site $y$ is off that bond. Collecting the two possible endpoints $x,x+1$ by continuity gives the difference, with the common orientation sign shown. Differentiating the third spin gives the last line. The formulas hold also when that spin was at an endpoint.

By (U4) the first line cancels **exactly** against the interaction part of the derivative of the last term of (U9), for every $k$. The other derivatives of that term give
$$
 U^{-1}\sum_{x,k}\left[
       (F(x,k)-F(x+1,k))K_x^3 S_k^2
           +(F(x,k+1)-F(x,k))j_x^3 j_k^2\right].                 \tag{U12}
$$
Each difference costs $CM/\ell$ in the norm over old positions at fixed offset, by the mean value formula and (U6). For $|x-k|>3$ the two clusters are centered and both remain visible up to a bounded shift. At the finitely many closer offsets the cluster has bounded size and scalar projection zero. Indeed $K_x^3S_k^2$ and $j_x^3j_k^2$ are odd under rotation by $\pi$ about the third spin axis. Thus summing squares over $O(\ell)$ relative offsets bounds (U12) in norm by $C|U|^{-1}M/\sqrt\ell$.

In the second line of (U11), $k=y$ gives a contraction over $y$ equal to $\chi j_x^1$ times the scalar weight. Subtract the derivative of $\chi\sum B_x S_x^1$. The remaining coefficient of $\chi j_x^1$ is
$$
 \begin{aligned}
  &\sum_{y\notin\{x,x+1\}}\operatorname{sgn}(y-x)
        \Delta G(x,y,y) -(B_{x+1}-B_x)\\
  &\quad=G(x+1,x,x)+G(x,x+1,x+1)\\
  &\quad=f(x+1/3,\mathbf y)+f(x+2/3,\mathbf y).
 \end{aligned}                                                     \tag{U13}
$$
The first equality is just the two omitted endpoints in the difference of $B$'s. After the prefactor of (U9) the result differs from $\mathcal B(f)$ by at most $CM/d$ by (U6), (U7).

Every other overlap in (U11) after cancellation or subtraction costs at most $CM/\sqrt\ell$ in total. Indeed for $k=y$ the noncontracted part retains a centered matrix at $y$ and the two current sites. For $k=x,x+1$ the current has odd factors at both sites even after multiplication by a spin. In the last line the same applies when $i$ or $j$ or both overlap the current. There are $O(\ell)$ or fewer possible offsets, each with coefficient bounded by $CM/\ell$ over the old slots. Both current sites stay visible, and each distant spectator remains centered. This accounts for every possible lost position before using the word counting bound.

### 4.2. Separated terms

The other terms of (U11) have three distinct centers $x,y,z$, the current bond being disjoint from the other two positions. The operator factors are
$$
        \operatorname{sgn}(y-x)(j_x\times S_y)^3 S_z^2,
                        \qquad {\bf1}_{y<z} C_{yz}^3 j_x^2.       \tag{U14}
$$
Write $u=(y-x)/\ell$, $v=(z-x)/\ell$, $w=(x+y+z)/3$. Their common scalar weight, before the prefactor of (U9), is
$$
     \Delta G(x,y,z)=
       \ell^{-1}\Psi(u,v) f(w,\mathbf y)
       +\tfrac13\Phi(u,v)\partial_q f(w,\mathbf y)
       +O_*(M/\ell^2).                                            \tag{U15}
$$
Here $O_*$ denotes the norm over the old slots at fixed offsets. Use Taylor's formula with two derivatives and (U6), including its supremum over shifts. The error is supported on $O(\ell^2)$ offset pairs, hence costs $CM/\ell$ after word counting.

Finally let $D$ act at each old spectator $b\ne q$. The continuity equation replaces that normalized spin by its current divided by $\sqrt\chi$ and the weight by a forward difference in argument $b$. This exact reindexing does not affect the prescribed order of slots. In the one-site-subtracted area the terms of two centered sites cost in total
$$
           C\sqrt\ell\sum_{b\ne q}|\partial_b f|_*
                        \le C\sqrt\ell M/d .
$$
For the last term of (U9) the same estimate with an additional factor $|U|^{-1}$ applies by counting the $O(\ell)$ spin offsets. In the three-site area terms replace the old forward difference by $\partial_b f$ at total norm cost $C\ell\sum_{b\ne q}|\partial_b^2 f|_*\le C\ell M/d^2$. This leaves for each $b$ the new cluster with weight
$$
              {\bf1}_{x<y} C_{xy}^3 S_z^2 \Phi(u,v)
                                      \partial_b f(w,\mathbf y) . \tag{U16}
$$
The only current is now at the old slot $b$. All terms in (U14)–(U16) become one-current nodes upon expanding the cross product, normalizing the new spin labels and imposing smooth separation below. All coefficients of the fixed label expansions are absolute constants.

## 5. Smooth separation and scale averaging

Use the minimum and maximum pairwise distances $\delta$ and $\mathcal D$ of $x,y,z$. Define
$$
 \begin{aligned}
 \zeta_u&=\prod_{\{a,b\}\subset\{x,y,z\}}[1-\theta((a-b)/u)],\\
 \Lambda_{\ell,n}&=\zeta_{u_n}-\zeta_{2u_n},\qquad
                u_n=2^{-n}\ell,\quad n\ge0,\quad u_n\ge H_0 .
 \end{aligned}                                                     \tag{U17}
$$
Each factor $\Lambda_{\ell,n}$ requires $u_n\le\delta\le4u_n$. On $\mathcal D\le2\ell$ their sum is $\zeta_{u_*}$ with $H_0\le u_*<2H_0$ by telescoping. The unsplit part of the leading weights therefore has $\delta\le4H_0$ and at most $C H_0\ell$ offset pairs. Its norm from (U14)–(U15) is at most $C\sqrt{H_0/\ell}\,M$ by (U6). For (U16) the bound summed in $b$ is $C\sqrt{H_0\ell}\,M/d$. This only drops terms with the original distinct centers and with disjoint current bond. Coincidences were treated in Section 4.1 and the Taylor error in (U15) was estimated on the full support of the difference, which can extend to diameter $2\ell+1$.

Multiply the leading weights by (U17) and split into the six orders of the new positions. Signs and order restrictions are smooth on these pieces because the weights vanish near every coincidence. The new positions lie within $2\ell$ of their mean, hence stay within the old gap. Restoring the old spectators gives
$$
       D P_\ell(f)=\mathcal B(f)+\sum_\nu\mathcal B(f_{\nu,\ell})
                       +E_\ell(f),\qquad
       \|E_\ell(f)\|\le C\sqrt{H_0/\ell}\,M .                     \tag{U18}
$$
Here the extra errors involving $|U|^{-1}$ are covered since $H_0\ge U^{-2}$. Each child has $m+2$ slots with exactly one current. All constants so far may depend on a fixed $\rho$, with no dependence on $U,m$.

Fix $K\ge1$ and $0<\varepsilon\le1/100$ independently of $N,U$, to be chosen below. Put
$$
     \lambda=\varepsilon16^{1-K},\qquad
     \ell_j=16^j\lambda d\quad(0\le j<K),\qquad
     d_n=2^{-n}\lambda d.
$$
For every active node, $\ell_j\ge\lambda H_1\gg H_0$ at sufficiently large $N$. Average (U18) over these scales. At common $n$, order, type of term, label choices and old derivative index, combine the weights over $j$ **before taking norms**. A missing term with $2^{-n}\ell_j<H_0$ is counted as zero. The resulting child scale is $d_n$. Actual new gaps on each nonzero piece are at least $2^{-n}\ell_j\ge d_n$ and at least $H_0$. All other gaps are at least $d-2\ell_j$.

We show that for a small enough fixed $\rho$,
$$
     \sum_{\nu:\ d_\nu=d_n} N_{\rho d_n}(f_\nu)
          \le C_0(K^{-1/2}+\varepsilon)\,2^{-n/2} M,              \tag{U19}
$$
with $C_0$ independent of $K,\varepsilon,n,m,N,U$. Indeed the derivatives of order $r$ of the three-variable factor from $\ell_j^{-1}\Psi$ in (U15), including (U17), signs and order restrictions, are bounded pointwise by
$$
        \ell_j^{-1} C^{r+1}(r!)^2 (2^{-n}\ell_j)^{-r}.
$$
Use the cutoff bounds and the product rule, absorbing the extra derivative of $\Phi$ into the exponential. For the other terms with $\Phi$ the same bound holds without $\ell_j^{-1}$. On each shifted lattice, with one new coordinate anchored, these derivatives are supported on at most $C2^{-n}\ell_j^2$ offsets since $\delta\le4\cdot2^{-n}\ell_j$ and $\mathcal D\le2\ell_j$. The $\Psi$ terms require also $\ell_j\le\mathcal D\le2\ell_j$ and thus have disjoint supports over $j$, giving an extra factor $K^{-1/2}$ after averaging by summing squares. For the other terms use the triangle inequality and $\ell_j\le\varepsilon d$. In $|\cdot|_*$ the resulting derivative bounds for the averaged kernels are therefore
$$
    C^{r+1}(r!)^2d_n^{-r}2^{-n/2}
           \begin{cases}
                K^{-1/2} &\text{for the term multiplying }f,\\
                \varepsilon d &\text{for terms multiplying a derivative of }f .
           \end{cases}
$$
There are $3^r$ derivative choices for a new kernel, so the series in (U5) at $\rho d_n$ converges geometrically after these bounds for fixed small $\rho$. The old factor has the same mean argument at every scale. Apply the product bound in (U6). For the old derivatives use $\rho d_n\le\rho d/2$ and the first line of (U6) summed over all choices, including the current argument. The other choices have bounded multiplicity. This proves (U19).

Choose $K$ large and $\varepsilon$ small enough that the sum of the coefficients on the right of (U19) over $n\ge0$ is less than $1/4$. By continuity choose $0<\beta<1/4$ such that
$$
       C_0(K^{-1/2}+\varepsilon)\lambda^{-\beta}
                  \sum_{n\ge0}2^{-n(1/2-\beta)}\le1/2.
$$
With these constants now fixed, the averaged primitive $P(f)$ satisfies
$$
 \begin{aligned}
     D P(f)&=\mathcal B(f)+\sum_\nu\mathcal B(f_\nu)+E(f),\\
     \|P(f)\|&\le C d M,\qquad \|E(f)\|\le C N^{-1/8} M,\\
     \sum_\nu(d/d_\nu)^\beta N_{\rho d_\nu}(f_\nu)&\le M/2 .
 \end{aligned}                                                     \tag{U20}
$$
The error estimate follows from $\ell_j\ge\lambda H_1$ in (U18).

## 6. Closing the iteration

Start at $d=R$, with one current slot and $f=1$. Iterate on active nodes, stopping at $d<H_1$. The tree is finite since the child scale is at most $\lambda d$ and (U17) is a finite split. At generation $h$ the sum of $(R/d)^\beta N_{\rho d}(f)$ is at most $2^{-h}$ by (U20). The sum of $M$ over all nodes is thus at most two. Its sum over stopped nodes is at most $2(H_1/R)^\beta=2N^{-\beta/2}$.

Solving the first line of (U20) for each parent and substituting recursively gives a finite sum of primitives with alternating signs. By (U7), (U20) it satisfies
$$
    \|P_R^{\rm tot}\|\le C M_U N,\qquad
    \|\mathcal J^a-DP_R^{\rm tot}\|
         \le C(N^{-\beta/2}+N^{-1/8})\le C' N^{-\beta/2}.
$$
Integrating by unitarity gives $C(M_U N+t N^{-\beta/2})$ for the norm in (U3). Choose $N=(t/M_U)^{1/(1+\beta/2)}$ when $t/M_U$ exceeds a fixed constant, and use the uniform linear bound otherwise. This proves (U1) with $\gamma=\beta/(2+\beta)$. By the mean ergodic theorem the uniform spin and charge currents have no invariant component at any fixed $U\ne0$.
