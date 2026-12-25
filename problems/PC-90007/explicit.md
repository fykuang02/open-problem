# An age cutoff for the phase correction on a ring

We quantify the weak-interaction estimates for the periodic fermion ring, allowing the monitoring rate to vary as well. Let
$$
 n=L,\qquad R=1+J/\gamma,\qquad
 T=R\log(2R),\qquad u=|U|/\gamma,\qquad t=\gamma t_{\rm phys}.
$$
Here $S$ denotes von Neumann entropy, and $\tau_P$ uses physical time. The positive constants $c,C$ are independent of $L,J,\gamma,U$ and may change from line to line. In particular the conclusions are
$$
 u\le c\min\{T^{-1},T^{-1/2}/n\}
 \quad\Longrightarrow\quad \tau_P\le 200 n/\gamma ,
 \tag{G1}
$$
and, if $0<u\le c/T$ and $t\ge C/(u\sqrt{T\log(2T/u)})$,
$$
 n^{-1}\mathbb E S(\rho_t)\le C u\sqrt{T\log(2T/u)} .
 \tag{G2}
$$
The first estimate controls the total entropy on a shrinking coupling scale. The second can be used in the thermodynamic limit, where it permits a small positive entropy density. We keep the algebra of [the correction lemma](corrector.md) and use only the physical record. The new feature is a cutoff of the most recent observation by its age. A bounded interval of integration gives a factorial denominator in the approximation error. This lets the longest memory have length of order $\log(2R)/R$.

## 1. Exact identity with a compact age kernel

Keep a last result $m_k$ and an age $s_k$ at site $k$. Initially both are zero. The ages advance at unit speed. A measurement of $Z_k$ with result $b$ sets $(m_k,s_k)=(b,0)$ at that site. Write $\partial=\sum_k\partial_{s_k}$ and $\xi=(m,s)$. The generator is applied to functions continuously differentiable in the ages, with right derivatives at zero. The scalar $\phi$ in the phase integral need only be continuous in the ages. The free joint generator is
$$
 \mathcal G_0 X
 =\partial X+i[H_0,X]
   +\sum_k\left(\sum_b P_{k,b}X(\xi^{k:b})P_{k,b}-X(\xi)\right).
$$
Use $\mathcal L,\mathcal L^{(k)},\Pi,O$ of the correction lemma, where $\mathcal L^{(k)}$ omits the dissipator at $k$.

For a real symmetric zero-diagonal array $c$ and $q>0$, set
$$
 g_q(s)=(1-s/q)_+^2,\qquad \kappa_q=\frac{3}{2q},\qquad
 C_k=\sum_{l\ne k} c_{kl} Z_l,
$$
$$
 D_q(\xi)=\kappa_q\sum_{k<l}c_{kl}m_km_l g_q(s_k)g_q(s_l),
 \qquad
 B_{k,q}(s)=\kappa_q\int_0^\infty
   g_q(s+v)e^{v(\mathcal L^{(k)}-I)}C_k\,dv .
$$
Here $D_q$ is scalar. The second is a Hermitian degree-two observable. Integration by parts gives
$$
 (\partial_s+\mathcal L^{(k)}-I)B_{k,q}(s)
 =-\kappa_q g_q(s) C_k .
$$
Each measurement overwrites just one factor of a memory pair. Its contribution to $\mathcal G_0(D_q I)$ apart from the loss and the age drift sums to $\kappa_q\sum_k m_k g_q(s_k)C_k$. This cancels the displayed derivative and free drift in the generator applied to the single-memory terms. Thus
$$
 \mathcal G_0\left(D_q I+\sum_k m_k B_{k,q}(s_k)\right)
   =(\partial D_q-2D_q)I
      +\sum_k\{Z_k,B_{k,q}(0)\}/2 .
 \tag{G3}
$$
Here $\sum_b b P_{k,b}B_{k,q}(0)P_{k,b}=\{Z_k,B_{k,q}(0)\}/2$ even for an observable acting on the measured site.

Write the last sum in (G3) as $\sigma_q(c) I+Y(q)c$, separating the scalar and degree-four components. This is exhaustive by the Majorana anticommutator rule in (P6). At the boundary of the age interval,
$$
 B_{k,q}(0)=\frac32\int_0^1 (1-v)^2
       e^{qv(\mathcal L^{(k)}-I)} C_k\,dv .
$$
Use unweighted absolute column sums, taking the maximum over columns, denoted by $\|\cdot\|_{\rm col}$. Matrices on degree two or four are written in the normalized Hermitian Majorana monomials, and the array basis consists of unordered pairs. The generators on these degrees have absolute row and column sums at most $CR$ by the one-index replacement rule. Since both ordered choices of an input pair contribute $1/2$ at $q=0$,
$$
 Y(q)=E+\sum_{\ell\ge1}q^\ell Y_\ell,\qquad
 \|Y_\ell\|_{\rm col}\le C\frac{(CR)^\ell}{\ell!},
 \qquad Ec=\sum_{k<l} c_{kl}Z_k Z_l.
 \tag{G4}
$$
Each degree-two monomial in the integral yields at most one degree-four output of the same coefficient magnitude upon taking the indicated anticommutator. This proves the estimate without any size factor.

## 2. Extrapolation and inversion

Choose an integer $m=\lceil K_0\log(2R)\rceil\ge2$ and
$$
 q_{\min}=\frac1{KRm},\qquad q_{\max}=\frac{m}{KR}.
$$
Here the integer $m$ is distinct from the memory values $m_k$. We take $K_0$ large and then $K$ sufficiently large, so $q_{\max}\le1$ and the Taylor bound below holds. Use the $m+1$ nodes $q_h$ obtained from $\cos(h\pi/m)$ by the increasing affine map onto $[q_{\min},q_{\max}]$. Let $a_h$ be the Lagrange interpolation weights at zero. They satisfy
$$
 \sum_h |a_h|\le C,\qquad R\sum_h |a_h|q_h\le C .
 \tag{G5}
$$
For the first bound the weights alternate in sign, hence their absolute sum is the absolute value of the extrapolated Chebyshev polynomial $T_m$,
$$
 \left|T_m\left(-\frac{m^2+1}{m^2-1}\right)\right|
  =\cosh(2m\,\operatorname{arctanh}(1/m))\le C .
$$
For the second, $|a_h|$ is proportional to $d_h/q_h$, where $d_0=d_m=1/2$ and all other $d_h=1$. Indeed, in the original variable the nodal polynomial is proportional to $(x^2-1)T'_m(x)$. Its derivative has magnitude $m^2$ at each interior node and $2m^2$ at either endpoint by $T_m(\cos\theta)=\cos(m\theta)$. The Lagrange formula gives the stated proportionality. Since $\sum d_h/q_h\ge1/(2q_{\min})$, the first bound yields $\sum |a_h|q_h\le C m q_{\min}$.

By exactness through degree $m$ and (G4),
$$
 Y_*=\sum_h a_h Y(q_h),\qquad
 \|Y_*-E\|_{\rm col}\le C\sum_{\ell>m}
        \frac{(C m/K)^\ell}{\ell!}\le C 2^{-m}.
 \tag{G6}
$$
The last inequality follows by taking $e C/K\le1/2$. The constants in this estimate can be chosen independently of $K_0$.

For clarity, the inverse on the off-diagonal subspace satisfies
$$
 \|\mathcal L_{oo}^{-1}\|_{\rm col}\le CR^2,\qquad
 \|\Pi\mathcal L\mathcal L_{oo}^{-1}\|_{\rm col}\le CR^3 .
$$
Indeed on this subspace $\operatorname{Re}\mathcal L_{oo}\le-2I$. For any column $J$ and the matching distance $d(I,J)$ of (P4), conjugation by $e^{a d(I,J)/R}$ changes the generator by at most $CR(e^{a/R}-1)$ in Hilbert space norm by the row and column bounds. For small numerical $a>0$ the weighted Euclidean column norm of the inverse is consequently bounded. Summation over annuli of width $R$ using $O((1+h)^4)$ indices in a ball of radius $h$ gives $\sum_I e^{-2a d(I,J)/R}\le CR^4$. Apply Cauchy-Schwarz and then the generator column bound.

Identify $\Pi$'s range with the pair arrays. By (G6), the map
$$
 \Pi Y_*-\Pi\mathcal L\mathcal L_{oo}^{-1} O Y_*
$$
differs from the identity in column norm by at most $C(1+R^3)2^{-m}\le1/2$ for sufficiently large $K_0$. The inverse has column norm at most two. Take $c$ to be its inverse image of $V=\frac14\sum_{k\sim l} Z_k Z_l$ and put
$$
 A_0=-\mathcal L_{oo}^{-1}OY_* c,\qquad
 D=\sum_h a_h D_{q_h},\qquad
 A'=A_0+\sum_{k,h}a_h m_k B_{k,q_h}(s_k),\qquad A=D I+A',
$$
$$
 \phi=\sum_h a_h(2D_{q_h}-\partial D_{q_h}-\sigma_{q_h}(c)).
$$
Then (G3) gives $\mathcal G_0 A=V-\phi I$ exactly. All maps preserve Hermiticity.

## 3. Uniform local bounds, including the age drift

Put $\eta_h=1/q_h$ and $\eta_*=\max_h\eta_h=KRm\asymp T$. For the degree-two semigroup we have for every $v\ge0$ and $k$,
$$
 \|e^{v(\mathcal L^{(k)}-I)}\|_{\rm col}\le C(1+Rv).
 \tag{G7}
$$
For one fixed input index pair the column has Euclidean norm at most one by dissipativity. Its part at distance at most $r=\lceil C_0(1+Rv)\rceil$ has absolute sum at most $C(1+r)$ by the degree-two ball count and Cauchy-Schwarz. Farther entries can come only from terms of order $\ell>r$ in the exponential series since each step moves at most one index by one lattice unit. Their total absolute sum is at most $\sum_{\ell>r}(CRv)^\ell/\ell!\le C$ for $C_0$ sufficiently large. No comparison of the ring size with $r$ is required.

If $\|\cdot\|_1$ denotes the absolute coefficient sum in this basis, (G7) gives
$$
 \begin{aligned}
 \sum_I\sup_{s\ge0}|(B_{k,q}(s))_I|
 &\le C(1+Rq)\|C_k\|_1,\\
 \sum_I\sup_{s\ge0}|(\partial_s B_{k,q}(s))_I|
 &\le C q^{-1}(1+Rq)\|C_k\|_1 .
 \end{aligned}
 \tag{G8}
$$
In fact in the defining integral one can replace $g_q(s+v)$ by $\mathbf 1_{\{0\le v\le q\}}$ after taking absolute values, or its derivative by $2q^{-1}\mathbf 1_{\{0\le v\le q\}}$. These bounds place the supremum over ages **inside** the coefficient sum. They also give a bound $C(1+Rq)\sum_k\|C_k\|_1$ for $|\sigma_q(c)|$.

Solve the linear system first with a single bond of $V$ as target. Then $\sum_{k<l}|c_{kl}|\le C$ and the absolute coefficient sum of $A_0$ is at most $CR^2 2^{-m}\le C$. By (G5) and (G8) the single-bond contribution to $A'$ has bounded sum of individual supremum norms and that to $\partial A'$ has sum at most $C(\eta_*+R)$. Translating the target bond translates the solution, with possible changes of basis signs. Each term involves at most four actual sites counting also the indices on which its memory depends. Thus at most four translations of that term involve a given site, even counting multiplicity. This proves
$$
 \begin{aligned}
 &\max_k\sum_{l\ne k}|c_{kl}|\le C,\qquad
 \max_i\sum_{\nu:\ i\in I_\nu}\sup_{\xi}
    \big(\|A'_\nu(\xi)\|+\eta_*^{-1}\|\partial A'_\nu(\xi)\|\big)
 \le C,\\
 &\sup_\xi|\phi(\xi)|\le Cn\eta_*^2,\qquad
 \sup_\xi\|A(\xi)\|\le Cn\eta_* .
 \end{aligned}
 \tag{G9}
$$
The terms are even Majorana monomials times memory functions. In the scalar estimates we used $|D_q|\le Cn/q$ and $|\partial D_q|\le Cn/q^2$. Periodicity is used only for the sums of coefficients.

## 4. Absorbing the cost of pairs by deterministic aging

Use the entire family of [the analytic estimate](analytic.md),
$$
 W_z=e^{iz\int_0^t\phi(\xi_v)\,dv}K_z,\qquad
 \widehat W_z=e^{izA(\xi_t)}W_z e^{-izA(\xi_0)} .
$$
We claim
$$
 \int\widehat W_z^\dagger\widehat W_z\,d\mu
   \le \exp(Cn\eta_*|z|^2t) I,\qquad |z|\le c/\eta_* .
 \tag{G10}
$$
Write $z=x+iy$. Define
$$
 p_{kh}=m_k^2 g_{q_h}(s_k),\qquad
 l_{kh}=\sum_{l\ne k}|c_{kl}|p_{lh},\qquad
 F=b_0\sum_h|a_h|\eta_h\sum_k p_{kh},\qquad
 B=e^{y^2 F}e^{-2yA}.
$$
Here $b_0$ is a positive numerical constant chosen below. By (G9), $0\le l_{kh}\le C$ and $\sum_k l_{kh}\le C\sum_k p_{kh}$. Since $g'_q\le -g_q/q$, the drift satisfies
$$
 \partial F\le -b_0\sum_h |a_h|\eta_h^2\sum_k p_{kh}.
 \tag{G11}
$$
A measurement of site $k$ increases $F$ by $b_0\sum_h |a_h|\eta_h(1-p_{kh})\le C b_0\eta_*$. Initially $F=0$.

The generator insertion for the averaged $W_z^\dagger B W_z$ is
$$
 \mathcal R=\mathcal G_0 B+ix[V,B]+y\{V-\phi I,B\}.
$$
Conjugate by $B^{-1/2}$. We first omit the scalar drift $y^2\partial F I$ and replace the scalar jump ratios by one. Expand all other terms through order one in $y$ as in (H3), using the local commutator estimate (H2) for $A'$ alone. The coefficient bound needed for (H2) is numerical by (G9). The same bound applies to starting operators on at most four sites by the same iteration with the initial support increased to four.

For the continuous age derivative the new term is
$$
 e^{yA}(\partial e^{-2yA})e^{yA}
 =-2y\int_0^1 e^{(2v-1)y A}(\partial A)e^{-(2v-1)y A}\,dv
 =-2y\partial A+O(n\eta_* y^2).
$$
The scalar part $\partial D$ contributes exactly, and (H2) applies to each summand of $\partial A'$ with the sum controlled by (G9). The Hamiltonian and interaction terms have total remainder $O(n(Ry^2+|xy|))$ by (H3), as the scalar $D$ cancels in every conjugation.

For a measurement at $k$ let $P=P_{k,b}$, $\xi'=\xi^{k:b}$ and
$$
 D_P=e^{-yA(\xi')}P e^{yA(\xi)}
    =e^{-yd}e^{-yA'(\xi')}P e^{yA'(\xi)},\qquad d=D(\xi')-D(\xi).
$$
Since $|m_l|=m_l^2$ and $|g_q|\le1$,
$$
 |d|\le C\sum_h|a_h|\eta_h l_{kh},\qquad
 d^2\le C\sum_h|a_h|\eta_h^2 l_{kh}.
$$
The second estimate follows by weighted Cauchy-Schwarz and $l_{kh}^2\le C l_{kh}$. Hence $|yd|\le Cc$. The expansion (H2) and the scalar exponential remainder show that $D_P^\dagger D_P\le C I$ and that its remainder through degree one in $y$ is bounded in norm by
$$
 C y^2\Big(1+\sum_h|a_h|\eta_h^2 l_{kh}\Big).
$$
The expansion is uniform for $c$ below a numerical constant independent of $b_0$.

After summing over outcomes and sites, the constant terms cancel the exit terms. The terms $-2y\mathcal G_0 A+2y(V-\phi I)$ cancel by (G3) and the choice of $c_{kl}$. The remaining operator is bounded above by
$$
 \Big(Cn\eta_*|z|^2 + C_1 y^2\sum_h |a_h|\eta_h^2\sum_k p_{kh}\Big)I .
$$
Now choose $b_0>C_1$. Restoring $y^2\partial F I$ absorbs the second term by (G11). Reduce the disk constant $c$ if needed so $0\le y^2\Delta F\le1$ at every measurement. Restoring each jump ratio adds $(e^{y^2\Delta F}-1)D_P^\dagger D_P$, bounded by $C b_0 y^2\eta_* I$ per outcome. Consequently $\mathcal R\le Cn\eta_*|z|^2 B$. As in (H3) this inequality integrates on every input, since at fixed finite volume and time the weights and their derivatives are bounded and the Poisson count has all exponential moments. At the final endpoint $F\ge0$, and $F=0$ initially. Dropping the extra terminal scalar and conjugating the initial form as in (H5) proves (G10).

## 5. Consequences

With radius $r=c_0\min\{\eta_*^{-1},(\sqrt{\eta_*}n)^{-1}\}$, (G10) gives a numerical bound in record norm for $t\le100n$. Thus (H6) yields the comparison (F3) with $\epsilon=10^{-3}$ for $u\le c_1 r$ and sufficiently small $c_1$. The physical evaluation point and the initial unitary in (F3) use the signed interaction $U/\gamma$. The radius condition uses only its magnitude $u$. The [block proof](blocks.md) gives (G1).

For [the two-radius proof](series.md), take outer radius $2u\le c/\eta_*$, inner radius $u^2/\eta_*^2$, and
$$
 \delta=\frac{\log 2}{\log(2\eta_*^2/u)},\qquad
 \alpha=1/(1+\delta),\qquad t_*=\frac{\sqrt\delta}{\sqrt{\eta_*}u}.
$$
By (G9), $C_\phi\le C\eta_*^2$ and $C_A\le C\eta_*$ in (A7). Applying (A8) with (G10) gives
$$
 n^{-1}\log\mathbb E e^{\delta S_\alpha(\rho_{t_*})}
 \le C\left[\eta_*u^2t_*+
  \delta\left(u^2t_*+u^2/\eta_*+(4+t_*)^{-1}\right)\right]
 \le C'\sqrt{\eta_*}u\sqrt\delta .
$$
The later-time concavity proof there applies unchanged. The observer can start a fresh age record at the beginning of the final interval, since the analytical correction does not affect the physical evolution. Jensen, $\eta_*\asymp T$ and $\delta\asymp1/\log(2T/u)$ give (G2).
