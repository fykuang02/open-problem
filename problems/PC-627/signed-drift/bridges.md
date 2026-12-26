# Transport between susceptibility levels by one marked bridge

Consider the zero-field ferromagnet on the simple cubic lattice, with one term $K_i\sigma_x\sigma_{x+e_i}$ per bond and $K=\beta J$, $J_i>0$. The question is how the width of the disordered region at high susceptibility changes when each shape has its **own** transition. We give a finite formula for this change. It uses the same current experiment at every intervening shape. A signed sum over scales transfers both logarithmic envelopes, even without a reference exponent. Vanishing of the sum for arbitrary fixed ratios remains open.

## 1. Two responses of a weighted source

Use a finite connected graph with positive edge couplings of types $i=1,2,3$, a root $o$ and fixed nonnegative sink weights $a_x$. Assume at least one positive weight away from $o$. Write
$$
 Q(K)=\sum_x a_x G(o,x),\qquad D_i=K_i\partial_{K_i}.
$$
Choose $x$ with probability $a_xG(o,x)/Q$. Take independent currents with sources $\{o,x\}$ and $\varnothing$, cancelling repeated vertices modulo two. In the sum of the two currents let $N_i$ count all copies of edges of type $i$. Let $B_i$ count individual copies of that type whose removal disconnects $o,x$ and set $B=\sum_iB_i$. For $x=o$ put $B=0$. We write $\mathbf B=(B_i)_i$, $\mathbf N=(N_i)_i$. A subscript $0$ on an expectation denotes **one** sourceless current.

Then
$$
 D_i\log Q=\mathbb E B_i=\mathbb E N_i-2\mathbb E_0 N_i,\qquad
 D_jD_i\log Q=\operatorname{Cov}(B_i,N_j).
 \tag{1}
$$
Indeed the unnormalized joint weight is $a_x$ times the two current weights, with normalization $Q(Z^\varnothing)^2$. Differentiating its log normalization gives the copy-count difference. For each fixed sink the bridge-removal proof of [Currents (8)](../fixed-ratios/current.md) gives $G(o,x)\mathbb E[B_i\mid x]=D_iG(o,x)$. A separating copy must be in the first current by parity, with no parallel copy. Removing it gives exactly the disconnected sector of the bond covariance, and reinserting it costs the bond coupling. Weighting by $a_x$ and summing proves the first identity. Differentiation of the expectation of $B_i$ gives the second, including the change of sink law. The factorial weights justify all finite-graph derivatives. In particular this mixed covariance matrix is symmetric. Also $\mathbb EB>0$ by a simple source path with empty second current.

Let $r\mapsto J(r)$ be a piecewise $C^1$ path of positive shapes, $0\le r\le1$, and $h_i=d\log J_i/dr$. At an attainable fixed level $Q=e^u$ write $b(u,r)$ for the unique inverse temperature, and set
$$
 P_i=\frac{\mathbb E B_i}{\mathbb EB},\quad
 \bar h=h\cdot P,\quad v=h-\bar h\,\mathbf1,\quad
 q=\partial_u\log b=\frac1{\mathbb EB}.
$$
All expectations here are at that level. By (1), $\partial_r\log b=-\bar h$ and $\partial_r\log K_i=v_i$ at fixed $u$. Hence
$$
 \boxed{\quad
 C(u,r):=\frac{\operatorname{Cov}(B,\mathbf N\cdot v)}{\mathbb EB}
 =-\partial_r\log q
 =\left.\beta\partial_\beta(h\cdot P)\right|_{\beta=b(u,r)} .
 \quad}                                                        \tag{2}
$$
The last derivative holds $r,h$ fixed. It follows by commuting the mixed derivatives of $\log b$, or by symmetry in (1). Under the probability with density $B/\mathbb EB$ one may distinguish one of the separating copies uniformly. Write $\mathbb E^\star$ for this marked law. Since $\mathbb E\mathbf B\cdot v=0$,
$$
 C(u,r)=\mathbb E^\star[(\mathbf N-2\mathbb E_0\mathbf N)\cdot v].
$$
The centering cancels the unmarked expectation exactly. For a common rescaling $v=0$.

For any two fixed attainable log levels $u_-<u_+$ define
$$
 w(r)=\log\frac{b(u_+,r)}{b(u_-,r)}
     =\int_{u_-}^{u_+}q(u,r)\,du .
$$
In particular $q\,du/w$ is a probability, uniform in log inverse temperature. The signed transport is
$$
 \log\frac{w(0)}{w(1)}
  =\int_0^1\!\int_{u_-}^{u_+} C(u,r)\frac{q(u,r)}{w(r)}\,du\,dr .
 \tag{3}
$$
This follows by differentiating $\log w$. Equivalently the inner integral is $[\bar h(u_+,r)-\bar h(u_-,r)]/w(r)$. Smoothness and positivity hold on the compact level interval at each smooth piece of the path. The double integral is independent of the path.

## 2. A single finite graph covering the thermal width

For $n\ge1$ put
$$
 M=2^n,\qquad R=n^4 M,\qquad
 \Lambda_R=[-R,R]^3\cap\mathbb Z^3,\qquad L=4|\Lambda_R|.
$$
Attach a separate leaf to each outgoing bond of the free cube, keeping that bond's type. Give interior and boundary sites of the original cube sink weight one, each leaf weight $L$, and root at zero. Summing the leaf spins preserves the free measure on the original cube. The conditional mean at each leaf is the adjoining spin times the hyperbolic tangent of its coupling, so
$$
 Q_n=\chi_R+L\Phi_R,\qquad
 \Phi_R=\sum_{x\in\Lambda_R,\,y\notin\Lambda_R,\,x\sim y}
    G_{\Lambda_R}(0,x)\tanh(\beta J_{xy}).
$$
Use $u_-=\log M,\ u_+=\log L$ in (3), writing $w_n$ for the resulting width. Both levels are strictly between the values at zero and at saturation. Neither depends on the shape.

Let $b_J(M)$ be the **infinite-volume** inverse temperature at $\chi=M$ and $d_J(M)=\beta_c(J)-b_J(M)$. Uniformly for $J$ in a compact subset of the positive octant,
$$
 \boxed{\qquad
 w_n(J)=\frac{d_J(2^n)}{\beta_c(J)}
       \big(1+O(n^{-2})\big).
 \qquad}                                                        \tag{4}
$$
Thus a logarithmic interval in an ordinary finite coupling variable has summable relative errors. The large weight on the leaves lets a single observable select both endpoints.

**Proof.** We use [Thermal (2)–(4)](../fixed-ratios/thermal.md), including the exit threshold $1/2$ and the cut bound $0\le\chi-\chi_R\le\Phi_R\chi$. In particular $c/M\le d_J(M)\le C/\sqrt M$. At the upper endpoint $Q_n=L$ gives $3/4\le\Phi_R\le1$, so
$$
 0\le\beta_c-b(u_+,r)\le C\log^2(R)/R=O(1/(Mn^2)).
$$
For the lower endpoint choose $\beta_0=\beta_c-c_0/M$ with fixed $c_0>0$ small enough that $\chi(\beta_0)\ge2M$. There the largest axial length is at most $CM\log M$ and the exit bound is $\Phi_R\le C R^2\exp(-c_1 n^3)$. Consequently $\chi_R(\beta_0)>M$ for all large $n$. At $b(u_-,r)\le\beta_0$ the same exit bound holds by monotonicity. Since $\chi_R=M-L\Phi_R$ there, the cut bound gives
$$
 M-L\Phi_R\le \chi\le\frac{M}{1-\Phi_R}.
$$
Thus $|\chi-M|\le C\exp(-c_2 n^3)$ there, absorbing the polynomial factors in $R$ into the exponential. The inverse-temperature error is of the same order. Indeed $\partial_\beta\chi$ has a uniform positive lower bound up to the transition from a single nearest-neighbour variance term $J_i(1-G(e_i)^2)$ and finite energy, as in [Levels §5](../levels.md). Taking the log ratio now gives $w_n=\log(\beta_c/b_J(M))+O(1/(Mn^2))$. Taylor expansion with the two bounds on $d_J$ proves (4).

All marked expectations in (3) are finite. No limit of infinite-volume total copy counts or derivatives at criticality is taken.

## 3. A signed sum with no individual scale requirement

Fix the endpoints $A=J(0)$ and $B'=J(1)$, where the prime distinguishes the second shape from the bridge count. Call the double integral in (3) on the graph of §2 $I_n$. Put $x_J(n)=\log(1/d_J(2^n))$. Equation (4) gives
$$
 I_n=x_{B'}(n)-x_A(n)+\log\frac{\beta_c(B')}{\beta_c(A)}
           +O(n^{-2}).
 \tag{5}
$$
In particular $|I_n|=O(n)$ regardless of the size of the unsigned current integral.

**Transfer.** If
$$
 \frac1{N^2}\sum_{n=1}^N I_n\longrightarrow0,                    \tag{6}
$$
then the two lower susceptibility powers agree and the two upper powers agree. If one exponent exists, (6) is also necessary for equality and existence of the other. When both exist the limit in (6) is
$$
 \frac{\log2}{2}\left(\frac1{\gamma_{B'}}-\frac1{\gamma_A}\right).
$$
Indeed (5) gives the last assertion by summation. For the first, the two increasing sequences $x_J(n)$ have partial sums differing by $o(N^2)$. Fix $0<\delta<1$ and put $k=\lfloor\delta n\rfloor$. Average $x_{B'}$ over the preceding $k$ indices and over the following $k$ indices. Each average changes by $o(n)$ upon replacement by $x_A$ by subtraction of partial sums. Monotonicity yields
$$
 x_A(n-k)-o(n)\le x_{B'}(n)\le x_A(n+k)+o(n).
$$
Divide by $n\log2$, take lower and upper limits, then let $\delta\downarrow0$ and interchange the shapes. The two limits at each shape are $1/\overline\gamma_J$ and $1/\underline\gamma_J$ by monotone inversion. This proves the claim.

**How much cancellation is possible?** Condition (6) is equivalent to
$$
 \frac{1}{N^2}\sum_{n\le N}|I_n|\longrightarrow0
 \quad\Longleftrightarrow\quad
 \frac1N\#\{n\le N:|I_n|>\epsilon n\}\longrightarrow0
 \quad\text{for every }\epsilon>0 .
 \tag{7}
$$
Indeed (5) gives $\sum_{n<N}|I_{n+1}-I_n|=O(N)$, using monotonicity, linear growth and summability of the errors. Split $1,\ldots,N$ into a fixed number $m$ of consecutive blocks of lengths at most $\lceil N/m\rceil$. In each block the sum of absolute values is bounded by the absolute value of the sum plus the length times the oscillation. Under (6) the first terms together are $o_m(N^2)$ by subtraction of partial sums. The total oscillation cost is $O(N\lceil N/m\rceil)$. Let $N$ and then $m$ tend to infinity. The reverse implication is immediate. For the density statement use $|I_n|=O(n)$ in one direction and discard the first $\delta N$ indices before applying the absolute estimate in the other, then send $\delta$ to zero.

Thus opposite signs at different scales cannot conceal persistent differences of order $n$. Isolated differences are possible for abstract widths. For instance let
$$
 \frac{x_A(n)}{\log2}=\frac35 n+\frac18\sum_{j\ge1:\,4^j\le n}4^j,\qquad
 \frac{x_{B'}(n)}{\log2}=\frac35 n+\frac18\sum_{j\ge1:\,4^j<n}4^j .
$$
Both sequences are increasing and lie between $n\log(2)/2$ and $n\log2$. The difference divided by $n$ has magnitude $(\log2)/8$ at powers of four and vanishes elsewhere. Hence (6) is strictly weaker than pointwise sublinear log-width discrepancy for this class of tails $d_J(2^n)=\exp(-x_J(n))$. The example makes no claim about realizability by Ising correlations.

The absolute values in (7) are **outside** the double integral in (3). Cancellation between shapes or levels inside that integral can still be essential. No estimate here proves (6) for arbitrary unequal coupling ratios.
