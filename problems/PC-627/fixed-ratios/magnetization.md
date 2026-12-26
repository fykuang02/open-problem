# A finite free-box test for the magnetic exponent at any fixed anisotropy

Take the zero-field Ising model on the simple cubic lattice with spins $\pm1$ and log weight $\beta\sum_{e=xy}J_{i(e)}\sigma_x\sigma_y$, counting each unoriented nearest-neighbour edge once. Set $K_i=\beta J_i$, $p_i=1-e^{-2K_i}$ and let $m(\beta)$ be the plus-state spontaneous magnetization. Its positivity threshold is $\beta_c$. Constants can be taken uniformly for $J$ in a fixed compact subset of $(0,\infty)^3$ and $\beta_c\le\beta\le\beta_c+1$. Comparison to isotropic models at the smallest and largest couplings puts the $K_i$ in a common compact subinterval of $(0,\infty)$.

Write $\Lambda_r=[-r,r]^3\cap\mathbb Z^3$, $\partial\Lambda_r=\{x:\|x\|_\infty=r\}$. Use the FK law $\phi$ with cluster weight two and edge parameters $p_i$. Define
$$
Y_{N,L}(\beta)=\phi^{\rm free}_{\Lambda_L,\beta}
  (0\longleftrightarrow\partial\Lambda_N\text{ inside }\Lambda_N).
$$

**Claim.** For $2\le N\le L/4$ and $0<\delta\le\beta-\beta_c$,
$$
m(\beta-\delta)-\frac{C N^3}{L\delta}
\ \le\ Y_{N,L}(\beta)
\le\left(m(\beta)^2+C N^{-1/12}\log^{11/12}(2N)\right)^{1/2}.       \tag{1}
$$
The upper bound applies also at $\beta_c$. We use the edge-count argument of [Pei, Lemma 3.1 and §4](https://arxiv.org/pdf/2612.12311), reproduced below. The changes to the two-arm reduction in Pei’s §§5–6 are to select a face point adaptively and condition on a **single** cluster. This allows one use of Simon–Lieb and a conditional FKG inequality. We retain the ordered-phase constant mode in the infrared bound and use an integrated surface estimate to obtain the lower bound.

## 1. Two arms on an even torus

Take an even torus of side $H>10L$. For an edge $e$ in a cube $D$, let $T_e(D)$ say that its endpoints are in distinct clusters of the restriction to $D$, both touching the inner vertex boundary of $D$. Outside connections play no part. We claim
$$
\phi_H(T_{\{0,e_i\}}(\Lambda_n))\le C\sqrt{\log(2n)/n}
\quad(2\le n\le N).                                             \tag{2}
$$
Here $e_i$ denotes a coordinate vector. For the count take $D=\Lambda_{\lfloor n/2\rfloor}$. In the Edwards–Sokal coupling, condition on spins and on all bonds except the set $E_0$ of equal-spin edges of direction $i$ in $D$. These edges are independent Bernoulli variables with parameter $p_i=p$. Other edges in $D$ are fixed.

For each boundary cluster $C$ in $D$ let $k(C)$ count incident edges in $E_0$ and $o(C)$ count open edges of $E_0$ inside it. Then
$$
p\,\mathbb E\sum_{e\in E_0}{\bf1}_{T_e(D)}
=\mathbb E\sum_C [p k(C)-o(C)]
$$
in this conditional law. Indeed, the event that some endpoint meets the boundary without using $e$ is independent of the status of $e$. The count of boundary clusters incident to $e$ equals that indicator plus ${\bf1}_{T_e(D)}$, whereas its open contribution is that indicator times the open indicator.

Explore the cluster from any fixed vertex by revealing every incident untested $E_0$ edge, including edges between already discovered vertices, until done, following all fixed open edges for free. The tested values, padded by unused independent coins, are iid Bernoulli. Hoeffding's inequality and a union bound over starting vertices and all possible test counts give $|pk(C)-o(C)|\le C_0\sqrt{k(C)\log(2n)}$ simultaneously except with probability $O(n^{-6})$, for a sufficiently large constant $C_0$. There are at most $O(n^2)$ boundary clusters and $\sum_C k(C)\le2|E_0|=O(n^3)$. Cauchy–Schwarz bounds the expected count by $C n^{5/2}\sqrt{\log(2n)}$, using the deterministic $O(n^3)$ bound on the exceptional event.

Given the full bond configuration, the endpoints of any edge have equal spins with probability at least $1/2$ by independent cluster coloring. Thus the same estimate up to a factor two holds for the sum of the probabilities of $T_e(D)$ over **all** edges of direction $i$ in $D$. For each such $e=\{x,x+e_i\}$, $T_e(x+\Lambda_n)$ implies $T_e(D)$ by restriction. Translation invariance and the order $n^3$ edges give (2).

## 2. From one edge to two separated vertices

Let $s\le N/4$ be a positive even integer and $W=\Lambda_s$. By [Duminil-Copin and Tassion, §2, Theorem 2.1 and the criterion defining the critical point](https://arxiv.org/pdf/1502.03050), the sum over outward edges $uv$ from $W$ of $\tanh(K_{uv})G_W(0,u)$ is at least one at $\beta_c$ and hence above it. Here $G_D$ denotes the Ising two-point function on the induced free graph $D$. There are $O(s^2)$ outward edges. Choose $y\in\partial W$ with $g=G_W(0,y)\ge c s^{-2}$. No particular face is presumed.

Put $R=N-s$. Let $F$ be the event that $0,y$ lie in distinct boundary clusters in $\Lambda_R$. Then
$$
g\,\phi_H(F)\le C\sum_{e\in E(W)}\phi_H(T_e(\Lambda_R)).          \tag{3}
$$
Indeed, expose the cluster $A$ of $0$ **within** $\Lambda_R$. Restrict to $A$ touching the boundary and $y\notin A$. With $U=\Lambda_R\setminus A$, condition also on all bonds outside $E(U)$. For any fixed candidate $A$ the assertion that it is the cluster of $0$ is decided by bonds outside $E(U)$. Thus the remaining law on $U$ is FK with induced boundary identifications. In that law let $B$ mean an open path in $U$ from $y$ to $\partial\Lambda_R$. For $u\in A\cap W$, $v\in W\setminus A$ with $u\sim v$, let $C_v$ mean a path from $v$ to $y$ in $W\setminus A$. Both events are increasing, and the conditional probability of $C_v$ is at least $G_{W\setminus A}(v,y)$ by comparison to the free boundary.

The finite-graph Simon–Lieb inequality, applied from $y$ to $0$ across the cut of $W\setminus A$ in $W$, gives
$$
g\le\sum_{u,v}K_{uv}G_{W\setminus A}(y,v) G_W(u,0)
\le K_{\max}\sum_{u,v}G_{W\setminus A}(y,v).
$$
See [Pei, Lemma 2.2](https://arxiv.org/pdf/2612.12311) for the homogeneous version. The same inequality with edge weights follows by taking a simple source path in the first current with sources $y,0$ and a sourceless second current restricted to $W\setminus A$. Remove one copy at the first exit $vu$, at weight cost at most $K_{uv}$. The reduced first current still connects $y,v$ in $W\setminus A$. Switching $y,v$ between the two currents along a path of the total restricted current, then dropping the connection restriction, gives the product bound above. At fixed exit edge the reduced first current determines the original. The path for switching can be chosen from the reduced total with labelled copies so that switching is bijective and preserves the counting weights.

Multiply this estimate by the conditional probability of $B$ and use conditional FKG to bound each product by the probability of $B\cap C_v$. On this intersection $\{u,v\}$ joins two distinct boundary clusters in $\Lambda_R$. Integrating proves (3), as the orientation from $A$ to its complement is unique. For each such edge, two arms in $\Lambda_R$ imply two arms in a cube of radius $R-s$ about an endpoint in $W$. Equation (2) now yields
$$
\phi_H(F)\le C s^5\sqrt{\log(2N)/N}.
$$
By translation invariance and FKG, the probability of simultaneous arms to distance $N$ from $0$ and $y$ is at least the square of the single-arm probability. They both reach $\partial\Lambda_R$ or connect inside $\Lambda_R$. Free boundary comparison with the torus thus gives
$$
Y_{N,L}(\beta)^2
\le G_H(0,y)+C s^5\sqrt{\log(2N)/N},                            \tag{4}
$$
where $G_H$ is the torus two-point function.

## 3. Separating the constant mode

Choose a coordinate $i$ with $|y_i|=s$. Site reflection in the midway plane normal to $i$ and Cauchy–Schwarz give $G_H(0,y)\le G_H(0,se_i)$. The axial sequence is nonincreasing up to $H/2$. Indeed reflection Cauchy–Schwarz across site and bond planes gives $G_H(0,ne_i)^2\le G_H(0,(n-1)e_i)G_H(0,(n+1)e_i)$ up to the midpoint, where periodic symmetry gives the final decrease. These reflections preserve the couplings, and the crossing kernels have positive eigenvalues $2\cosh K_i,2\sinh K_i$. Therefore
$$
G_H(0,y)\le\left\langle\left(\frac1s\sum_{j=0}^{s-1}\sigma_{je_i}\right)^2\right\rangle_H.
$$

Apply the torus infrared bound [Aizenman, Duminil-Copin and Sidoravicius, §3.3, (3.13)–(3.15)](https://arxiv.org/pdf/1311.1937). At fixed $s$, as $H\to\infty$, the nonzero-mode contribution is bounded by
$$
C\int_{[-\pi,\pi]^3}\frac{\min(1,(s|k_i|)^{-2})}{|k|^2}\,d^3 k
\le C\,\frac{\log(2s)}s .
$$
Here the anisotropic Fourier energy is comparable to $|k|^2$ and the two transverse integrations give at most $C\log(C/|k_i|)$. Split the remaining integral at $1/s$.

The constant term is the torus expectation of the squared spatial mean. Jensen's inequality over translates bounds it by the mean square on any fixed cube $\Lambda_\ell$. For each larger fixed cube, the even two-point moments inside it are bounded above by those with its exterior pinned plus, by GKS with all exterior spins joined and the common spin left free. First let $H\to\infty$, then let the larger cube exhaust the lattice. Finally the mean square in the plus state on $\Lambda_\ell$ tends to $m^2$ as $\ell\to\infty$. Indeed for $x$ outside $\Lambda_r$, the conditional mean at $0$ given the exterior is bounded above by the finite plus mean $m_r^+$. Since its expectation is $m$, the absolute covariance with $\sigma_x$ is at most $2(m_r^+-m)$, which tends to zero.

Consequently $\limsup_H G_H(0,y)\le m^2+C\log(2s)/s$. Taking $s$ even of order $(N\log(2N))^{1/12}$ in (4) proves the upper half of (1), enlarging constants for bounded $N$.

**A shorter test when a vanishing relative loss is allowed.** Retain the factor $G_W(u,0)$ in the cut bound before conditioning. Equations (2) and (3) then give
$$
g\,\phi_H(F)\le C\sqrt{\log(2N)/N}\sum_{u\in W}G_W(u,0).
$$
The sum is at most $C(s^2+s^3m^2)$. Indeed, each displacement in $W$ occurs at least $c s^3$ times among pairs in $\Lambda_{2s}$. Free correlations are bounded by torus correlations by GKS. Thus the sum is at most $C s^3$ times the torus second moment of the normalized average on $\Lambda_{2s}$. Take $H\to\infty$ as above. The constant mode contributes at most $m^2$ to the second moment. The nonzero modes contribute at most $C/s$, since the Fourier transform of the averaging weights is bounded by one on $|k|\le 1/s$ and on the complement one can use $|k|^{-2}\le s^2$ and Parseval's identity, with squared norm $O(s^{-3})$. Consequently
$$
Y_{N,L}^2 \le m^2(1+Cs^5\sqrt{\log(2N)/N})
   +C\big(\log(2s)/s+s^4\sqrt{\log(2N)/N}\big).
$$
With $s$ even of order $(N/\log^3(2N))^{1/10}$ this yields
$$
Y_{N,L}^2\le m^2(1+C/\log(2N))+C N^{-1/10}\log^{13/10}(2N).     \tag{5}
$$

## 4. Lower bound by an integrated surface estimate

Use plus boundary on $\Lambda_L$ by retaining the outgoing bonds and identifying all exterior endpoints as a single ghost. In this FK measure the probability of connection to the ghost is the finite plus mean and hence at least $m$. That event implies the inner arm. Couple the free and plus bonds monotonically. Their probabilities of the arm differ by at most the sum over $E(\Lambda_N)$ of the edge marginal gaps. By Edwards–Sokal each gap is $p_i/2$ times the difference between the plus and free spin two-point functions on the edge.

For a given such edge, this spin difference is bounded above by the corresponding difference at **each** edge of the same orientation in $\Lambda_{\lfloor L/4\rfloor}$, by translating the smaller cube inside $\Lambda_L$ to match the edges. This uses domain monotonicity of the free and plus even moments in opposite directions, by GKS. In that smaller cube the derivative in $\beta$ of $\log Z^+-\log Z^{\rm free}$ is the sum of all internal spin differences weighted by $J_i$ plus nonnegative boundary terms. The log ratio is between zero and $C L^2$ by the boundary energy bound, with the exterior fixed plus and identical internal spin normalization. Integrating the derivative over $[\beta-\delta,\beta]$ and dividing by the order $L^3$ edges of the chosen orientation bounds the integrated gap on each inner edge by $C/L$. Monotonicity in $\beta$ bounds $Y_{N,L}(\beta)$ from below by its interval average. This proves (1).

## 5. A single finite test at each temperature

Let $t\downarrow0$, $\beta=\beta_c+t+o(t)$, and use either $N=\lceil t^{-13}\rceil,\ L\ge\lceil t^{-41}\rceil$ or
$$
N=\left\lceil t^{-12}\log^{12}(1/t)\right\rceil,\qquad
L\ge\lceil t^{-38}\rceil.
$$
With $\delta=t/3$, both choices give
$$
m(\beta_c+t/2)-o(\sqrt t)\le Y_{N,L}(\beta)
\le m(\beta_c+2t)+o(\sqrt t).
$$
The additive errors can be absorbed into factors tending to one by the mean-field lower bound $m(\beta_c+t/2)\ge c\sqrt t$ from [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050). Thus the lower and upper logarithmic powers of $Y$ agree separately with those of $m$, including along $t=2^{-k}$ by monotonicity of $m$. This conclusion does not require a power limit.

The same power conclusion holds for the simpler polynomial choices
$$
N=\lceil t^{-11}\rceil,\qquad L\ge\lceil t^{-35}\rceil.           \tag{6}
$$
Indeed the lower error is $O(t)$, and the additive term of (5) is $O(t^{11/10}\log^{13/10}(1/t))=o(t)$ in the square, with coefficient of $m^2$ tending to one. One can also take $N=\lceil t^{-10}\log^{14}(1/t)\rceil$ and $L\ge\lceil t^{-32}\rceil$. The lower error then is $O(t\log^{42}(1/t))=o(\sqrt t)$, and the additive term of (5) is $O(t\log^{-1/10}(1/t))=o(t)$.

**Locating the temperature from arm data alone.** For the choices (6), define the finite threshold
$$
\widehat\beta(t)=\inf\{\beta>0:Y_{N,L}(\beta)\ge \sqrt t/\log(1/t)\}.
$$
The finite arm probability is continuous and increasing from zero to one. At $\beta_c$ the magnetization vanishes by [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4](https://arxiv.org/pdf/1311.1937), since the coordinate reflections preserve the interactions and the inverse Fourier energy is integrable. By (5), $Y_{N,L}(\beta_c)=O(t^{11/20}\log^{13/20}(1/t))=o(\sqrt t/\log(1/t))$. At $\beta=\beta_c+t/\log(1/t)$, take $\delta=t/(2\log(1/t))$ in (1). The lower bound there is at least $c\sqrt{t/\log(1/t)}-Ct\log(1/t)$, strictly above the threshold for all sufficiently small $t$. Hence
$$
0<\widehat\beta(t)-\beta_c\le t/\log(1/t).
$$
In particular the finite test $Y_{N,L}(\widehat\beta(t)+t)$ recovers both powers without a critical-temperature input. This is an asymptotic assertion. It supplies no computable cutoff for the stated inequalities.

For a critical-data representation let $n_i$ count open bonds in direction $i$ in $\Lambda_L$, and put $v_i(\beta)=e^{2\beta J_i}-1$. Under the **free critical** FK measure the exact test is
$$
Y_{N,L}(\beta)=
\frac{\mathbb E_c[{\bf1}_{\{0\leftrightarrow\partial\Lambda_N\}}\prod_i(v_i(\beta)/v_i(\beta_c))^{n_i}]}
{\mathbb E_c[\prod_i(v_i(\beta)/v_i(\beta_c))^{n_i}]}.
$$
The numerator event stops at the inner boundary. The identity follows by dividing the two finite configuration weights. It requires the joint count distribution with the arm event. It supplies no comparison of these distributions at two different anisotropies by itself.
