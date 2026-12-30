# The pair collision estimate

We show (C) and (L) imply (N) in the [statement](README.md). This is an adaptation of [Huang v2, §§2 and 7.2](https://hexagonmath.org/pdf/2612.02399v2#page=46) to a separated-point subsequential limit. We give the current argument, including the key [four-color inequality of Huang, v1 Proposition 2.1](https://hexagonmath.org/pdf/2612.02399v1#page=15), to specify exactly which parts of that preprint are used. No new four-color estimate or collision rate is claimed.

## 1. Marked components

Use a finite zero-field ferromagnet with free boundary. Write $G_{ij}$ for a pair, $S_{ijuv}$ for a four-spin function and
$$
 J(i,j,u,v)=\tfrac12(G_{ij}G_{uv}+H_{ij}(u,v)-S_{ijuv}),\quad
 H_{ij}(u,v)=G_{iu}G_{jv}+G_{iv}G_{ju}.
$$
In this file $J$ denotes the negative half of the fourth cumulant. A color is one current with weight $\prod_e K_e^{n_e}/n_e!$ divided by the sourceless partition sum. The boundary of the current is the set of odd incident degrees. Its mass at boundary $ij$ is $G_{ij}$ by the exponential series. Repeated labels cancel modulo two. A vacuum color has empty boundary. For a fixed sum of two currents label the copies of every edge. Each allocation of colors then has the same weight. Switching colors on a subgraph adds its boundary to both prescribed boundaries. Exactly the sets of even size on each component are available for this operation, by pairing vertices along paths. In particular all feasible allocations of boundaries have equal total weight at fixed sum.

The mass for colors with sources $ij$ and $uv$ on which all four marks are connected is $J(i,j,u,v)$. Indeed for sources $ijuv$ and a vacuum, if connected all three changes to pairings are feasible. Otherwise only the pairing given by the components is feasible. This proves the assertion by subtraction and works with repeated labels.

Let $C$ be the component containing $i,j$ for a color with sources $ij$ and an independent vacuum, normalized to probability. Zero source mass can be treated by continuity. For $i=j$ mark the component even if isolated. Then
$$
 G_{ij}\Pr(u\in C)=G_{iu}G_{ju},
 \qquad
 G_{ij}\Pr(u,v\in C)\le G_{uv} H_{ij}(u,v).                 \tag{1}
$$
The first follows by switching $uj$ when connected. For the second let $G'$ be the pair $uv$ in the complement of $C$, taken zero when either endpoint is deleted. Exposing $C$ with its two colors and vacant cut leaves two vacuum colors in that complement. Changing one exterior vacuum to sources $uv$ counts the disconnected part of the two-pair mass. Thus $G_{ij}\mathbb E(G_{uv}-G')=J(i,j,u,v)$. In addition
$$
 G_{ij}\{\Pr(u,v\in C)+\mathbb E[(G')^2]\}=G_{uv} S_{ijuv}.
$$
Indeed the left counts connectivity of $u,v$ either inside or in the exterior, since two vacua connect a pair with probability the pair squared by switching. Switch $uv$ between the two colors on that event. Combining gives equality in the second formula of (1) with the nonpositive correction $-G_{ij}\mathbb E[(G_{uv}-G')^2]$ on the right.

## 2. A square inequality for four colors

Fix a labeled multigraph of edge copies with four distinct odd marks and no other odd vertices. Write $L$ for the count with all sources in color one, and $R_i$ for the count placing the two pairs of matching $i$ in colors one and two, first mark in color one. Other colors are vacua. The meeting count $T$ in the first two colors is common to all three matchings by fixing the last two colors and switching. In particular $L=\sum R_i-2T$. We need
$$
 R_i R_j\le T(R_i+R_j),\qquad i\ne j .                      \tag{2}
$$

Here is the sign argument. At each vertex use two independent families of independent fair signs $s_p,t_p$ indexed by $p\in\mathbb F_2^2$. All vertices are independent. Put $q(i)=i_1i_2$, $Ji=(i_2,i_1)$ in this paragraph, $O_{ip}=\frac12(-1)^{q(i)+i\cdot p}$ and
$$
 \phi_{h,i}=\sum_p O_{ip}s_p t_{p+h}.
$$
All mixed monomial expectations at one vertex are nonnegative. To see this let the binary exponents of $s,t$ be $a q(p)+u\cdot p+c$, $b q(p)+v\cdot p+d$ with all coefficients independent uniform, using the basis of all functions on four points. Write $l=u+v$. For $a=b$, only $i=l+bJh$ survives and the result is twice the sign with exponent $(v+bl)\cdot h+c+d+q(l)$. Averaging over $v,c$ at fixed $a,b,l$ gives nonnegativity. For $a\ne b$, the Walsh transform of $(-1)^q$ gives a sign with exponent
$$
 (Jl)\cdot i + (v+bl)\cdot h+c+d+q(l)+ b\,i\cdot h.
$$
Conditional on this case the coefficients of $i,h,1,i\cdot h$ are independent uniform. Products therefore have mean zero or one.

At the four marks insert $\phi_{0,i}$ using each $i$ once. Multiply by the product over edge copies of the Euclidean scalar products of the two endpoint arrays $\phi$. The expectation is nonnegative by expansion at vertices. By orthogonality of $O$, each edge term is also the product of the scalar products in the $s$ signs and the $t$ signs. Expanding this way counts two independent colorings whose assigned colors at the marks coincide. The four mark coefficients for equal color sum to $-1/4$ since $\sum_i q(i)$ is odd. For each specified two-pair pattern with distinct colors, the coefficients sum to $1/4$ by row orthogonality and subtraction of the equal-color contribution. All other patterns violate even total boundary size for some color. Hence $\sum R_i^2-L^2\ge0$. Substituting $R_i=T+B_i$ yields $\sum_{i<j}B_i B_j\le T^2$. Since $B_i\ge0$ this implies (2).

## 3. Observation weights

Take the matchings $i=xa|yb$ and $j=xy|ab$. In each matching join the first pair color with vacuum color three and the second with vacuum color four. With $C_1,C_2$ the resulting marked components and $w$ finitely supported and nonnegative, measure $Z=\sum_u w(u)1_{\{u\in C_1\cap C_2\}}$. At fixed multigraph let $S$ be the sum of this score over the $R_i$ allocations. This sum is identical with that for $R_j$. Indeed switch the colors in each marked union as in the first identity of (1) to obtain one source leg from each marked point to $u$ in four separate colors. Permute the colors to regroup the legs. This also works at a marked observation point, using a vacuum for its zero-length leg.

By (2) and completing a square,
$$
 T\ge\frac{R_iR_j}{R_i+R_j}
 \ge 2S-S^2(1/R_i+1/R_j)
 \ge 2S-\sum_{i\text{ allocations}} Z^2-\sum_{j\text{ allocations}} Z^2.
$$
Only the first and last expressions are needed if a count vanishes, when $S=0$. Sum with the common multigraph weights, obtaining $J$ on the left because the two vacuum colors integrate out. Apply (1) to independent marked components in each of the two second moments. This gives
$$
 J(x,a,y,b)\ge
 2\sum_u w(u)G_{xu}G_{au}G_{yu}G_{bu}
 -\sum_{u,v}w(u)w(v)G_{uv}^2
   [H_{xa}(u,v)H_{yb}(u,v)+H_{xy}(u,v)H_{ab}(u,v)].          \tag{3}
$$
Take free infinite volume first at fixed finite support. In (3) take all four marks at distinct rescaled sites approaching the designated points. Multiply by $b_k^4$ and choose lattice weights $b_k^4 r_k^{-3} w(u/r_k)$ for bounded nonnegative Riemann integrable $w$ compactly supported away from the marks. Then (3) holds with integrals and $G_{uv}=c|u-v|^{-p}$ in the limit. Indeed all factors except $G_{uv}^2$ converge uniformly on the necessary separated sets and (L) controls its diagonal. This is the only meeting estimate used below.

## 4. Collision

Translate to $x=0$, $|y|=s\downarrow0$ and $a,b$ at distance in $[1/2,2]$ from $x$ and bounded apart from one another. Write $m=G_{xa}G_{yb}$ and use radii $r=4s\,8^j$, $j\ge0$, up to $1/16$. Let $N$ be their count and
$$
 w=N^{-1}\sum_r w_r,\quad
 w_r(u)=\frac{1_{\{r\le |u|<2r\}}}{\int_{r\le|v|<2r}G_{xv}^2\,dv}.
$$
Write $\rho_r=s/r+r$. The first integral without its factor two equals $m(1+O(1/N))$ because the shell error is $O(m\rho_r)$ and $\sum_r\rho_r=O(1)$.

Let $u,v$ have respective radii of order $r,t$ in the specified shells. At $r=t$ the integral in the second term with $w_r w_r$ is $O(m)$ by rescaling and $2p<3$. For $r<t$ one has
$$
 G_{uv}^2=G_{xv}^2(1+O(r/t)),\qquad
 H_{xa}H_{yb}=mG_{xu}^2\{1+O(\rho_r+\rho_t+r/t)\},\qquad
 H_{xy}H_{ab}=O(mG_{xu}^2 r/t).
$$
Indeed the long-distance factors change by relative $O(t)$ and $G_{xv}/G_{xu}=O((r/t)^p)$ with $p\ge1$ by [Bai Proposition 5.1 and Lemma 5.2](spectrum.md). Each cross-shell term integrates to $m$ up to the indicated relative errors. Their total error before division by $N^2$ is $O(mN)$ by the geometric series. Equation (3) now gives
$$
 0\le m-J\le C m/N .
$$
The lower bound follows from the meeting interpretation. Interchanging $a,b$ gives the other missed pairing. The sum of the two misses is exactly $S_4(x,y,a,b)-G_{xy}G_{ab}$ by definition. Taking $x,y$ to be the translated close symmetric pair proves (N).
