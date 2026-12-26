# Critical correlation counts and the magnetic isotherm for unequal Ising couplings

This note concerns [3D Ising block B1](https://openrsi.foundation/openrsi-physics/ising-3d/#B1) and [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/). It gives an equivalence of two existence questions and quantitative bounds when limits are unknown. It leaves open the existence of the exponents in three dimensions and their equality across different fixed coupling ratios.

## 1. Statements

Take the nearest-neighbour Ising model on $\mathbb Z^3$, with spins $\pm1$ and finite-volume log weight
$$
  \beta\sum_{x,i}J_i\sigma_x\sigma_{x+e_i} + h\sum_x\sigma_x .
$$
Each bond occurs once, $J_i>0$ are fixed and $h$ is the coefficient of the spin in the log weight. Write $\beta_c=\beta_c(J)$ for the onset of positive spontaneous magnetization. Denote by $G_\beta(x)$ the infinite-volume free zero-field correlation between $0$ and $x$, by $G=G_{\beta_c}$ the critical correlation, and by $M(h)$ the infinite-volume magnetization at $(\beta_c,h)$ for $h>0$. Set
$$
 N(s)=\#\{x:G(x)\ge s\},\qquad B(s)=\sum_{G(x)\ge s}G(x)^2,\qquad 0<s\le1.
$$
The cutoff in $B(s)$ is on the value of the correlation. Both functions include the origin. Write $p_-,p_+$ for the lower and upper limits of $\log N(s)/\log(1/s)$ as $s\downarrow0$, and put
$$
 P=\max(2,p_+),\qquad b_-=\liminf_{s\downarrow0}\frac{\log B(s)}{\log(1/s)} .
$$
Define $\delta_-,\delta_+$ as the lower and upper limits of $\log(1/h)/\log(1/M(h))$ as $h\downarrow0$. This convention takes the reciprocal **before** passing to either limit.

**Theorem 1.** For every such $J$,
$$
 \boxed{\quad \delta_+=2P-1,\qquad
 \max(3,2p_--1)\le\delta_-\le 3+2b_-
 \le 3+2p_-(1-2/P).\quad}                                      \tag{1}
$$
In particular $P\le3$ and
$$
 c_J h^{1/3}\le M(h)\le C_J h^{1/5}                            \tag{2}
$$
for small positive $h$. The isotherm exponent exists if and only if $\max(2,\log N(s)/\log(1/s))$ converges. Indeed, if $P=2$ both field powers are three. If $P>2$ and $p_-<P$, then $3+2p_-(1-2/P)<2P-1$. If $p_-=p_+=P>2$, the first inequality for $\delta_-$ is sharp.

For $t>0$ small put
$$
 m(t)=\langle\sigma_0\rangle^+_{\beta_c+t,0},\qquad
 \chi(t)=\sum_xG_{\beta_c-t}(x).
$$
Let $\beta_{\mathrm{mag},\pm}$ denote the lower and upper limits of $\log(1/m(t))/\log(1/t)$, respectively, and $\gamma_\pm$ those of $\log\chi(t)/\log(1/t)$.

**Theorem 2.** At the same fixed couplings,
$$
 \begin{aligned}
 c_J\sqrt t &\le m(t)\le C_J t^{1/4},&
 c_J/t &\le\chi(t)\le C_J/t^2,\\
 \beta_{\mathrm{mag},-}&\ge 1/(\delta_+-1),&
 \beta_{\mathrm{mag},+}&\ge 1/(\delta_--1),\\
 \gamma_+&\le P-1,& \gamma_-&\le 1+b_- .
 \end{aligned}                                                   \tag{3}
$$
If $\xi_i(t)$ is the exponential correlation length along axis $i$ at $\beta_c-t$, then
$$
 \liminf_{t\downarrow0}
 \frac{\log(\xi_1(t)\xi_2(t)\xi_3(t))}{\log\chi(t)}
 \ \ge\ \frac{P}{P-1}.                                         \tag{4}
$$
In particular $\delta_+=3$ would force both $\gamma=1$ and $\beta_{\rm mag}=1/2$. No assumption in (1)–(4) interchanges axes carrying unequal couplings.

**Corollary 3.** In the isotropic model write $1+\eta_\pm$ for the lower and upper limits of $-\log G(ne_1)/\log n$. Then
$$
 \delta_+=\frac6{1+\eta_-}-1,\qquad
 \eta\text{ exists }\ \Longleftrightarrow\ \delta\text{ exists}.
                                                                    \tag{5}
$$
When these limits exist, $\delta=(5-\eta)/(1+\eta)$. The implication from $\eta$ to $\delta$ and this value were obtained by [Li, Mei and Xia, Corollary 1.2](https://arxiv.org/pdf/2612.27027#page=2). They also obtain the converse under (UB) [after (3.23)](https://arxiv.org/pdf/2612.27027v2#page=13). Our derivation below does not assume (UB). The authors describe prior work on (UB) on [p. 2](https://arxiv.org/pdf/2612.27027v2#page=2). Their [(5.6)–(5.7)](https://arxiv.org/pdf/2612.27027v2#page=22) also give unconditional radial bounds. We include the isotropic calculation to illustrate the count criterion. Our focus is the anisotropic case, where the level sets need not be comparable to Euclidean balls.

The proof uses the marked-current method of [Li, Mei and Xia, §§5.2–5.3](https://arxiv.org/pdf/2612.27027#page=22) and the finite-graph inequality of [Huang, §§2–4](https://hexagonmath.org/pdf/2612.01421v1#page=5). Both sources are preprints. Sections 3 and 4 give the finite-graph arguments needed here, including the four-colour count. The change in passing from the finite graph to critical data is to split at a correlation threshold and to tilt the sites above that threshold. The isotropic comparison in §7 is the only use of the radial two-point function.

## 2. The infrared estimate and a lower bound by tilting a finite set

We use the Griffiths inequalities (GKS), the Griffiths–Hurst–Sherman inequality (GHS) for nonnegative fields, and uniqueness in a nonzero uniform field by the Lee–Yang theorem. At zero field the critical free correlation is the limit from below. Indeed the free correlation is the supremum over finite free boxes by GKS, and the suprema over boxes and over $\beta<\beta_c$ commute by finite-volume continuity. Continuity of the spontaneous magnetization at criticality follows from [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4](https://arxiv.org/pdf/1311.1937#page=8). Reflection in any coordinate plane preserves the couplings and the associated nearest-neighbour random walk is transient, since its Fourier energy is comparable to $|k|^2$ near zero.

For $\beta_c/2\le\beta<\beta_c$ the subcritical correlations are summable by [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9). The infrared bound gives, with normalized Haar measure on $[-\pi,\pi]^3$,
$$
 0\le \widehat G_\beta(k)\le C_J |k|^{-2}\quad(k\ne0).
$$
See [Aizenman, Duminil-Copin and Sidoravicius, §3.3](https://arxiv.org/pdf/1311.1937#page=25). The coordinate bond reflections have positive crossing kernels $\exp(\beta J_i ab)$ for $a,b=\pm1$, and the Laplacian multiplier is $2\beta\sum_i J_i(1-\cos k_i)$. Gaussian domination on even tori therefore applies at the stated fixed ratios. For the passage to infinite volume one can first test against finitely supported vectors of zero sum, for which the zero mode drops out. Subcritical uniqueness gives convergence of their covariances. Taking vectors of the form $f-f(\cdot-e_j)$ gives the multiplier inequality almost everywhere away from $k_j=0$ by density of trigonometric polynomials, since $|1-e^{ik_j}|^2|k|^{-2}$ is bounded. Continuity off zero gives the asserted bound.

Split the Fourier inversion into $|k|\le r$ and its complement. The low-frequency part has supremum norm at most $Cr$ by integration. The complementary part has squared $\ell^2$ norm at most $C/r$ by Parseval. Taking $r$ a sufficiently small constant times $s$ and using the squared norm bound on sites where the complementary part has magnitude at least $s/2$ gives $\#\{G_\beta\ge s\}\le Cs^{-3}$. Every finite subset of $\{G\ge s\}$ is contained in $\{G_\beta\ge s/2\}$ sufficiently close to criticality. Consequently
$$
 N(s)\le Cs^{-3}.                                               \tag{6}
$$
Here and below constants may depend on $J$. Whenever $N(s)\le C_p s^{-p}$ with $p>2$, including $p=3$ and every $p>P$, the decreasing rearrangement of $G$ satisfies $G^*(j)\le C'_p j^{-1/p}$. Summing its square up to $N(s)$ yields
$$
 B(s)\le C''_p N(s)^{1-2/p}\le C'''_p s^{2-p}.                \tag{7}
$$
This proves $b_-\le p_-(1-2/P)$ by letting $p\downarrow P$.

Now let $A=\{G\ge s\}$, $n=N(s)$, $U=\sum_{x\in A}G(x)$ and $S=\sum_{x\in A}\sigma_x$. The $n$ entries in $A$ are largest among all entries of $G$. Thus every row sum of the covariance matrix on $A$ is at most $U$, by translation invariance, and $\langle S^2\rangle\le nU$. Brackets in this paragraph refer to the critical free state. GHS makes the second derivative of $\log\langle e^{uS}\rangle$ nonincreasing for $u\ge0$. Its first derivative at zero vanishes. Integrating twice gives $\langle e^{uS}\rangle\le\exp(u^2nU/2)$. Thus
$$
 M(u)\ \ge\ \frac{\langle\sigma_0 e^{uS}\rangle}{\langle e^{uS}\rangle}
       \ \ge\ u U e^{-u^2 nU/2}.
$$
The first inequality increases the field on the complement of $A$. The second retains the linear term of the numerator, all Taylor coefficients being nonnegative by GKS. Both arguments hold first in a finite free exhaustion containing $A$ and pass to the limit. Taking $u=(nU)^{-1/2}$ and using $U\ge ns$ proves
$$
 \boxed{\quad M\big(1/(N(s)\sqrt s)\big)\ge e^{-1/2}\sqrt s .\quad} \tag{8}
$$
No geometric regularity of $A$ is needed.

## 3. A finite-graph fourth cumulant inequality

Let $H$ be any finite zero-field ferromagnetic Ising graph with nonnegative couplings $K_e$. Denote its spin pair by $C(a,b)$, take $I\subseteq V(H)$, set $S_I=\sum_{a\in I}\sigma_a$, $q_z=\sum_{a\in I}C(a,z)$, and define
$$
 D_I=\tfrac12\big(3\langle S_I^2\rangle^2-\langle S_I^4\rangle\big).
$$
We need the following specialization of [Huang, Theorem 4.2](https://hexagonmath.org/pdf/2612.01421v1#page=9), also [Li, Mei and Xia, Lemma 5.2](https://arxiv.org/pdf/2612.27027#page=24),
$$
 \left(\sum_{z\in I}q_z^2\right)^2
       \le 8D_I\sum_{z,w\in I}C(z,w)^2 .                       \tag{9}
$$

### 3.1. Two colours

Write $Z=2^{-|V(H)|}\sum_\sigma\exp(\sum_{e=xy}K_e\sigma_x\sigma_y)$. A current is a collection of counts $n_e\ge0$ with weight $\prod_e K_e^{n_e}/n_e!$. Its sources are the vertices of odd degree, with repeated source labels cancelled in pairs. Expansion and spin summation show that the total weight with sources $A$, divided by $Z$, is the spin moment with labels $A$. For several currents normalize each by $Z$ and multiply the weights. At fixed total multiplicities $m_e$ one may label all copies and count their colourings, with common weight $\prod_e K_e^{m_e}/m_e!$ times the normalization. For two colours a prescribed first-colour source set is feasible exactly when it has even multiplicity in each component of the total, provided the combined parity is correct. Toggling colours along paths pairing up the changes of sources bijects any two feasible splits.

For labels $a,b,c,d$ let $D(a,b,c,d)$ be the mass of the configurations with sources $ab,cd$ in which all four labels are in one component of the two-colour total. Switching shows that this mass is the same for all three pairings. With four labels in the first colour and the other colour sourceless, either one pairing is feasible or all three are, according as the labels are split between two components or lie together. This includes repeated labels and isolated vertices. Consequently
$$
 2D(a,b,c,d)=C(a,b)C(c,d)+C(a,c)C(b,d)+C(a,d)C(b,c)
                     -\langle\sigma_a\sigma_b\sigma_c\sigma_d\rangle .
$$
Summing over the four ordered labels in $I$ gives $\sum D(a,b,c,d)=D_I$.

In the pair of currents with sources $ab,\varnothing$ let $K$ be the component containing $a,b$. Use $\mathcal W$ for the corresponding unnormalized expectation after division by $Z^2$, so $\mathcal W(1)=C(a,b)$. Write $C'$ for the free pair on $H\setminus K$, extended by zero if either argument was removed. Given $K$ and the currents on it, the exterior consists of two sourceless currents because the crossing counts vanish. Replacing one exterior vacuum by a current with sources $zw$ counts exactly the configurations with the pairs $ab,zw$ in distinct components. Thus
$$
 \mathcal W(C'(z,w))=C(a,b)C(z,w)-D(a,b,z,w).
$$
Switching $z,w$ on $\{z\leftrightarrow w\}$ gives mass $C(z,w)\langle\sigma_a\sigma_b\sigma_z\sigma_w\rangle$. In the original configuration this connection occurs either inside $K$ or outside it, where its conditional probability is $C'(z,w)^2$ by switching two vacua. Substitution gives
$$
 \begin{aligned}
 \mathcal W(\mathbf1_{\{z,w\in K\}})
 &=C(z,w)\big[C(a,z)C(b,w)+C(a,w)C(b,z)\big]\\
 &\quad-\mathcal W\big((C(z,w)-C'(z,w))^2\big).
 \end{aligned}                                                   \tag{10}
$$

### 3.2. A count at fixed total multiplicity

We give the argument of [Huang, Proposition 3.1](https://hexagonmath.org/pdf/2612.01421v1#page=6) for the comparison needed in (9). Fix four marked labels $a_1,\ldots,a_4$ and a total of labelled edge copies whose boundary agrees with those labels modulo two. Let $L$ count four-colour allocations with all four sources in colour one. For a pairing $\pi$ let $R_\pi$ count allocations with the pair containing label one assigned to the first colour and the other pair to the second, leaving colours three and four sourceless. Of these allocations let $T$ count those whose first two colours together connect all four marks. Fixing the two vacuum colours and applying the preceding parity count gives
$$
 T\text{ independent of }\pi,\qquad L=\sum_\pi R_\pi-2T .
$$
We claim $L^2\le\sum_\pi R_\pi^2$. This will imply, for distinct pairings,
$$
 R_\pi R_\rho\le T(R_\pi+R_\rho).                               \tag{11}
$$
Indeed, substitution of $R_\pi=T+B_\pi$ with $B_\pi\ge0$ gives $\sum_{\pi<\rho}B_\pi B_\rho\le T^2$.

Index colours and marks by $F=\mathbb F_2^2$. Write $Q(p)=p_1p_2$ and $J_0 p=(p_2,p_1)$. At each vertex take independent fair signs $s_p,t_p$, $p\in F$, independently between vertices. Put
$$
 O_{ip}=\tfrac12(-1)^{Q(i)+i\cdot p},\qquad
 \psi_{r,i}=\sum_{p\in F} O_{ip}s_p t_{p+r}\qquad(r,i\in F).
$$
All mixed monomial expectations of the sixteen variables $\psi_{r,i}$ at one vertex are nonnegative. To verify this, represent the sign tables uniquely as
$$
 s_p=(-1)^{aQ(p)+u\cdot p+c},\qquad t_p=(-1)^{bQ(p)+v\cdot p+d}.
$$
The coefficients $a,b,c,d$ are independent uniform bits and $u,v$ independent uniform vectors, independent of the bits. Write $\lambda=u+v$. If $a=b$, only entries with $i=\lambda+bJ_0r$ survive and there
$$
 \psi_{r,i}=2(-1)^{(v+b\lambda)\cdot r+c+d+Q(\lambda)}.
$$
Given $a,b,\lambda$ the exponent is a uniform affine function of $r$. If $a\ne b$, the identity $\frac12\sum_p(-1)^{Q(p)+z\cdot p}=(-1)^{Q(z)}$ gives
$$
 \psi_{r,i}=(-1)^{(J_0\lambda)\cdot i+(v+b\lambda)\cdot r+c+d+Q(\lambda)+b\,i\cdot r}.
$$
Conditional just on $a\ne b$, the coefficients $J_0\lambda,v+b\lambda,c+d+Q(\lambda),b$ are independent and uniform. This follows by inverting the linear change of $u,v$ at fixed $b$ and using the independent fair bit $c+d$. In either case averaging the signs of a product gives zero or one on its support.

Take the product of the scalar products $\psi(x)\cdot\psi(y)$ over all labelled edge copies, insert $\prod_{i\in F}\psi_{0,i}(a_i)$ using the four distinct indices for the labels, and take expectation. Expansion in $\psi$ gives a nonnegative result by the preceding calculation. By orthogonality of $O$, each edge scalar product also equals
$$
 \left(\sum_p s_p(x)s_p(y)\right)\left(\sum_p t_p(x)t_p(y)\right).
$$
In this expansion the two sign families see the same insertion colour at each mark and choose edge colours independently. A nonzero term requires each insertion colour to occur an even number of times. For four equal insertions their total coefficient is $\sum_p\prod_i O_{ip}=-1/4$, multiplying $L^2$. For each specified pairing the coefficient of insertions in two distinct colours is $1/4$, since allowing the colours to coincide gives zero by row orthogonality. This multiplies $R_\pi^2$. Hence the nonnegative expectation is $(\sum_\pi R_\pi^2-L^2)/4$. All parity arguments count labels even if their vertices coincide.

### 3.3. Common visits

For an allocation counted by $R_\pi$ group colours one and three, and separately two and four. Let $K_1,K_2$ be the marked components of these two groups. Put $Y=\sum_{z\in I\cap K_1\cap K_2}q_z^{-2}$, well-defined since $q_z\ge1$ on $I$. The sum $S$ of $Y$ over allocations is independent of the pairing. Indeed, for a given common visit to $z$, switching within each group changes its sources $ab,\varnothing$ to $az,bz$. The latter force the common visit. Up to relabelling colours the resulting count has the four sources $a_i z$ in their respective colours. This works at fixed total, by first fixing the two group totals.

Let $D_\pi^*$ be the sum of $Y^2$ over the $R_\pi$ allocations. Cauchy–Schwarz gives $S^2\le R_\pi D_\pi^*$ for every pairing. For two distinct pairings, adding the bounds on $S^2/R_\pi$ and $S^2/R_\rho$ and using (11) gives $S^2\le T(D_\pi^*+D_\rho^*)$. If either count vanishes, then $S=0$. If $T=0$, (11) forces a vanishing count.

Sum over the four ordered marks in $I$ and the totals with common weight $Z^{-4}\prod_e K_e^{m_e}/m_e!$, denoting this operation by square brackets. Then $[S]=\sum_{z\in I}q_z^{-2}q_z^4$ and $[T]=D_I$, since the extra vacua sum to one. In $[D_\pi^*]$ the two groups factor after summation. For each $z,w$ the bound (10), summed over the two marks of one group, is $2C(z,w)q_zq_w$. Multiplying the two bounds and the factors $q_z^{-2}q_w^{-2}$ yields $[D_\pi^*]\le4\sum_{z,w\in I} C(z,w)^2$. Finally $[S]^2\le[T]\big([D_\pi^*]+[D_\rho^*]\big)$ by Cauchy–Schwarz, proving (9).

## 4. A finite-field inequality with a cutoff in correlation value

In a finite free induced graph $\Lambda\subset\mathbb Z^3$ at $\beta_c$, apply the field $h>0$ on a nonempty set $I\subseteq\Lambda$. Put $n=|I|$, $Y(h)=\langle S_I\rangle_h/n$ and $X(h)=Y'(h)=\operatorname{Var}_h(S_I)/n>0$. The next argument follows [Li, Mei and Xia, (5.8)–(5.12)](https://arxiv.org/pdf/2612.27027#page=23). We retain the random graph up to the point where the correlation cutoff enters.

Expand the field factor as well as each edge weight, with $j_x$ marks at $x\in I$ contributing $h^{j_x}/j_x!$. The degree plus the mark count at each vertex must be even. Take two independent such configurations, red and blue, dividing the weights by the respective normalized spin partition functions. Use components of their occupied edge union, including isolated vertices. Let $N_r,N_b$ count the marks in the two colours, $N_2$ the components with exactly two marks and $N_{2,2}$ those with two of each colour. The expected number of marks of each colour is $nhY$ by differentiation. Differentiating twice gives
$$
 nh^2 X
 =\mathbb E\left[\binom{N_r}{2}+\binom{N_b}{2}-N_r N_b\right]
 =\mathbb E N_2 .                                               \tag{12}
$$
For the second equality label all copies and marks and fix the uncoloured counts. Each pair of selected marks contributes $+1$ for the same colour and $-1$ for different colours. If one selected mark lies in a component with an unselected mark, switch their colours and those along a path between them. Choose the two marks and path deterministically from the uncoloured configuration and the selected pair. This preserves the parity requirements and reverses the sign, including for an empty path. Each component has an even number of marks of each colour, so the surviving pairs are precisely the two marks alone in a component.

Delete all components with marks, obtaining the induced graph $H$ of the remaining vertices. Write $I_H=I\cap H$ and use the zero-field quantities $C_H,q_z,D_{I_H}$ from §3 on $H$ with set $I_H$, interpreting empty sums as zero. Then
$$
 nX=\mathbb E\sum_{z,w\in I_H} C_H(z,w),\qquad
 \frac{h^4}{4}\,\mathbb E D_{I_H}=\mathbb E N_{2,2}\le nhY/2 . \tag{13}
$$
To see this, distinguish one marked component and fix the full configurations of all other marked components. The crossing counts from the fixed components vanish. On the complement, the weight for no marks is $Z_H(0)^2$, with $H$ now denoting that complement. Multiplying this weight by a normalized two-current mass on $H$ replaces the two vacuum sums by the prescribed source sums. Reinserting two marks in the same colour costs $2h^2/2!$ for ordered sites summed over $I_H$ and a choice of colour. Parity forces the two marks into one component. This gives $\mathbb E N_2=h^2\mathbb E\sum C_H(z,w)$, since summing the weight for no further marks over the fixed configurations averages over the original law of the unmarked remainder. With two marks of each colour the required connected mass is $D_{I_H}$ by §3.1 and the factor is $h^4/(2!2!)$. The factorials also count coinciding sites. Finally $4N_{2,2}\le N_r+N_b$, proving the upper bound.

By (13) and Cauchy–Schwarz, $nX^2\le\mathbb E\sum_{z\in I_H}q_z^2$. Apply (9) and Cauchy–Schwarz once more to obtain
$$
 (hX)^4\le 16hY\,\frac1n\mathbb E\sum_{z,w\in I_H}C_H(z,w)^2 .
$$
On pairs with $G(z-w)\ge s$ use $C_H(z,w)\le G(z-w)$ by GKS, and sum the square one row at a time. On all other pairs use $C_H(z,w)^2\le s C_H(z,w)$ and (13). Thus
$$
 \boxed{\quad(hX)^4\le16 hY\big(B(s)+sX\big),\quad s>0.\quad}    \tag{14}
$$
Here $B(s)=0$ for $s>1$. The estimate is uniform in the graph and field set.

## 5. Upper field bounds and the two envelopes

Suppose $N(s)\le C_p s^{-p}$ for some $p>2$. In (14) take $s=X^{-1/(p-1)}$. By (7),
$$
 (hX)^4\le C_p hY X^{(p-2)/(p-1)},\qquad
 Y'\le C_p h^{-3a}Y^a,\qquad a=\frac{p-1}{3p-2}.
$$
Since $3a<1$, integration from zero, using $Y(0)=0$, gives
$$
 Y(h)\le C_p h^{(1-3a)/(1-a)}=C_p h^{1/(2p-1)}.                \tag{15}
$$
Take $I=\Lambda$ along an increasing sequence of free cubes. At fixed uniform $h>0$ the site means far from the boundary converge uniformly to $M(h)$ by uniqueness and compactness, since all translated subsequential limits there are Gibbs states at the same uniform field. The fraction of sites within any fixed boundary distance tends to zero. Thus $Y(h)\to M(h)$. We use finite-volume derivatives only. Taking $p=3$ proves the upper half of (2), and taking $p\downarrow P$ gives $\delta_+\le2P-1$.

For the lower envelope keep the cutoff $s$ fixed during integration. At least one of the terms on the right of (14) is at least half the left-hand side, so
$$
 Y'(h)\le C(B(s)Y)^{1/4}h^{-3/4}+C(sY)^{1/3}h^{-1}.
$$
Let $h_s=s^{3/2}/B(s)$. Equations (6)–(7) and the contribution of the origin give $c s^{5/2}\le h_s\le s^{3/2}$, hence $s^3<h_s$ for small $s$. Write $Y_*=Y(h_s)$. Integrate on $[s^3,h_s]$, using monotonicity and (15) at $p=3$ for the initial value. This gives
$$
 Y_*\le C s^{3/5}+C s^{3/8}Y_*^{1/4}
                + C s^{1/3}Y_*^{1/3}\log(1/s).
$$
One term must be at least $Y_*/3$. Solving each alternative and passing to the infinite-volume mean yields
$$
 M(h_s)\le C\sqrt s\,\log^{3/2}(1/s).
$$
Along a sequence realizing $b_-$, the numerator $\log(1/h_s)$ is $(3/2+b_-+o(1))\log(1/s)$, and $\log(1/M(h_s))\ge(1/2-o(1))\log(1/s)$. This proves $\delta_-\le3+2b_-$.

For the opposite bounds, if $p_+>2$, choose a sequence $s\downarrow0$ realizing $p_+$. Then $h=1/(N(s)\sqrt s)$ tends to zero and (8) gives $\delta_+\ge 2p_+-1$. If $p_->2$, for every $2<q<p_-$ we have $N(s)\ge s^{-q}$ for all sufficiently small $s$. Monotonicity and (8) give $M(s^{q-1/2})\ge e^{-1/2}\sqrt s$ for every such $s$, whence $\delta_-\ge 2p_--1$. The remaining lower bound of three follows next.

## 6. Temperature changes

### 6.1. Fixed magnetization

Let $M_\beta(h)$ denote the uniform positive-field magnetization, so $M_{\beta_c}=M$, and set $A=2\sum_i J_i$. The following argument is the constant-magnetization comparison of [Aizenman and Fernández, Appendix B, Lemma B.1](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=54). On a finite torus use the same symbols with a volume subscript suppressed. GHS gives
$$
 \operatorname{Cov}(\sigma_0,\sigma_x\sigma_y)
 \le M_\beta(h)\big(\operatorname{Cov}(\sigma_0,\sigma_x)
                          +\operatorname{Cov}(\sigma_0,\sigma_y)\big)
$$
because the truncated triple is nonpositive. Summing over the bonds with their weights and using GKS gives
$$
 0\le\partial_\beta M_\beta(h)\le A M_\beta(h)\partial_h M_\beta(h).
$$
For a level $v=M_{\beta_c+t}(h)$ with $h>0$, the field producing this level is unique, positive and smooth for every intermediate inverse temperature, since the field derivative is a positive variance divided by volume and the finite magnetization ranges from zero to one. Its derivative in $\beta$ lies in $[-Av,0]$. Thus $v\le M_{\beta_c}(h+Atv)$. Take the torus limit at positive field by uniqueness, with monotone bracketing at nearby fixed fields for the moving argument. The infinite-volume magnetization is continuous at positive field by uniqueness and compactness. Letting $h\downarrow0$ gives
$$
 m(t)\le M(A t m(t)).                                          \tag{16}
$$
Here the zero-field right limit gives the plus state by stochastic ordering, and $m(t)>0$ by [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9), which also gives $m(t)\ge c\sqrt t$.

For any small $h>0$ take $t=h^{2/3}$. If $A t m(t)\le h$, then $M(h)\ge m(t)\ge c h^{1/3}$. Otherwise concavity in the nonnegative field by GHS and (16) imply $M(h)\ge h/(At)=h^{1/3}/A$. The $h^{1/3}$ lower bound is classical, see also [Duminil-Copin and Tassion, p. 21](https://arxiv.org/pdf/1502.03050#page=21). This completes (2), so $\delta_-\ge3$, finishing the proof of (1).

Using (15) in (16) gives $m(t)\le C_p t^{1/(2p-2)}$. The choices $p=3$ and $p\downarrow P$ prove the stated upper bound and the lower power bound for $m$. For the upper power take $t=h/(2A M(h))$, which tends to zero by (2). If $Atm(t)\ge h$, concavity and (16) yield $m(t)\le (Atm(t)/h)M(h)=m(t)/2$, an impossibility. Hence $m(t)\le M(h)$. Along fields realizing $\delta_-$ we have
$$
 \frac{\log(1/m(t))}{\log(1/t)}
 \ \ge\ \frac{\log(1/M(h))}{\log(1/h)-\log(1/M(h))+\log(2A)}
 \ \longrightarrow\ \frac1{\delta_--1}
$$
where the limit applies to the expression on the right. This gives the second bound on the magnetic powers in (3).

### 6.2. Susceptibility and lengths

Write $F(\beta)=\chi(\beta_c-\beta)$ and $\mathcal B_\beta=\sum_xG_\beta(x)^2$ for $\beta<\beta_c$. We use the zero-field Aizenman–Graham differential inequality in the form of [Aizenman and Fernández, (5.31) and Appendix A, (A.4)](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=42),
$$
 c\, F^2/\mathcal B_\beta\le F'(\beta)\le A F^2                 \tag{17}
$$
near criticality. The hypotheses are translation invariance, ferromagnetic Ising spins and finite total coupling. In the lower bound the denominator $1+2\beta A\mathcal B_\beta$ is at most a constant times $\mathcal B_\beta$ since $\mathcal B_\beta\ge1$. The upper bound follows by dropping the nonnegative connected mass in §3.1 in the covariance of two spin pairs and summing. Subcritical exponential decay at the upper endpoint of any compact subcritical interval dominates these sums of products uniformly and justifies differentiation by free exhaustion. The susceptibility diverges at criticality by the finite-set criterion and shell argument of [Duminil-Copin and Tassion, §2](https://arxiv.org/pdf/1502.03050#page=10).

For clarity, if using (17) first on tori, fix a cube $Q$ whose free exit sum $\sum_{x\in Q,y\notin Q,x\sim y}\tanh(\beta J_{xy})G_Q(0,x)$ is at most $a<1$ at the upper endpoint of the interval. Such a cube exists by subcritical exponential decay, and GKS gives the same estimate throughout. For tori large enough to embed $Q$ and its neighbours, the Simon–Lieb inequality for sites outside $Q$ bounds the sum of correlations to periodic sup distance at least $n$ by $a$ times the sum to distance at least $n-R-1$ whenever $n>R$, where $R$ is the radius of $Q$. Summing first over all sites gives a uniform total bound $|Q|/(1-a)$. Iteration gives uniform summable tails. Thus the integrated inequalities pass to infinite volume by uniqueness and dominated convergence, including the squared correlations.

By GKS, $\mathcal B_\beta\le B(s)+sF$. Taking $s=F^{-1/(p-1)}$ and (7) gives $\mathcal B_\beta\le C_p F^{(p-2)/(p-1)}$. Integrating (17) up to the divergence of $F$ yields $c/t\le\chi(t)\le C_p t^{-(p-1)}$. In particular $p=3$ recovers the classical upper bound in (3) from [Aizenman and Fernández, Lemma A.1](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=50), and $p\downarrow P$ gives $\gamma_+\le P-1$.

For the lower power, write $t(u)$ for the subcritical distance at which the susceptibility is $u$, well-defined for large $u$ by (17). Set $u_s=B(s)/s$. Since $1\le B(s)\le C/s$, for small $s$ we have $s^{-1}\le u_s<s^{-3}$. Keep $s$ fixed in the bubble estimate and use (17) to obtain
$$
 t(u_s)\le t(s^{-3})+C\int_{u_s}^{s^{-3}}
                  \big(B(s)/u^2+s/u\big)\,du
          \le C s^{3/2}+ C s(1+\log(1/s)).
$$
The last step used $\chi(t)\le C t^{-2}$. Taking a sequence realizing $b_-$ now gives $\gamma_-\le1+b_-$.

Finally let $r_i=\exp(-1/\xi_i(t))$, where $\xi_i(t)^{-1}=\lim_{n\to\infty}-\log G_{\beta_c-t}(ne_i)/n$. This limit exists by GKS supermultiplicativity of the pair and is positive by exponential decay. Put $S_i(n)=\sum_{x_i=n}G_{\beta_c-t}(x)$. Coordinate reflection positivity gives $S_i(n+1)^2\le S_i(n)S_i(n+2)$ for $n\ge0$ by reflected Cauchy–Schwarz on sums over two congruent squares, divided by their area and taken to infinite size. Specifically use the plane at height zero for even $n$ and a bond plane for odd $n$, with the squares on the same side at distances $n/2$ and $n/2+1$. Each fixed transverse offset has overlap fraction tending to one, and subcritical summability gives domination. GKS and reflection of the transverse displacement give $G_{\beta_c-t}(x)^2\le G_{\beta_c-t}(2ne_i)$ at height $n$. By supermultiplicativity the latter is at most $r_i^{2n}$. Interpolating this bound on the pair with subcritical exponential decay gives $S_i(n)\le C_{\beta,\epsilon}r_i^{(1-\epsilon)n}$ for every $0<\epsilon<1$. The single axial term provides the reverse exponential rate. Hence $S_i(n+1)/S_i(n)$ increases to $r_i$, giving
$$
 \sum_{|x_i|\ge k}G_{\beta_c-t}(x)\le2r_i^k\chi(t),\qquad k\ge1 .
$$
The box $|x_i|<\lceil4\xi_i(t)\rceil$ therefore contains at least $(1-6e^{-4})\chi(t)$ of the total sum. Each $\xi_i(t)$ is bounded below near criticality by the single-chain comparison $G_\beta(ne_i)\ge(\tanh(\beta J_i))^n$, so the box has at most $C_J\prod_i\xi_i(t)$ sites. Summing the rearrangement bound after (6) over that many sites gives $\chi(t)\le C_p(\prod_i\xi_i(t))^{1-1/p}$. Taking logarithms and $p\downarrow P$ proves (4).

## 7. Isotropic specialization

Write $g(n)=G(ne_1)$. The Messager–Miracle-Solé inequalities, in the form recorded by [Li, Mei and Xia, (2.1)](https://arxiv.org/pdf/2612.27027#page=5), give $g(\|x\|_1)\le G(x)\le g(\|x\|_\infty)$ and $g$ nonincreasing. In this section only we use the equality of couplings. We have $g(n)\le C/n$ from (6) and the inner ball, and $g(n)\ge c/n^2$ from the critical finite-set criterion on a cube of radius $n$, since it has $O(n^2)$ outgoing edges with free pair at most $g(n)$. Thus the logarithmic powers are finite and positive.

Let $r(s)=\max\{n:g(n)\ge s\}$. The two norm balls give $N(s)\asymp(1+r(s))^3$. The inequalities $g(r(s))\ge s>g(r(s)+1)$ and the tests $s=g(n)$ and $s=2g(n)$ yield
$$
 p_+=\frac3{1+\eta_-},\qquad p_-=\frac3{1+\eta_+}.
$$
Indeed the bracketing bounds the upper and lower limits in the respective directions, while $r(g(n))\ge n$ and $r(2g(n))<n$ give the opposite bounds, even in the presence of plateaus.

If $p_+\le2$, then $\eta_-\ge1/2$. For every $\epsilon>0$ we have $g(n)\le C_\epsilon n^{-3/2+\epsilon}$. Summing squares over sup-norm shells gives $\sum_{\|x\|_\infty\le4n}G(x)^2=n^{o(1)}$. The three-dimensional estimate of [Duminil-Copin and Panis, (1.40)](https://arxiv.org/pdf/2404.05700#page=8) gives
$$
 g(n)\ge \frac{c}{n^{3/2}\sqrt{\sum_{\|x\|_\infty\le4n}G(x)^2}}
$$
for all sufficiently large $n$. Consequently $\eta_+\le1/2$, so in this case both powers equal $1/2$ and $p_-=p_+=2$. In particular $P=p_+$ in the isotropic model. If $p_+>2$, (1) shows that existence of $\delta$ forces $p_-=p_+$, equivalent to existence of $\eta$. Conversely, equality of the two $\eta$ powers yields equality of the two count powers and hence of the field powers. This proves (5).
