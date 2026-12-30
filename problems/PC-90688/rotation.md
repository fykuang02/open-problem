# From uniform exterior predictions to all mixed angular estimates

This is a **conditional** result for [PC-90688, B3](https://github.com/OpenRSI-Foundation/physics-commons/issues/4789). The hypothesis concerns a single observable at a time. It has no angular, multipoint or continuum premise. We use the pinned [manuscript W from #8487](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md), in particular its transfer framework, interpolation Lemmas 4.1–4.2 and Mellin inversion Lemma 5.2. The construction follows W §§5.2 and 6.1–6.2, which build on Qiu and Huang. The changes are the slab estimate for *every* field, a single recursion in the total number of fields, and a direct removal of averaging. These changes allow interior energies, unbounded numbers of energies, and general configurations.

## Statement

Assume [(P)](slab.md) along a set of integer radii $R\to\infty$. Fix $n\ge2$ and $c_0,C_0>0$. For any label tuple $i\in\{\sigma,\varepsilon\}^n$, set
$$
 F_R(x)=\frac{\langle\prod_{b=1}^n\phi_{i_b}(x_b)\rangle}
 {\prod_{b=1}^n z_{i_b}(R)},\qquad
 f_R(X)=F_R(\lfloor RX\rfloor).
$$
Then, along the same radii,
$$
 \sup_{O\in SO(3),\,X} | f_R(OX)- f_R(X)| \ \le\ C R^{-\delta},               \tag{R}
$$
where $\|X_b\|_2\le C_0$ and $\|X_b-X_c\|_2\ge c_0$ for all distinct sites. One explicit choice is
$$
 \begin{aligned}
 N&=100(n+1),\quad \zeta=40^{-n}/256,\quad
 d=\frac{\zeta}{10^{19} N n^8},\quad u=\frac{d}{n+1},\\
 a_*&=\min(1,c_0)/8,\quad r_*=2^{-16 n^3}a_*/64,\quad L=2n+C_0+1,\\
 J&=\left\lceil 2\pi n (L+2n)/r_*\right\rceil+2n,\qquad
 \delta=\tfrac12 u\,5^{-J}.
 \end{aligned}                                                            \tag{D}
$$
This exponent is small and is only for definiteness. It is independent of unknown critical dimensions. The same argument works with any fixed permutation of the coordinate axes.

## 1. Uniform analytic charts

We will use the following consequences of W, Lemma 4.2. Factors denoted $R^{o(1)}$ here and below may depend on $n,c_0,C_0$ and $K_R$, and are uniform over the displayed configurations. Only a fixed finite number of powers or products of such factors are used.

* In three dimensions at every configuration of minimum Euclidean separation $a>0$ fixed, $F_R$ agrees on the lattice mesh with a polynomial of size $R^{o(1)}$ on the complex ball of radius $2^{-16n^3} a/2$ in the maximum over sites of the Euclidean norm. On the inner half-ball its value at real sites differs from $f_R$ by $O(R^{-1+o(1)})$ by Cauchy's estimate.
* In two dimensions we allow a transverse average at each slot as in [the slab estimate](slab.md). The weight functions are real, of absolute value at most $R^{-1}$, supported on $|j|\le R/8$. Each slot may also have a fixed arbitrary integer offset along $e_3$. Keep the same per-slot normalizations. For two mirror directions forming a basis as in W, Lemma 4.2(a), assume the projected gaps of every distinct pair are at least $a>0$ in absolute value for each direction. There is a polynomial chart on the complex ball of radius $a/(10^6 n^3)$, of size $R^{o(1)}$ for fixed $a$. For $a$ depending on $R$ with $Ra$ sufficiently large, a bound $O_n(R^{2n})$ suffices and holds. These charts admit approximations to degree $p$ with error bounded by their stated size bounds times $O_n(2^{-p})$.

Here is the cut condition for these applications. For fixed positive $a$, all sites remain separated by $c_n a R$ in W's permitted neighborhoods. In the planar version the same holds under *every* transverse choice by planar separation. Conditioning on the exterior of disjoint nonadjacent cubes of radius $\lfloor c'_n\min(1,a)R\rfloor$ gives the normalized moment bound $O_{n,a}(K_R^n)$ by (P). The same argument bounds the norms in a cut. In detail, if the gap in direction $b$ is at least $\Delta R$ with $\Delta$ at least W's fixed cutoff, put $\ell=\lfloor\Delta R/(8 b\cdot b)\rfloor$ and take the integer mirror plane nearest the midpoint of the gap. Shift the lower and upper subconfigurations towards the plane by $\ell b$ and $-\ell b$. Represent the lower product after reflection and the upper product directly in the positive half. Their inner product with $T^{2\ell+j}$ inserted is the original moment with the upper sites translated by $jb$, for each integer $2\ell+j\ge1$. Both squared norms are moments on reflected lists. Each list and its image have mutual distances at least $c\Delta R$ for large $R$ and preserve internal separation. The disjoint cubes therefore give the required norm product bound, also after taking finite sums of transverse weights of absolute mass at most one. For shrinking $a$ use $\|\phi_i\|_\infty\le12$ and $z_i(R)^{-1}\le C R^2$ by [the bubble bound](bubble.md). This proves the cut conditions in W, Lemma 4.2(a)–(b), including for exponents and lengths $n$ replaced by any $2\le m\le N$.

## 2. Complex angular averages

This section gives details of the extension of W, Lemma 6.1. Each list $\mathcal L$ has arbitrary labels in $m$ slots, $2\le m\le N$, with transverse averages and integer offsets as in §1. Denote these observables by $O_i$ after absorbing offsets into the functions of the planar center. Set $Z=\prod_i z_{i}(R)$, with the index on each factor understood as its field label. There are $q=2(m-1)$ variable steps with $r_j\in[1/2,3/2]$ and $\varphi_j\in\{\pm\varphi\}$, in any order. Put
$$
 \varphi=\pi/32,\quad \eta=\pi/128,\quad p=\lfloor R^{1/8}\rfloor,\quad
 Y=(\log R)/256,\quad I_R=[-\tfrac12\log R,2\log R].
$$
Use the angular intervals
$$
 \begin{aligned}
 S_-&=[-\pi/4+\varphi+\eta,\,\pi/4-\varphi-\eta],&
 S_+&=[\varphi+\eta,\,\pi/2-\varphi-\eta],\\
 S_{\rm end}&=S_-+\pi/2,& S_0&=[-\varphi+\eta,\,\varphi-\eta].
 \end{aligned}
$$
Their frames have angles $\alpha=-\pi/4,0,\pi/4,0$ respectively. Let $v$ be the primitive integer vector in that direction, $v^\perp$ the quarter-turn of $v$ and $\Delta_v=\|v\|_2/R$. For a sector $S$, $z=x+iy$ with $x\in S$, $|y|\le Y_0\le Y+1$, and $t\in I_R^q$, write
$$
 \begin{aligned}
 \theta_j&=z+\varphi_j-\alpha,\quad
 \epsilon_j=\operatorname{sign}\sin(\Re\theta_j),\\
 U_j&=\epsilon_j e^{t_j}\cot\theta_j,\quad D_j=\epsilon_j e^{t_j},\\
 P_j&=\psi_B\big(t_j-\log(r_j\epsilon_j\sin\theta_j)\big),\qquad
 \psi_B(l)= e^{-B(\cosh(l/2)-1)}\frac{\sin B l}{\pi l},
 \end{aligned}
$$
using the right-half-plane logarithm, the removable value at zero and $2\le B\le\log R$. For interior slots put
$$
 a_i=\min\left(R,\left\lfloor R e^{\min(t_{2i-2},t_{2i-1})-2Y_0}/200\right\rfloor\right).
$$
Every $a_i$ tends to infinity uniformly, and $2a_i\le\Re(U_j/\Delta_v)$ for either adjacent $j$. Indeed $\epsilon_j\Re\cot\theta_j\ge(\sin(2\eta)/2)e^{-2Y_0}$, so $\Re(U_j/\Delta_v)\ge R e^{t_j-2Y_0}/100$ and $R e^{\min I_R-2(Y+1)}=e^{-2}R^{63/128}$.

For transverse increments $k\in\mathbb Z^q$ set $y_i=(\sum_{j\le2i-2} k_j)v^\perp$ and $\Phi_i=[O_i(2v+y_i)]$ for the two endpoints, with $y_1=0$. Use the operators of (S) for the appropriate fields and shifts, with no spectral cutoff. Define
$$
 \begin{aligned}
 \mathcal K(U,k)=Z^{-1}
 \Big\langle T^{\overline{U_1}/\Delta_v-2}\Phi_1,\
 \Big(\prod_{i=2}^{m-1}
 T^{U_{2i-2}/\Delta_v-a_i} W^{(i)}_{a_i,y_i}
 T^{U_{2i-1}/\Delta_v-a_i}\Big) T^{U_q/\Delta_v-2}\Phi_m \Big\rangle ,\\
 H(U,D)=\sum_k \mathcal K(U,k)\prod_{j=1}^q c_p(D_j/\Delta_v;k_j),
 \qquad A_{S,Y_0}^{\mathcal L}(z)=\int_{I_R^q} H(U,D)\prod_{j=1}^q P_j\,dt .
 \end{aligned}                                                            \tag{A}
$$
The product is ordered from left to right. The $c_p$ are consecutive-integer Lagrange weights, degree $2p$, centered at the nearest integer with the arithmetic mean of the two rules at ties. W, Lemma 4.1(c) gives $\sum_k |c_p(b;k)|\le3+2\log p$ and symmetry upon simultaneous negation. The first Hilbert argument is conjugate-linear.

**Growth.** For $b_m=19m/10$, put $E_0=C_N (1+K_R)^N(\log(2R))^{5N}e^{6NB}$ with $C_N$ sufficiently large. The functions in (A) are continuous up to the edges, holomorphic inside, real under complex conjugation, and the end sector equals the first after a quarter-turn. These properties follow by the contraction calculus for $T$, real self-adjoint insertions and lattice rotations. The floor choices and tie conventions are independent of $z$ for fixed $t$ and change only on finitely many coordinate hyperplanes. The bounds below justify integration. With $l_j=t_j-\log(r_j|\sin\theta_j|)$,
$$
 |H(U,D)|\le C_N (1+K_R)^m(\log(2R))^q
 e^{b_m(2Y_0-|y|)+2\sum_j|l_j|},\qquad
 |A_{S,Y_0}^{\mathcal L}(z)|\le E_0 e^{b_m(2Y_0-|y|)} .                  \tag{G}
$$
Indeed $|\sin\theta_j|\ge c e^{|y|}$, and each interior factor after normalization costs at most
$C K_R e^{(19/10)(2Y_0-|y|+|l_{2i-2}|+|l_{2i-1}|)}$ by (S). Each endpoint costs at most $C K_R e^{(19/10)(|y|+|l_j|)}$ by the endpoint estimate using $\Re(U_j/\Delta_v)\ge cR e^{l_j-|y|}$. Every $l_j$ is counted once. Finally $|P_j|\le C e^{3B-\frac12\cosh(l_j/2)}$ by W, Lemma 5.2(a), proving (G).

**Matching at real angles.** For real $z=\theta$ write
$$
 X_i(\theta,l)=\sum_{j\le 2i-2} r_j e^{l_j}(\cos(\theta+\varphi_j),\sin(\theta+\varphi_j)).
$$
For $|l_j|\le(\log R)/3$, $t_j=l_j+\log(r_j|\sin\theta_j|)$ lies in $I_R$ and every $U_j/\Delta_v\ge cR^{2/3}$. For any polynomial $P$ of degree $\le2p$ approximating the normalized smeared planar moment at all mesh points within $4q(p+1)/R$ of these centers with error $\epsilon_P$,
$$
 |H(U,D)-P(X(\theta,l))|
 \le C_N (\log(2R))^{2q}\epsilon_P+C_N e^{-c R^{1/8}}.                   \tag{M}
$$
To verify this, freeze $a_i$ and interpolate the longitudinal variables $U_j/\Delta_v$ to integers using the same $c_p$. In the complex polydisk of relative radius $1/4$ the transfer exponents have positive real parts. The endpoint vectors have norm at most $12$ and (S) gives at most polynomial growth even after normalization. Taylor expansion to degree $2p$ in each variable about the interpolation point followed by reproduction and the bound on the absolute weights costs at most a polynomial in $R$ times $(C_N(p+1)R^{-2/3})^{2p+1}$, by telescoping over the fixed number of variables. With integer longitudinal and transverse steps, the expression is **exactly** the smeared lattice moment by the definition of $W_{a_i,y_i}^{(i)}$ and $T$. The centers are linear in all steps and differ from the prescribed centers by at most $4q(p+1)/R$. Reproduction in all variables proves (M).

There is a common planar chart for any overlapping real angle. To see this, choose a signed axis within angle $\pi/4$ of $\theta$, then the adjacent diagonal on the same side as $\theta$ with respect to that axis. Both unnormalized dot products with the step directions are at least $\cos(5\pi/16)>1/2$. Use §1 with $a=R^{-1/3}/2$. Its approximant of degree $p$ has mesh error $O_N(R^{2N}2^{-p})$, and the interpolation neighborhood fits since $p/R=o(a)$. On changing variables to $l$, all real sector integrals have the same kernel $\prod_j\psi_B(l_j)$. Outside $|l_j|\le(\log R)/3$ for every $j$ the omitted tail is $O_N(e^{-c R^{1/6}})$ by (G) and real kernel decay. Thus the mismatch for any overlapping sectors and heights is $O_N(e^{-c R^{1/8}})$.

**Complex seams.** Apply W, Lemma 4.1(a) in each overlap rectangle, with unit spare vertical height. The overlap widths at $\pi/8,3\pi/8$ are $11\pi/64$, and the central overlap has width $3\pi/64$. On their center lines to height $Y$, the exponent of the small real error is at least $c e^{-22Y}$. In view of (G) the outer bound is polynomial in $R$, and $1/8-22/256>1/32$. The mismatch is therefore $O_N(e^{-cR^{1/32}})$ there at height parameter $Y+1$. Comparing the central branch to the same branch with height parameter $h+1$ above the real interval, for $0\le h\le Y$, also gives
$$
 |A_{S_0,Y+1}^{\mathcal L}(ih)|\le C_N E_0 e^{b_m h}.                  \tag{I}
$$
The same estimates hold below by conjugation.

**Splitting.** Write $A_0=A_{S_0,Y+1}$ and $A_-=A_{S_-,Y+1}$. For any $1\le s<m$, the first $s$ slots followed by their reversal give a list $\mathcal L_L$ of length $2s$. Its steps are the first $2s-1$ steps followed by their reversed copy with all angles negated. Reverse the last $m-s$ slots and then repeat in the original order to form $\mathcal L_R$, with steps $q,\ldots,2s$ with angles negated followed by $2s,\ldots,q$ with original angles. Carry all weights and offsets with their slots. Then
$$
 |A_0^{\mathcal L}(ih)|^2
 \le A_0^{\mathcal L_L}(ih)\, A_0^{\mathcal L_R}(ih).                   \tag{C}
$$
Use this when the two new lengths are at most $N$. In (A) translate by $-(\sum_{j\le2s-1} k_j)e_2$, so transverse positions on opposite sides of the cut depend on disjoint variables. Move the first $s$ slots to the left of the inner product, using $W^*=W$. The integrals and sums on the two sides now factor into an inner product. On reversing a step and negating its angle at $ih$, $U_j,P_j$ are conjugated, $D_j$ changes sign and the transverse integer is negated. The two adjacent-variable rule for $a_i$ is symmetric. Thus the squared norms are the displayed doubled lists, since $Z^2=Z_L Z_R$. This is precisely the argument of W, Lemma 6.1(c), with the self-adjoint operator (S) for every interior label. Finite sums and bounded piecewise continuous integrands justify the factorization.

## 3. Elimination of nonconstant modes for all lists

For any $1\le H_1\le Y/2$, put $S_{H_1}=\sup_{H_1-1\le t\le H_1}|A_0^{\mathcal L}(it)|$. The preceding estimates give
$$
 \begin{aligned}
 |A_-^{\mathcal L}(\theta)-A_-^{\mathcal L}(0)|
 &\le C_N(E_0 e^{-2Y}+e^{-4H_1} S_{H_1}),\quad |\theta|\le\pi/16,\\
 |A_0^{\mathcal L}(ih)|&\le C_N(E_0+ e^{-4(H_1-h)} S_{H_1}),\quad 0\le h\le H_1.
 \end{aligned}                                                            \tag{V}
$$
For completeness, integrate the Cauchy kernel $2\cot(2(w-z))$ times the branches on the rectangle of one period $[-\pi/8,3\pi/8]\times[-Y,Y]$, split at $\pi/8$. The vertical terms cancel up to the seam errors and the quarter-turn, with kernel bounded on the vertical lines for $|\Re z|\le\pi/16$. Expansion on the horizontal sides gives coefficients $c_{\pm4k}$ bounded by $C_N E_0 e^{(b_m-4k)Y}$, conjugate in pairs. For $|\Im z|\le Y/2$ the tail past $Q=\lceil b_m/2\rceil$ is $O_N(E_0e^{-2Y})$. Evaluate the finite sum at $i(H_1-j/(2Q))$, $0\le j\le2Q$, and invert the Vandermonde matrix with nodes $\exp(4j/(2Q))$ after shifting the powers by $Q$. At those points the seam estimate in §2 replaces $A_-$ by $A_0$ at error $O_N(e^{-cR^{1/32}})$. Its inverse depends only on $Q$. This bounds both coefficients of frequency $4k$, $1\le k\le Q$, by $C_N(S_{H_1}+E_0 e^{-2Y})e^{-4kH_1}$ using conjugation. The constant term is controlled by evaluation at zero and (I). This proves (V), as in W, Lemma 6.2.

Put $M_m(h)=\max(E_0,\sup_{\mathcal L}|A_0^{\mathcal L}(ih)|)$ over all lists of length $m$. For even $4\le m\le N-2$, choose $s=m/2-1$ in (C), obtaining $M_m^2\le M_{m-2} M_{m+2}$. For odd $m$ take $s=(m-1)/2$ to get $M_m^2\le M_{m-1}M_{m+1}$. Set $H_j=40^{-j}Y/2$. We show $M_{2j}(h)\le C_N E_0$ on $0\le h\le H_j$ for $1\le j\le\lceil n/2\rceil$.

For $j=1$, (I) gives growth $e^{3.8h}$ on $[0,H_0]$. At subsequent $j$ interpolate log-convexly between $m-2$ and $N$ with $m=2j$, using (I) at $N$. The growth exponent on $[0,H_{j-1}]$ is at most
$$
 \frac{2(19/10)N}{N-m+2}\le 3.9
$$
by the choice of $N$. Apply the second part of (V) at $H_1$ there taken equal to $H_{j-1}$. The exponent $-4(H_{j-1}-h)+3.9 H_{j-1}$ is nonpositive for $h\le H_j$. This proves the induction. The odd inequality handles all remaining lengths up to $n$. In particular $M_n\le C_N E_0$ on $[0,H_n]$. The first part of (V) now gives
$$
 |A_-^{\mathcal L}(\theta)-A_-^{\mathcal L}(0)|\le C_N E_0 R^{-\zeta}
 \quad (|\theta|\le\pi/16),                                             \tag{B}
$$
since $4H_n\ge\zeta\log R$. All heights used here eventually exceed one.

## 4. Returning to microscopic fields

Let $P_i=2(i-1)\cos\varphi\, e_1$ and $\max_i\|X_i-P_i\|_2\le1/512$. Translate so that $X_1=0$, with a discrepancy $O(R^{-1+o(1)})$ in each unsmeared rounded moment, by translation invariance and the charts in §1. Each consecutive planar gap $(2\cos\varphi+\xi,\nu)$ with $|\xi|,|\nu|\le1/64$ equals the sum of two steps in directions $-\varphi,+\varphi$ with lengths $1+\xi/(2\cos\varphi)\mp\nu/(2\sin\varphi)$ in $[1/2,3/2]$. Take slot offsets $\lfloor R X_{i,3}\rfloor$ and use any allowed weights.

Set $B=\zeta\log R/(24N)$ so $E_0=R^{\zeta/4+o(1)}$. Replace $A_-$ at each real angle by the branch of height zero with exponentially small error. In the variables $l$ restrict integration to $|l_j|\le l_0=(2\cdot 10^7 n^4)^{-1}$. At height zero (G) and the real kernel bound give a tail $R^{o(1)} e^{-B l_0^2/16}$ by reserving half the decay for integration. The remaining centers at $l=0$ have projection gaps at least $1/2$ in an appropriate basis as in the matching argument. For complex $|\Re l_j|\le l_0$, $|\Im l_j|\le l_0/4$, the shift of each planar center is at most $8nl_0<1/(2\cdot10^6 n^3)$, leaving room for the interpolation nodes. Thus use the degree-$p$ approximant of §1 and (M) throughout the real integration box, with exponentially small error. For a holomorphic function bounded by $A$ on this small rectangle, W, Lemma 5.2(c) replaces its $\psi_B$-weighted integral by the value at zero with error at most $C_{l_0} A e^{-B l_0^2/16}$. Apply this one variable at a time, using $\int|\psi_B|\le C B$ for the others. Cauchy's estimate to round the centers adds $R^{-1+o(1)}$. Because $B l_0^2/16>d\log R$, (B) yields a smeared angular difference $O(R^{-d+o(1)})$.

For each slot choose the uniform probability weights on $|j|\le\lfloor R^{1-u}\rfloor$. For large $R$ their support is admissible, and dividing them by $R^u$ makes their absolute values at most $1/R$. By multilinearity the normalized angular difference with probability weights is $O(R^{-d+nu+o(1)})$. The unsmeared chart of §1 bounds the error from this averaging by $O(R^{-u+o(1)})$, since each transverse shift is at most $R^{-u}$ in scaled coordinates and does not change under planar rotation. This proves the microscopic estimate with exponent $u$ up to $o(1)$ on the whole reference ball.

## 5. Propagation and composition

For a fixed rotation $P$ through at most $\pi/16$ in the first coordinate plane consider $D_P(X)=f_R(PX)-f_R(X)$. At any configuration with separation at least $a_*$, §1 supplies a polynomial difference bounded by $R^{o(1)}$ on the complex ball of radius $8r_*$ and agreeing with $D_P$ up to $R^{-1+o(1)}$ on the real ball of radius $2r_*$. Rotation preserves the complexified Euclidean norm. A bound $R^{-b+o(1)}$, $0<b<1$, on a real ball of radius $r_*$ about that center thus extends to radius $2r_*$ with exponent $b/5$ up to $o(1)$. Indeed apply W, Lemma 4.1(b)(ii) on each complex line in a real unit direction in the maximum-over-sites norm.

Use intermediate sites $(L+2j)e_1$, $1\le j\le n$. First move the reference configuration to them one site at a time, then move to the target one site at a time. The stationary sites have mutual separation at least $8a_*$ at every stage. Both endpoints of the moving site are also that far from them. Replace portions of the straight segment entering balls of radius $2a_*$ about stationary sites by shorter great-circle arcs on their boundaries. These balls are disjoint, and the length increases by a factor at most $\pi/2$. The total length is at most $2\pi n(L+2n)$. Subdivide each motion into steps of length at most $r_*$. At most $J$ propagations suffice, starting with the reference estimate since $r_*<1/512$. Every center has separation at least $2a_*$, and all constants are uniform in the target and angle. We obtain $R^{-u5^{-J}+o(1)}$.

The same construction applies in each coordinate plane by using the corresponding ordering of axes. Decompose any rotation into at most three coordinate-plane rotations of angles of absolute value at most $\pi$, and subdivide each into at most 16 small rotations. Real configurations retain their separation and radius, so the bounds telescope before any intermediate rounding error can accumulate. Absorb the uniform $o(1)$ to obtain (R) with (D).

This proves the stated implication. The proof uses W's analytic interpolation lemmas as inputs. The full-scale verification of (P) in [the slab note](slab.md) depends on unrefereed claims, and we do not treat this implication as an unconditional solution of B3.
