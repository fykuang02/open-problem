# PC-11309 · Pinning costs and an exactly summable part of the FCC cell series

**Partial result.** I obtain two statements about the recursive expansion in [Charbonneau et al., Sec. IV A and Appendix A](https://arxiv.org/pdf/2109.03063).

1. For the linearized FCC crystal, fixing any additional fraction $\eta$ of the sites at their lattice positions changes the log volume per site by at most $O(\eta\log(e/\eta))$, uniformly in the periodic box and the pin locations. The unpinned log volume per site has a thermodynamic limit. I show this limit also describes actual spherical contacts in a shrinking crystal window spanning many gaps. This controls the physical endpoint of a random-pinning interpolation for $C$. It leaves a series convergence question at that endpoint.
2. For **all straight nearest-neighbor segments**, the recursive weights for $C,D,E$ decay as $O(n^2\,0.19^n)$ or faster. The sum over the six axes and $n\ge2$ contributes approximately $(0.230893348,-1.278338423,-1.441030400)$ to $(C,D,E)$. These are contributions, not FCC estimates. I use Taylor coefficients of the hard-sphere constraint and obtain a discrepancy at quadratic order with Table II, detailed below.

I do not control the sum over bent, branched and cyclic clusters. I also do not exchange a thermodynamic limit with two density derivatives.

## Definitions

Measure displacements in units of $\epsilon$ times the current nearest-neighbor spacing. A reference bond with unit direction $e$ has the hard-sphere condition

$$
|e+\epsilon(u_j-u_i)|\ge 1-\epsilon .
$$

Use the local crystal region around zero displacement. Pinned sites have $u_i=0$. The limiting constraints are $1+e\cdot(u_j-u_i)\ge0$. Noncontact neighbors have a strict distance margin for each bounded displacement region. Let $V(S,\epsilon)$ be the scaled volume for free sites $S$, after removing the dimensional factors specified in the problem. Set $F(S,\epsilon)=-\log V(S,\epsilon)$ and $F(\varnothing,\epsilon)=0$. Then the three coefficients of $F$ through degree two enter with the signs $C,D,E$ in the question.

For a finite free set use the unique weights $w$ defined by

$$
F(S,\epsilon)=\sum_{T\subseteq S}w(T,\epsilon).
$$

At fixed size this identity is applied to the coefficients at $\epsilon=0$. Separate nearest-neighbor components factorize, so disconnected weights vanish. This gives the pair subtraction of Eq. (A2) and fixes the higher-order convention.

## 1. Arbitrary pinned sets at close packing

Here and throughout this section $\epsilon=0$. Take the periodic FCC lattice of $N=L^3$ sites in primitive coordinates, $L\ge5$. Put $b_0=0$ and

$$
b_1=(0,1,1)/\sqrt2,\quad b_2=(1,0,1)/\sqrt2,\quad b_3=(1,1,0)/\sqrt2.
$$

The six positive directions may be taken as $b_i-b_j$ for $i>j$. Fix only $u_o=0$ to remove global translation. Write $V_L$ for the resulting volume and $V_L(P)$ for the volume after additionally setting $u_r=0$ on $P$, where $|P|=m$. Both use Lebesgue measure in the remaining site coordinates. There is a universal $K$ such that

$$
|\log V_L(P)-\log V_L|\le K m\log(eN/m),\qquad 1\le m<N. \tag{1}
$$

### Uniform strain bound

Write $\Delta_e u(r)=u_{r+e}-u_r$ and $h_e(r)=e\cdot\Delta_e u(r)$. We first prove

$$
\sum_r\sum_{i=1}^3|\Delta_{b_i}u(r)|^2
\le 216\sum_{r,e} |h_e(r)|^2, \tag{2}
$$

where the left sum is over all $r$ and $i=1,2,3$. For one Fourier mode the four translation phases are $1,\zeta_1,\zeta_2,\zeta_3$. Let $d$ be their diameter in the complex plane. If $d>0$, the edges with phase distance at least $d/2$ connect these four labels. Each label is this far from at least one endpoint of a diameter. Choose a spanning tree of such edges. Its three real-space directions have determinant of magnitude $1/\sqrt2$ because the reduced incidence matrix of a tree has determinant $\pm1$. Their frame matrix has trace 3 and determinant $1/2$, so its smallest eigenvalue is at least $1/18$. The right sum before the factor 216 is at least $d^2/72$ times squared mode amplitude, while the left is at most $3d^2$ times that amplitude. This proves (2), including the zero mode.

The body is convex, bounded and full-dimensional in the gauge. Indeed all slacks $1+h_e(r)$ are nonnegative with total $6N$, and (2) gives injectivity after removal of the constant mode. A product of balls of radius $1/2$ is feasible. To bound the volume above choose $k=3(N-1)$ independent strain rows. Their determinant in gauge coordinates has magnitude at least $2^{-k/2}$ by integer scaling. The corresponding slacks lie in a simplex of volume $(6N)^k/k!$. Thus $|\log V_L|=O(N)$.

Take the uniform law in the body. Translation of the sites followed by subtraction of the displacement at the new origin preserves the law. This linear map has an integer inverse and determinant of magnitude one. It follows that the mean displacement is additive on the finite torus and hence zero. In particular each slack $Y$ has mean one. Its survival probability is log concave by Brunn–Minkowski applied to the body cut by $Y\ge t$. Markov's bound at 2 and log concavity give $\Pr(Y\ge 2j)\le 2^{-j}$ for integers $j\ge0$, whence $\mathbb E Y^2\le24$ by summation over these intervals. By (2) and stationarity,

$$
\mathbb E|\Delta_{b_i}u(r)|^2\le 216\cdot 6\cdot24 .
$$

### Cost of setting sites to zero

Let $g$ be the joint density on the $m$ specified sites in the unpinned law. Its value at zero is $V_L(P)/V_L$. Section volumes are log concave by Brunn–Minkowski. Since the mean is zero,

$$
\log g(0)\ge\int g\log g=-\mathcal H(g),
$$

where $\mathcal H$ denotes differential entropy. To bound the entropy, order the sites by first visit on a traversal of a spanning tree of primitive steps from $o$, of total length at most $2N$. Replace the ordered displacements on $P$ by differences from the preceding specified site, starting with $u_o$. This change has determinant one. For path lengths $s_1,\ldots,s_m$ between the corresponding visits, each difference has second moment at most $216\cdot6\cdot24\,s_j^2$ by Cauchy–Schwarz. Subadditivity and the Gaussian maximum entropy bound imply

$$
\mathcal H(g)\le \sum_{j=1}^m 3\log(K_1s_j)\le3m\log(2K_1N/m).
$$

In the other direction, scale all free coordinates of a pinned configuration by $1-a$ and put the $m$ released sites independently in balls of radius $a/2$. The scaled slacks before release are at least $a$, which suffices for every bond. Thus

$$
V_L\ge V_L(P)(1-a)^{3(N-1-m)} |B_{a/2}|^m.
$$

Putting $a=m/(2N)$ proves (1).

### Existence and what the interpolation actually controls

Set $f_L=N^{-1}\log V_L$. Pin the three primitive coordinate planes through the origin. Their union has $O(L^2)$ sites. The remaining interior of side $L-1$ has log volume $L^3 f_L+O(L^2\log L)$ by (1). In a larger torus of side $R$, put $\lfloor R/L\rfloor^3$ such independent interiors in cells of side $L$ with a pinned layer between them and the remainder pinned. The nearest-neighbor steps change any primitive coordinate by at most one, so each interior sees exactly the same constraints. Applying (1) to the large torus, first sending $R$ to infinity with $L$ fixed, gives

$$
\liminf_{R\to\infty} f_R\ge f_L-O((\log L)/L).
$$

Taking a limsup in $L$ proves existence of $f=\lim f_L$. The linearized, translation-fixed entropy constant in this order of limits is $C_{\rm lin}=-f$.

Now free every site except $o$ independently with probability $p$. Write $G_L(p)=N^{-1}\mathbb E F(S,0)$. By (1) and concavity,

$$
|G_L(p)+f_L|\le K(1-p)\log(e/(1-p)).
\tag{3}
$$

At finite volume $G_L(p)=\sum_n a_{n,L}p^n$ with $a_{n,L}$ the summed $n$-site recursive weight per site excluding sets containing the gauge site. Each fixed-order coefficient tends to the infinite-lattice coefficient $a_n$ by locality. For sufficiently small $p$, the limits and sum can be interchanged. In fact every $k$-site pinned subset has $|\log V|=O(k)$ uniformly. For the upper bound choose $3k$ independent strain rows as above and use only slacks on bonds meeting the subset, whose sum equals their count and is at most $12k$. For the lower bound use the product of balls. Inclusion-exclusion gives $|w(T,0)|\le K_2 n2^n$, and at most $12^{2(n-1)}$ connected sets of size $n$ through a fixed site are needed by a tree walk. For example $|p|<1/288$ suffices.

Equation (3) controls even a joint approach $p\uparrow1$, $L\to\infty$. It does **not** justify evaluating the limiting Taylor series there. A sufficient remaining step for Abel convergence is to identify $\lim_L G_L(p)$ with the convergent series $\sum a_n p^n$ for every $0<p<1$. If that step holds and the ordinary series converges, its value must equal $C_{\rm lin}$. High orders could still prevent the identification or ordinary convergence.

### What changes for actual spherical contacts

There is a direct interpretation of $f$ for a restricted crystal branch. In the same periodic gauge impose the exact hard-sphere inequalities and the displacement window $|u_r|\le B(\epsilon)$ at each site, with $B\to\infty$ but $\alpha=\epsilon B\to0$. In physical units this window shrinks relative to the lattice spacing while spanning arbitrarily many gap lengths. Denote its scaled volume by $U_{L,\epsilon}$. Then

$$
\lim_{\substack{L\to\infty\\\epsilon\downarrow0}} N^{-1}\log U_{L,\epsilon}=f.
\tag{3a}
$$

The conclusion also holds if only the component containing the reference configuration is retained. No fixed-size physical window or defect-rich ensemble is asserted.

For the lower bound tile with fixed-size interiors of side $M-1$ as above, initially leaving the seams and leftover sites pinned. Scale by $1-1/M$ and release those pins except $o$ in balls of radius $1/(2M)$. The resulting linearized volume per site on a log scale is at least $f_M-O((\log M)/M)$ in the large-box limit. For fixed $M$ its displacements are uniformly bounded by compactness of the pinned cell. Now scale all coordinates by $1-\epsilon/2$. Every resulting linear slack is at least $\epsilon/2$, which suffices for the exact constraint

$$
1+h_e(r)+\epsilon(|\Delta_e u(r)|^2-1)/2\ge0.
$$

These configurations fit the window eventually, and contraction toward zero preserves this sufficient linear test. Noncontacts cannot overlap since their original distance is at least $\sqrt2$ and $2\alpha\to0$. The final scaling costs $o(1)$ per site. Send $M$ to infinity.

For the upper bound put $t_e(r)=\epsilon|\Delta_e u(r)|^2/2$ and $T=\sum_{r,e}t_e(r)$. The proof of (2) with all six directions on the left gives the factor 432. Since $|h|\le2B$, $\sum h=0$ and the negative part $h_-\le1+t$,

$$
T\le216\epsilon\sum h^2\le432\alpha\sum|h|
\le864\alpha(6N+T).
$$

Thus $T=O(\alpha N)$. Round each $t$ down in units $a=\sqrt\alpha$ to $a k$ with $k$ a nonnegative integer. All resulting profiles have $\sum k=O(aN)$, so stars and bars gives at most $\exp[O(Na\log(e/a))]$ profiles. Each is covered by the linear body with allowed compressions $-h\le c=1+a+a k$ on its respective bonds.

For any positive profile $c$ this body's volume is at most $\bar c^{3(N-1)}V_L$, where $\bar c$ is the mean over bonds. Indeed translations and symmetries of the regular tetrahedron $b_0,b_1,b_2,b_3$ act transitively on the unoriented bonds. The latter act by $b_i\mapsto b_{\pi(i)}-b_{\pi(0)}$, orthogonal integer-basis changes on the primitive torus. Returning to the gauge preserves volume. The Minkowski average of the symmetry images lies inside the body for constant compression $\bar c$, and Brunn–Minkowski bounds its volume below by that of the original body. Here $\bar c=1+O(a)$. Summing the volume bounds over profiles gives an excess in log volume per site of at most $O(a\log(e/a))$, proving the limit.

## 2. Exact straight-segment generating function through second order

In the rest of the note $n$ free sites lie consecutively along one contact axis, with every other site fixed. There are six unoriented axes. Introduce orthogonal coordinates along $(1,1,0)/\sqrt2$, $(1,-1,0)/\sqrt2$ and $(0,0,1)$, writing the physical scaled displacement as $(X,Y,Z/\sqrt2)$ in that frame. Use transformed volume $Z_n=(\sqrt2)^n V_n$ and $Z_0=1$. The extra per-site factor cancels from every recursive weight of order $n\ge2$.

The ten pinned side contacts at each site give exactly

$$
|Y|\le1+\epsilon Q/2,\quad |X|+|Y|+|Z|\le2+\epsilon Q,\quad
Q=X^2+Y^2+Z^2/2-1. \tag{4}
$$

Use the bounded local component, equivalently restrict to $|X|+|Y|+|Z|\le 5/2$ for sufficiently small $\epsilon$. Its boundary at $5/2$ is infeasible. The physical allowed region inside is connected to the origin by radial contraction for small $\epsilon$ because each contact is affine plus a uniformly small quadratic on the box and has positive slack at the origin.

Let $v=(Y,Z/\sqrt2)$. An axial edge from one site to the next is **violated** when

$$
X_i-X_{i+1}> \frac{1-\sqrt{(1-\epsilon)^2-\epsilon^2 T}}{\epsilon}
=1+\epsilon T/2+\epsilon^2 T/2+O(\epsilon^3),\quad
T=|v_i-v_{i+1}|^2 .
\tag{5}
$$

Include fixed endpoints with all coordinates zero. Each violation requires a drop greater than one. Expand the product of allowed axial indicators by inclusion-exclusion over violations. The chosen violations form disjoint runs. Each unpinned block of $k$ sites with all $k-1$ inner edges violated has weight $b_k$ equal to its side-cage integral times $(-1)^{k-1}$. A run attached to one pin and containing $k$ mobile sites has sign $(-1)^k$, and the two pin orientations are equivalent. A run touching both pins is impossible.

Equation (4) gives $|X|\le 2+O(\epsilon)$ and transverse area $O(\epsilon^2)$ within $O(\epsilon)$ of either extreme. A block of five free sites with four violations would require all five $X$ positions in intervals of size $O(\epsilon)$ around $2,1,0,-1,-2$. It contributes nothing through degree two. Longer blocks are impossible. A run from a pin through two free sites would force the last $X$ beyond an extreme of the limiting cage, with volume $O(\epsilon^3)$ or smaller. Only the one-site attached run, denoted $\ell$, survives to this order.

Consequently, as a coefficient identity modulo $\epsilon^3$ with $z$ counting mobile sites,

$$
\sum_{n\ge0} Z_n z^n =
\frac{(1+\ell z)^2}{Q_*(z,\epsilon)},\qquad
Q_*(z,\epsilon)=1-\sum_{k=1}^4 b_k z^k .
\tag{6}
$$

The numerator selects the two possible attached blocks. The reciprocal denominator sums all ordered lists of unattached blocks, including isolated sites. This finite reduction is specific to a straight segment and the one-sided nature of a violation.

| term | constant | $\epsilon$ | $\epsilon^2$ |
|---|---:|---:|---:|
| $\ell$ | $-2/3$ | $-23/12$ | $-739/120$ |
| $b_1$ | $28/3$ | $41/6$ | $1021/60$ |
| $b_2$ | $-578/45$ | $-1199/45$ | $-359557/3360$ |
| $b_3$ | $124/63$ | $47689/3780$ | $8111753/103950$ |
| $b_4$ | $-157/28350$ | $-26819/187110$ | $-8164951/3891888$ |

### Convergence and sum

Every connected subset of a segment is an interval. Subtracting all smaller intervals therefore gives the single-segment weight

$$
w_n=-\log Z_n+2\log Z_{n-1}-\log Z_{n-2}\quad(n\ge2).
$$

At zero density correction the denominator in (6) has four distinct positive roots. Substitution gives opposite signs at the endpoints of each of

$$
(1/8,13/100),\quad (2/3,1),\quad (2,10),\quad(100,500).
$$

They exhaust the quartic. The smallest two are near 0.129904032 and 0.684602304, with ratio less than 0.19 by rational bisection. The numerator does not vanish at the first root. Regard the table as actual degree-two polynomials for this argument. Their rational generating function gives exactly the desired Taylor coefficients for each $n$. Its four simple poles continue analytically near zero. By partial fractions $Z_n$ in this polynomial model is a sum of amplitudes times inverse $n$th powers of the four roots. Factoring out the leading term leaves a relative error with coefficients of orders $j=0,1,2$ bounded by $O(n^j\,0.19^n)$. The same holds in its logarithm. The leading affine function of $n$ in the logarithm cancels in $w_n$. This proves absolute convergence for the three segment series.

Writing $r(\epsilon)$ for the first root, telescoping gives

$$
6\sum_{n\ge2} w_n=6\log\!\big[r(\epsilon) Z_1(\epsilon)\big]\pmod{\epsilon^3}.
$$

The multiplicity is six per site for every $n\ge2$ by counting placements in a fixed direction on each axis. The singleton is excluded. Selected sums of the **remaining straight weights** after cutoff $n$ are

| $n$ | $C$ | $D$ | $E$ |
|---:|---:|---:|---:|
|2|0.06615227|−0.13379881|−0.14856571|
|4|0.00247640|−0.00178081|0.00913218|
|8|$3.2115\,10^{-6}$|$3.1281\,10^{-6}$|$4.3103\,10^{-5}$|
|12|$4.1633\,10^{-9}$|$1.1060\,10^{-8}$|$1.0776\,10^{-7}$|

## 3. Reproducing the block integrals

[check.py](check.py) uses Python 3.14 standard-library rational arithmetic for the table and root brackets, then decimal logarithms for the printed sums. See [check_output.txt](check_output.txt). Here are details of the integration and conventions.

**Side sections.** At $s=|X|$, set $t=2-s$, $b=\min(1,t)$ and $h=t-1$. Work on $0<s<2$, split at 1. In the positive transverse quadrant define

$$
J_{ij}=\int_0^b y^i(t-y)^j\,dy,\qquad
B_{ij}=(s^2-1)J_{ij}+J_{i+2,j}+\tfrac12 J_{i,j+2}.
$$

For $Y^{2p}(Z^2/2)^q$ write $i=2p,j=2q$. The baseline and first coefficients of the integrated moment, divided by $4/2^q$, are

$$
\frac{J_{i,j+1}}{j+1},\qquad
B_{ij}+\frac{\mathbf1_{h>0}}2
\left(\frac{s^2 h^{j+1}}{j+1}+\frac{h^{j+3}}{2(j+3)}\right).
$$

These follow by integrating up to $Z=t-Y$ and displacing the two upper faces in (4). The needed second coefficient is only for the area. Divided by four it is

$$
B_{01}+
\begin{cases}
(s^2 h+h^3/6)/2+3(s^2+h^2/2)^2/8,& h>0,\\
(s^2-1+t^2)^2/2,& h<0 .
\end{cases}
$$

Indeed the upper $Z$ face gives the integral of $QZ$ there. For $h>0$ the $Y=1$ face gives the integral of $Q/2$ from 0 to $h$, with corner correction $-Q(1,h)^2/8$ from differentiating the other cutoff and $+Q(1,h)^2/2$ from both displaced faces. Here $Q(1,h)$ means $Q$ at $Y=1,Z=h$. For $h<0$ the moving intercept on $Z=0$ contributes $Q(t,0)^2/2$. Near $s=1$ the changing corner affects area by $O(\epsilon^2)$ over an interval of length $O(\epsilon)$, and the tips near $s=2$ likewise have integrated order at least three. The program reconstructs each piece by exact interpolation using the degree bound $2+2p+2q+j'$ at Taylor order $j'$, directly from these formulas.

**Axial insertions.** With $g=X_i-X_{i+1}-1$, (5) gives the violation indicator through degree two as

$$
H(g)-(\epsilon+\epsilon^2)\frac T2\,\delta(g)
+\epsilon^2\frac{T^2}{8}\delta'(g).
$$

Include two first insertions on different edges with coefficient $T_i T_j/4$ and all products with side corrections at matching total order. By reflection symmetry the dot term in $T$ drops out, even for two distinct bonds since an outer site would be odd. In $T^2$ one must add $4(Y_i^2Y_j^2+Z_i^2Z_j^2/4)$ to the contribution from $(|v_i|^2+|v_j|^2)^2$. Thus every term reduces to products of the single-site moments above. Acting on a suffix density $f(y)$ the three edge operations are respectively

$$
\int_{-\infty}^{x-1}f(y)\,dy,\quad f(x-1),\quad f'(x-1).
$$

Multiply by the next moment and continue toward the left. A final pin evaluates at $x=0$. The derivative operation occurs only on baseline continuous profiles. At the pinned evaluation point the relevant first derivatives agree from both sides.

The indicator expansions can be justified by thin strips at each original face. On a bounded box a changed indicator is supported on a strip of thickness $O(\epsilon)$. Any three original contact planes meeting at a point have independent normals. For pinned contacts on one site this follows since three distinct unit normals in a common affine plane of support cannot be collinear. Pinned contacts at different sites have disjoint supports. The axial difference rows form a forest. A dependence involving one axial row and two pinned rows would require two opposing axial end constraints whose equalities are inconsistent with a unit drop. Two axial rows and one pinned row are independent by the exposed endpoints of the path. Thus triple strips are empty or have volume $O(\epsilon^3)$. For a single strip integrate along its normal, differentiating the integrand and the other cutoffs once. For a pair use their independent normal coordinates to first order each. These operations give the displayed delta rules, including the corner terms. They concern fixed finite blocks, so no uniform Taylor remainder in system size is being assumed.

### Independent one- and two-particle check

For a second derivation flatten every pinned face at once. Write the physical displacement as $h u$ with $q=|u|^2$ and choose the branch of $h=1+\epsilon(h^2 q-1)/2$ near one. Then the pinned constraints on $u$ are exactly those at zero. Expanding the Jacobian $h^2(h+2q\,\partial_q h)$ gives

$$
h=1+\epsilon(q-1)/2+\epsilon^2 q(q-1)/2+O(\epsilon^3),\quad
J=1+\epsilon(5q-3)/2+\epsilon^2(21q^2-20q+3)/4+O(\epsilon^3).
$$

For two sites the internal violation is the positive sign of

$$
h_iX_i-h_jX_j-1-\epsilon(|h_i u_i-h_j u_j|^2-1)/2 .
$$

The independent code path expands this expression and both Jacobians over the fixed baseline sections. It reproduces $\ell,b_1,b_2$ exactly, without the moving side-section corrections. After undoing the measure factor the physical scaled volumes are

$$
V_1=4\sqrt2+\frac{3\sqrt2}{2}\epsilon+\frac{47\sqrt2}{20}\epsilon^2+O(\epsilon^3),\qquad
V_2=\frac{467}{15}+\frac{1318}{45}\epsilon+\frac{1062167}{20160}\epsilon^2+O(\epsilon^3).
$$

The constant and linear entries agree with the $D_3$ row of [Table II of the accepted manuscript](https://link.aps.org/accepted/10.1103/PhysRevE.104.064612). The entries there labeled $I_1^{(2)}, I_2^{(2)}$ are $47\sqrt2/10$ and $29493/224$. They differ from my Taylor coefficients. A factor of two for second derivatives reconciles the first entry alone. My $E$ uses $-[\epsilon^2]\log V$ as in the question. The discrepancy needs independent review. I have not identified the origin of the published pair value.

The difference also survives a common reparametrization $\epsilon=t+\beta t^2+O(t^3)$. If $a,b$ are the linear and quadratic coefficients of a volume, the new quadratic coefficient is $b+\beta a$. Reading both tabulated entries as second derivatives requires $\beta=0$ from the singleton and $\beta=132509/295232$ from the pair. Reading both entries as quadratic coefficients instead requires $47/30$ and $1592203/590464$, respectively. In particular, a common change of this form and a factorial convention do not suffice.

There is a further check on how the table is used. For $V=c+a\epsilon+b\epsilon^2+\cdots$ the single-cell and **direct** pair conventions of (A2), (A4) and (21) give $\kappa_1=(2b/c-a/c-(a/c)^2)/3$. Using the two entries of Table II as $b$ reproduces the $D_3$ entries of Table I to the printed precision, $587/960=0.61146\ldots$ and $1458018281/659501136=2.21079\ldots$. With the Taylor coefficients above the same calculation gives $211/960=0.21979\ldots$ and $685360159/1319002272=0.51960\ldots$. The second column in this comparison uses a direct pair approximation, distinct from summing recursive pair weights.

One way to check conventions against [Appendix A, Eqs. (A7)–(A9)](https://arxiv.org/pdf/2109.03063) is to put $u=w\cdot z$ and $p=(|z|^2-u^2)/2$ for a unit bond $w$ and relative displacement $z$. Direct expansion gives

$$
 \frac{|w+\epsilon z|-(1-\epsilon)}{\epsilon}
 =1+u+\epsilon p-\epsilon^2 up+O(\epsilon^3).
$$

Thus the coefficient in the argument of the step at order two is $-up$ in this convention, whereas the printed definition of $p^{(2)}$ following (A7) has $+up$. A term $2p^{(2)}\delta+p^2\delta'$ is structured as a second derivative, which must be divided by two for a Taylor coefficient. Also for an ordinary derivative of the delta with respect to its argument, differentiating (A8) with respect to $a$ gives $\int f(x)\delta'(a+bx)\,dx=-f'(-a/b)/(b|b|)$ for $b\ne0$. The factor $1/b$ beyond the absolute Jacobian is needed if the integration variable has not already been normalized. These are checks of the printed formulas. They do not establish how the numerical table was computed.

The pinning estimate, the straight-segment pole separation and the constant and linear calculations are independent of this quadratic comparison. The segment result cannot determine convergence of the full pressure coefficients because the count and the geometry of all other clusters enter at every higher order.
