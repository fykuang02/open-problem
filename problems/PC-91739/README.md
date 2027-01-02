# A uniform two-sphere lower bound for band-limited radiative heat transfer

This addresses the constructive side of [Yixiong Chen's PC-91739](https://github.com/OpenRSI-Foundation/physics-commons/issues/19380). I prove that two **identical solid spheres**, each with a single scalar Drude term, attain at least

$$
 c\,\frac{s^{-1}+x+x^2}{(1+s)^2}
 \quad\text{in }K_{[1,2]}/K_0
 \qquad (s,x>0).
$$

The constant is absolute. This leaves the uniform upper bound over arbitrary bodies open. In particular the argument cannot exclude designs with still larger order. No proximity approximation, dipole truncation, or additivity of one-pass transfer is assumed.

I use the full-retardation volume trace formula in [Molesky et al., Eq. (2)](https://arxiv.org/pdf/1907.03000), with the convention that the vacuum Green operator maps polarization to electric field. The material-dependent bounds and geometries in [Venkataram et al.](https://arxiv.org/pdf/1903.07968) provide context. My argument tests an identity for the inverse of the coupled two-body operator. This permits localized gap probes even for optically large spheres, and near-resonant probes with a nonconstant correction when the spheres are small and far apart.

## 1. Exact reduction and a comparison inequality

Rescale lengths by $R$ so the balls have radius one, distance between centers $D=2+s$ and gap $s$. Write $y=\hbar\omega/(k_BT)$ and $k=xy$. On the two vector $L^2$ spaces let $G_{ij}$ be the restricted blocks of the outgoing vacuum operator with kernel (as a distribution)
$$
 G_k(r)=(k^2I+\nabla\nabla^T)\frac{e^{ik|r|}}{4\pi|r|}.
$$
The change of variables absorbs the volume factor. Take identical homogeneous scalar response in both balls,
$$
 a(k)=\chi^{-1}=(-k^2-i\Gamma k)/F,\qquad \eta=-\Im a>0,
$$
where $F,\Gamma>0$ are in units $(c_{\rm light}/R)^2,c_{\rm light}/R$, respectively. These are admitted by the question with pole frequency zero. Define
$$
 B=aI-G,\quad R_b=B^{-1},\quad A_i=aI-G_{ii},\quad C=G_{12}.
$$
The full restricted $G$ has positive semidefinite imaginary part: the imaginary part of the scalar kernel is the spherical plane-wave average times $k/(4\pi)$, and differentiation inserts $k^2(I-\hat n\hat n^T)$. Thus $B$ and $B^*$ are bounded below in norm by $\eta$, implying invertibility (closed and dense range). The same holds for the diagonal blocks. Boundedness of the Green operators is justified below. By transpose reciprocity $G_{21}=C^T$ and $(R_b)_{21}=((R_b)_{12})^T$. Write $R_{ij}$ for the latter inverse blocks. Off-diagonal blocks are Hilbert–Schmidt by the positive gap and the identity $R_{12}=A_1^{-1} C R_{22}$.

The volume formula gives
$$
 K_{[1,2]}/K_0=\frac{2}{\pi}\int_1^2
 \frac{y^2 e^y}{(e^y-1)^2}\eta^2\|R_{12}\|_{\rm HS}^2\,dy . \tag{1}
$$
Indeed in Eq. (2) cited above each loss factor is $\eta I$ and the multiple-reflection product between them is the off-diagonal inverse block, by Schur complementation. Differentiation acts on the source occupation at fixed design. The thermal weight on this band is bounded above and below by positive constants.

From $BR_b=R_b B=I$ one gets
$$
 A_1 R_{12} A_2=C R_{22}A_2=C+C R_{21} C.
$$
Consequently for arbitrary bounded test maps $U_i$ into the respective balls,
$$
 \|U_1^* C U_2\|_{\rm HS}
 \le \left(\|A_1^* U_1\|\|A_2 U_2\|
       +\|C^*U_1\|\|C U_2\|\right)\|R_{12}\|_{\rm HS}. \tag{2}
$$
Unmarked norms are operator norms. Crucially the term containing the reverse transfer costs only the **same** Hilbert–Schmidt norm. Small denominators from multiple scattering need no perturbative expansion.

## 2. Free operator estimates

Uniformly over both balls, their separation and $k>0$,
$$
 \|G_{ij}\|\lesssim 1+k,\qquad
 \|C\|_{\rm HS}^2\gtrsim D^{-6}+k^4 D^{-2}. \tag{3}
$$
Here and below implicit constants are absolute. For the second inequality, off the origin the transverse eigenvalue of the kernel is
$$
 \frac{e^{ikr}}{4\pi r^3}\big((kr)^2+ikr-1\big),\qquad r=|r|.
$$
Its squared polynomial factor is $1-z^2+z^4\ge(1+z^4)/2$ at $z=kr$. Integrate on both balls and use $r\le D+2\le2D$.

For the operator estimate let $P=\sqrt{-\Delta}$ on free space and $S(t)=\sin(tP)/P$ for $t\ge0$. Its kernel for $t>0$ is $\delta(|r|-t)/(4\pi |r|)$, as follows by Fourier transformation. Between the balls the scalar resolvent is the integral of $e^{ikt}S(t)$ over an interval $[l,h]$ of length at most 6 containing all possible distances, with strict margins except at zero: take $l=\max(0,D-3), h=D+3$ for cross terms and $[0,3]$ for self terms. The same representation holds when applying the Hessian before restriction, since distances remain inside the interval on a neighborhood of the supports. At zero this includes the distributional self term.

For $k^2 S(t)$ integrate by parts once against the exponential. The integral of the derivative $\cos(tP)$ costs at most $6k$, while the two restricted endpoints cost $O(k)$: the restricted norm of $S(t)$ is bounded uniformly by the Schur test, since a sphere of radius $t$ intersects a unit ball in area $O(\min(t^2,1))$. For the Hessian use the bounded multiplier $\xi_i\xi_j/|\xi|^2$ times $\partial_t\cos(tP)$ **before compression**. Integrating by parts gives operator norm at most $2+6k$. These identities follow first against smooth compactly supported tests and then by density. This proves (3).

We also use $G_0=\nabla\nabla^T(4\pi |r|)^{-1}$, of norm at most one by Fourier transformation, and
$$
 |G_k(r)-G_0(r)|\lesssim k^2/|r|.
 \tag{4}
$$
The delta terms cancel. For $k|r|\le1$ use Taylor expansion and the vanishing Hessian of a constant, and for $k|r|\ge1$ use the explicit differentiated kernel.

## 3. Broad designs, including very narrow gaps

A useful broadband design is
$$
 m=1+x,\quad F=x^2/m,\quad \Gamma=x.
$$
On the full band $\eta\asymp |a|\asymp 1+x$. Using identity test maps in (2) and (3) gives
$$
 K_{[1,2]}/K_0\gtrsim\frac{D^{-6}+x^4 D^{-2}}{(1+x)^2}. \tag{5}
$$

For $0<s\le s_0$ and $x^2s\le1$, use instead $F=x^2,\ \Gamma=x$, so $\eta\asymp |a|\asymp1$. Here $s_0$ is a sufficiently small absolute constant. I show
$$
 K_{[1,2]}/K_0\gtrsim s^{-1}. \tag{6}
$$
Choose the common axis to be the third coordinate with gap centered at the origin. In each ball place congruent cubes of side $s/20$ centered at heights $\pm 3s/2$ at matching transverse points of the square $[-\sqrt s/8,\sqrt s/8]^2$ on a grid of step $s/5$. For small $s$ these cubes lie inside the balls by the unit sphere equation, are disjoint within each ball and number $\asymp1/s$ per ball. Let $U_i$ be isometries sending the coordinate basis to their volume-normalized indicators times the axial unit vector.

For each matching pair the static axial kernel equals $(3\hat r_3^2-1)/(4\pi |r|^3)$ and is bounded below by a positive constant times $s^{-3}$. The error (4) is $O(k^2/s)$, smaller by a factor $O(s)$ in this regime. The real part of every corresponding diagonal matrix element is thus bounded below by an absolute positive constant after volume normalization. Hence $\|U_1^* C U_2\|_{\rm HS}^2\gtrsim s^{-1}$.

All four tested operator norms in (2) are bounded. Indeed the static part is a contraction, and the squared Hilbert–Schmidt norm of the error from sources on the union of cubes to an entire ball is at most $C_0 k^4 s^2$ by (4): the source volume is $O(s^2)$ and $|r|^{-2}$ is uniformly integrable on a translated unit ball. The same argument applies to adjoints. Since $k^2s\le4$, (2) and (1) prove (6). This step uses the cubes only as probes of the inverse identity. The actual material is homogeneous throughout the two balls.

## 4. Small thermal size and large separation

Assume $0<x\le x_0$ and $D\ge D_0$ for absolute $x_0$ small and $D_0$ large. Set
$$
 k_c=3x/2,\qquad \delta=D^{-3}+x^3,\qquad H=D^{-3}+x^2/D.
$$
Thus $H\lesssim\delta$, including the crossover $xD\asymp1$. We use
$$
 F=\frac{k_c^2}{1/3-4k_c^2/15},\qquad \Gamma=\frac{F\delta}{k_c}.
$$
The denominator is positive. On the interval $|y-3/2|\le\delta/4$ we have
$$
 \eta\asymp\delta,\qquad |a+1/3-4k^2/15|\lesssim\delta .
 \tag{7}
$$

**Self residual.** In coordinates $z$ centered at either ball choose a constant transverse unit vector $e$ orthogonal to the axis. For $k\le2x_0$, the self operator is
$$
 G_{ii}=G_{0,ii}+k^2 L+O(k^3),\qquad
 L(r)=\frac{I}{4\pi |r|}-\nabla\nabla^T\frac{|r|}{8\pi}
$$
in operator norm by Taylor expansion on $|r|\le2$ (the remainder kernel is bounded by $C k^3$). Inside the ball the convolution of $1/(4\pi |r|)$ with the indicator is $1/2-|z|^2/6$, by radial Poisson integration. That of $|r|/(8\pi)$ equals a constant plus $|z|^2/12-|z|^4/120$, by taking its Laplacian. In particular
$$
 G_{0,ii}e=-e/3,\qquad Le=\tfrac4{15}e+v(z),\quad
 v(z)=\tfrac1{15}\big((1-2|z|^2)e+z(z\cdot e)\big).
$$
This $v$ has zero divergence and vanishing normal component at the boundary. Its zero extension is therefore divergence-free, so $G_{0,ii}v=0$. Use the real probe $f_i=e-3k^2v$ as a one-column $U_i$. Direct substitution gives
$$
 \|A_i f_i\|+\|A_i^*f_i\|\lesssim \delta .
$$
Indeed the second-order nonconstant term cancels, the scalar mismatch is (7), and $k^3=O(\delta)$. Using a constant probe alone would leave an error of order $k^2$, too large at radiative linewidth.

**Cross residual and numerator.** At separations in $[D-2,D+2]$, the differentiated kernel is bounded by $C H$, and its first spatial derivative by $C(k+D^{-1})H$. The bounds follow by differentiating the outgoing radial formula, with the mixed term $k/D^2$ bounded by the other two terms. Thus the cross norms in (2) are $O(H)$ and
$$
 \langle f_1,C f_2\rangle =
 |B_1|^2 e^T G_k(D\hat e_3)e
 +O((k+D^{-1}+k^2)H),
$$
where $|B_1|$ denotes the unit ball volume. By the transverse polynomial in (3), the main term has modulus $\gtrsim H$. Choose $x_0$ sufficiently small and $D_0$ sufficiently large to retain half this lower bound. Now (2) gives $\|R_{12}\|_{\rm HS}\gtrsim H/\delta^2$. The interval length in $y$ is $\delta/2$, so (1) implies
$$
 K_{[1,2]}/K_0\gtrsim H^2/\delta
 =D^{-3}\frac{(1+(xD)^2)^2}{1+(xD)^3}
 \asymp D^{-3}+xD^{-2}. \tag{8}
$$
This design broadens the resonance on the scale of the larger of the quasistatic coupling and radiative loss. The calculation used the full inverse on both balls at every frequency.

## 5. Covering the parameters

Since $1+s\asymp D$, (8) gives the target for $x\le x_0,D\ge D_0$. When $s\le s_0$ and $x^2s\le1$, (6) dominates all terms in the target. Otherwise, for $x\ge x_0$, (5) controls $x^2/D^2$, and this suffices since either $s\ge s_0$ or $1/s<x^2$. The remaining regime $x<x_0,\ s\ge s_0,\ D<D_0$ has bounded target and a positive uniform lower bound in (5). This proves the claimed constructive inequality.

The explicit choices can be used without knowing transition constants: try the three designs wherever their pole strengths are positive and take the best band conductance. Only one pole per sphere is needed for each choice. The accompanying checks concern algebra and scaling, not a numerical solution of the scattering problem. No shape-independent upper estimate or optimal leading constant follows.

## Research record

[PC-91739](https://openrsi.foundation/openrsi-physics/commons/p/PC-091739/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script verifies the polynomial self correction, transverse lower estimate, resonance width, crossover factors and cap geometry on test ranges. It does not compute the full Maxwell conductance.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
