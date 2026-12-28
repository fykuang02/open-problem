# Logarithmic terms beyond the conformal energy on balanced SU(N) rings

Partial extension of [PC-90784](https://github.com/OpenRSI-Foundation/physics-commons/issues/5795) · Feng-Yuan Kuang (Huazhong University of Science and Technology)

For fixed $N\ge2$ put $L=mN$ and let $e_L$ be the ground energy per site of the sum of neighboring swaps on the periodic fundamental chain. Put $v=2\pi/N$, $r=\log L$ and $e_\infty=1-(2/N)[\psi(1)-\psi(1/N)]$. I obtain
$$
 \boxed{\displaystyle
 L^2(e_L-e_\infty)=
 -\frac{\pi v(N-1)}6
 -\frac{\pi^2(N^2-1)}{6N^3 r^3}
 \left(1-\frac{3}{N}\frac{\log r}{r}+O_N(r^{-1})\right).}
 \tag{1}
$$
In particular the deviation from the conformal term eventually has a strict sign. This does not evaluate the constant at order $r^{-4}$ or cover unbalanced lengths.

[Bai, #6458](https://github.com/OpenRSI-Foundation/physics-commons/issues/6458) proved the thermodynamic formula. [Damböck, #6861](https://github.com/OpenRSI-Foundation/physics-commons/issues/6861) identified finite Bethe roots and proved the first term on the right of (1) with an $o_N(1)$ remainder. I use that work as an external input, including its reliance on Bai for ground-state selection. In fact the correction below is proved for the energy expression at **any** ordered real solution of the centered equations. It needs neither uniqueness of that solution nor symmetry under reflection of its roots.

The mechanism is a pair of distant edges of the distribution of roots. A positive residue measure has nearly constant density on the scale of many roots. Its total mass fixes a first moment, while its one-sided leakage fixes another moment. Their logarithmic terms cancel in the signed area at an edge. The residual log-log term comes from the separation dependence of the kernel between edges.

### Comparison with the physics prediction

[Majumdar and Mukherjee](https://arxiv.org/pdf/cond-mat/0206359), Eqs. (21), (28), (29), give a marginal-coupling prediction in a thermal convention. In the usual comparison of the dimensionless effective central charge using $T\propto1/L$, the $r^{-3}$ coefficient inside that charge is $2/b^2=(N^2-1)/(2N^2)$ for their $b=2N/\sqrt{N^2-1}$. This agrees with (1) after multiplication by $-\pi v/6$. Directly cubing their Eq. (21) would instead give relative log-log coefficient $-3/2$, the same as (1) only for $N=2$. The comparison is formal. Equation (1) concerns the lattice ring and uses no temperature-size correspondence. For higher-order continuum analysis at rank one see [Itoi](https://arxiv.org/abs/cond-mat/9804075). Compare [Granet, Jacobsen and Saleur](https://arxiv.org/abs/1801.05676) for a distributional approach to root sums and [Nataf and Mila](https://arxiv.org/abs/1802.05482) for open-chain numerics.

## 1. Counting discrepancies and confinement

In the notation of Damböck's [root equations (B1)–(B2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90784/blob/c1a7914642a37fb9eaacfe9545800490e9824a1e/roots.md), level $l=1,\ldots,N-1$ has $M_l=m(N-l)$ ordered real roots $u_{lj}$. Level 0 has $L$ copies of zero, level $N$ is empty, and $a\sim l$ denotes adjacent levels. Set
$$
 Z_l(x)=\frac1\pi\left[\sum_{a\sim l,k}\arctan(2(x-u_{ak}))
                  -\sum_k\arctan(x-u_{lk})\right].
$$
At $u_{lj}$ the value is $j-(M_l+1)/2$. Write $C_l$ here for the **unscaled** count up to $x$ minus $M_l/2$, using the midpoint at a jump. Put
$$
 \rho_l(x)=\frac{\sin(\pi l/N)}{N[\cosh(vx)-\cos(\pi l/N)]},
 \quad C_l^*(x)=L\int_0^x\rho_l(y)\,dy,\quad
 h_l=Z_l-C_l,\quad d_l=C_l^*-C_l .
$$
Let $J$ be adjacency on the $N-1$ internal levels, $A=2I-J$ the Cartan matrix, $P$ convolution with $1/[2\pi(x^2+1/4)]$, and
$$
 M=(1+P^2)I-PJ,\qquad K=I-M^{-1}.
$$
Here $P^2$ is convolution twice. Use Damböck's [bounds (D3),(D5)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90784/blob/c1a7914642a37fb9eaacfe9545800490e9824a1e/densities.md) and [energy identity (F4)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90784/blob/c1a7914642a37fb9eaacfe9545800490e9824a1e/finite-size.md). In these conventions
$$
 \|h\|_\infty+\|d\|_\infty\le C,\quad h=M d,\quad Z'=L\rho+K'*h .
 \tag{2}
$$
With $g_l=\rho_l'/\rho_l$ the energy $e_L=1-L^{-1}\sum_j(u_{1j}^2+1/4)^{-1}$ satisfies
$$
 \begin{aligned}
 L^2(e_L-e_\infty)
 ={}&\pi\sum_l\int g_l'(x)h_l(x)^2\,dx\\
 &+\pi\sum_{l,k}\iint [g_l(x)-g_k(y)]
             K'_{lk}(x-y)h_l(x)h_k(y)\,dx\,dy .
 \end{aligned}
 \tag{3}
$$
The energy identification uses [the continuation theorem, (C2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90784/blob/c1a7914642a37fb9eaacfe9545800490e9824a1e/continuation.md). Constants below can depend on $N$. Use $\widehat f(w)=\int e^{-iwx}f(x)dx$. Then $\widehat P=p=e^{-|w|/2}$ and $\widehat M=p(2\cosh(w/2)I-J)$. In particular
$$
 K'(t)=-\frac{A^{-1}}{\pi t^3}+O(|t|^{-5})\qquad (|t|\to\infty).
 \tag{4}
$$
Indeed $\widehat K=I-A^{-1}-(|w|/2)A^{-1}+O(w^2)$ near zero. Integrate the inverse transform of $iw\widehat K$ by parts on the half-lines five times. The jump of the second derivative gives (4), the third derivative is continuous there, and the one-sided derivatives decay exponentially at infinity. Likewise $K$ and its first two derivatives are bounded and integrable.

### Locating the edges

Set $R=r/v$. All roots lie in $[-R-C,R+C]$. Here is a proof. On $x\ge R$, $d_l(x)$ is the remaining number of roots to the right minus $T_l(x)=L\int_x^\infty\rho_l$, with $T_l(x)\le C e^{-v(x-R)}$. Thus by (2) only a bounded number of roots can lie to the right of $R$. If the rightmost root reaches far enough past $R$, there is a gap of length $2D$ free of roots on **all levels**, lying to the right of $R+D$ with roots beyond it, for any preassigned large constant $D$. Take all roots beyond that gap as a group, with vector of counts $n$. Denote their remaining counts by $d^{\rm grp}(x)$, using midpoint conventions and extending by $n$ to the left.

At every group root, $(M d^{\rm grp})_l$ differs from $h_l=0$ by $O(e^{-vD}+D^{-1})$. To the right of the gap midpoint the input difference is just $T$ up to sign, and to the left it is bounded and separated by at least $D$ from the root, so the Cauchy tails suffice. Summing over the group gives
$$
 \sum_{l,j\ {\rm in\ group}}(M d^{\rm grp})_l(u_{lj})
 =\tfrac12 n^{\mathsf T}A n .
$$
In each pair sum this follows from evenness and unit integral of the kernels, including the identity with midpoint convention. Since $A$ is positive definite and the group size bounded, this is impossible for large fixed $D$. Reflection gives the left bound. Also each level has a root to the right of $R-C$ by (2) and the lower bound on $T_l(R-C)$ for large $C$. The same holds at the left edge.

### Bulk cancellation

On $0\le a\le b\le R$,
$$
 \left|\int_a^b h_l\right|+\left|\int_a^b(h_l^2-1/12)\right|
 \le C e^{-v(R-b)} .
 \tag{5}
$$
Indeed $h_l$ jumps from $1/2$ to $-1/2$ at its roots, so distributionally
$$
 (h_l^2)'=2h_l Z_l',\qquad (h_l^3-h_l/4)'=3(h_l^2-1/12) Z_l'.
$$
Substitute (2), divide by $L\rho_l$ and integrate by parts. The reciprocal and its first derivative are bounded by $C e^{-v(R-x)}$ on this interval and $K'*h$ is bounded. The negative half has the reflected estimate.

We also need that $\int_I d_l$ is bounded uniformly on **every** interval $I$. Outside $[-R,R]$, $d_l$ is bounded and has exponential tails in distance to that interval by confinement. Thus $h=M d$ gives the preliminary estimate $|h_l(\pm(R+t))|\le C/(1+t)$ for $t\ge0$, by the Cauchy tails. Inside $[-R,R]$ use $d=h-K*h$. The part of $h$ inside the interval has bounded primitive by (5), hence so does its convolution with $K$. The exterior contribution to the convolution integrated on the inside is bounded absolutely, since its absolute integral costs at most $C\int_0^\infty(1+t)^{-2}dt$ by $K(x)=O((1+|x|)^{-2})$. This proves the assertion.

## 2. A positive measure from Bethe residues

Use $Q_l(z)=\prod_j(z-u_{lj})$ on every level, including $Q_0=z^L$, $Q_N=1$. Put
$$
 F_l(z)=\frac{Q_{l-1}(z)Q_{l+1}(z)}
 {Q_l(z+i/2)Q_l(z-i/2)}
 =1-\int\frac{d\lambda_l(u)}{(z-u)^2+1/4},\qquad
 \lambda_l=\sum_j a_{lj}\delta_{u_{lj}},\quad a_{lj}>0 .
 \tag{6}
$$
This is the **balanced** version of the partial fraction argument (B3) in [Damböck's roots proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90784/blob/c1a7914642a37fb9eaacfe9545800490e9824a1e/roots.md). For completeness the argument of the residue at $u_{lj}+i/2$ equals
$$
 \pi M_l-\pi M_l/2-\pi Z_l(u_{lj})-\pi(M_l-j)=\pi/2
 \pmod{2\pi}
$$
using $\arg(y+ia)=\pi/2-\arctan(y/a)$ for $a>0$. Thus the residue is $ia_{lj}$, its conjugate is $-ia_{lj}$ and the polynomial part is one by balance. The coefficient of $1/z$ now gives $A(\sum_j u_{lj})_l=0$, so each first root sum is zero.

### Uniform interior control of the ratio

For $|x|\le R$ I claim
$$
 |F_l(x)|\le C\exp(-c L e^{-v|x|}).
 \tag{7}
$$
The same proof gives a uniform constant on all real $x$. First replace the root measures by $L\rho_l$ in $\log|F_l(x)|$ (keeping the point source). Per unit length this gives
$$
 f_l(x)=\log\frac{|1-e^{-v|x|+i(l-1)\pi/N}|}
                     {|1-e^{-v|x|+i(l+1)\pi/N}|}
 \le -c e^{-v|x|}.
 \tag{8}
$$
The inequality uses the difference of the squared moduli and $\sin(l\pi/N)\sin(\pi/N)>0$.

Here are details of the evaluation. Write $\rho_0=\delta_0,\rho_N=0$. By (D6),
$\widehat\rho_{l-1}+\widehat\rho_{l+1}=2\cosh(w/2)\widehat\rho_l$.
For $a\ge0$ the transform of $\log|x+ia|$ away from zero is $-\pi e^{-a|w|}/|w|$, for instance by differentiation in $a$ and by the principal-value transform of $1/x$ at $a=0$. Thus the continuous log ratio has transform
$$
 -\pi\frac{2\sinh(w/2)}{w}\widehat\rho_l(w)
$$
away from zero. This is also the transform of $-\pi\int_{-1/2}^{1/2}\rho_l(x+it)\,dt$, by shifting contours in the open strip, then taking the endpoint limit. The only boundary singularities possible are simple poles at $x=0,l=1$ and are locally integrable in the two variables. No polynomial ambiguity remains, since both expressions vanish at infinity by mass balance and exponential tails. For $x>0$, expand
$$
 \rho_l(x+it)=\frac2N\sum_{k\ge1}e^{-kv(x+it)}\sin(k l\pi/N).
$$
Termwise integration and the cosine series for a logarithm give (8). Reflection and continuity give the rest, with value $-\infty$ at the point-source zero for $l=1$.

To pass back to the roots, set $B=L e^{-v|x|}$ and $\delta=(1+B)^{-1}$. In each **internal numerator** log potential replace $\log|x-u|$ by $\log\max(|x-u|,\delta)$, an upper bound. Its cost in the continuum is $O(B\delta)$ since $L\rho_a(u)\le C B$ for $|x-u|\le1$. Leave the point source exact. For the truncated kernel, the difference of the discrete and continuum sums is an integral of its first derivative against $d_a$ by parts. On $|x-u|\le1$ this is $O(1+|\log\delta|)$ by (2). Outside, the bounded primitive of $d_a$ and a second integration by parts give $O(1)$, since the kernel derivative decays as inverse distance with integrable derivative there. The smooth denominator logs obey the same bound without truncation. Consequently
$$
 \log |F_l(x)|\le -c B+C(1+\log(1+B)),
$$
which proves (7) with adjusted constants, also at zeros by the inequality form.

### Counting residue mass and its tails

For this paragraph suppress $l$. Put $k(t)=1/(t^2+1/4)$ and $\Lambda=\lambda(\mathbb R)$. The real-line identity $1-F=k*\lambda$ and (7) give a uniform bound on the mass of every unit interval. On $[-R,R]$, $\int |F|\le C$ since the right side of (7) is integrable in distance from either edge. For any subinterval $I$ there,
$$
 \lambda(I)=|I|/(2\pi)+O(\log(2+|I|)).
 \tag{9}
$$
Indeed integration of $1-F$ on $I$ gives $|I|+O(1)$. Replacing the integrated kernel by $2\pi\mathbf 1_I$ loses at most $C\log(2+|I|)$ against $\lambda$. On the inside use the inverse-distance tail from each endpoint with a cutoff at distance one. On the outside at distance $s$ use $C\min((1+s)^{-1},|I|(1+s)^{-2})$ and sum on unit intervals.

Integrating (6) on the whole line now yields
$$
 \Lambda=\frac R\pi+\frac{\log R}{2\pi^2}+O(1).
 \tag{10}
$$
To see the second term, the integral of $1-F$ over $x>R$ is
$\int d\lambda(u)\int_{R-u}^\infty k(t)\,dt$. Contributions from $u\notin[-R,R]$ are bounded by confinement and the unit-interval bound. Inside, replace $\lambda$ by $du/(2\pi)$. The cost is $O(1)$ by partial summation from the right endpoint using (9), since $\int_0^\infty \log(2+s)k(s)\,ds<\infty$. With the uniform measure the result is $(\log R)/(2\pi)+O(1)$ by the Cauchy tail. The left edge contributes the same. Add the interior integral $2R+O(1)$ and divide by $2\pi$.

## 3. Moments of the signed counting error

The residue calculation fixes the logarithmic term of the first moment without an individual extreme-root expansion. Define $m_l^{(2)}=\sum_j u_{lj}^2$ on internal levels, and use $\Lambda=(\lambda_l(\mathbb R))_l$ as a vector. Expanding (6) at infinity to order $1/z^2$ gives
$$
 -\Lambda=\tfrac12 A m^{(2)}-(M_l/4)_l .
 \tag{11}
$$
Here we used the zero first sums to pass from the ratio to its logarithm. The continuum analogue of the right side is zero, by twice differentiating $(2\cosh(w/2)I-J)\widehat\rho=e_1$ at zero, with $e_1$ the first coordinate. Since the measure discrepancy is $-d'$,
$$
 \int_{\mathbb R}d(x)\,dx=0,\qquad A\int_{\mathbb R}x d(x)\,dx=-\Lambda .
 \tag{12}
$$

For $t$ larger than a fixed constant and $x=R+t$ we have
$$
 h_l(x)=-\frac1\pi\arg F_l(x+i/2).
 \tag{13}
$$
Indeed each neighboring root contributes $\arctan(1/(2(x-u)))$ to that argument, and each root of level $l$ contributes $-\arctan(1/(x-u))$ since $x$ exceeds all roots. The unwrapped expression agrees with $-\pi h_l(x)$ by balance. It also agrees with the small branch near zero, since (6) gives $F_l(x+i/2)=1+O(1/t)$ uniformly, and the argument tends to zero at positive infinity.

Write $s=x-u$. The imaginary part of the ratio in (13) is $\int d\lambda_l(u)/[s(s^2+1)]$. Its magnitude is $O(t^{-2})$ by the bound on unit masses. Therefore
$$
 h_l(R+t)=
 -\frac1{4\pi^2}\left(\frac1{t^2}-\frac1{(t+2R)^2}\right)
 +O\left(\frac{\log(2+t)}{t^3}\right).
 \tag{14}
$$
In detail, replacing the argument by the imaginary part costs $O(t^{-3})$. Replace the integrand by $s^{-3}$ at cost $O(t^{-4})$, and discard the bounded mass outside $[-R,R]$ at cost $O(t^{-3})$. Partial summation by (9) replaces the remaining measure by $du/(2\pi)$ at cost
$$
 O\left(\frac{\log(2+2R)}{(t+2R)^3}
           +\int_0^{2R}\frac{\log(2+w)}{(t+w)^4}\,dw\right)
 =O(t^{-3}\log(2+t)).
$$
The resulting elementary integral gives (14). For $t\ge R$ one also has $|h_l(R+t)|\le C R/t^3$ directly by (10),(13). The same calculation applies to the reflected error $-h_l(-x)$ by reflecting the roots in reverse order.

In particular $x h$ is integrable for fixed $L$, as is $x d$ by confinement. From $h=M d$, (12), and $\widehat M(0)=A$,
$$
 \int h=0,\qquad \int xh(x)\,dx=-\Lambda .
 \tag{15}
$$
The cusp in $\widehat M$ contributes no derivative term in this product since $\widehat d(0)=0$.

On $x\ge0$ put $h^+(x)=h(x)$ and $h^-(x)=-h(-x)$. Write $\mathbf1$ for the all-ones column. We now have
$$
 \begin{aligned}
 T^\pm&=\int_0^\infty (x-R)h^\pm(x)\,dx
     =-\frac{\log R}{4\pi^2}\mathbf1+O(1),\\
 Q^\pm&=\int_0^\infty h^\pm(x)\,dx
     =-\frac1{2\pi}\mathbf1+O(R^{-1}).
 \end{aligned}
 \tag{16}
$$
For the first identity use (5) and integration by parts on $[0,R]$, then (14) through $t=R$, then the direct tail bound. For the second, $Q^+=Q^-$ and $R(Q^++Q^-)+T^++T^-=-\Lambda$ by (15). The log terms in (10) therefore cancel in the areas.

## 4. Coupling the two edges

The first line in (3) equals $-\pi v(N-1)/6$ up to an exponentially small error in $R$. On $[-R/2,R/2]$ apply (5) by parts, using bounded integrable derivatives of $g_l$. Outside this interval $g_l'$ is exponentially small with integrable tails. In the double integral the part with at least one variable in the central interval is likewise exponentially small. Indeed integrate first in a central variable using (5) and one derivative of the smooth kernel. The supremum of this kernel and the integral of its absolute derivative in that variable are bounded uniformly in the other variable, by the bounds on $K',K''$ and $g,g'$. The absolute integral of the remaining $h$ is $O(R)$ by (2),(14). This argument also covers the case of two central variables.

Off the central interval $g_l(x)$ can be replaced by $-v\operatorname{sgn}x$ with exponentially small total error, so only opposite edges contribute. By oddness of the derivative kernel and symmetry in level space, their sum is
$$
 4\pi v \int_{R/2}^\infty\int_{R/2}^\infty
       h^+(x)^{\mathsf T} K'(x+y) h^-(y)\,dx\,dy .
 \tag{17}
$$

For clarity, define a signed integration functional $\mathcal H_l^\pm f=\int_{R/2}^\infty h_l^\pm(x)f(x)\,dx$. For smooth tests with $|f^{(j)}|\le B R^{-j}$ for $0\le j\le2$ on this half-line,
$$
 \mathcal H_l^\pm f= Q_l^\pm f(R)+T_l^\pm f'(R)+O(B/R).
 \tag{18}
$$
The missing central portions of both moments are exponentially small by (5). On $[R,2R]$ the absolute second centered moment is $O(R)$ by (14), sufficient for Taylor's theorem. Above $2R$ the absolute mass is $O(R^{-1})$ and the absolute first centered moment is bounded. On $[R/2,R]$ integrate the Taylor remainder by parts using the primitive from the left endpoint bounded by $C e^{-v(R-x)}$ from (5), and the derivative bound on the remainder $B|x-R|/R^2$. This proves (18) even though absolute values on the entire interior would lose a power of $R$. In particular each functional is bounded by $C B$ on these tests.

Apply (18) in the two variables to (17). The bounds also hold for derivatives of the first remainder in the other variable, by applying the same estimate to differentiated tests. Specifically $R^3K'(x+y)$ satisfies the test bounds with an absolute-in-$R$ constant, also after up to two derivatives in each variable scaled by $R$. This follows by the same one-sided Fourier integrations as (4), which give the differentiated asymptotics with the corresponding extra inverse powers. Thus the two remainders together cost $O(R^{-4})$ before the factor $4\pi v$. The mixed first derivative term costs $O(R^{-5}\log^2 R)$. Using (4) in the remaining terms gives
$$
 -\frac{4v}{(2R)^3}\left[
 (Q^+)^{\mathsf T} A^{-1} Q^-
 -\frac{3}{2R}\left((T^+)^{\mathsf T} A^{-1} Q^-+
             (Q^+)^{\mathsf T} A^{-1} T^-\right)
 +O(R^{-1})\right].
$$
By (16) this is
$$
 -\frac{v}{8\pi^2 R^3}\mathbf1^{\mathsf T}A^{-1}\mathbf1
 \left[1-\frac{3\log R}{2\pi R}+O(R^{-1})\right].
$$
The solution of $A y=\mathbf1$ is $y_l=l(N-l)/2$, so its sum is $N(N^2-1)/12$. Substituting $R=r/v$ now proves (1).

## Numerical diagnostics

Run `python -B -I -X utf8 check.py` with Python 3.14 and NumPy 2.4.3. [The script](check.py) solves nine small systems from continuum midpoint guesses. It tests the residue identities at real and complex points including the displaced line of (13), compares residue sums with the second root moments and checks the Cartan factor. [The output](check_output.txt) includes the remainder after subtracting the first two terms of (10), and the energy correction divided by the leading inverse-cube prediction. The sizes are far too small to resolve an asymptotic log-log coefficient. No fit enters the argument. See the [research record](log.md).
