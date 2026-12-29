# Strict axial decrease in square-lattice percolation through density 0.26

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-90507](https://openrsi.foundation/openrsi-physics/commons/p/PC-090507/). In independent bond percolation with $0<p\le13/50$ on $\mathbb Z^2$ let $\tau(n)=\Pr(0\leftrightarrow (0,n))$, allowing paths anywhere in the plane. Then
$$
                   \tau(n+1)<0.99\,\tau(n),\qquad n\ge1.
$$

[#4418](https://github.com/OpenRSI-Foundation/physics-commons/issues/4418) gives endpoint asymptotics and a high-density interval. I use the [two-interface construction of #12495](https://github.com/yuema137/physics-commons-tasks/blob/53775dd0280a4dcb000704bcaaba9275f4c74017/results/pc-090507-interface-bound/percolation-interface.md), which gives a factor 0.94 through $p=6/25$. The new comparison extends the density interval to $13/50$ with a weaker factor, by capping short displacements through endpoint isolation, allowing vertical detours, and constraining both ends of the middle walk. See also [Campos and de Lima](https://arxiv.org/abs/2601.00291) and [de Lima, Procacci and Sanchis](https://arxiv.org/abs/1504.06549). The full intermediate-density question remains open.

## 1. Two interfaces

Take $b=1$ for odd $n$ and $b=2$ otherwise. In the half-plane of depth $j\ge0$ let $A$ be the set of boundary abscissas connected inside to $(0,(n-b)/2)$. Write
$$
 f(x)=\Pr(x\in A),\quad f_h(x)=\Pr(x,x+h\in A),\quad
 S=\|f\|_2^2,\quad D=\sum_{h\ne0}\|f_h\|_2^2/S.
$$
The nonbacktracking path count with $3p<1$ ensures $0<S<\infty$. Place two independent facing copies at boundary separation $b$. Count boundary matches at equal abscissas joined by the straight intervening segment of $b$ open edges. This count $N$ satisfies $\mathbb EN=p^bS$ and $\mathbb EN(N-1)=p^{2b}SD$. A match suffices for connection. From Cauchy–Schwarz for $b=1$ and $1_{\{N\ge1\}}\ge N-N(N-1)/2$ for $b=2$,
$$
 \tau(n)\ge
 \begin{cases}
 pS/(1+pD)&b=1,\\
 p^2S(1-p^2D/2)&b=2.
 \end{cases} \tag{1}
$$

For distance $n+1$ place the copies $b+1$ apart. On a simple connecting path mark the first outward step from the lower half-plane and the last step into the upper one, both upward. The middle segment, at vertical displacement $b-1$, cannot start or finish downward because it cannot backtrack over either marked step. Let $G_j$ count full-plane nonbacktracking walks from the origin to any point of row $j\ge0$, weighted by $p^{\rm length}$, **excluding** a downward first or final step. Include the empty walk for $j=0$. For each possible simple middle segment the prefix and suffix lie in disjoint half-planes. Requiring them to avoid the specified segment and two marked edges makes them independent of the forced openings and can only reduce their probabilities. Thus summing over translations and middle segments and using $\sum_x f(x)f(x+h)\le S$ gives
$$
                       \tau(n+1)\le p^2 S G_{b-1}. \tag{2}
$$

## 2. Two complementary estimates on the boundary

Let $q=1-p$ and $\kappa=2(1-q^3)/(2-q^3)$. For $h\ne0$,
$$
 f_h(x)\le \tfrac12\kappa(f(x)+f(x+h)),\qquad
 \|f_h\|_2\le\kappa\sqrt S. \tag{3}
$$
Indeed when both points are reached, at least one is reached avoiding the other. Connection to $x$ avoiding $y=x+h$ is independent of the three edges incident to $y$. For that connection and both points reached one needs at least one of these three open, whereas closing all three ensures only $x$ is reached. If $y$ is the root, the event of avoiding it is empty. Hence this contribution is bounded by $(1-q^3)q^{-3}(f(x)-f_h(x))$. Add the reversed estimate and rearrange.

For longer displacements use
$$
 d=p+q(2p^3-p^6).
$$
Two successive sites in a vertical column are joined within their depth interval if the direct edge is open or one of the two three-edge detours around a unit square is open. These alternatives have total probability $d$. Harris's inequality for increasing events gives probability at least $d^j$ of joining $(z,j)$ to $(z,0)$ via successive such connections. Intersecting with connection from the root to $(z,j)$ and applying Harris again bounds the latter probability by $d^{-j}f(z)$.

Let $W(h)$ count half-plane nonbacktracking walks from $(0,0)$ to $(h,0)$ with one marked vertex, separately for every possible mark, including endpoints. Use weight $p^{\rm length}d^{-j}$ for a mark at depth $j$. Then
$$
 \|f_h\|_2\le W(h)\sqrt S . \tag{4}
$$
Take a tree joining root and the two points. The path between them has a branch vertex connected to the root avoiding all path edges. For a fixed simple path and mark the probability is at most the path weight times $f(z)$ by independence and the column estimate. Sum over translated marked paths in $\ell^2$, using the common norm of all translates, then enlarge simple paths to nonbacktracking walks. This also explains why the same edge may not start both outgoing arms.

Both (3) and (4) are bounded by their values at $p=13/50$. For (4), length is at least $2j$ and $d/p^2=p^{-1}+q(2p-p^4)$ is decreasing here by differentiation. Hence every individual weight is nondecreasing. The constrained counts $G_j$ are nondecreasing as well.

## 3. The generating functions

Use horizontal Fourier angle $t$ and put
$$
 a=1+3p^2-2p\cos t,\qquad R=\sqrt{a^2-4p^2},\qquad
 l=\frac{2p}{a+R},\qquad B=\frac{1-p^2}{a-p^2-pl}.
$$
The nonbacktracking sum $F_j$ from depth $j$ to the boundary in Fourier variables equals $Bl^j$. Indeed the contribution starting with the edge $v\to w$ to any fixed target sum $F$ is
$p(F(w)-pF(v))/(1-p^2)$ by solving the two equations excluding immediate reversal. This gives $a F_j=p(F_{j-1}+F_{j+1})$ for $j>0$ and $(a-p^2)F_0-pF_1=1-p^2$. Boundedness selects the smaller root. On the full plane the unrestricted row sum is $U_j=(1-p^2)l(0)^j/R(0)$ by the same recurrence with two neighbors at the origin.

For $j\ge0$ the count starting downward is $A_j=p(U_{j+1}-pU_j)/(1-p^2)$, equal also to the count ending downward by reversing step order. Repeating the first-edge recursion with final step required downward gives the count subject to both downward requirements as $p(A_{j+1}-pA_j)/(1-p^2)$. The recursion has no single-step correction since a single downward step cannot have height $j\ge0$ or $j+1$. Thus
$$
 G_j=U_j\left(\frac{1-p l(0)}{1-p^2}\right)^2.
$$

At each mark sum the products of the two outgoing arm transforms, with one reflected horizontally, then subtract the products with a common first edge. The neighbor factors relative to $F_j$ are $e^{\pm it},l$ and, for $j>0$ only, $l^{-1}$. The first-edge formula and geometric summation with ratio $l^2/d$ yield
$$
 \widehat W(t)=\frac{B^2}{1-l^2/d}
 \left(1-\frac{p^2}{(1-p^2)^2}
 \left[2(1+p^2-2p\cos t)+(l-p)^2+\frac{(1-pl)^2}{d}\right]\right). \tag{5}
$$
Absolute convergence follows already from the unrestricted arm product at $t=0$. For a tail estimate use horizontal weight $r^h$ with $r=7/5$ in place of $e^{ith}$. The single-arm sum is bounded since each subsequent step has total weight at most $p(2+r)<1$. Reflection of the other arm gives the same sum. Substituting $\cos t=(r+r^{-1})/2$ in $a,l,B$ gives $l^2<d$ and $B^2/(1-l^2/d)<31$ by the certificate below. Hence $\sum_{|h|\ge30}W(h)<62r^{-30}$ by symmetry.

## 4. Finite upper certificate

At $p=13/50$ take
$$
 P(t)=1.88+2.84\cos t+1.88\cos(2t),\qquad
 J=\tfrac1{32}\sum_{i=0}^{31}|\widehat W(2\pi i/32)-P(2\pi i/32)|^2 .
$$
The polynomial removes only frequencies $0,\pm1,\pm2$. By finite Parseval, $J$ is a sum of squares of sums of residual coefficients in each residue class modulo 32. In classes avoiding those five frequencies, all coefficients are nonnegative. Thus $J$ bounds the sum of individual squares there. In the other five classes use (3) at $\pm1,\pm2$, omit zero, and use the preceding tail bound for all remaining terms. It follows that
$$
 D\le4\kappa^2+J+(62r^{-30})^2<7/2.
$$
The subtraction constants simply reduce slack. This is an upper bound with aliasing.

Run `python -I -B check.py`. The [rational certificate](check.py) bounds cosines by successive half-angle square roots, with integer square roots enclosing positive radicals to within $10^{-12}$. It bounds the bracket in (5) using both endpoints for the squared differences, allowing zero when an interval straddles zero. The [output](check_output.txt) verifies $J<1.195$ and the bound above. Finally (1)–(2) bound the ratio by $pG_0(1+7p/2)<0.932$ for odd $n$ and $G_1/(1-7p^2/4)<0.984$ for even $n$. All constants use the endpoint $13/50$.
