# Global hard-sphere dynamics from small affine slices of every dimension

For $d=2,3$ put
$$
 w(v)=e^{|v|^2}(1+|v|^2),\quad
 S_k(h)=\sup_{v,P}w(v)\left(\int_P |h(x,v)|^k\,d\mathcal H^k(x)\right)^{1/k},
 \quad S=\max_{1\le k\le d}S_k ,
$$
where $P$ ranges over **all affine** $k$-planes in position space. For time-dependent profiles apply $S$ to the pointwise supremum in time of the absolute value. Use the full impact sphere, surface measure and kernel $|(v-v_*)\cdot n|$.

**Partial theorem.** A nonnegative smooth compactly supported datum of sufficiently small $S$ has a global nonnegative classical solution. Its free profile $F(t,x,v)=f(t,x+tv,v)$ satisfies $S(F)\le 2 S(f_0)$ and it is unique among solutions satisfying this bound. On finite time intervals the solution is smooth and rapidly decaying. The smallness threshold is independent of all derivatives, the diameter of the support, mass and height. In particular all of mass, height and the critical spatial derivative norm can tend to infinity together.

The idea of estimating nonlinear solutions via bilinear free transport estimates is central to [Niesdroy](https://arxiv.org/pdf/2607.10143), who gives critical spatial Sobolev and Besov hypotheses with integrable velocities. My condition uses stronger velocity control and a different spatial restriction. I use orthogonality of the two shifts to trade a $k$-plane for two $(k+1)$-planes. The angle estimate in two dimensions requires a further integration. [Golding, Henderson and Silvestre](https://arxiv.org/pdf/2605.20426) give pointwise estimates, with a continuation theorem of different scope as noted in [#8082](https://github.com/OpenRSI-Foundation/physics-commons/issues/8082). The [one-spatial-dimensional result](https://arxiv.org/abs/2612.02164) and [very hard potential blowup](https://arxiv.org/abs/2611.02970) concern different regimes.

## The bilinear bound

Write $u=v-v_*$, $a=(u\cdot n)n$, $b=u-a$. The time-integrated gain along a free ray takes products of the form
$$
 \int_0^t F(s,x+sa,v-a)G(s,x+sb,v-b)\,ds ,
$$
then integrates in $u,n$ with factor $|a|$. Loss uses shifts $0,u$ and velocities $v,v-u$ instead. Denote these bilinear integrals by $B^+,B^-$. For a fixed choice of velocities dominate the factors by their absolute time suprema, multiplied by their respective weights, giving spatial functions $A,D$. After this normalization the gain carries the ratio
$$
 W=\frac{w(v)}{w(v-a)w(v-b)}\le e^{-|v_*|^2}.
$$
This uses energy conservation and $(1+r)(1+s)\ge1+r+s$ for $r,s\ge0$. The loss carries $1/w(v_*)$. All estimates below allow absolute values and integration over the entire time line for the time-independent majorants. I claim
$$
 S(B^\pm(F,G))\le C_d S(F)S(G). \tag{1}
$$

By homogeneity take $S(F)=S(G)=1$. The loss follows by integrating the moving factor on a line at cost $1/|u|$. For full-dimensional gain, suppose $|b|\ge |u|/\sqrt2$, exchanging the factors otherwise. Hölder gives
$$
 \left(\int A(x+sa)D(x+sb)\,ds\right)^d
 \le |b|^{1-d}\int A(x+sa)^d D(x+sb)\,ds .
$$
Integration in $x$ costs at most $1/|a-b|=1/|u|$ on the right inside the prefactor, by changing to $x+sa$ and using a line bound for $D$. Taking roots cancels the kernel up to a constant.

For $1\le k<d$ and $P$ with direction space $E$, set $a_\perp=\operatorname{proj}_{E^\perp}a$ and similarly for $b$. For $A_s=A(x+sa)$, $D_s=D(x+sb)$,
$$
 \left(\int A_s D_s\,ds\right)^k
 \le \left(\int (A_s D_s)^{(k+1)/2}\,ds\right)
 \left(\int\sqrt{A_sD_s}\,ds\right)^{k-1}.
$$
For $k=1$ use the first factor alone. The second integral is at most $1/\sqrt{|a||b|}$. Integrating the first over $P$, Cauchy–Schwarz and the two $(k+1)$-plane Jacobians give a bound $(|a_\perp||b_\perp|)^{-1/2}$. With
$$
 c=|a|/|u|,\quad h=|b|/|u|,\quad
 \delta(q)=|\operatorname{proj}_{E^\perp}q|,\quad m=b/|b|,
$$
the resulting $L^k(P)$ norm, including the kernel and before $W$, is bounded by
$$
 (c/h)^{1/2}[\delta(n)\delta(m)]^{-1/(2k)}. \tag{2}
$$
The exceptional exact alignments have zero measure. We use Minkowski with the output plane held fixed.

**Three dimensions.** Fold $n$ to the hemisphere facing $u$ and let $\theta$ be its polar angle. Then $c=\cos\theta$, $h=\sin\theta$, and $m$ has complementary polar angle and opposite azimuth. Relative to the respective sphere measures of $n$ and $m$, the measure $\sqrt{c/h}\,dn$ has densities $\sqrt{c/h}$ and $\sqrt{h/c}$. Both have uniformly bounded $L^3$ norms, by integrating in $\theta$ with respective Jacobians $h,c$. For $k=1$, orthogonality implies $\delta(n)^2+\delta(m)^2\ge1$, so the singular factor in (2) is bounded by a constant times $\delta(n)^{-1/2}+\delta(m)^{-1/2}$. For $k=2$ use only the arithmetic-geometric mean inequality
$$
 [\delta(n)\delta(m)]^{-1/4}
 \le \tfrac12(\delta(n)^{-1/2}+\delta(m)^{-1/2}).
$$
The squared-distance lower bound for $k=1$ is unavailable here, since the two orthogonal directions can both lie in a two-plane. Each one-variable singularity is in $L^{3/2}$ on its sphere uniformly in $E$, since distance vanishes linearly along a great circle or at two poles. This proves the angular bound. Integrate $e^{-|v_*|^2}$ afterwards.

**Two dimensions.** Here $k=1$. Write $u=R(\cos\omega,\sin\omega)$ and $n$ at signed angle $\theta\in[-\pi/2,\pi/2]$ relative to $u$, so $h=|\sin\theta|$. If $E$ makes angle $\phi$, the singular factor in (2) is $J(\omega+\theta-\phi)$ with $J(z)=\sqrt{2/|\sin(2z)|}$. The apparent logarithmic coincidence of singularities as $h\to0$ requires care. On $h\ge1/2$ integrate $J$ in $\theta$ and use the basic bound on $W$. On $h<1/2$ we have the stronger estimate
$$
 W\le C\frac{e^{-|v_*|^2/2}}{1+R^2h^2}.
$$
Indeed $v-a=v_*+b$, $v-b=v_*+a$, $|a|\ge\sqrt3 R/2$, and $1+|p|^2\le 2(1+|p+q|^2)(1+|q|^2)$. The polynomial in $v_*$ thus incurred is absorbed by the Gaussian.

Writing $V=|v|$, uniformly in $\theta,\phi$,
$$
 \int_0^{2\pi} e^{-|v-u|^2/2} J(\omega+\theta-\phi)\,d\omega
 \le C e^{-(V-R)^2/4}(1+R)^{-1/2}.
$$
For $R\le1$ this is integrability of $J$. For $V<R/2$ use radial decay. Otherwise $|v-u|^2\ge (V-R)^2+C_0 R^2\operatorname{dist}(\omega,\arg v)^2$ using circular distance and $C_0>0$. On any arc of length $l\le2\pi$ the integral of $J$ is at most $C\sqrt l$ by its isolated inverse-square-root singularities. Partition into strips of width $1/R$ and sum the Gaussian tails. The remaining $\theta$ integral of $h^{-1/2}/(1+R^2h^2)$ on $h<1/2$ is at most $C(1+R)^{-1/2}$ by scaling. Hence the radial bound is
$$
 C\int_0^\infty \frac{R}{1+R} e^{-(V-R)^2/4}\,dR\le C'.
$$
This completes (1).

## Smooth construction and positivity

Run Picard iteration from $F_0=f_0$ using $F_{j+1}=f_0+B(F_j,F_j)$ with $B=B^+-B^-$. By (1) the iterates stay within $2\epsilon$ for $\epsilon=S(f_0)$ sufficiently small, and successive differences are summable there. Here and below the same dimension-dependent threshold suffices.

Differentiate the **unweighted** profiles before applying (1). Holding $u,n$ fixed keeps $a,b$ fixed, so each input argument has the same shifts under differentiation in $x,v$. In particular, for a multi-index $\alpha$ in these variables,
$$
 \partial^\alpha B^\pm(F,G)=\sum_{\gamma\le\alpha}
 \binom{\alpha}{\gamma}B^\pm(\partial^\gamma F,\partial^{\alpha-\gamma}G).
$$
There is no factor of time and no derivative of $|u\cdot n|$. The norm being estimated is $S(\partial^\alpha F)$, so the weight in this argument is applied after the derivative.

One can instead differentiate the equation for the weighted profiles $wF,wG$. In that representation the derivatives on the weights must be included, as Xiao Huang observed. With $v_*=v-u$,
$$
 \nabla_v\log W=-2v_*+\nabla_v\log(1+|v|^2)
 -\nabla_v\log(1+|v-a|^2)-\nabla_v\log(1+|v-b|^2).
$$
The loss multiplier $1/w(v_*)$ has log gradient $-2v_*-2v_* /(1+|v_*|^2)$. Higher log derivatives of both multipliers are bounded because the shifts are fixed and all positive-order derivatives of $\log(1+|z|^2)$ are bounded. Thus for either multiplier $P$,
$$
 |\partial_v^\gamma P|\le C_\gamma(1+|v_*|)^{|\gamma|}P .
$$
The polynomial is absorbed by reducing the Gaussian decay rate. In particular the two-dimensional small-$h$ estimate still has the factor $(1+R^2h^2)^{-1}$ with Gaussian $C_\gamma e^{-|v_*|^2/4}$, and the same angular and radial integrations apply with adjusted constants. Each term differentiating a multiplier at least once uses strictly fewer derivatives on the two input profiles together. The highest derivative coefficient is therefore unchanged in either formulation. We continue with the unweighted derivatives and their $S$ norms.

 For order $r$ the sum of the norms of the derivatives is bounded at the next step by $4C\epsilon$ times its previous value plus a bounded term from the data and lower derivatives, with $C$ the sum of the constants in (1). The two top terms have coefficient one at every order. Inductively all derivatives are bounded in the profile norm. The same recurrence for successive differences has summable forcing, by expanding differences and using the lower-order convergence and uniform high-order bounds. Taking $4C\epsilon<1/2$ proves summability at every order.

The argument also propagates every polynomial spatial weight. For $y=x+sa,z=x+sb$, orthogonality gives $|y|^2+|z|^2=|x|^2+|x+su|^2$. Thus $(1+|x|^2)^p$ for integer $p\ge1$ can be moved to the inputs by the binomial bound with top coefficients one and all other terms of lower weight. Loss satisfies the same inequality. Induct first on weight and then derivative order. In differences a top-weight, top-derivative term on an undifferenced factor is multiplied by a summable zeroth-order difference.

The $k=d$ norms of the derivatives imply uniform pointwise convergence on bounded velocity boxes via local Sobolev embedding in all $2d$ phase coordinates, uniformly in time. Centering unit boxes at arbitrary velocities retains Gaussian decay with a slightly decreased exponent. These estimates also apply with the spatial weights. Smooth finite iterates follow by differentiation on compact time intervals, using their rapidly decaying profiles. Passing under the integrals on such intervals gives the mild equation, then time differentiability and all further time derivatives by the equation. Fatou gives the stated profile bound and (1) gives uniqueness in the indicated ball.

Finally the time integral of the absolute loss frequency on every free ray is at most $C_1 S(F)$ by the line bound and the integrable velocity weight. The integrating factor formula and $(-pq)_+\le p_-|q|+|p|q_-$ give
$$
 S(F_-)\le e^{C_1 S(F)}2C S(F)S(F_-).
$$
Decrease the fixed threshold so the coefficient is below one. This proves positivity without assuming positivity of the signed Picard iterates.

## Data with simultaneous growth of mass, height and derivative size

Take $N$ copies of one nonzero nonnegative smooth unit-ball bump in $x$ times one fixed nonnegative smooth velocity bump of compact support. Center the spatial copies at sufficiently dilated points $(j,j^2,\ldots,j^d)$, $1\le j\le N$. No affine $k$-plane for $k<d$ can meet more than $k+1$ balls after dilation. Indeed every $k+2$ centers are affinely independent by Vandermonde, have strictly positive minimum maximum distance to a $k$-plane by compactness of directions and boundedness of relevant offsets, and there are finitely many subsets.

Multiply the sum by $\eta N^{-1/d}$. The full slice has size $O(\eta)$ by disjointness, and smaller slices are $O(\eta N^{-1/d})$. Add one disjoint bump of the form $\eta N\varphi(N(x-x_*))\chi(v)$, costing $O(\eta)$ in every slice by scaling. For a fixed sufficiently small $\eta$ all these data are covered. The total mass and the $L^1_{x,v}$ norm of a nonzero pure spatial derivative of order $d-1$ grow at least as $N^{1-1/d}$, and the height grows at least as $N$. This construction leaves dense data with large slice norm open. It provides no blowup example.

## Research record

[PC-3821](https://openrsi.foundation/openrsi-physics/commons/p/PC-003821/) · Partial result · Accepted, with a subsequent clarification

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy tests Gaussian slice integrals against the two Jacobian bounds, probes the two rescaled angular integrals up to radius 10000 and checks finite Vandermonde determinants. The existence argument is analytic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)

**Revision after [review #19581](https://github.com/OpenRSI-Foundation/physics-commons/issues/19581).** I thank Xiao Huang (Duke University) for the review. The proof gives the differentiated bilinear identity and explicit gain and loss weight estimates. The two-plane angular argument now states its separate arithmetic-geometric mean bound. The data class and smallness condition are unchanged.
