# A quantitative finite-state approximation at fixed relaxation rates

**PC-90184. Partial result.** Fix a compact convex polygon $P$ containing the origin in its interior, and $D=\operatorname{diag}(1,\rho)$, $\rho>1$. A design consists of distinct sites $x_i=(u_i,v_i)\in P$, masses $p_i>0$ of sum one and symmetric conductances $J_{ij}\ge0$ with
$$
\sum_{j\ne i}J_{ij}(x_i-x_j)=p_i D x_i.
$$
Let $s_N$ be the best value of $\min(\sum p_i u_i^2,\sum p_i v_i^2)$ with at most $N$ sites (supremum), and $s_W$ its unrestricted finite-design supremum. Reducible chains are allowed.

## Result

There is a constant $C=C(P,\rho)$ such that for all sufficiently small $\epsilon>0$ one finite set $S_\epsilon\subset P$ supports a design of value at least $s_W-\epsilon$, where

* for general $P$, $|S_\epsilon|\le\exp(C/\epsilon)$,
* if $n\cdot Dx\ge0$ on every face with outward unit normal $n$, $|S_\epsilon|\le C\epsilon^{-C}$,
* if all these inequalities are strict, $|S_\epsilon|\le C\epsilon^{-4}$.

All rate equations are exact. In particular the capacity deficit $s_W-s_N$ is $O(1/\log N)$ generally and $O(N^{-1/4})$ in the strict case. No hypothesis on the smallest stationary mass, maximum rate, graph size or limiting support is used. The construction selects test sites before optimizing over models.

[Aznagulov, Definition 8.2 and appendices](https://arxiv.org/pdf/2611.27406) gives the problem, cable duality and background paths used below. The high-rate compression in [#1965](https://github.com/OpenRSI-Foundation/physics-commons/issues/1965) controls the error as $\rho\to\infty$ with bounded support size. The replacement criterion of [#2335](https://github.com/OpenRSI-Foundation/physics-commons/issues/2335) addresses exact attainment under a support condition. Here $\rho$ is fixed and the accuracy is independently variable. The new steps are to perturb the initial load of background paths to control discrete dual fields, then test them on a rounded positive-time transition law. These estimates yield an explicit order for the number of sites. They do not decide whether $s_N=s_W$ for some finite $N$ or control the size of a smallest exact optimizer.

## 1. Finite linear program and a uniform interior bound

Write $R=\max_P |x|$ and choose $q>0$ with the square $[-q,q]^2$ inside $P$. Always include the four corners as anchors. For a finite set $S$ containing them maximize $s$ subject to the two second moments being at least $s$, allowing zero masses and keeping all other linear constraints. A zero-mass vertex of positive total conductance $a$ is the barycenter of its neighbors with weights $J_{ij}/a$. Delete it and add $J_{ij}J_{ik}/a$ to the edge between each distinct pair of its neighbors $j,k$. This preserves forces on every remaining site. Isolated zero-mass sites can just be deleted. Thus the optimum $s(S)$ is realized by a design on a subset.

The anchor design has mass $1/4$ at each corner, conductance $1/16$ on each pair, and an extra $(\rho-1)/8$ on each vertical pair. The program is feasible and bounded above by $R^2$. By finite LP duality it has an optimal certificate with $0\le\theta\le1$ and vectors $U(x)$ on $S$ satisfying
$$
\begin{aligned}
 (U(x)-U(y))\cdot(x-y)&\ge0 \qquad (x,y\in S),\\
 Q_\theta(x)+D x\cdot U(x)&\le s(S),\qquad
 Q_\theta(u,v)=\theta u^2+(1-\theta)v^2 .
\end{aligned} \tag{1}
$$
In fact multiply the two moment inequalities by $\theta,1-\theta$ and the equations $p_i D x_i-\sum_j J_{ij}(x_i-x_j)=0$ by $U(x_i)$. Maximization over the nonnegative conductances imposes the first inequality, and maximization over the mass simplex gives the maximum of the second left side.

All such $U$ are uniformly bounded at the four anchors independently of $S$. Otherwise divide their anchor values by their divergent maximum norm and pass to a subsequence. The limit $V$ is monotone on the square corners, has maximum norm one and satisfies $D a\cdot V(a)\le0$ at each corner $a$. Summing with the positive anchor masses gives a nonpositive number equal to the sum of all six nonnegative pair works times strictly positive conductances. Thus all six works and all four individual scalar products vanish. Zero works on a noncollinear triangle give a rigid infinitesimal motion $V(a)=b+\omega(-a_2,a_1)$, by first subtracting the translation and rotation matching one edge and then using the other two edges. Two independent edges determine the fourth value as well. The four equations
$$
 b_1 a_1+\rho b_2 a_2+(\rho-1)\omega a_1a_2=0
$$
force $b=\omega=0$, a contradiction. For any $|x|\le q/2$ in $S$ choose a corner $a$ with $U(x)\cdot a\ge q|U(x)|$. Monotonicity gives
$$
 (q/2)|U(x)|\le U(x)\cdot(a-x)\le U(a)\cdot(a-x).
$$
This bounds the entire inner ball wherever the field is defined.

## 2. Site selection and four test paths

Use the compact set
$$
 K=\{z\in P:\ e^{-tD}z\in P\ \text{for every }t\ge0\}.
$$
Every admissible site belongs to it. Indeed the generator with rates $J_{ij}/p_i$ maps the coordinate columns to their prescribed negative multiples. Its stochastic semigroup therefore represents $e^{-tD}x_i$ as a convex combination of the sites. If $P$ contains a ball of radius $r$ about zero and $0<\delta<1/2$, all deterministic orbits from $H=(1-\delta)K$ have clearance at least $r\delta$ in $P$, by convexity. Choose an $h$-net $Z\subset H$ of size at most $C h^{-2}$ by packing in the disk of radius $R$. Below constants may change between occurrences and depend only on $P,\rho$ and fixed auxiliary choices.

At every $z\in Z$ and for each $d\in\{\pm e_1,\pm e_2\}$ adjoin points
$$
 z_0=z,\qquad z_1=z_0-\eta(Dz_0+\tau d),\qquad
 z_{i+1}=z_i-\eta Dz_i+c(z_i-z_{i-1})\quad (1\le i<m).
 \tag{2}
$$
Here $0<c<1$ and $\eta,\tau>0$. This is the background path recurrence of [Aznagulov, Appendix F](https://arxiv.org/pdf/2611.27406#page=37) with a signed extra force at its initial site. Repeated locations are included just once in $S$, the union of the net, the paths and anchors.

In the general case set $\tau=1$, $c=1/2$, take $L$ fixed with $R e^{-2L}<q/4$, and $\eta=L/m$. Uniformly for $0\le j\le m$,
$$
 |z_j-e^{-2j\eta D}z_0|\le C_L\eta.
$$
To see this, sum the geometric recurrence for increments, obtaining
$$
 z_j=z_0-2\eta\sum_{i<j}(1-2^{-(j-i)})Dz_i-2\eta(1-2^{-j})d .
$$
For $y_i=e^{-2i\eta D}z_0$ the corresponding sum with the geometric term and $d$ omitted has error $O_L(\eta)$ by the rectangular integration rule. The geometric term evaluated at $y$ is also $O(\eta)$. The difference thus satisfies $E_j\le C_L\eta+2\rho\eta\sum_{i<j}E_i$, giving the claim by iteration. Take $m=\lceil C_0/\delta\rceil$ with $C_0$ large. Every path remains in $P$, and its terminal point has norm at most $q/2$. The geometric increment formula gives $|z_m-z_{m-1}|/\eta\le C$.

Put $w_i=c^{-i}$. Sum the nonnegative pair works in (1) along (2), giving edge $i,i+1$ weight $w_i/\eta$. The exact result is
$$
 0\le (Dz_0+\tau d)\cdot U(z_0)
 +\sum_{i=1}^{m-1}w_i Dz_i\cdot U(z_i)
 +\frac{w_{m-1}}\eta(z_m-z_{m-1})\cdot U(z_m).
 \tag{3}
$$
The interior forces follow from $c w_i=w_{i-1}$. No extension of $U$ is needed. Every term involving $Dz_i$ is bounded above by $w_i R^2$ including $i=0$. The terminal term is at most $C w_{m-1}$ by the inner bound. Taking both signs in each coordinate therefore gives
$$
 \max_{z\in Z}|U(z)|\le M,\qquad M=C 2^m
 \tag{4}
$$
independently of $h$. This a priori estimate allows the mesh to be chosen before solving the LP.

## 3. Testing with a positive-time kernel

Take any finite design and scale its sites to $y_i=(1-\delta)x_i\in H$. Choose $\zeta_i\in Z$ at distance at most $h$ from $y_i$. For $t>0$ let $P_t$ be its original transition matrix. Reversibility and (1) imply
$$
 \sum_{ij}p_i P_t(i,j)(\zeta_i-\zeta_j)\cdot U(\zeta_i)\ge0
$$
by pairing opposite orientations. Replacing both positions by $y$ costs at most $2hM$, since the coefficients sum to one. Conditional expectation yields
$$
 \sum_i p_i\frac{(I-e^{-tD})y_i}{t}\cdot U(\zeta_i)\ge -2hM/t.
$$
For $t\le1$, the vector preceding the dot product differs from $D\zeta_i$ by at most $C(t+h)$. Averaging the second inequality in (1), using the uniform Lipschitz bound on $Q_\theta$ and the fact that a convex combination dominates the minimum, gives
$$
 s(S)\ge \min(A,B)-C\{\delta+h+M(h/t+t)\},
 \qquad A=\sum_i p_i u_i^2,\quad B=\sum_i p_i v_i^2.
$$
Directly rounding the conductance equations could cost terms proportional to the unbounded total conductance. The time step avoids this dependence.

Take $h=(\delta/(1+M))^2$, $t=\sqrt h$, and pass to the supremum over the original designs. For $\delta$ a sufficiently small fixed multiple of $\epsilon$ the error is at most $\epsilon$. Counting sites gives $|S|\le4+(4m+1)C h^{-2}\le\exp(C/\epsilon)$.

## 4. Polynomial bounds for inward drift

When $n\cdot Dx\ge0$ on each face, fix $\eta\in(0,1/\rho)$ small enough that $E=I-\eta D$ maps $P$ into $P$. For each face inequality this follows by testing the finitely many vertices. Incident vertices move inward or tangentially, the others initially have strict slack. Strict inwardness gives $E P\subset\operatorname{int}P$. Fix $m$ so that $(1-\eta)^mR<q/4$.

If inwardness is weak, use the previous shrunk net. The unperturbed iterates $E^j z$ have clearance $r\delta$ because $E^j K\subset P$. For fixed $m$ the difference between (2) and these iterates is bounded by $C_m(c+\tau)$, by polynomial dependence on the two parameters on the unit square. Choose $c=\tau=c_0\delta$ with $c_0$ small. This keeps the path in $P$ with terminal norm below $q/2$. Equation (3) now gives $M\le C\delta^{-m}$ from the largest weight divided by $\tau$. Hence $|S|\le C\epsilon^{-4m-4}$.

Under strict inwardness take a net in $P$ itself and leave all original positions unscaled. For $j\ge1$, $E^j P\subset EP$ has a fixed positive clearance. Small fixed $c,\tau$ suffice for all paths beginning anywhere in $P$. This gives a fixed $M$, so $h$ proportional to $\epsilon^2$ suffices, proving the final bound.

## Diagnostic

Run **python check.py** with Python 3 and NumPy. It checks the signed force identity, interior clearance on sample paths, exact anchor equilibrium to floating precision and the paired transition-kernel estimate. The uniform theorem is analytical.
