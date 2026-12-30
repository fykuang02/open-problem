# Joint spatial large deviations and exact logarithmic tails

Assume the conditional inputs of the [main note](README.md). We prove a joint spatial large-deviation principle even if the limiting [pressure](pressure.md) has a cusp. The proof uses separated boxes and smooth log moments of **finite** boxes. No differentiability of the infinite-volume two-variable scaling function is assumed.

## 1. Two families and the statement

Use $Q=[0,1)^3$, and periodic Fourier coordinates on $Q$ for the topology. The underlying lattice law is always the infinite critical law. Write $D=\min(E,3/2)$, $p=3/(3-D)$, $q=3/(3-\Delta)$ and $p'=3/D$, $q'=3/\Delta$. Use energy as first coordinate. For vector tests $b=(f,g)$ extended by zero outside $Q$ define
$$
 Z_{R,L}(b)=L^{-3}\{Y_R(f(\cdot/L))+X_R(g(\cdot/L))\}.
$$
Let $R,L$ go to infinity through **any** simultaneous integer sequences. The continuum version is
$$
 Z_L(b)=L^{-D}Y(f)+L^{-\Delta}\Phi(g),
$$
with real $L\to\infty$. By dilation this has the same law as $L^{-3}\{Y(f(\cdot/L))+\Phi(g(\cdot/L))\}$.

For either family, denoted by $Z$, and bounded Riemann-integrable $b$,
$$
 \lim L^{-3}\log\mathbb E e^{L^3 Z(b)}
       =\int_Q\mathcal P(b(x))\,dx .
 \tag{17}
$$
On $H^{-s}(\mathbb T^3)^2$ for each $s>3/2$ there is a good large-deviation principle with speed $L^3$ and rate
$$
 I(z)=
 \begin{cases}
 \displaystyle\int_Q \mathcal P^*(u(x),v(x))\,dx,
       &z=(u,v)\in L^{p'}(Q)\times L^{q'}(Q),\\
 +\infty,&\text{otherwise}.
 \end{cases}
 \tag{18}
$$
Here $\mathcal P^*(z)=\sup_\theta(\theta\cdot z-\mathcal P(\theta))$. The rate bounds are an upper limit of $L^{-3}\log\mathbb P$ at most $-\inf I$ on closed sets and a lower limit at least $-\inf I$ on open sets. Periodization is only used to specify the topology for restriction to $Q$. The weights are not periodic boundary conditions.

## 2. Exponential bounds and profiles

In the coordinates of the $L$-cube, denote by $U(A)$ the two unscaled integrated fields on a set $A$. On the lattice these are $Y_R(1_A),X_R(1_A)$ and in the continuum $Y(1_A),\Phi(1_A)$. Three facts apply to both.

* For a fixed cube of side $l$ whose lower corner is integral,
$$
 J_l(\theta)=l^{-3}\log\mathbb E\exp(\theta\cdot U(Q_l))
       \ \longrightarrow\ \mathcal P(\theta)
$$
locally uniformly as $l\to\infty$, and on the lattice as both $l,R\to\infty$. For fixed $l$ the lattice functions converge locally uniformly to the corresponding continuum function. The statements for integer $l$ are (14) and its proof. In the continuum arbitrary translations are allowed. On the lattice use translations by integral numbers of lattice spacings.
* For $m$ boxes of comparable diameter with gaps at least a fixed fraction of their diameter, their integrated variables have joint law between $e^{-Cm}$ and $e^{Cm}$ times the product of their marginal laws. Apply the density estimate of (12) to nonnegative functions of the variables. For continuum boxes, first hold the boxes and their number fixed, use Riemann-test convergence from [fields.md](fields.md), and pass the measure inequalities to the limit on bounded continuous functions, then Borel sets. Constants for the continuum do not depend on $m$. For lattice boxes the gaps must accommodate a bond, which they do in the applications below.
* For bounded profiles supported in a region covered by $m$ cells of side one the log moment is at most $C m$ with $C$ depending only on the bound of the coefficients. This is (13) and its continuum limit. It applies to the negatives of profiles as well.

For a constant on a subcube of side $\lambda$ of $Q$, the corresponding log moment divided by $L^3$ tends to $\lambda^3\mathcal P(\theta)$. In the lattice case one can first round the sides and location of the dilated subcube to integer coordinates in the $L$-cube. The difference lies in $O_\lambda(L^2)$ unit cells. For any two profiles $b,c$ bounded by $K$ whose difference is supported in $m$ cells in the $L$-cube, the absolute difference of their log moments divided by $L^3$ is at most
$$
 C_K\alpha+C_{K,\alpha}\,m/L^3,\qquad 0<\alpha<1/2 .
 \tag{19}
$$
Indeed apply Hölder to the sum of a profile and the difference, then reverse their roles. Scaling the background by $1/(1-\alpha)$ costs at most $C_K\alpha$ after division, by convexity and the third fact applied to the background at twice its amplitude. The same argument shows uniform Lipschitz continuity in the sup norm on bounded profiles, by restricting the convex log moment to a line in any unit direction. A related version of (19) holds if the difference outside the exceptional cells is uniformly small, by applying these two estimates in succession.

For a step profile on a fixed cubic partition, shrink each cell by a small relative width and use the second fact. The log error from replacing the separated boxes by their independent product is $O(1)$ at fixed partition and shrinkage. The uncovered strips have a covering by $O(\omega L^3+L^2)$ unit cells for shrinkage $\omega$, with the constant depending on the partition. Apply (19), send $L$ to infinity, then $\omega$ to zero and finally $\alpha$ to zero. This proves (17) for these profiles. For Riemann-integrable profiles use partitions on which the cells of oscillation above any fixed tolerance have arbitrarily small total volume. The same bounds and continuity of $\mathcal P$ prove (17).

## 3. Exponential tightness and upper bound

Take $3/2<s_0<s$ and $0<\epsilon<s_0-3/2$. The last fact in §2 gives for every real or imaginary part of a Fourier coefficient, on either component,
$$
 \mathbb P\big(|\widehat Z(k)_{\rm part}|>
 M(1+|k|)^\epsilon\big)
 \le2\exp\{L^3(C-M(1+|k|)^\epsilon)\}.
$$
Sum over $k\in\mathbb Z^3$ and the four parts. Outside a set whose upper exponential rate can be made arbitrarily negative the field is bounded in $H^{-s_0}$ by a constant times $M$. Its closed balls have compact closure in $H^{-s}$. This is exponential tightness.

For every real trigonometric vector polynomial $b$, use the exponential Markov bound and (17) in a small neighbourhood of a prescribed $z$. Taking a finite cover on compact sets, then using exponential tightness, gives the closed-set upper bound with the supremum of
$$
  z(b)-\int_Q\mathcal P(b)
 \tag{20}
$$
over these polynomials. This supremum equals (18). In fact $\mathcal P$ is comparable to $|s|^p+|t|^q$, so if the supremum is finite the functional $z$ is bounded on the polynomial unit ball of $L^p\times L^q$ by testing both signs. Density and duality give the displayed integrability of $u,v$. On this space of tests the integral of $\mathcal P$ is continuous by the growth bound and uniform integrability under strong convergence. Extend (20) to all such tests. The pointwise supremum can be taken over a countable dense set of rational vectors including zero. Choosing the best of the first $n$ pointwise gives a bounded measurable test, and monotone convergence then gives (18). The rate is lower semicontinuous by (20). Its finite sublevels are bounded in $L^{p'}\times L^{q'}$ and hence in $L^2\times L^2$, so they are compact in $H^{-s}$.

## 4. Lower bound without assuming a smooth pressure

Fix $z=(u,v)$ of finite rate, a finite number of Fourier tests and an open tolerance about their values at $z$. First replace the tests by step functions on a common sufficiently fine finite cubic grid. Deterministic errors at $z$ tend to zero. For random errors, given $A>I(z)+1$ and a prescribed tolerance, choose a Chernoff multiplier large enough and then the uniform test error small enough. By (17) and continuity at zero the upper exponential rate for any of these errors exceeding its tolerance is less than $-A$. It suffices to force close agreement of all grid-cell integrals with those of $z$.

For a grid cell $C$ put $z_C=|C|^{-1}\int_C z$. By Jensen,
$$
  \sum_C |C|\,\mathcal P^*(z_C)\le I(z).
$$
In each cell of the $L$-cube retain many boxes of an integer side $l$, on a regular grid of step $l+g$, $g=\lceil\omega l\rceil$. Use a common grid over the entire cube and discard tiles intersecting any cell boundary. For fixed $\omega>0,l$ and large $L$, the number $m_C$ retained in that cell satisfies
$$
 m_C l^3/L^3\longrightarrow \lambda |C|,\qquad
 \lambda=(l/(l+g))^3.
$$
The gaps are at least $\omega l$. The remaining set has a unit-cell cover of size at most
$C_0(\omega+1/l)L^3+O_l(L^2)$, with a constant allowed to depend on the fixed partition. This follows by taking every intersected unit cell of the corridors and boundary strips.

For each target $w=z_C$, use the finite-box log moment $J_l$ of §2. For all sufficiently large $l$ and, in the lattice case, sufficiently large $R$, the supremum defining $J_l^*(w)$ is attained in a common bounded set. Indeed $\mathcal P$ grows faster than linearly. On some sphere $\mathcal P(\theta)-\theta\cdot w>1$ and this remains positive for $J_l$ by compact convergence. Beyond that sphere use convexity and $J_l(0)=0$. Hence $J_l^*(w)$ approaches $\mathcal P^*(w)$. These arguments hold simultaneously for the finite list of targets. Every maximizing $\theta$ has $\nabla J_l(\theta)=w$ since finite-box exponential moments are finite on all real parameters.

Under the independent product of the retained box laws, tilt each box in cell $C$ by the density $\exp(\theta\cdot U-l^3J_l(\theta))$ with this maximizing $\theta$. The mean of $U/l^3$ is $w$. With $l$ fixed the tilted second moments are bounded uniformly in all sufficiently large $R$, by the third fact of §2 on the compact parameter set and Jensen's lower bound one for the normalizing factor. Therefore the empirical mean of $U/l^3$ in each cell lies within $\tau$ of $z_C$ with tilted probability tending to one, by Chebyshev. Undo the tilt on this event. By the second fact of §2, its probability under the true field has lower logarithmic rate at least
$$
 -\limsup\sum_C\frac{m_C l^3}{L^3}
       \big(J_l^*(z_C)+C_1\tau\big)-C(\omega)l^{-3}.
 \tag{21}
$$
Here $C_1$ bounds the finite list of tilts uniformly. This proof also works along arbitrary diverging $R,L$, since only $l,\omega$ and the partition are held fixed in the empirical average.

The contribution of the uncovered sites to any one cell integral exceeds a fixed positive tolerance in absolute value with upper exponential rate less than $-A$ by the last fact of §2. Choose the Chernoff multiplier first, then $\omega$ sufficiently small and $l$ sufficiently large. These choices also make $(1-\lambda)z_C$ negligible. For each prescribed small loss in (21), take $\tau$ small and $l$ still larger as needed for the conjugate approximation and the cost $C(\omega)l^{-3}$. Thus (21) is at least $-I(z)$ minus that loss. Subtracting the exponentially smaller exceptional probabilities of the corridors and test approximations leaves the bound unchanged. This gives the finite-test lower bound.

Finally, for any $H^{-s}$-open neighbourhood of $z$, use exponential tightness with rate beyond $I(z)+1$. On its compact set, finitely many Fourier coordinates control membership near $z$ by uniform convergence of Fourier truncation in $H^{-s}$. Subtract the complement of the compact set as above and let the loss tend to zero. This proves (18).

## 5. Exact logarithmic tails

For a real bounded Riemann-integrable $f$ on $Q$ nonzero in $L^p$ set
$$
 C_\pm(f)=\int_Q\{A_+(\pm f)_+^p+A_-(\pm f)_-^p\}\,dx
$$
where $r_+=\max(r,0)$ and $r_-=\max(-r,0)$. The continuum case of (17) gives
$$
 \log\mathbb E e^{\pm tY(f)}\sim C_\pm(f)t^p,\qquad
 \log\mathbb P(\pm Y(f)>y)\sim
 -(p-1)p^{-p'}\, C_\pm(f)^{-1/(p-1)}\,y^{p'} .
 \tag{22}
$$
For the second statement set $L=y^{1/D}$. The scaled variable $\pm Y(f)/y$ has log moment per speed $L^3$ tending, on positive multipliers $\theta$, to $C_\pm(f)\theta^p$. Markov's inequality gives the upper bound at the optimum for target one. For a target $1+\epsilon$ tilt by the positive multiplier with derivative equal to this target. In the tilted law, the probability outside a small interval about the target decays exponentially, by applying the same moment bound at the multiplier plus and minus a sufficiently small number. Undo the tilt inside that interval, then shrink the interval and send $\epsilon$ to zero. This gives the matching lower bound for the strict inequality. In the independent Gaussian case $p=p'=2$ this reduces to the usual constant $1/(2\int f^2)$. For $E<3/2$ the exact exponent $3/E>2$ follows without identifying the dimension numerically.
