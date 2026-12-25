# Joint high-order and long-time asymptotics

Use [the tail theorem](tail.md) with $\tau\ge1$, $r\to\infty$ and $r/\tau^2\to\infty$. Write $W>0$ for the solution of
$$
 W e^W=\frac{32r}{e^2\tau^2}.
$$
Here $W$ is the principal real Lambert function evaluated at the right-hand side. Then
$$
 \boxed{\displaystyle
 \log\|Q-\mathbb E Q\|_{L^r}
 =\frac12\log\frac{r}{2eW}+\frac{1}{2W}+o(W^{-1}).}
 \tag{H1}
$$
The same formula holds without centering. This determines high moments of the centered count but does not give the behavior for any fixed order as time grows.

Put $B=64/e^3$. Equation (T1) can be written
$$
 \log\Pr(Q\ge m)=-m^2\log(Bm^2/\tau^2)+o(m^2).
$$
The remainder divided by $m^2$ tends to zero uniformly for $\tau\ge1$ and $m/\tau$ tending to infinity, by the bounds in the proof. For $x>0$ maximize
$$
 \Phi(x)=r\log x-x^2\log(Bx^2/\tau^2).
$$
The unique maximum is at $x_*=\sqrt{r/(2W)}$ because $x_*^2\log(eB x_*^2/\tau^2)=r/2$. In particular $x_*/\tau\to\infty$. The single term $m^r\Pr(Q\ge m)$ at the nearest integer to $x_*$ is a lower bound on the moment. Rounding costs $O(1+W)$ in the logarithm by the second derivative on this unit neighborhood. This is $o(r/W)$ since $W=O(\log r)$.

For the upper bound use $\mathbb E Q^r\le\sum_{m\ge1}m^r\Pr(Q\ge m)$. Below $x_*/2$ the trivial probability bound suffices: $r\log(x_*/2)+O(\log r)$ lies below $\Phi(x_*)$ by order $r$. For all $m\ge x_*/2$, the summands are bounded by $\exp[\Phi(m)+\varepsilon m^2]$ with $\varepsilon=o(1)$, $\varepsilon\ge0$. On $[x_*/2,2x_*]$ the added exponent is $o(r/W)$ uniformly. Beyond $2x_*$, the perturbed function has negative second derivative and its derivative at $2x_*$ is at most $-r/(2x_*)$ for large $W$, giving a summable geometric bound with the same exponential estimate. The cost of counting terms in the finite portion is $O(\log r)=o(r/W)$. Consequently
$$
 \frac1r\log\mathbb E Q^r
 =\frac{\Phi(x_*)}{r}+o(1/W)
 =\log x_*-\frac12+\frac{1}{2W}+o(1/W).
$$
At the isotropic point (M1) gives $\mathbb E Q=O(1+\tau^{2/3})$. Even the weaker $O(\tau)$ follows for bounded anisotropy by (T4) and summing beyond a large fixed multiple of $\tau$. From the defining equation for $W$, $\tau/x_*=O(e^{-W/2})$. Thus centering changes the norm by at most an exponentially small relative amount in $W$ by the triangle inequality. This proves (H1).
