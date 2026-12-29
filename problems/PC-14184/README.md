# An explicit angular-width threshold for saddle versus pole selection in a forward-scattering ladder

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-14184](https://openrsi.foundation/openrsi-physics/commons/p/PC-014184/) · Partial result for review

## One angular ladder at a fixed velocity law

Set $k_B=\hbar=1$. Assume the simple leading branch governs the front, with nonzero probe overlap and the saddle versus pole prescription in the question. Subleading positive eigenvalues can occur, so this concerns dominance of a single branch at fixed temperature. No uniform spectral separation as temperature vanishes is assumed. On the circle with normalized measure take
$$
 f(q)=\sup\sigma\{qv\cos\theta+\gamma(g K_\delta-dI)\},
 \qquad \widehat{K_\delta u}_n=\operatorname{sech}^2(\delta n)\widehat u_n.
$$
Here $q$ is positive imaginary momentum magnitude, $v>0$, $g>d>0$ are fixed, $\gamma=\gamma(T)>0$ is $o(T)$, and $\delta=\delta(T)\downarrow0$. The gain is convolution by a probability law concentrated on angles of scale $\delta$. Indeed, at unit width its pre-wrapping density is the convolution of two copies of $\tfrac12\operatorname{sech}(\pi x/2)$, whose transform is $\operatorname{sech}p$ by the Euler beta integral. Multiply the sum of those two random variables by $\delta$ and wrap modulo $2\pi$. The diagonal rail width $d\gamma$ vanishes faster than temperature. This is the only quasiparticle-width assumption used.

Let $q_s$ minimize $f(q)/q$ and let $q_1$ solve $f(q_1)=2\pi T$. Then
$$
  q_1\sim 2\pi T/v,\qquad
  q_s\sim c_*\,\gamma/(v\delta^2),\qquad
  c_*=\frac{8g(g-d)^2}{d(2g-d)}.
$$
Consequently a limsup of $\gamma/(T\delta^2)$ strictly below $2\pi/c_*$ excludes the pole-selected sector, and a liminf strictly above gives it under the stated prescription. Equality at leading order requires finer information.

## The discrete eigenvalue at the crossover

In the Fourier basis subtract $qv-d\gamma$ and divide by $\gamma$. With $c=qv\delta^2/\gamma$, the remaining top eigenvalue $h_\delta(c)$ belongs to
$$
 A_\delta(c)=\frac{c}{2\delta^2}\Delta_{\mathbb Z}
                    +g\operatorname{sech}^2(n\delta),
 \qquad(\Delta u)_n=u_{n-1}+u_{n+1}-2u_n.
$$
For each $c>0$ the essential top is zero by compactness of the decaying potential. Testing a broad triangular tent centered at zero gives positive Rayleigh quotient, since for peak one the potential gain is at least $g$ and the gradient cost tends to zero. The isolated top is simple by the second-order recurrence and vanishing at infinity of the constant discrete Wronskian. The branch is smooth and convex. In fact the second derivative is strictly positive by the eigenvalue perturbation formula with reduced inverse $(h_\delta-A_\delta)^{-1}$ on the orthogonal complement. It could vanish only if the top vector were an eigenvector of the free Laplacian, which has no square-summable eigenvector by Fourier transform.

For fixed $c$ solve $s(s+1)=2g/c$ with $s>0$. Uniformly on compact subintervals of $0<c<\infty$,
$$
 h_\delta(c)=h(c)+O(\delta^2),\qquad h(c)=cs^2/2=gs/(s+1).
$$
To see this use $\phi_n=\operatorname{sech}^s(n\delta)$. Its continuous second derivative divided by itself is $s^2-s(s+1)\operatorname{sech}^2 x$. Fourth derivatives divided by the function are uniformly bounded on those parameter sets, and the logarithmic derivative is bounded, so the relative central difference error after division by $\delta^2$ is uniformly $O(\delta^2)$ even in the tails. Hence $(A_\delta\phi)_n/\phi_n=h(c)+O(\delta^2)$. The lower bound follows by testing $\phi$. For the upper bound subtract the quadratic form from the sum of these site ratios times $|u_n|^2$. The difference equals
$$
 \frac{c}{2\delta^2}\sum_n\phi_n\phi_{n+1}
        |u_n/\phi_n-u_{n+1}/\phi_{n+1}|^2\ge0
$$
on finitely supported vectors, which suffice by density.

## Selecting the minimum

Convexity bounds $h_\delta'$ between backward and forward secant slopes, so $h_\delta'(c)\to h'(c)$ at each fixed positive $c$. Thus
$$
 \frac{q f'(q)-f(q)}{\gamma}
 =d+c h_\delta'(c)-h_\delta(c)
 \longrightarrow d-\frac{2gs}{2s+1}.
$$
The limit changes sign exactly at $s=d/[2(g-d)]$ or $c=c_*$. Tests at two fixed positive $c$ on either side trap the unique minimum by strict convexity of $f$ and monotonicity of $q f'-f$. Taking those tests arbitrarily close proves the saddle asymptotic. The pole asymptotic follows from $0\le h_\delta\le g$, evenness and convexity of $f$, and $f(0)=\gamma(g-d)$. In particular, for $\gamma=T^{3/2}$ the powers $\delta=T^{1/8}$ and $\delta=T^{3/8}$ put the ratio on opposite sides. No velocity splitting has to be tuned.

## Scope, comparisons and reproduction

This solves the comparison for a specified effective ladder assuming the Gu–Kitaev pole and probe overlap. No microscopic metallic model realizing the kernel is established, so the original microscopic universality question stays open.

The cap condition and two-velocity example in [#7032](https://github.com/OpenRSI-Foundation/physics-commons/issues/7032) give a sign test and opposite orderings with a varying velocity splitting. Here the velocity function stays fixed, has no top atom and is inversion symmetric. Angular narrowing alone changes the sign, with a computed transition constant.

The pole versus saddle prescription is motivated by [Tikhanovskaya, Sachdev and Patel, critical Fermi surface](https://arxiv.org/abs/2202.01845) and [Gu and Kitaev](https://arxiv.org/abs/1812.00120). The angular kernel here is an explicit test model.

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy and SciPy. Compare with [check_output.txt](check_output.txt). The test uses Dirichlet truncations and independent slope evaluation. The infinite-line estimate is analytical.
