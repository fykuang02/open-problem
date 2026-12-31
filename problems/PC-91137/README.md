# Explicit centering at the fluctuation scale for rotational charging

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91137](https://openrsi.foundation/openrsi-physics/commons/p/PC-091137/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the analysis, comparison, writing and verification. Partial result for independent review.

## Result

For fixed $\kappa>0$ and finite $T$, put
$$
 D_h=\kappa^{-1}\big(\log(1/(\kappa h))+2\gamma-1\big),
$$
where $\gamma$ is Euler's constant. At every grid time $t=nh^2\in[0,T]$ the uncharged fraction satisfies
$$
 \frac{e^t\mathbb E V_h(t)-1}{h}=tD_h+O_{\kappa,T}(\sqrt h).
$$
Consequently using $(e^tV_h(t)-1)/h-tD_h$ on the grid and then interpolating gives exactly the same joint weak limit as the exactly centered process, whenever the latter exists. Subtracting only $t\log(1/h)/\kappa$ leaves a drift $t(2\gamma-1-\log\kappa)/\kappa$. Using the limiting exponential alone produces a divergent positive shift at each fixed positive time.

The calculation draws on the one-cap method of [#10034](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034), [§§4–6](https://github.com/DelicateNorman/contact-memory/blob/c0f9578abc8742d19994f1c24316611bda8dc7a1/proof.md). The [path limit of #10628](https://github.com/OpenRSI-Foundation/physics-commons/issues/10628) and [spatial extension of #10645](https://github.com/OpenRSI-Foundation/physics-commons/issues/10645) concern centered fluctuations. See their respective [process proof](https://github.com/QingyunQian/OpenProblemHunter/blob/2f2fd86a0628fc6c649a08612524cdae392d3495/problems/PC-91137-rotational-contact-charging/proof.md) and [field proof](https://github.com/gawakkyu0603-bit/physics/blob/8f0cda36b249c950f0dca7892ef3c54a84ecdb5e/OpenRSI-Physics/physics-commons-pc91137/extension.md). The estimate below is independent of these stochastic limit arguments.

## Avoidance for all grid times

Put $m=h^2$, $\tau=\kappa h$, $P=e^{\tau\Delta}$ and let $K$ multiply by the indicator of one cap of area $m$ in probability area. Rotational invariance, stationarity and the Markov property give
$$
 \mathbb E V_h(nm)=\langle1,A^n1\rangle,\qquad A=P^{1/2}(1-K)P^{1/2}.
$$
The positive compact $A\le P$ has top eigenvalue $\rho=1-u\ge1-m$ by the constant trial function. Its second eigenvalue is at most $e^{-2\tau}$. Take the top eigenfunction $f$ with integral one, possible by the same gap on mean-zero test functions. Write $z=P^{1/2}f$. From $\rho z=P(1-K)z$,
$$
 u=\int Kz\,d\sigma,\qquad z=1-R_u Kz,
$$
where $R_u$ has multipliers $p_\ell/(1-u-p_\ell)$ at degrees $\ell\ge1$, zero at zero, with $p_\ell=e^{-\tau\ell(\ell+1)}$.

By the addition theorem the kernel sup norm of $R_0$ is at most its diagonal
$$
 M(\tau)=\sum_{\ell\ge1}\frac{2\ell+1}{e^{\tau\ell(\ell+1)}-1}.
$$
It is $O(h^{-1}\log(1/h))$ by splitting at $\tau^{-1/2}$. Since $1-u-p_\ell\ge(1-p_\ell)/2$, the kernel change for $R_u$ is $O(m/\tau^2)=O(1)$ by summing $(2\ell+1)p_\ell/(1-p_\ell)^2\le(2\ell+1)/(\tau\ell(\ell+1))^2$. The same series bounds $\|f-1\|_2^2$ by $O(m^2\|z\|_\infty^2/\tau^2)$, using the eigenfunction equation with numerator $\sqrt{p_\ell}$ and the degree projection of $Kz$ of norm at most $\sqrt{2\ell+1}\,m\|z\|_\infty$. Here $z$ is smooth by heat regularization and $\|z\|_\infty\le 2$ by the kernel bound. Thus the total constant-vector spectral mass away from $\rho$ is $O(h^2)$, giving $\mathbb E V_h(nm)=\rho^n+O(h^2)$ uniformly even at very early times.

Within the cap $R_0(x,y)=M(\tau)+O(1)$ since $|1-P_\ell(\cos d(x,y))|\le O(h^2\ell^2)$ by the polynomial Markov inequality for Legendre polynomials, and $\sum(2\ell+1)\ell^2 p_\ell/(1-p_\ell)=O(\tau^{-2})$ by the same split. Iterating the equation for $z$ once therefore gives
$$
 u=m-m^2 M(\tau)+O(h^4\log^2(1/h)).
$$
The remainder uses $\|R_u K\|_{\infty\to\infty}=O(h\log(1/h))$. Exponentiation gives $e^t\mathbb E V_h(t)=1+tmM(\tau)+O_T(h^2\log^2(1/h))$.

## Finite part of the return sum

Let $F(v)=v/(e^v-1)$ and $G(v)=(F(v)-\mathbf1_{v\le1})/v$. Then
$$
 \tau M(\tau)=\sum_{\ell(\ell+1)\le1/\tau}\left(\frac1\ell+\frac1{\ell+1}\right)
 +\sum_{\ell\ge1}\tau(2\ell+1)G(\tau\ell(\ell+1)).
$$
The harmonic sum gives $\log(1/\tau)+2\gamma-1+O(\sqrt\tau)$. The second sum differs from $\int_0^\infty G(v)dv$ by $O(\sqrt\tau)$. Indeed for $g(x)=\tau(2x+1)G(\tau x(x+1))$ on $x\ge0$, the unit-mesh error is bounded by its total variation. The product rule bounds this by
$$
 2\tau\int_0^\infty |G(\tau x(x+1))|dx+
 \int_0^\infty\sqrt{\tau^2+4\tau v}\,|dG|(v)=O(\sqrt\tau)
$$
because $G$ extends smoothly at zero, has one jump and decays exponentially with its derivative at infinity. Finally $\int_0^\infty G=\lim_{\eta\downarrow0}[\log\eta-\log(1-e^{-\eta})]=0$. Substitution proves the claimed centering, and linear interpolation preserves the uniform error.
