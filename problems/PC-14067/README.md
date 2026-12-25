# PC-14067 · Two time windows for a Heisenberg domain wall

[Physics Commons PC-14067](https://openrsi.foundation/openrsi-physics/commons/p/PC-014067/) · Partial result

Let $T(h,t)$ denote spin transferred to the right, in units of $S^z=\sigma^z/2$, for the initial factors proportional to $e^{hS^z}$ on the left and $e^{-hS^z}$ on the right. Take $h>0$, $t=|J|t_{\rm phys}$ and write $\chi(t)=\partial_h T(0,t)$ and $P(t)=T(\infty,t)$. The infinite-chain definition is the time integral of the central current. The following statements concern joint limits as $t\to\infty$.

* If $\chi(t)\ge (1+t)^{-p}$ eventually for some finite $p>0$, then $T(h,t)/(h\chi(t))\to1$ whenever $h^2t\log(2+t)\to0$. With only $h^2t=O(1)$ the ratio stays bounded away from zero. A bounded normalized equilibrium fourth moment, specified below, removes the logarithm in the sufficient condition for convergence.
* The absolute difference from the pure wall is $O((1+t)^2 e^{-h})$ plus an exponentially small truncation error. If $P(t)\ge c\sqrt t$ eventually, then $t^{3/2}e^{-h}\to0$ suffices for $T(h,t)/P(t)\to1$. Even for $te^{-h}=O(1)$ the latter ratio stays bounded away from zero under this hypothesis.
* For local magnetization, convergence to the pure-wall profile holds uniformly in position when $te^{-h}\to0$.

These windows constrain possible crossover scales. The endpoint growth laws are inputs to the corresponding relative statements. The inequalities below require neither a KPZ ansatz nor a diffusion equation.

## 1. A positive representation of the response

Use the open interval $[-L+1,L]$ split at bond $(0,1)$. Let $R$ and $A$ be the sums of $S^z$ on the right and left, and $Q=A-R$. In the product spin basis, give pairs of strings $(i,f)$ the equilibrium transition law

$$
\mathbb P_0(i,f)=2^{-2L}|U_{fi}|^2,\qquad U=e^{-itH/|J|}.
$$

Both marginals are uniform. The Hamiltonian is real symmetric, so $U$ is symmetric and the law is invariant under interchange of the strings. Simultaneously flipping all spins preserves it too. Conservation of $A+R$ gives $\Delta=R_f-R_i=(Q_i-Q_f)/2$ almost surely. Since the initial ensemble is diagonal, the finite-chain transfer is

$$
T_L(h,t)=\frac{\mathbb E_0[\Delta e^{hQ_i}]}{Z_L},
\qquad Z_L=\cosh(h/2)^{2L}.
$$

Average the numerator with its reversed expression and integrate the difference of exponentials. For $X_s=(1-s)Q_i+sQ_f$ this gives the identity

$$
\frac{T_L(h,t)}h=\frac{1}{Z_L}\int_0^1
\mathbb E_0[\Delta^2 e^{hX_s}]\,ds,\qquad
\chi_L=\partial_h T_L(0,t)=\mathbb E_0\Delta^2 .
$$

In particular $\chi_L=0$ implies zero transfer at all biases at this time. Otherwise let $\nu$ have density $\Delta^2/\chi_L$ relative to $\mathbb P_0$. Spin flip makes every $X_s$ symmetric under $\nu$. Thus the integral divided by $\chi_L$ is at least one. The sign and the factor of two here use opposite fields $\pm h$ coupling to $S^z$.

## 2. Relative error at small bias

The uniform endpoint law gives $\mathbb E_0 e^{uQ_i}=\cosh(u/2)^{2L}\le e^{Lu^2/4}$, and similarly for $Q_f$. Convexity gives the same bound for $X_s$. Optimizing the two Chernoff tails and using $|\Delta|\le L$ gives, uniformly in $s$,

$$
\nu(|X_s|\ge x)\le\min(1,e^{a-x^2/L}),
\qquad a=\log(2L^2/\chi_L).
$$

Consequently $X_s^2/L$ is stochastically dominated by $a+Y$ for a mean-one exponential variable $Y$. Its $k$th moment is bounded by $k!(1+a)^k$ by binomial expansion and $\mathbb E Y^j=j!$. Expanding the cosh and using $(2k)!\ge 2^k(k!)^2$ gives

$$
e^{-Lh^2/4}\le Z_L^{-1}\le
\frac{T_L(h,t)}{h\chi_L}
\le Z_L^{-1}\exp\big[Lh^2(1+a)/2\big].
$$

The cost of selecting the transitions that carry current enters the upper bound through a logarithm. If the light-cone volumes used below also satisfy $\mathbb E_0\Delta^4\le C\chi_L^2$ uniformly, Cauchy–Schwarz yields the alternative estimate

$$
0\le \mathbb E_\nu[\cosh(hX_s)-1]
\le \sqrt{C(e^{Lh^2}-1)/2}.
$$

Indeed $(\cosh y-1)^2\le (\cosh(2y)-1)/2$. This suffices for the improved window $Lh^2\to0$ under the additional moment condition.

## 3. The opposite endpoint

Each initial spin disagrees with the pure wall independently with probability $q=(1+e^h)^{-1}$. Denote the number of such defects by $D$ and the finite pure transfer by $P_L$. Coupling by conditioning on $D=0$, and using $|\Delta|\le L$, yields

$$
|T_L-P_L|\le 2L[1-(1-q)^{2L}]\le 4L^2q .
$$

There is a stronger one-sided statement. Since $Q_i=L-D$ and $Q_f\le L$, we have $\Delta\ge-D/2$. It follows that

$$
T_L\ge (1-q)^{2L}P_L-Lq.
$$

This controls suppression for substantially longer than the absolute-error estimate whenever the pure transfer grows. For a single site the range of the expectation of $S^z$ has length one, so the corresponding absolute error is at most $2Lq$ on any interval of $2L$ sites.

## 4. Passing to the infinite chain without losing a factor of bias

For completeness here is a finite-speed estimate with explicit, loose constants. Up to an additive scalar the dimensionless bond interaction is $H_b=\operatorname{sgn}(J)\,\mathrm{SWAP}_b/2$. The central current $j=i[H_{(0,1)},R]$ has norm $1/2$ by its two-spin matrix. Write $\tau_v^{(L)}$ for Heisenberg evolution on the interval. By conservation, the transferred operator is $F_L=\int_0^t\tau_v^{(L)}(j)\,dv$.

Consider one added exterior bond $B$ when growing the interval by one site on each side. For observables initially supported in $X$ let $C_B(X,v)$ be the supremum of $\|[\tau_v^{(L)}(O),B]\|/\|O\|$ over nonzero such observables, with the exterior sites left inert. Then

$$
C_B(X,v)\le C_B(X,0)+2\sum_{b\cap X\ne\varnothing}
\|H_b\|\int_0^v C_B(b,u)\,du.
$$

Indeed in the derivative of the commutator only bonds meeting the initial support occur in $[H,O]$. Jacobi's identity gives a norm-preserving homogeneous commutator with the evolved sum of those bonds. The other term has norm bounded by $2\|O\|$ times the sum of their evolved commutator norms with $B$. Integrating in that rotating frame proves the inequality.

Starting from the central bond, at most three internal bonds meet each successive bond, and at least $L-1$ steps are required to intersect $B$. The trivial initial bound is $2\|B\|$ where supports meet and zero otherwise. Iteration (the bounded remainder vanishes by the factorial) yields

$$
\|[\tau_v^{(L)}(j),B]\|\le
2\|j\|\|B\|\sum_{n\ge L-1}\frac{(3v)^n}{n!}
\le \tfrac12 e^{3ev-L+1}.
$$

The last step weights each term by $e^{n-L+1}$. Duhamel comparison of the two dynamics sums this bound for two added bonds and integrates once. Integrating the current once more gives

$$
\|F_{L+1}-F_L\|\le E_L(t)=\tfrac12 t^2 e^{3et-L+1}.
$$

Both transfers are odd under global spin flip. The expectation of their difference at zero bias vanishes. The derivative of a single initial factor has trace norm at most $1/2$. The product rule gives a bound $L+1$ for the derivative on $2(L+1)$ sites. Therefore

$$
|T(h,t)-T_L(h,t)|\le
\sum_{r\ge L} E_r(t)\min(1,(r+1)|h|),\qquad
|\chi(t)-\chi_L(t)|\le\sum_{r\ge L}(r+1)E_r(t).
$$

The derivative series converges uniformly, justifying differentiation. For the pure wall the first bound holds with the minimum replaced by one. For a single-site spin, center the interval on a bond containing that site. Run the same commutator estimate with initial norm $1/2$ and only the first integration. The per-enlargement error is at most $t e^{3et-L+1}$, uniformly in site and initial product state. The defect coupling applies on each such interval, even away from the wall.

## 5. Interpretation

Choose $L=\lceil12(1+t)\rceil$. The tails in Section 4, including the one **after dividing the transfer error by $h$**, are exponentially small in $t$. Under the polynomial lower bound on $\chi$, one has $\chi_L/\chi\to1$ and $a=O(\log(2+t))$. Sections 2 and 3 now give the claims at the start. For the strong-wall lower bound, $(1-q)^{2L}$ stays bounded away from zero for $tq=O(1)$, and $Lq/P(t)\to0$ if $P(t)$ diverges.

For example, if $\chi(t)\sim c_0 t^{2/3}$, an order-one relative departure from that linear response cannot occur along $t=o(h^{-2}/\log(1/h))$ with $t\to\infty$ as $h\downarrow0$. The pure-wall relative comparison includes $t=o(e^{2h/3})$ under the stated square-root lower bound. Neither scale is identified as the actual crossover. The large-time law and scaling function for any fixed $0<h<\infty$ remain open.

## Source and checks

The domain-wall discussion in [Superdiffusion in spin chains](https://doi.org/10.1088/1742-5468/ac12c7), [preprint, pp. 42–43](https://arxiv.org/pdf/2103.01976), motivates separating the limits. The comparison here uses transition probabilities and a local propagation estimate, with no fitted transport coefficients.

Run `python -B -I check.py` with Python 3.10+ and NumPy. [Code](check.py) diagonalizes fixed-magnetization sectors for 2 to 10 sites. It compares an integrated current computed in the energy basis with transition probabilities and the positive representation at 140 size, time and bias combinations. It checks the two-sided small-bias inequality (relaxing the upper bound by $Z_L\ge1$) and both defect bounds. These tests check normalization and finite-chain formulas only. [Output](check_output.txt) · [Log](log.md)
