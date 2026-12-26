# PC-6882 · A memory criterion using the initial impulse response

**Partial result.** Above the mode-coupling temperature, a positive limiting overlap with the Gibbs starting point requires a nonvanishing response to an impulse at time zero, at least along a subsequence. Conversely, such a response suffices if the overlap has a limit. There is a quantitative lower bound on the fraction of the overlap that must be supplied by the early history, and a finite-time bound on the part that can be regenerated without the initial impulse. These statements concern the exact dynamical mean-field equations. They do not locate the transition or establish that the response has a plateau at any particular temperature.

The issue is cancellation. The identity for the impulse in [Folena, Franz and Ricci-Tersenghi, Appendix C](https://arxiv.org/pdf/1903.01421) subtracts a positive preparation term from the overlap. That identity by itself allows complete cancellation in the limit. The two-time covariance gives an additional constraint. The new comparison below rules out complete cancellation above the mode-coupling threshold. It does not require the one-scale aging approximation. See also the proposed transition in [the numerical renormalization study, Table I](https://arxiv.org/pdf/2504.06849), the response plateau in [the long-time DMFE study, Fig. 2](https://arxiv.org/pdf/2504.12367), and [the random-start phase diagram](https://arxiv.org/pdf/2608.20623).

## 1. Hypotheses and exact identities

Use the normalization of [Eq. (7)](https://arxiv.org/pdf/2504.06849) for a high-temperature preparation at $T$ followed by descent at zero temperature. Set $\beta=1/T$, and take
$$
 F(x)=f'(x)=\sum_{n\ge1} b_n x^n,\qquad b_n\ge0,\qquad
 T_d^2=\sup_{0<x\le1}\frac{(1-x)F(x)}x .
$$
Only finitely many coefficients are nonzero. This is the zero-field class with no linear term in $f$. The definition of $T_d$ is the usual mode-coupling criterion from the first nonzero plateau of $x/(1-x)=F(x)/T^2$. The estimates below use this explicit supremum. They do not address a random field requiring different preparation equations.

Let $C$ be the physical continuous correlation kernel with $C(t,t)=1$, and $R$ the retarded response with $R(s,s)=1$. Write
$$
 c_t=C(t,0),\quad r_t=R(t,0),\quad K(t,s)=F'(C(t,s))R(t,s).
$$
For fixed final time coordinates the equations for $t\ge s$ are
$$
\begin{aligned}
 \partial_t R(t,s)&=-\mu_t R(t,s)+\int_s^t K(t,v)R(v,s)\,dv,\\
 \partial_t C(t,s)&=-\mu_t C(t,s)+\int_0^t K(t,v)C(v,s)\,dv\\
 &\quad+\int_0^s F(C(t,v))R(s,v)\,dv+\beta F(c_t)c_s .
\end{aligned}
$$
Here $\mu_t$ fixes the unit diagonal and is locally bounded. On any finite time triangle both kernels are strictly positive. Indeed until any first zero all source terms after the diagonal damping are nonnegative. The homogeneous lower bound $\exp(-\int_s^t\mu_v\,dv)$ excludes that zero by compactness. In particular
$$
 R(t,s)r_s\le r_t\le c_t,\qquad
 c_t=r_t+\beta\int_0^t R(t,v)F(c_v)\,dv . \tag{1}
$$
For the first inequality keep the history before $s$ as an additional nonnegative forcing in the equation for $r_t$. The last identity is variation of constants in the equation for $c_t$.

We will also use the full covariance identity
$$
 C(t,u)=c_t c_u+
 \int_0^t\int_0^u R(t,s)R(u,v)F(C(s,v))\,dv\,ds . \tag{2}
$$
One verification is to fix the actual $K,\mu,F(C)$ and evolve a scalar variable $Y$ from an independent standard normal initial value with drift $-\mu Y+\int K Y$, preparation force $\beta F(c_t)Y(0)$ and independent centered Gaussian forcing of covariance $F(C)$. The latter is positive semidefinite by the nonnegative Taylor coefficients. The solution is $c_t Y(0)+\int R(t,s)\eta_s ds$. Its covariance has the same triangular evolution as $C$, with the same source. On the diagonal both derivatives along $t=u$ are twice the corresponding one-sided evolution. Uniqueness follows from the supremum norm integral inequality on any finite square, using symmetry below the diagonal. This proves (2) without any late-time factorization of the kernels.

## 2. An early contribution that cannot vanish

Assume $0<T_d<T<\infty$ and $c_t\to q$. For a deterministic cutoff $S<t$ put
$$
 E_t(S)=r_t+\beta\int_0^S R(t,s)F(c_s)\,ds,\qquad
 E_*=\lim_{S\to\infty}\limsup_{t\to\infty}E_t(S).
$$
This order of limits isolates an actual finite early window, not a fraction of the age. The limit exists by positivity and $E_t(S)\le c_t$. Then
$$
 E_*\ \ge\ q\left(1-\frac{T_d}{T}\right).
 \tag{3}
$$
More precisely for $q>0$ define
$$
 m=\lim_{S\to\infty}\inf_{t,u\ge S} C(t,u),\qquad
 T_{\rm pair}=\frac{F(q)}{q}\sqrt{\frac{m-q^2}{F(m)}} .
$$
One may replace $T_d$ in (3) by $T_{\rm pair}\le T_d$. The infimum includes pairs separated by arbitrarily many time scales.

**Proof.** Equation (2) gives $q^2\le m\le1$. Write $m_S=\inf_{t,u\ge S} C(t,u)$, $b_S=\sup_{s\ge S}c_s$ and $h_t(S)=\int_S^t R(t,s)\,ds$. Positivity in (1) and (2) gives
$$
 h_t(S)\ge T\frac{c_t-E_t(S)}{F(b_S)},\qquad
 C(t,u)\ge c_t c_u+F(m_S) h_t(S)h_u(S).
$$
Take the joint lower limit as $t,u\to\infty$ at fixed $S$, then increase $S$. Thus
$$
 m\ge q^2+F(m)T^2 (q-E_*)^2/F(q)^2.
$$
This proves the sharper bound. To eliminate $m$, set $z=q^2/m$. The feature vectors with entries $\sqrt{b_n}m^{n/2}$ and $\sqrt{b_n}z^{n/2}$ give $F(q)^2\le F(m)F(z)$. Therefore
$$
 T_{\rm pair}^2\le(1-z)F(z)/z\le T_d^2 .
$$
For $q=0$ (3) is automatic. For a genuine mixture with two different powers and a unique interior maximizer $z_d$, equality in the two algebraic upper bounds requires $q=m=z_d$.

**Consequence.** For every fixed $S$, (1) gives
$$
 E_t(S)\le r_t\left(1+\beta\int_0^S F(c_s)/r_s\,ds\right).
 \tag{4}
$$
The parenthesis is finite, even when large. A positive $q$ therefore implies $\limsup r_t>0$ by (3). The converse follows from $r_t\le c_t$. If $r_t$ has a limit, it is positive exactly when $q$ is positive. In the absence of a response limit one cannot replace the upper limit by a lower one by this argument. Nor is (3) a bound of the same size on $r_t$ alone.

For $f=(x^3+x^4)/2$ the maximizing point is $(1+\sqrt{37})/12$ and $T_d=0.805165922\ldots$. For example at $T=1.0377 T_d$, **if** there is a nonzero plateau, at least $3.63\%$ of it must be accounted for in the sense of (3). This number does not presume the fitted temperature is the true onset.

## 3. An independent finite-depth bound

The following gives a finite-time diagnostic even when $c_t$ has no known limit. To measure the part of the overlap that can be rebuilt through $k$ recursive uses of the preparation force, define
$$
 g_0(t)=c_t,\quad g_{k+1}(t)=\beta\int_0^t R(t,s)F(g_k(s))\,ds,
 \qquad z_0=1,\quad z_{k+1}=\frac{F(z_k)}{T^2+F(z_k)}.
$$
All integrations use the **original** response kernel. Then
$$
 0\le g_{k+1}\le g_k,\qquad
 \sup_t g_k(t)\le\sqrt{z_k},\qquad
 c_t\le \sqrt{z_k}+r_t\sum_{j=0}^{k-1}\frac{(\beta F'(1)t)^j}{j!}.
 \tag{5}
$$
In particular, above $T_d$ the part with no pulse contribution down to depth $k$ goes to zero uniformly in the observation time. With $b_1=0$ this is eventually at least doubly exponential in $k$. The time-dependent multiplier in (5) prevents reading off a uniform response plateau from (5) alone.

To prove the middle inequality, use the Hilbert space with orthonormal basis indexed by finite ordered trees. The leaf is $e$, and a root with $n$ ordered children represents the corresponding tensor product of subtrees. Keep arities for which $b_n>0$. In this space define
$$
 \Phi(x)=\bigoplus_n\sqrt{b_n}\,x^{\otimes n},\qquad
 X_t=c_t e+\int_0^t R(t,s)\Phi(X_s)\,ds .
$$
The squared norm of $X_t$ equals one and $\langle X_t,X_u\rangle=C(t,u)$. Indeed, truncate the recursion by starting with $c_t e$. Each iterate gives the projection to trees through one greater depth. By (2) the Gram kernels increase and are bounded entrywise by $C$. Their limiting integral equation is (2) with the limiting kernel in $F$. The same equation has a unique bounded solution in $[0,1]$ by the Lipschitz constant $F'(1)$ and the finite-square integral inequality. This also shows that every coefficient is nonnegative.

Construct unit test vectors $W_0=e$ and
$$
 W_{k+1}=\sqrt{z_{k+1}}\left[e+\frac{T}{F(z_k)}\Phi(\sqrt{z_k} W_k)\right].
$$
Their normalization follows from $\|\Phi(\sqrt{z_k}W_k)\|^2=F(z_k)$. Inductively $\sqrt{z_k}\langle X_t,W_k\rangle\ge g_k(t)$. The next inner product multiplied by $\sqrt{z_{k+1}}$ is at least
$$
 z_{k+1}\left(c_t+T^2 g_{k+1}(t)/F(z_k)\right)\ge g_{k+1}(t),
$$
since $g_{k+1}\le c_t$ by (1) and monotonicity. Cauchy–Schwarz proves the claim. Finally $c_t-g_{k+1}(t)\le r_t+\beta F'(1)\int_0^t R(t,s)(c_s-g_k(s))ds$. Iterate using $R(t,s)r_s\le r_t$ to obtain the factorial bound in (5). The scalar map for $z_k$ lies strictly below the identity on $(0,1]$ exactly for $T>T_d$ when the maximum is interior. This explains why the same temperature enters two different constraints.

The tree form gives an additional observation. Every fixed tree coefficient of $X_t$ is bounded by a tree-dependent constant times $c_t$. This is immediate at a leaf. At arity $n$ bound the product of child coefficients by a constant times $c_s^n$ and use $\beta b_n\int R(t,s)c_s^n ds\le c_t$. Consequently $c_t\to0$ implies weak convergence of $X_t$ to zero and $C(t,s)\to0$ uniformly for $s$ in compact time windows, since $s\mapsto X_s$ is norm continuous. This uses $0<\beta<\infty$.

**How fast does the scalar certificate improve?** For the benchmark take $z_d=(1+\sqrt{37})/12$, fix $0<z_{\rm cut}<z_d$ and let $N(T)$ be the first depth with $z_k<z_{\rm cut}$. Then
$$
 \lim_{T\downarrow T_d}\sqrt{T^2-T_d^2}\,N(T)=
 \frac{\pi}{A\sqrt{B}}=4.828629\ldots,\qquad
 A=\frac{z_d}{T_d^2+F(z_d)},\quad B=6z_d-\tfrac12 .
$$
In fact, for $\tau=T^2-T_d^2$, $h(z)=(1-z)F(z)/z$, the exact step down is $z(\tau+h(z_d)-h(z))/(T^2+F(z))$. On $|z-z_d|\le\delta$ this is $A(\tau+B(z-z_d)^2)$ times $1+O(\delta+\tau)$. During any such step the denominator in $dz/(\tau+B(z-z_d)^2)$ changes by a relative $O(\delta+\tau)$. Integrating over the steps thus counts them up to the factor $A(1+O(\delta+\tau))$. Entry from above cannot skip the interval as the update is increasing and its step at the upper boundary is $O(\delta^2+\tau)$. Similarly the final overshoot changes the integral by a bounded amount at fixed $\delta$. The number of steps away from this neighborhood above the cutoff stays bounded at fixed $\delta$. The elementary arctangent integral gives the result by taking $\tau\downarrow0$ and then $\delta\downarrow0$. This concerns the depth in (5), not a relaxation time or a critical exponent at the proposed higher onset temperature.

## 4. Interpretation and checks

The equivalence in §2 reduces a true onset in the stated temperature range to the appearance of an impulse at arbitrarily late times. It does not assert a closed equation for that impulse independent of the rest of the evolution. The finite-depth bound cannot control the physical time at which the propagation through a finite number of generations occurs. The dichotomy for the benchmark and the vanishing exponent remain open here.

Run `python -B -I -X utf8 check.py` with one BLAS thread. The [tests](check.py) use projected time steps solely to cross-check the covariance and response identities, independently assembling the propagated Gram matrix and the noise coefficients. The scalar iteration and the interpolation bound are checked separately. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
