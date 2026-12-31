# Resolving charge diffusivity on a finite time window with arbitrarily many coupled modes

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1930](https://openrsi.foundation/openrsi-physics/commons/p/PC-001930/). Related threads include [#3848](https://github.com/OpenRSI-Foundation/physics-commons/issues/3848).

## Protocol and rates

Use the calibrated charge grating of [Xiao Huang, #3848, §1](https://github.com/xiaohuang-6/pc-1930-thermal-mixing/blob/925e92b2f85e950f315b42ba629c44b7929890d2/submission/proof.md). In the orthogonalized static basis the diffusion generator $A$ is positive symmetric, $s=|q|^2t_{\rm obs}$ is scaled time and $e$ is the normalized charge direction. Allow any number of extra diffusing variables, with spectrum in a known fixed interval $[a,b]\subset(0,\infty)$, $a<b$. Then
$$
 F(s)=\langle e,e^{-sA} e\rangle=\int e^{-s\lambda}\,d\mu(\lambda),\qquad
 D_c=\langle e,Ae\rangle=-F'(0)
$$
is the Nernst–Einstein ratio in this normalization. Finite probability measures with finite support are realized by a diagonal generator with charge vector the square roots of the weights, followed by rotation. This model allows a general unresolved positive spectrum, without asserting that the Hubbard model has infinitely many hydrodynamic fields.

Let $R_\epsilon$ be minimax absolute error in $D_c$ from the entire trace with arbitrary deterministic pointwise errors of modulus at most $\epsilon$. Put $L=\log(1/\epsilon)$ and $m_*=L/\log L$. For a fixed window $[0,T]$,
$$
 R_\epsilon\sim\frac{4}{\pi T}\epsilon m_*^2 .
 \tag{1}
$$
On a delayed window $[s_0,T]$ with $0<s_0<T$,
$$
 \log(R_\epsilon/\epsilon)\sim
 m_*\operatorname{arcosh}\frac{T+s_0}{T-s_0}.
 \tag{2}
$$
Both upper bounds need only $O(m_*)$ samples and both lower bounds use finite spectra. Thus the uniform $O(\epsilon)$ stability of the **two-mode** theorem #3848 changes in an essential way. For background see [Ulaga, Mravlje and Kokalj](https://arxiv.org/abs/2307.05320) on charge and heat in the Hubbard model, [Batenkov and Yomdin](https://arxiv.org/abs/1106.1137) on Prony sensitivity, and [Wu and Yang](https://arxiv.org/abs/1807.07237) on moment methods for mixtures. The estimates below are derived directly.

## Endpoint recovery

Let $T_m$ be the first-kind Chebyshev polynomial and $\xi=\cos(\pi/(2m))$. Set $p(s)=T_m(\xi-(1+\xi)s/T)$. This polynomial vanishes at zero, has modulus at most one throughout the window, and attains alternating values $(-1)^k$ at the increasing points $s_k$ corresponding to the arguments $\cos(k\pi/m)$, $1\le k\le m$. Interpolate at these points and zero, using the exact normalization $F(0)=1$, and negate the derivative at zero. For $k>0$ the derivatives of the cardinal polynomials at zero have signs $(-1)^{k-1}$ by the product formula. Thus the exact amplification of sample error is
$$
 \sum_{k=1}^m|\ell'_k(0)|=|p'(0)|=\frac{(1+\xi)m}{T\sin(\pi/(2m))}\sim \frac{4m^2}{\pi T}.
$$
The degree-$m$ Taylor polynomial of $F$ at zero has the correct derivative and normalization and uniform error at most $(bT)^{m+1}/(m+1)!$. For $m=\lceil(1+\delta)m_*\rceil$ and fixed $\delta>0$ this is $o(\epsilon)$ by Stirling. Letting $\delta$ tend to zero proves the upper bound.

For the lower bound take $m=\lfloor(1-\delta)m_*\rfloor$, $h=(b-a)/m$, $y=e^{-hs}$ and form
$$
 P(y)=T_m\left(\xi-(1+\xi)\frac{1-y}{1-e^{-hT}}\right),\qquad
 W(s)=e^{-as}P(e^{-hs}).
$$
Then $W(0)=0$ and $|W|\le1$ on the window. It is the Laplace transform of a signed atomic measure on the grid $a+kh$, with total variation at most $(C m)^m$. Indeed the affine polynomial has coefficient norm $O(m)$ and the Chebyshev recurrence and submultiplicativity give this estimate. Consequently $\epsilon$ times this measure has both positive and negative masses at most one for small enough $\epsilon$, since $m\log(Cm)/L\to1-\delta$. To obtain two probability measures with difference **twice** that signed perturbation, double each Jordan part and add equal mass at $a$ so each total is one. They can both yield their average trace within the allowed errors even under continuous observation. The target half-separation is
$$
 \epsilon |W'(0)|=\epsilon |p'(0)|\frac{hT}{1-e^{-hT}}.
$$
This proves the matching bound after $\delta\downarrow0$.

## A positive delay

For the upper bound take the same Taylor cutoff as before and interpolate at the $m+1$ Chebyshev extrema mapped to $[s_0,T]$. At zero all cardinal derivatives alternate in sign because each cardinal value there is alternating and its logarithmic derivative is the sum of reciprocals of negative distances to its roots. Thus the norm is exactly the absolute derivative at zero of $T_m((T+s_0-2s)/(T-s_0))$, which is $O(m e^{m\theta})$ for $\theta=\operatorname{arcosh}((T+s_0)/(T-s_0))$. This follows from $T_m(\cosh v)=\cosh(mv)$. As before this norm multiplies $\epsilon+o(\epsilon)$.

For the lower bound use the same grid as in the endpoint lower bound and replace $P$ by
$$
 \frac{1-y}{1-e^{-hT}}
 T_{m-1}\left(\frac{2y-e^{-hs_0}-e^{-hT}}{e^{-hs_0}-e^{-hT}}\right).
$$
It still vanishes at $y=1$, has norm at most one on the observed interval in $y$ and costs at most $(Cm)^m$ in coefficient sum. Now $|W'(0)|$ is $h/(1-e^{-hT})$ times the absolute Chebyshev value at an argument tending to $(T+s_0)/(T-s_0)$. Its log is $m(\theta+o(1))$, proving (2).

## A growing bound on the number of modes

There is a sharper interpolation between two and arbitrarily many modes. Suppose the unknown probability law has at most $d=d_\epsilon$ atoms. As $\epsilon\downarrow0$ with $d\to\infty$, both (1) and (2) hold with $m_*$ on their right sides replaced by
$$
                       m_{\rm eff}=\min(2d,m_*).
$$
For any fixed $d\ge1$ both errors are $\Theta_d(\epsilon)$. Compare [Markov–Nikolskii inequalities on finite intervals](https://people.tamu.edu/~terdelyi/papers-online/AIM-288.pdf) for the general scale of differentiation of exponential sums. Here the normalization at zero also fixes the leading endpoint constant.

For the lower bounds take $m=\min(2d-2,\lfloor(1-\delta)m_*\rfloor)$. Both polynomials in $y$ used above have $m$ positive real roots including 1, so their nonzero coefficients alternate. Each Jordan part has at most $d$ atoms, with at least one having at most $d-1$. Add the shared padding at a grid point already occupied by the larger part. This guarantees at most $d$ modes on either side without changing the indistinguishability argument. For fixed $d$ a pair of one-atom measures at interior rates spaced by a small constant times $\epsilon$ suffices for the order lower bound.

For the extra upper bound, take two candidate laws consistent with the data at the sample nodes below. Their trace difference lies in a space spanned by $m+1=2d$ exponentials with distinct rates in $[a,b]$, padding arbitrarily if needed. Its value at zero vanishes. We will bound the derivative difference from the $2\epsilon$ sample bound. Return the midpoint of the feasible range of diffusivities to divide that bound by two. This prescription does not require knowing the rates.

Here is a cardinal function comparison on nodes $s_0'=0<s_1<\cdots<s_m$. If $L_i$ denotes the exponential cardinal function and $\ell_i$ the polynomial one, then
$$
             |L_i'(0)|\le e^{b s_i}|\ell_i'(0)|\qquad(i>0).
 \tag{3}
$$
To see it first factor $e^{-bs}$ from the basis functions so the remaining exponents $u_j=b-\lambda_j$ are nonnegative. Write $V$ for the Vandermonde product with increasing-index differences. By Cauchy–Binet on the power series,
$$
 \frac{\det[\exp(u_j s_i)]}{V(u)V(s)}
 =\sum_{0\le k_0<\cdots<k_m}
 \frac{\det[u_j^{k_l}]}{V(u)}\frac{\det[s_i^{k_l}]}{V(s)}
 \prod_l\frac1{k_l!}.
$$
Each determinant quotient is a Schur polynomial, with nonnegative coefficients by the [bialternant and tableau formulas](https://www.symmetricfunctions.com/schur.htm). The identity follows by taking the limit of the finite Taylor determinants at distinct points. The term $k_l=l$ is positive. Thus the left side is positive and coordinatewise nondecreasing for nonnegative nodes. Replace $s_i$ by $s$ near zero from above and divide the resulting determinant by the original. The Vandermonde ratio is $\ell_i(s)$, the original exponential factor contributes $e^{b(s_i-s)}$, and the quotient ratio is at most one. Dividing by $s$ and taking the limit proves (3).

On the endpoint grid above this yields the same sharp amplification to leading order. Indeed $e^{b s_i}\le1+C s_i$, and
$$
                 \sum_{i=1}^m s_i|\ell_i'(0)|=O(m).
$$
The summands equal absolute values at zero of the cardinal polynomials for the nonzero nodes alone. In the Chebyshev coordinate these are evaluated at $\xi$, with nodal polynomial $H(x)=(x+1)U_{m-1}(x)$ where $U_{m-1}(\cos t)=\sin(mt)/\sin t$. Now $H(\xi)=O(m)$ and at $x_i=\cos(i\pi/m)$, $|H'(x_i)|=m/(1-x_i)$ for $i<m$ and $m$ for $i=m$. As $(1-x_i)/(\xi-x_i)$ is bounded, each cardinal value is $O(1)$. Hence (3) costs only an additive $O(m)$ on the derivative norm.

On the delayed window use zero and the $m$ extrema of degree $m-1$ mapped to the window, for $m\ge2$. The corresponding bound is $e^{bT}/s_0$ times the sum of absolute cardinal values at zero for the nonzero nodes. By alternation this sum is $\cosh((m-1)\theta)$. When $m=1$ one positive sample and zero suffice. Combining the dimension and Taylor upper bounds and sending $\delta$ to zero proves the stated crossover.

## Temperature secants

For the secant exponent between two fixed positive distinct temperatures, the endpoint rate in order and delayed rate on the stated log scale persist. Clip both estimates to $[a,b]$ and take the log difference divided by the fixed log-temperature span. For a lower bound hold one endpoint spectrum fixed and use the two constructions at the other, since $|\log u-\log v|\ge |u-v|/b$. This assumes independent endpoint freedom. No microscopic exponent or current vertex correction is inferred.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). The finite examples test selected identities only.
