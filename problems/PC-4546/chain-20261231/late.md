# A uniform bound on the amount of time below a number-entropy threshold

Use the definitions and finite-block estimates in [the main note](README.md). Time is in exchange units and entropy in nats. The result below strengthens the interval assertion there and controls exceptional times even if they are scattered through the interval.

**Theorem 3.** Write $H_w=\exp[(\log w)^2/2500]$ and
$$
 \begin{aligned}
 c(x)&=|x|/\sqrt{1+x^2},\\
 L(c,z)&=\int_0^{2\pi} h\left(\frac{1+cz+\sqrt{(1-c^2)(1-z^2)}\cos\theta}{2}\right)\frac{d\theta}{2\pi},\\
 C_*&=\frac14\int_{\mathbb R}\min_{0\le z\le1} L(c(x),z)\,dx .
 \end{aligned}
$$
Then $0.71752<C_*<0.71753$ by the interval check in §4, with an independent elementary certificate $0.70629<C_*\le G+\pi/2-3/2$ in §3. For every $\gamma<C_*$ there exist finite $K_\gamma,w_\gamma$ such that
$$
 \sup_{a\ge0}\big|\{t\in[a,a+H_w]:w\,s_w(t)\le\gamma\}\big|
 \le K_\gamma\qquad(w\ge w_\gamma).
$$
Here $|\cdot|$ is Lebesgue measure. In particular for **any** $T_0(w)\to\infty$,
$$
 \liminf_{w\to\infty}\inf_{a\ge0,\ T\ge T_0(w)}
 \frac wT\int_a^{a+T}s_w(t)\,dt\ge C_*.
$$
Indeed cover an interval by $\lceil T/H_w\rceil$ windows. Its fraction of low-entropy times is at most $K_\gamma(1/T+1/H_w)$. This does not bound the number of separate visits to low entropy, rule out arbitrarily late revivals or give an upper bound on late growth.

## 1. Start in an arbitrary orthonormal basis

It suffices to show that along any $w\to\infty$, any choices of $a\ge0$ and measurable $E\subset[0,H_w]$ with $|E|\to\infty$,
$$
 \liminf \frac{w}{|E|}\int_E s_w(a+u)\,du\ge C_* .
$$
Otherwise, for the claimed bounded-measure conclusion to fail for a fixed $\gamma<C_*$, one could take $E$ to be the entire violating time set in a sequence of windows with $w,|E|\to\infty$.

Work first on a large finite half-filled chain. At time $a$ the individual inputs are the columns of the full propagator at that time, an orthonormal basis of the sector for every field realization. No approximation has been made. Keep only fields with $|d|\le R$ for a fixed large $R$ and with all other gaps exceeding $w^{1/2}$ throughout this compact range, as in §4 of the main note. The loss of conditioning fields tends to zero. Use the truncated propagator only for the next $u\le H_w$. The norm error is $o(1)$ uniformly in the column. Replace number entropy by its binary parity lower bound **before** estimating errors. This costs at most $h(o(1))$ on the retained region by continuity of the binary entropy, still $o(1)$ after disorder integration and multiplication by $w$ for fixed $R$. No charge-moment bound depending on $a$ is needed.

For each configuration of frozen spectator bits with an active central pair, the retained Hamiltonian has the form of a two-level Hamiltonian plus a common exterior Hamiltonian. The exterior preserves the number to the left outside the frozen region, since no retained term transports charge across the cut except the central swap. Equivalently, the active subspace splits further by spectator parity so that total parity reads out the central bit up to an overall sign. Inactive subspaces are also invariant. The parity projectors are block diagonal in this decomposition. The probabilities in a column are thus a convex combination with time-independent weights given by the initial projections of that column at $a$. In each active block trace out the exterior and decompose the reduced qubit into pure states. Concavity of binary entropy gives a lower bound by the corresponding weighted pure-qubit entropies. Inactive weights can be dropped.

Averaging the weights over the orthonormal columns gives exactly the dimension fractions by trace invariance, even if every column depends on all fields. For fixed $w$ these fractions tend to fair-bit weights with total active fraction $1/2$ in the thermodynamic limit. In particular the shift $j=n_{-1}-n_2$ in the splitting has its original spectator weights. This step needs neither mixing nor a product assumption at time $a$.

## 2. Phase averaging on a set of times

Let $X,Y$ be the effective splitting and twice the coupling modulus as in §4, $\omega=(X^2+Y^2)^{1/2}$ and $c=|X|/\omega$. For an arbitrary pure state the component of the Bloch vector along the rotation axis has absolute value $z\in[0,1]$. The measured parity entropy has the integrand in $L(c,z)$ with angle $\omega u+\phi$. Sign changes are absorbed by symmetry of $h$ and a phase shift. The parameters $z,\phi$ may depend arbitrarily on fields, on the column and on $a$.

The integrand is continuous jointly on the compact parameter set and the circle, so its Fejér sums in angle approximate it uniformly within any $\epsilon>0$, with a common finite degree $m_\epsilon$ and constant term $L(c,z)$. All coefficients are bounded by $\log2$. Consequently its mean over $E$ is bounded below by
$$
 \min_z L(c,z)-\epsilon-2\log2\sum_{k=1}^{m_\epsilon}
 \frac{|\widehat{\mathbf1_E}(k\omega)|}{|E|},
 \qquad \widehat f(v)=\int f(u)e^{ivu}\,du .
$$
This lower bound is independent of the pure-state decomposition. It may therefore be multiplied by the trace weights above.

Exclude $|d+j|<\rho$ with $\rho>0$ fixed. Uniformly on each of the two remaining intervals, $\omega'(d)$ converges to $(d+j)/\sqrt{1+(d+j)^2}$ by the derivative estimates of §4. Hence the maps are monotone with derivatives bounded away from zero. For each frozen configuration and fixed conditioning fields, Cauchy–Schwarz, change of variable and Plancherel give
$$
 \int_{\substack{|d|\le R\\|d+j|\ge\rho}}
 \frac{|\widehat{\mathbf1_E}(k\omega(d))|}{|E|}\,dd
 \le \frac{C_{R,\rho}}{\sqrt{k|E|}} .
$$
The same $E$ is used for all fields. This is why the theorem concerns the disorder-averaged entropy. No independence between a late input state and the detuning is needed.

All estimates are uniform in the volume once the block fits. Take the thermodynamic limit first for fixed $w,a,E$, justified by the finite-time bound of §2 on the finite interval in question. Next let $w,|E|\to\infty$. The finitely many harmonics disappear. Also $c\to c(d+j)$ uniformly and the minimum is continuous. Let $\epsilon,\rho\downarrow0$ at fixed $R$ and then $R\to\infty$. The density $dd/(2w)$ and active fraction $1/2$ give exactly $C_*$ since the integer shifts disappear in the full integral. Finiteness and the upper comparison follow by choosing the initial parity eigenstate $z=c$, which reproduces the ordinary plateau integral.

### Quantitative version

For $M=|E|\ge2$ the argument in fact gives
$$
 \frac{w}{M}\int_E s_w(a+u)\,du\ge
 C_*-C\left(w^{-1/8}+\sqrt{\frac{\log(2+M)}{M}}\right).
$$
Use the full range $|d|\le D=w^{1/4}$ and remove $|x|<\rho=\max(w^{-1/8},M^{-1/2})$, with $x=d+j$. The removed part costs $O(\rho)$ and the tail costs $O(\log(2+D)/D)$ by the trial $z=1$. The field exceptions and parity continuity error are $O(w^{-1/8})$ by §§3–4 of the main note. Replacing $(|X|,Y)/\omega$ by $(|x|,1)/\sqrt{1+x^2}$ in the **angle average** costs at most $O(D\,h(C\delta))$ by continuity of binary entropy, where $\delta=O((1+\log w)^3w^{-1/2})$ controls the error in the unnormalized pair. Keep the actual frequency in all nonconstant harmonics.

The angular integrand has total variation at most $C\log(2+|x|)/(1+|x|)$. Indeed the argument of $h$ moves monotonically over a range of length at most $Y/\omega$ on each half-circle. Split at $1/2$ if necessary and apply the entropy modulus of continuity. Thus each nonzero Fourier coefficient is bounded by this envelope divided by $|k|$. The same holds for Fejér sums. Since $|\omega'|\ge c_0 |x|/(1+|x|)$ on the retained set, the squared envelope divided by $|\omega'|$ has integral $O(1+\log(1/\rho))$. Weighted Cauchy–Schwarz and Plancherel now give the integrated error $O(\sqrt{(1+\log(1/\rho))/M}\sum_{k\ge1}k^{-3/2})$. One can let the Fejér order tend to infinity at fixed $w,M$. This proves the displayed estimate.

## 3. An elementary lower certificate

Set $p=\max(c,z)$, $q=\min(c,z)$. The phase average is
$$
 L(c,z)=\log4-1+p-\log(1+p)-\tfrac12\log(1-q^2)-pq\,\operatorname{artanh}q
$$
with continuous endpoint values. To see this, average $(A+B\cos\theta)\log(A+B\cos\theta)$ for $A=1\pm cz$ and $B=\sqrt{(1-c^2)(1-z^2)}$. With $D=\sqrt{A^2-B^2}$ the average is $A\log((A+D)/2)+A-D$ by factoring the argument into $(A+D)|1+B e^{i\theta}/(A+D)|^2/2$ and keeping just the constant and first Fourier coefficients of its logarithm. Here $D=|c\pm z|$.

For $z<c$ the derivative in $z$ is $(1-c)z/(1-z^2)-c\operatorname{artanh}z$. For $z>c$ it is $z/(1+z)-c\operatorname{artanh}c$, with matching limits. If $c\le1/2$ the first is nonnegative since $\operatorname{artanh}z\le z/(1-z^2)$ and the second is increasing. The minimum is at zero. If $c\ge1/\sqrt2$, the second is nonpositive since $c\operatorname{artanh}c\ge c^2$. The first is also nonpositive since $(1-z^2)\operatorname{artanh}(z)/z$ decreases (differentiate and use $\operatorname{artanh}z\ge z$), so its sign after factoring out $z/(1-z^2)$ can only change from negative to positive, and it is nonpositive at $c$. Thus the minimum is at one. In between use $h((1+v)/2)\ge(\log2)(1-v^2)$ and average the square.

For $x\ge0$ write $a_0=1/\sqrt3$ and $b_0=1/\sqrt2$. The resulting integrals over $[0,a_0]$, $[a_0,1]$ and $[1,\infty)$ are respectively
$$
\begin{aligned}
 I&=(\log4-2)a_0+2(\sqrt{1+a_0^2}-1)-a_0\operatorname{arsinh}a_0
 +\tfrac{a_0}2\log(1+a_0^2)+\arctan a_0,\\
 J&=\log2\left[b_0-a_0-\tfrac12(\arctan b_0-\arctan a_0)+\pi/4-\arctan b_0\right],\\
 K&=-\log(2\sqrt2)+\sqrt2\operatorname{arsinh}1+\pi/4.
\end{aligned}
$$
For the last integral use $h((1+c(x))/2)=\log(2\sqrt{1+x^2})-c(x)\operatorname{arsinh}x$ and integrate by parts. Hence $C_*\ge(I+J+K)/2=0.7062922867\ldots$. The [check](rational.py) includes a rational enclosure for this inequality. This is a lower certificate, without a claim that the bound is optimal for an evolving many-body state.

## 4. A tighter computer-assisted enclosure

[enclose.py](enclose.py) uses mpmath interval arithmetic with 26 decimal digits. It uses the same analytic integrals on $[0,0.57]$ and $[1,\infty)$. The following bounds explain the intervening quadrature.

For fixed $z$ write $c=\sin\theta$. The Bloch coordinate $v$ inside $h((1+v)/2)$ is a dot product between a unit vector moving at speed one in $\theta$ and a fixed unit vector. Thus $|dv/d\theta|\le\sqrt{1-v^2}$ and the entropy derivative has magnitude at most $\sqrt{1-v^2}|\operatorname{artanh}v|\le1$ (put $v=\tanh u$). Continuity covers the endpoints. Since $\theta=\arctan x$, averaging and minimizing preserve a unit Lipschitz bound in $x$. On each midpoint cell of length $d$ the error is at most $d^2/4$.

At each midpoint minimize on $0\le z\le c$ and $c\le z\le1$ separately. On the former use the coordinate $y=-\log(1-z^2)/2$. The derivative in $y$ is
$$
 1-c-c(1-z^2)\operatorname{artanh}(z)/z ,
$$
continued at zero by $1-2c$. It is increasing by §3. On the latter interval the derivative in $z$ is increasing. Both are therefore convex minimizations in the indicated coordinates. In each piece a trial value gives an upper bound and the smaller endpoint value of its tangent gives a lower bound. The ordinary floating-point bisection in the code only suggests a trial fraction inside each piece. Correctness requires no accuracy of the bisection. With 12,000 cells the two-sided enclosure, rounded outward, is $[0.71752132,0.71752518]$.
