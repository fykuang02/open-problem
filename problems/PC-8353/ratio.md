# What a middle measurement must preserve in the XXX chain

This note treats the three projective readouts in [PC-8353](https://openrsi.foundation/openrsi-physics/commons/p/PC-008353/). It proves the midpoint result unconditionally and gives tests at other ratios. The tests separate the ordinary two-point data from an additional correlation of operators surviving the middle measurement. No KPZ scaling assumption is used in Sections 1–3. The asymptotic implications in Sections 4–6 are conditional.

## 1. Three readings and two interval lengths

Take the bond between $0$ and $1$ as the cut and write $A=\sum_{x\le0}S_x^3$ in an even open chain split into equal halves. Let $\omega$ be the normalized trace and $\alpha_u$ the Heisenberg evolution with $H=J\sum_x\mathbf S_x\cdot\mathbf S_{x+1}$, $J>0$. Work on Hermitian operators with real inner product $\langle X,Y\rangle=\omega(XY)$. Put
$$
 D_u=\alpha_u A-A,\qquad V(u)=\|D_u\|_2^2,\qquad
 P X=\sum_m P_m X P_m=\int_0^{2\pi}e^{i\theta A}X e^{-i\theta A}\frac{d\theta}{2\pi},
 \tag{1}
$$
where $P_m$ is the full eigenspace projection of $A$. The twirl is an orthogonal projection. The differences of eigenvalues of $A$ are integers, including for an odd number of sites on the left.

Write the times as $0,t,T=t+s$. Let $Q_1=m_1-m_0$, $Q_2=m_2-m_0$ and $W(t,s)=\operatorname{Var}(Q_2)$ in this protocol. Every marginal state before a measurement is tracial when previous outcomes are ignored. Thus the mean changes vanish, the variance of $Q_1$ is $V(t)$, and that of $Q_2-Q_1$ is $V(s)$. Here one uses trace cyclicity in the two-measurement second moment. Consequently
$$
 \boxed{\ \mathcal R(t,s)=
 \frac{\operatorname{Cov}(Q_1,Q_2)}{\operatorname{Var}(Q_2)}
 =\frac12+\frac{V(t)-V(s)}{2W(t,s)}.\ }
 \tag{2}
$$

To compute $W$, take the middle instant as time zero. The joint probability of outcomes $i,j,k$ is
$\omega((\alpha_{-t}P_i)P_j(\alpha_s P_k)P_j)$
by the projective rule and trace cyclicity. In particular the first and last readings have product mean $\langle\alpha_{-t}A,P\alpha_s A\rangle$. Since $PA=A$, putting $B=D_{-t}$ and $C=D_s$ gives
$$
\begin{aligned}
 W(t,s)
 &=V(t)+V(s)-2\langle PB,PC\rangle\\
 &=V(T)+2\langle (1-P)B,(1-P)C\rangle\\
 &=\|P(B-C)\|_2^2+\|(1-P)B\|_2^2+\|(1-P)C\|_2^2 .
\end{aligned} \tag{3}
$$
In the second equality $\|B-C\|_2^2=V(T)$ by stationarity. The isometry $2P-I$ gives
$$
 \tfrac12\big[V(T)+(\sqrt{V(t)}-\sqrt{V(s)})^2\big]
 \ \le W(t,s)\le\
 \tfrac12\big[V(T)+(\sqrt{V(t)}+\sqrt{V(s)})^2\big] ,
 \tag{4}
$$
by writing $W=(V(T)+V(t)+V(s))/2-\langle B,(2P-I)C\rangle$. Time translation and reality also give $W(t,s)=W(s,t)$. In fact complex conjugation in the site $S^3$ basis maps $D_t$ to $D_{-t}$ and commutes with $P$.

All these moment identities pass to the prescribed thermodynamic limit. Only $D_u$ is needed there. It is the time integral of the evolved commutator $i[H,A]$ supported initially at the cut. For bounded finite-range spin interactions the fixed-time local dynamics exists in operator norm with exponentially small truncation errors outside a linearly growing interval by the Lieb–Robinson bound. The one-sided rotations defining $P$ act consistently on each local matrix and extend by norm continuity. Thus products, traces and projections above have limits. The same argument works with each Cartesian spin direction.

Moreover $V(T)>0$ for every $T>0$ in the infinite chain. Start from the fully polarized state with one spin flipped at site $0$. In the one-flip subspace, after subtracting the polarized energy, the hopping is $J/2$ and the diagonal in the bulk is $-J$. The flip amplitude at $n$ has modulus $|J_n(JT)|$, by Fourier transform of the dispersion $J(\cos k-1)$, with $J_n$ the Bessel function. One can first use finite open chains, since the hopping exponential series bounds the tails at fixed time independently of the boundaries. The expectation of $D_T$ is then the probability of finding the flip on the right,
$(1-J_0(JT)^2)/2>0$ in the limit. Strictness follows from the average of the nonconstant phase $e^{-iJT\cos k}$. The product trace is faithful on the quasi-local algebra. For example, if $\omega(D_T^2)=0$, the tracial conditional expectation onto every finite interval vanishes on $D_T$ by Cauchy–Schwarz, and these expectations converge in norm to $D_T$. This contradicts the one-flip expectation.

Hence (4) ensures a nonzero denominator. In particular **$\mathcal R(t,t)=1/2$ for every $t>0$** after the volume limit. This exact answer at $r=1/2$ cannot distinguish candidate exponents.

## 2. Extracting the part visible in the two-point function

Let $\chi=1/4$ and use the real even signed kernel
$$
 f_t(x)=\chi^{-1}\omega(S_x^3\alpha_t S_0^3),\qquad
 \widehat f_t(k)=\sum_x e^{ikx}f_t(x).
$$
It is even in $x$ by reflection and even in $t$ by reflection, stationarity and cyclicity. Conservation gives $\sum_x f_t(x)=1$. The spatial sums below converge absolutely at fixed times by locality and trace factorization. Also $|\widehat f_t(k)|\le1$. Indeed use the normalized overlap of the interval Fourier sum of $S_x^3$ with its time evolution, then pass to the limit by summability. These facts do not require pointwise positivity.

Write $L$ for orthogonal projection onto the closed span of all $S_x^3$ in the trace Hilbert space. Then $L\le P$. Define
$$
 H_t=LD_t,\qquad R_t=(P-L)D_t .
$$
The latter contains all contributions preserved by the measurement and orthogonal to single-site spin densities. If $h(x)=\mathbf1_{x\le0}$, the coefficients of $H_t$ in the basis $S_x^3$ are $f_t*h-h$. Indeed compute the correlation of $D_t$ with each fixed $S_x^3$, passing from finite volume by the same locality bound. In particular $H_{-t}=H_t$.

The integrated two-point identities are
$$
\begin{aligned}
 V(t)&=\chi\sum_x |x| f_t(x),\\
 K(t,s)&=\chi\sum_{x,y}|x-y| f_t(x)f_s(y)
          =V(t)+V(s)-2\langle H_t,H_s\rangle,\\
 W(t,s)&=K(t,s)-2\langle R_{-t},R_s\rangle .
\end{aligned} \tag{5}
$$
For the first, change the magnetization on an interval of $N$ sites. The two boundary changes have vanishing mutual pairing as $N\to\infty$ by locality and each has variance $V(t)$. Direct expansion gives $2\chi\sum_x\min(N,|x|)f_t(x)$. For the second use $\|h(\cdot-x)-h(\cdot-y)\|_{\ell^2}^2=|x-y|$, expand the inner product of two step differences and sum with the normalized kernels. The last identity is (3) with $P=L+(P-L)$. In particular
$$
 \|R_t\|_2^2\le V(t)-\|H_t\|_2^2=K(t,t)/2 .
 \tag{6}
$$
There are two complementary diagnostics. Equation (3) tests the part *removed* by the measurement. Equation (5) compares with a prediction constructed using only the one-site spin densities, and tests which extra components the measurement *retains*. Both are exact.

## 3. The spin representation of the retained contribution

Separate the time-even and time-odd parts,
$$
 E_t=(D_t+D_{-t})/2,\qquad O_t=(D_t-D_{-t})/2 .
$$
These are respectively even and odd under complex conjugation, an orthogonal involution preserving $P$ and $L$. In particular $LO_t=0$ and
$$
 \|O_t\|_2^2=V(2t)/4,\qquad
 \langle R_{-t},R_t\rangle=\|(P-L)E_t\|_2^2-\|P O_t\|_2^2 .
 \tag{7}
$$
A negative correlation in (7) gives a lower bound on the correlations retained in the time-odd sector.

For an explicit selection rule, complexify the operator Hilbert space and act by independent spin rotations on the two halves, by conjugation. One site carries spin zero on the identity and spin one on its three Pauli operators. Thus the left and right angular momenta $j,k$ are nonnegative integers. Write $\Pi_{jk}$ for the joint projections. In infinite volume this decomposition can be taken on each finite Pauli support and then on their Hilbert direct sum. The two Casimirs, $P$ and $L$ commute with each other. For $L$ this follows by the support decomposition and the single-site ranks.

Each of $D_u,E_u,O_u$ is the component of total spin one with magnetic number zero under simultaneous rotations, because the Hamiltonian is invariant and $A$ is the third component of a vector. Thus $\Pi_{jk}$ is zero on these vectors unless $|j-k|\le1\le j+k$. On such a vector $Y$ the exact fraction of squared norm surviving the twirl is
$$
 \|P\Pi_{jk}Y\|_2^2=
 \begin{cases}
 0,&j=k,\\
 c_l\|\Pi_{jk}Y\|_2^2,& |j-k|=1,\quad l=\min(j,k),
 \end{cases}
 \qquad c_l=\frac{3(l+1)}{(2l+1)(2l+3)} .
 \tag{8}
$$
In fact $P$ selects the left magnetic number zero, forcing the same on the right. In each copy of the product of the two irreducible representations the fraction is the squared Clebsch–Gordan coefficient $|\langle j0,k0\mid10\rangle|^2$. To compute it, the zero-to-zero matrix element of a rotation taking the north pole to polar angle $\theta$ in spin $j$ is the Legendre polynomial $\mathsf P_j(\cos\theta)$, by the zonal spherical harmonic formula. Expand the product of two such matrix elements in the coupled basis. Its coefficient at $\mathsf P_1(x)=x$ is exactly the desired square. Orthogonality gives
$\frac32\int_{-1}^1 x\mathsf P_j(x)\mathsf P_k(x)\,dx$.
The Legendre three-term recurrence gives (8). Multiplicities add orthogonally.

Write $\Pi_{<N}=\sum_{|j-k|=1,\,\min(j,k)<N}\Pi_{jk}$. The numbers $c_l$ decrease to zero. Equations (5), (7), (8) imply the following finite-time bound using only second moments and two-point data,
$$
 \boxed{\ \|P\Pi_{<N}O_t\|_2^2
 \ge \frac{W(t,t)-K(t,t)}{2}-\frac{c_N V(2t)}4 .\ }
 \tag{9}
$$
In particular a positive excess over the convolution prediction can force a definite fraction into bounded left and right angular momenta. A bound on angular momentum is distinct from a bound on the number of sites supporting a Pauli word.

## 4. Consequences of the endpoint variance alone

Suppose $V$ is regularly varying with index $\alpha=2/3$, meaning $V(aT)/V(T)\to a^\alpha$ for each $a>0$. For $r\in(0,1)$ set $t=rT,\ s=(1-r)T,\ a=r^\alpha,\ b=(1-r)^\alpha$. By (2), for each $r\ne1/2$ the claimed ratio $(1+a-b)/2$ is equivalent to
$$
 \frac{W(t,s)}{V(T)}\to1,\qquad\text{equivalently}\qquad
 \frac{\langle(1-P)D_{-t},(1-P)D_s\rangle}{V(T)}\to0 .
 \tag{10}
$$
The equivalence uses $a-b\ne0$. The fixed-time midpoint ratio alone cannot imply (10).

However, if the claimed ratio holds on **any sequence of fixed ratios** $r_n\ne1/2$ accumulating at $1/2$, it implies
$$
 \frac{W(u,u)}{V(2u)}\longrightarrow1 .
 \tag{11}
$$
Indeed $\|D_v-D_w\|_2=\sqrt{V(|v-w|)}$. Compare $W(t,s)$ with $W(T/2,T/2)$ by (3). For a fixed $r\ne1/2$, the difference divided by $V(T)$ has absolute limsup bounded by
$$
 |a+b-2^{1-\alpha}|
 +2|r-1/2|^{\alpha/2}\big(\sqrt b+2^{-\alpha/2}\big).
$$
Here the cross term is expanded by changing the first argument and then the second, using contractivity of $P$. Apply (10) at $r_n$ and then send $n$ to infinity. No uniform convergence assumption in $r$ is needed.

In particular (9) and (11) give a test using a single additional scalar endpoint statistic $h_*=\limsup_{t\to\infty}K(t,t)/V(t)$,
$$
 \liminf_{t\to\infty}\frac{\|P\Pi_{<N}O_t\|_2^2}{V(t)}
 \ \ge\ \tfrac12(2^\alpha-h_*)-\tfrac14 c_N 2^\alpha .
 \tag{12}
$$
If $h_*\le3/2$, take $N=6$. Since $c_6=21/195$, the right side is greater than $0.00096$. These time-odd components have no one-site density projection, and both ranks are at most six. Without any angular cutoff, the lower bound on $\|PO_t\|_2^2/V(t)$ is then $(2^{2/3}-3/2)/2>0.0437$.

### A test when the endpoint exponent differs

Keep the target exponent $\alpha=2/3$ but now suppose only that $V$ varies regularly with a known index $\beta>0$. If the target holds at every fixed ratio in a sequence $r_n\ne1/2$ tending to $1/2$, a **necessary equal-time test** is
$$
 \boxed{\quad
 \frac{W(u,u)}{V(u)}\longrightarrow b_\beta=\frac{\beta}{\alpha}2^\alpha ,
 \qquad
 \frac{W(u,u)}{V(2u)}\longrightarrow
 \frac{\beta}{\alpha}2^{\alpha-\beta}.
 \quad} \tag{12a}
$$
Indeed for each such $r$, equation (2) now requires
$$
 \frac{W(rT,(1-r)T)}{V(T)}
 \longrightarrow
 \frac{r^\beta-(1-r)^\beta}{r^\alpha-(1-r)^\alpha}.
$$
The continuity estimate proving (11) applies with all exponents there replaced by $\beta$, as it uses only the interval variances. Its bound tends to zero as $r\to1/2$. The displayed quotient tends to $(\beta/\alpha)2^{\alpha-\beta}$ by differentiation. Set $T=2u$ to obtain (12a).

In this chain $V(u)=O(1+u)$ for $u\ge0$. Indeed truncate the cut-current integral defining $D_u$ to an open chain with $M=\lceil C(1+u)\rceil$ sites on each side. By the same locality estimate as in Section 1 the operator norm error is bounded uniformly in $u$ for sufficiently large $C$. In the truncated chain the trace Hilbert norm of the change is at most $2\sqrt{\chi M}$ by unitarity. Hence $0<\beta\le1$ by regular variation, or directly by iterating the ratio at scale two. The function $\beta\mapsto\beta 2^{-\beta}$ increases strictly on this interval. In particular (12a) requires a strictly smaller three-readout variance than the two-readout variance at the same total time, at leading order, for $\beta<\alpha$ and a strictly larger one for $\beta>\alpha$. If the measurement is asymptotically invisible to this variance then $\beta=\alpha$ is necessary.

The lower bound in (4) further requires $\beta\ge\alpha 2^{\beta-1-\alpha}$, so $\beta$ must be at least the unique root in $(0,1)$ of the associated equality, approximately $0.24966$. Finally (9) gives the general version of (12),
$$
 \liminf_{t\to\infty}\frac{\|P\Pi_{<N}O_t\|_2^2}{V(t)}
 \ \ge\ \tfrac12(b_\beta-h_*)-\tfrac14 c_N 2^\beta .
 \tag{12b}
$$
Thus the midpoint provides a test through its variance even though its covariance ratio is fixed exactly by stationarity.

## 5. Calculating the convolution limit with minimal spatial input

Here is one sufficient set of conditions for evaluating $K$. Let $\ell_t\to\infty$ be regularly varying of index $\alpha=2/3$. Let $X$ have a symmetric probability law with characteristic function $\varphi$ and $0<m=\mathbb E|X|<\infty$. Assume
$$
 \widehat f_t(p/\ell_t)\longrightarrow\varphi(p)
 \quad\text{for each fixed real }p,\qquad
 V(t)/(\chi\ell_t)\longrightarrow m.
 \tag{13}
$$
These conditions do not require the microscopic kernel to be positive, spatially local convergence, or absolute tail bounds on its signed first moment. For $X,Y$ independent with this law, we claim
$$
 \frac{K(rT,(1-r)T)}{\chi\ell_T}\longrightarrow \mathbb E|aX-bY|,
 \qquad \frac{K(t,t)}{V(t)}\longrightarrow h=\frac{\mathbb E|X-Y|}{m}.
 \tag{14}
$$

Use
$|x|=\int_{-\pi}^{\pi}(1-\cos(kx))/(1-\cos k)\,dk/(2\pi)$
for integer $x$, obtained by squaring a sum of consecutive phases. Thus the nonnegative functions
$$
 g_t(p)=\mathbf1_{|p|\le\pi\ell_t}
 \frac{1-\widehat f_t(p/\ell_t)}{\ell_t^2(1-\cos(p/\ell_t))}
$$
have integrals $V(t)/(\chi\ell_t)$ in $dp/(2\pi)$. They converge almost everywhere to $g(p)=2(1-\varphi(p))/p^2$. Its integral is $m$ by the continuum absolute-value formula, which follows by Parseval on an interval. Consequently $g_t\to g$ in $L^1$ by applying dominated convergence to $\min(g_t,g)$. At common scale $\ell_T$ the corresponding rescaled function at time $rT$ is $a_T^2g_{rT}(a_Tp)$ with $a_T=\ell_{rT}/\ell_T\to a$. It therefore converges in $L^1$ to $a^2g(ap)$ by strong continuity of dilations. The same reasoning applies at $(1-r)T$.

For $K$, replace the numerator $1-\widehat f_t$ in the common-scale integrand by $1-\widehat f_t\widehat f_s$. This nonnegative integrand is bounded above by the sum of the two rescaled functions. From any subsequence take a further subsequence on which both converge almost everywhere, so the corresponding Fourier factors also converge there, since $\ell_T^2(1-\cos(p/\ell_T))\to p^2/2$. The integrals converge by the upper bound converging in $L^1$ and almost everywhere. This follows for instance by Fatou on the integrand and on its difference from the upper bound. The limit is the integral of $2(1-\varphi(ap)\varphi(bp))/p^2$, proving the first assertion. Taking both times equal with common scale $\ell_t$ proves the second.

For (12) one can drop the exact mass matching in (13) if an upper bound suffices. Suppose instead $V(t)/(\chi\ell_t)\to M$ with $0<M<\infty$. Then $M\ge m$ by Fatou. Also
$$
 h_*\le 2-(2-h)m/M .
 \tag{15}
$$
Indeed $(2V(t)-K(t,t))/(\chi\ell_t)$ uses the nonnegative numerator $(1-\widehat f_t)^2$ in the same integral. Fatou gives the lower bound $(2-h)m$ on its liminf.

## 6. An obstruction to retaining only the single-site densities

Under (13), for any fixed $r\ne1/2$ the claimed ratio forces
$$
 \frac{\langle R_{-rT},R_{(1-r)T}\rangle}{\chi\ell_T}
 \longrightarrow \frac{\mathbb E|aX-bY|-m}{2} .
 \tag{16}
$$
This is immediate from (5), (10) and (14). In contrast, the hypothesis $\|R_t\|_2=o(\sqrt{V(t)})$ would give, by those same identities,
$$
 \lim\mathcal R(rT,(1-r)T)=\frac12+\frac{(a-b)m}{2\mathbb E|aX-bY|}.
 \tag{17}
$$

A strict discrepancy is easy to certify. For a symmetric law, conditioning on the absolute values and averaging the two signs gives
$$
 \mathbb E|aX-bY|=\mathbb E\max(a|X|,b|Y|).
$$
If the law has a bounded density and finite second moment, this equals
$b m+O(a^2/b)$ as $r\downarrow0$. Indeed the additional term is the expectation of $(a|X|-b|Y|)_+$, bounded by $C a^2\mathbb E X^2/b$ by integrating the bounded density over $|Y|\le a|X|/b$. Since $2\alpha>1$, the result is $m-\alpha m r+o(r)$. Thus for all sufficiently small **fixed** $r$, (16) requires a strictly negative correlation at leading order. By Cauchy–Schwarz and $\|R_s\|_2\le\sqrt{V(s)}$, even one such ratio implies
$$
 \liminf_{t\to\infty}\frac{\|R_t\|_2^2}{V(t)}
 \ \ge\ \frac{(1-\mathbb E|aX-bY|/m)^2}{4ab}>0 .
$$
The same argument with the first bound of (8) shows that this negative correlation cannot be carried only by ranks diverging on both halves. The contribution of $\min(j,k)\ge N$ to its absolute value is at most $c_N\sqrt{V(t)V(s)}$.

An optional stronger test uses only the survival function $S(x)=\Pr(|X|>x)$ on $x\ge0$. If $S(x+y)\le S(x)S(y)$, then
$$
 \mathbb E|aX-bY|
 =m(a+b)-\int_0^\infty S(u/a)S(u/b)\,du
 \le m\frac{a^2+ab+b^2}{a+b}<m .
 \tag{18}
$$
The first bound uses $\int_0^\infty S(u(1/a+1/b))\,du=mab/(a+b)$. For the strict inequality, $a^{3/2}+b^{3/2}=1$ and with $x=\sqrt{a/b}$ one has
$$
 (1+x^2)^3(1+x^3)^2-(1+x^2+x^4)^3
   =x^3(x^2-x+1)^2(2x^2+x+2)>0 .
$$
This gives a sign at every noncentral ratio, and the same survival argument with coefficients both one gives $h\le3/2$ for (12). Another elementary test is
$$
 h\le1+\frac{\sqrt{\operatorname{Var}(|X|)}}{\sqrt3\,m}.
$$
Indeed for the increasing quantile $q$ of $|X|$, the expected maximum of two draws equals $\int_0^1 2u q(u)\,du$. Subtract $m$ and apply Cauchy–Schwarz to $(2u-1)(q(u)-m)$.

Neither the survival inequality nor a particular moment bound is asserted here for a candidate KPZ density. They are explicit sufficient tests. The remaining microscopic question includes whether the XXX endpoint law satisfies the scaling conditions and whether the measured operator correlations have the required limiting values. A two-point scaling ansatz alone does not supply those correlations.
