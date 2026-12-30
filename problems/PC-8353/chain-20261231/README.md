# PC-8353 · Logarithmically many middle twists suffice at any time ratio

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008353/) · [earlier note #5072](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5072/)

**Partial result.** Use the infinite-temperature XXX chain in units $J=1$, as in [our three-measurement calculation](../ratio.md). Fix an upper time $M\gg1$ and $0<\eta<1/2$. One can use a single list of at most $C\eta^{-2}\log(2+M)$ twist angles for every $1\le t+s\le M$. Measure only the initial and final left charge in each experiment, rotating by one of those angles at the middle instant. The mean of the resulting transfer variances satisfies
$$
 |W_{\rm list}(t,s)-W(t,s)|\le(\eta+Ce^{-M})W(t,s).
$$
Here $W$ is the true final transfer variance **with** a middle projective measurement. Reconstruct $\mathcal R_{\rm list}=1/2+[V(t)-V(s)]/(2W_{\rm list})$ with ordinary two-time variances $V$. If $\delta=\eta+Ce^{-M}<1$, then
$$
 |\mathcal R_{\rm list}-\mathcal R|\le
 \frac{\delta}{1-\delta}|\mathcal R-1/2|.
$$
This works at $s=2t$ without a transport ansatz. For instance $\eta=\log^{-1}(2+M)$ gives vanishing relative error in the deviation from $1/2$ using $O(\log^3(2+M))$ angles. The list size counts control settings, excluding the repetitions needed for statistical precision.

### Why relative error is possible

In an open box let $A$ be left spin, $D_u=\alpha_u(A)-A$, $B=D_{-t}$, $C'=D_s$. Let $P$ be the exact left-charge pinching and $\Phi$ a mean of twists $X\mapsto e^{i\theta A}X e^{-i\theta A}$. Under normalized trace, expansion of the two endpoint readings gives
$$
 W_\Phi=V(t)+V(s)-2\langle B,\Phi C'\rangle .
$$
Each conditional mean transfer vanishes after averaging over input states. The terms involving $A$ cancel since both $\Phi$ and its adjoint fix $A$. For $\Phi=P$ this gives $W$. Crucially
$$
 W=\|P(B-C')\|_2^2+\|(1-P)B\|_2^2+\|(1-P)C'\|_2^2 .
$$
If the empirical phase average has magnitude at most $\eta$ at every nonzero integer frequency through the number $N$ of left sites, the operator $\Phi-P$ on Hilbert–Schmidt space has norm at most $\eta$, and vanishes on the neutral sector in either slot. Cauchy–Schwarz on the two charged parts therefore bounds the error by $\eta W$, even if the denominator is small.

Sample $k$ independent uniform angles. Applying Hoeffding to the real and imaginary parts and a union bound, the probability that this frequency test fails is at most $4N e^{-k\eta^2/4}$. Taking $k=\lceil4\eta^{-2}\log(8N)\rceil$ suffices, and the frequency test is directly checkable before using any chain data. No assumption on independence of charge transfers in successive intervals enters.

### Removing the box uniformly

We give the details because an absolute truncation error alone does not imply the relative estimate. $D_u$ is an integral of one bounded local current. The finite-range Lieb–Robinson estimate used in [the growth bound](../growth.md) approximates it in operator norm on a box of $N$ sites on each side, with error $\le C e^{vM-cN}$ for $|u|\le M$ (enlarge $v$ to absorb polynomial factors). Twists act on the same local algebra isometrically on the box and on the line. Since $\|D_u\|\le C M$, both variance formulas have truncation error of the same form uniformly over angle lists.

For $1\le u\le M$, apply the infinite-volume $D_u$ to the polarized state with one down spin at site zero. Its expectation has magnitude $(1-J_0(u)^2)/2$ by the single-magnon computation in [§2](../ratio.md). This has a strictly positive infimum $d$ since $|J_0(u)|<1$ for $u>0$ and $J_0(u)\to0$. Prepare the same spins only on a box of half length $\lceil b M\rceil$, taking the tracial state outside. For a sufficiently large fixed $b$ the expectation changes by at most $d/2$ by locality. The preparing density relative to trace has normalized $L^2$ norm $2^{\lceil bM\rceil}$. Hence
$$
 V(u)\ge(d/2)^2 2^{-2\lceil bM\rceil},\qquad
 W(t,s)\ge V(t+s)/2 .
$$
The last inequality follows from (4) of the three-measurement calculation. Now choose $N=\lceil b' M\rceil$ with $cb'>v+2b\log2+1$. The box errors divided by $W$ are $O(e^{-M})$. The finite-box construction gives the asserted single list.

This estimates the middle protocol in terms of controlled twist experiments. The zero-twist value alone does not give this guarantee. The asymptotic covariance and scaling function remain undetermined.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
