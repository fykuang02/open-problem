# A probability law for the change of thermal scale

Use an integer $p\ge2$, $W=W_{J,p}$ and $s=\chi_J(\beta)$ from [Thermal scales (1)](thermal-scales.md). All the following laws are defined separately at each fixed shape. For real $M>1$, normalize
$$
 \frac{s^p}{M^p+s^p}\,d\beta,\qquad 0\le\beta<\beta_c(J)
$$
to a probability. Under this measure let $Z=M^p/(M^p+s^p)$ in $[0,1]$. Write $\nu_{J,M}$ for its law and $m_J(M)=\mathbb E Z$. The letter $m$ in this note is a probability mean, not a spin mean. For $p=2$ the underlying level law has density proportional to $1/[(M^2+s^2)A_J(s)]$, where $A_J$ is the current disconnection probability.

## 1. A signed comparison at independently matched levels

For all $M>1$ and $c>0$ with $cM>1$,
$$
 -\frac{d\log W(M)}{d\log M}=p\,m_J(M),\qquad
 \frac{W(cM)}{W(M)}=\int\frac{d\nu_{J,M}(z)}{1+(c^p-1)z}.          \tag{1}
$$
Differentiate the bounded weight or take the pointwise ratio. Differentiation is legitimate since the absolute logarithmic derivative of the weight is at most $p$. Consequently for any two shapes and $U>0$,
$$
 \log\frac{W_{B,p}(2e^U)}{W_{A,p}(2e^U)}
 =\log\frac{W_{B,p}(2)}{W_{A,p}(2)}
 -p\int_0^U (m_B(2e^u)-m_A(2e^u))\,du .                         \tag{2}
$$
Unlike a comparison of positive derivatives in a cone, the right side keeps the sign after the two transition locations are removed. The law of $s$ at $B$ is the law at $A$ reweighted by $L(s)=A_A(s)/A_B(s)$ and renormalized, by [Thermal scales (1)](thermal-scales.md). In particular
$$
 m_B(M)-m_A(M)=
 \frac{\operatorname{Cov}_{A,M}(Z,L)}{\mathbb E_{A,M}L}.          \tag{3}
$$
The denominator is positive and finite by the two normalizations. Thus a scale-independent multiplier of the current probabilities cancels exactly.

A quantitative bound uses the variation of the disconnection ratio between two sampled levels. For $s,t$ independent under the $A,M$ law, reweight the product measure by $(L(s)+L(t))/(2\mathbb E L)$ and call the resulting probability $\pi_M$. Equivalently choose the two orders of an independent $A,M$ level and $B,M$ level with equal probabilities. Then
$$
 |m_B(M)-m_A(M)|\le
 \mathbb E_{\pi_M}\left[
 |Z(s)-Z(t)|\tanh\!\left(\tfrac12|\log L(s)-\log L(t)|\right)
 \right].                                                       \tag{4}
$$
Indeed (3) equals the expectation under $\pi_M$ of
$(Z(s)-Z(t))(L(s)-L(t))/(L(s)+L(t))$. The expression in (4) is bounded by one even for very large ratios. No derivatives in shape or regularity at the endpoints are needed.

If $\gamma_A$ exists, a vanishing mean of the right side of (4) in $dM/M$ suffices for equal existence and value at $B$ by (2) and [Thermal scales §1](thermal-scales.md). The same assertion with the **signed** expression in (3) is necessary and sufficient. If both exponents exist then
$$
 \frac1{\gamma_B}-\frac1{\gamma_A}
 =\lim_{U\to\infty}\frac pU\int_0^U (m_B(2e^u)-m_A(2e^u))\,du .
$$
A proof of vanishing signed bias for arbitrary fixed ratios is missing. Even $L(s)=s^\epsilon$ has nonzero variation across a multiplicative interval of fixed width.

## 2. If a single mean converges, the whole limiting law is determined

At one shape the following statements are equivalent, with $1/2\le a\le1$.

1. $m_J(M)\to a/p$.
2. $\nu_{J,M}$ converges weakly to the beta law on $[0,1]$ with parameters $(a/p,1-a/p)$.
3. $d(cM)/d(M)\to c^{-a}$ for every $c>0$, where $d(M)=\beta_c-b(M)$ is the susceptibility level width.

Any of these implies $\gamma_J=1/a$. For general decreasing tails a logarithmic power alone is weaker than the ratio limits in item 3. For example $M^{-a}\exp(\epsilon\sin(\log M))$ with $1/2<a<1$ and $0<\epsilon<a$ is decreasing, has logarithmic power $a$ and has no limiting ratio at $c=e^\pi$. This example is not asserted to be an Ising level width.

The regular-variation argument is a Stieltjes-transform application of classical Tauberian theory. For context see [Langer and Woracek, Appendix A, Theorem A.7](https://doi.org/10.1017/prm.2023.128). We give the short proof for the specific normalized law here.

**From the mean to the law.** If the mean has any limit, (1) first gives $W(cM)/W(M)\to c^{-a}$ by integration over the fixed log interval, with $a=p\lim m_J(M)$. Averaging over an increasing interval and [Thermal scales §1](thermal-scales.md) give the range of $a$ and the exponent. Every subsequential weak limit on the compact interval then satisfies
$$
 \int\frac{d\nu(z)}{1+xz}=(1+x)^{-a/p},\qquad x>-1.
$$
Expanding for $|x|<1$ determines the moments $\prod_{j=0}^{k-1}(a/p+j)/(1+j)$ of order $k$. These are the moments of the probability density proportional to $z^{a/p-1}(1-z)^{-a/p}$, by integration by parts in the beta integral. Polynomials are dense in continuous functions on $[0,1]$. This identifies every limit and proves item 2, which also implies item 1.

**From the law to level widths.** Undo the normalization on $s\ge cM$ to obtain
$$
 \frac{d(cM)}{W(M)}
 =\int_{[0,(1+c^p)^{-1}]}(1-z)^{-1}d\nu_{J,M}(z).
$$
At fixed $c>0$ this is a bounded test with a single discontinuity of zero limiting mass. For the limiting density the integral is $c^{-a}/[\lambda\,\mathrm B(\lambda,1-\lambda)]$, $\lambda=a/p$, by integrating $z^{\lambda-1}(1-z)^{-1-\lambda}$. Divide by the result at $c=1$. This proves item 3.

**From level widths to the mean.** Put $f(u)=u^p/(1+u^p)$. Extend $d(s)=\beta_c$ for $s<1$. Layer integration gives
$$
 \frac{W(M)}{d(M)}=\int_0^\infty f'(u)\frac{d(uM)}{d(M)}\,du.
$$
For any $0<\epsilon<p-a$ the quotient is bounded by $C u^{-a-\epsilon}$ for $0<u\le1$, uniformly for large $M$. To see this iterate $d(y/2)/d(y)\le2^{a+\epsilon}$ until reaching a fixed large lower cutoff and use monotonicity between dyadic arguments. Below the cutoff a further fixed factor suffices since $d\le\beta_c$ and the width at the cutoff is positive. For $u\ge1$ the quotient is at most one. The integrable majorant proves $W(M)/d(M)\to\int_0^\infty f'(u)u^{-a}\,du\in(0,\infty)$. Hence $W(cM)/W(M)\to c^{-a}$ and the same compact moment argument proves item 2.

In particular, when the means converge at both shapes, equality of exponents is equivalent to equality of their limiting probabilities of **one** event, $\chi\ge M$, under these tilted measures. This event is $Z\le1/2$. The limiting probability is strictly decreasing in $a$, because the ratio of two beta densities with the larger $a$ in the numerator is strictly increasing from zero to infinity on $(0,1)$. The two densities cross exactly once.

## 3. Finite version of the mean

Use the same cube, mesh and $k_*$ as in [Thermal scales §2](thermal-scales.md). Replace $s$ by $\chi_R(k)$ and normalize the finite weights to compute $\widehat m_{J,n}(M)$ for $2^n\le M\le2^{n+1}$. With $\omega=s^p/(M^p+s^p)$ we have $m=1-\int\omega^2 d\beta/\int\omega\,d\beta$. Both $\omega$ and $\omega^2$ are increasing in $\beta$, both logarithms are $2pM$-Lipschitz in $1/s$, and both integrals are at least $d(M)/4$. The proof of (5) there gives
$$
 \sup_{2^n\le M\le2^{n+1}}
 |\widehat m_{J,n}(M)-m_J(M)|=O_{J,p}(n^{-2}).
$$
This can also give a signed comparison with only rational operations before taking limits. Differentiation yields
$$
 \frac{d m_J}{d\log M}=p\big(\mathbb E[Z(1-Z)]-\operatorname{Var}(Z)\big),
$$
of magnitude at most $p/4$. On the $n$th dyadic interval integrate the mean against $dM/M$ by the left rule in $x=M/2^n\in[1,2]$, at $x=1+i/n^2$ for $0\le i<n^2$, averaging $\widehat m_{J,n}(2^n x)/x$. The Lipschitz bound for the exact integrand and the displayed approximation give total error $O_{J,p}(n^{-2})$ on that interval. The sum of all errors is bounded even before division by the number of intervals. No inference about the limit follows from a finite starting segment.
