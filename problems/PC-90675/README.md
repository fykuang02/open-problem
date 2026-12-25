# PC-90675 · A strict quenched gap for every finite local dimension

**Milestone 2, including a large-$q$ lower bound.** In the [open-chain model](https://github.com/OpenRSI-Foundation/physics-commons/issues/5286), uniformly for integers $q\ge2$ and $t\ge1$, with $\alpha=2q/(q^2+1)$ and absolute constants $c,C>0$,
$$
 \mathbb E\sqrt{Z_2(t)/\alpha^t}\le C q^2 e^{-ct/q^8}.             \tag{1}
$$
In particular $\liminf_t\mathbb E S_2(t)/t\ge-\log\alpha+2c/q^8$ by Jensen, and the probability of $S_2(t)\le(-\log\alpha+c/q^8)t$ is at most $C q^2 e^{-ct/(2q^8)}$. This gives a lower bound at the predicted power of $q$, without assuming existence of the quenched limit. A matching upper bound, the leading constant, fluctuation law and variance milestones remain open.

We start from the exact purity recursion of [Nahum, Vijay and Haah](https://arxiv.org/abs/1705.08975). The strict gap is predicted in [Zhou and Nahum](https://arxiv.org/abs/1804.09737). The change of measure and fractional moment approach is inspired by [Lacoin](https://arxiv.org/abs/0901.0699). A difficulty here is that the next random update depends on the entire entering state. The proof uses an exact tilt on individual unitaries which closes the **mean** with two-step memory. No independent polymer-weight representation of the random purity is assumed.

## 1. Gates tilted away from identity

Use the infinite line with alternating Haar brickwork starting from $|0\rangle^{\otimes\mathbb Z}$. A bond $x$ denotes $(x,x+1)$. For each layer $s$ define $Z_s(x)$ at the active bonds only, as the purity of either side immediately after the layer. This is a finite-cone definition. In a two-copy contraction the swap on a half-line commutes through all gates entirely in either side. At each earlier layer the region between untouched identity and swap backgrounds grows by at most one site per end. Hence the required purity can be computed in any sufficiently long finite chain, consistently on every finite set of bonds and times, with the product input. At the central bond the law agrees with the question for $L\ge2t$, choosing parity to make it active last. Use $Z_0(x)=1$ on the parity preceding layer one. Set $W_s(x)=\alpha^{-s} Z_s(x)$ and $P f(x)=(f(x-1)+f(x+1))/2$. Functions on one parity are extended by zero off it.

Condition on all earlier layers. Only the gate $U$ across $x$ matters for $Z_s(x)$. It is a real polynomial of bidegree at most $(2,2)$ in entries of $U$ and their conjugates. Haar averaging gives
$$
 \mathbb E[W_s(x)\mid\text{past}]=P W_{s-1}(x).
$$
Indeed the single-site swap at the cut averages under two-copy conjugation to $q/(q^2+1)$ times the sum of identity and the full bond swap, by projection onto this two-dimensional commutant and tracing against its two generators. If instead $U=I$, $Z_s(x)=Z_{s-2}(x)$ for $s\ge2$, since the intervening layer was idle across $x$.

The dimension of the functions of $U$ matters for the size of the gap. Write $\mathcal U=U^{\otimes2}$ on the doubled two-site space of dimension $q^4$ and let $F$ swap the copies of just the right site. The possible purity functions are contained in the real vector space
$$
 \mathcal V=\{f_T(U)=\operatorname{Tr}(T\mathcal U^\dagger F\mathcal U):
                       T=T^\dagger\}.
$$
Indeed in the swap expression one can contract the entering two-copy density with all exterior swaps first, leaving $T$ on the doubled bond. The contraction is Hermitian by cyclicity under the exterior partial trace. This space has dimension $M\le q^8$, contains constants since $\operatorname{Tr}F\ne0$ and is invariant under right translations, which conjugate $T$.

There is a bounded real $K$ on $U(q^2)$ with $\int K f\,dU=f(I)$ for all $f\in\mathcal V$. Haar $L^2$ is nondegenerate on this finite-dimensional function space by continuity and full support. For a real orthonormal basis $f_i$, take $K(U)=\sum_i f_i(I)f_i(U)$. The sum $\sum_i f_i(U)^2$ is constant by right invariance and orthonormal basis independence. Its integral is $M$. Thus $|K|\le M$, $\int K^2=M$ and $\int K=1$. Tilt one gate by the density
$$
 D(U)=1+d(1-K(U)).
$$
When $d q^8\le1/2$ it integrates to one and is at least $1/2$. Also $\int D^{-1}\,dU\le 1+2d^2 q^8$, by expanding $1/(1+z)=1-z+z^2/(1+z)$.

## 2. A deterministic kernel

Consider a block of $n$ layers conditioned on the complete entering history at absolute time $m$. Write $e_s(x)$ for the conditional mean of $W_{m+s}(x)$ under independent tilts at selected bonds within the block. In particular $e_0=W_m$ and all $e_s$ are nonnegative. At tilted sites the two gate evaluations give
$$
 e_s=(1+d)P e_{s-1}-b e_{s-2},\qquad b=d/\alpha^2,              \tag{2}
$$
and at ordinary sites $e_s=P e_{s-1}$. At $s=1$ the subtracted term uses the known preceding row, or for $m=0$ uses the constant initial purity (equivalently $e_{-1}=\alpha$ on the corresponding parity). Only its nonnegativity will matter.

Let $G_0=\delta_0$, $G_{-1}=0$ and $G_s=(1+d)P G_{s-1}-bG_{s-2}$. Put $a=(1+d)/2$. For small $d$, $a^2>b$. These convolution kernels are nonnegative, since their formal generating series is
$$
 \frac1{1-az(X+X^{-1})+bz^2}
 =\sum_{j\ge0}\frac{(a^2-b)^j z^{2j}}{[(1-aXz)(1-aX^{-1}z)]^{j+1}}.
$$
Here $z$ counts steps and $X$ spatial displacement. Thus $G_s\le(1+d)^s P^s\delta_0$ by dropping the negative term. The total mass is
$$
 \|G_s\|_1=\frac{r_+^{s+1}-r_-^{s+1}}{r_+-r_-},\qquad
 r_\pm=\frac{1+d\pm\sqrt{(1+d)^2-4b}}2 .
$$
For $b\le1/8$ the discriminant is at least $1/2$ and $0\le r_-<r_+\le1$. Indeed $(1-r_+)(1-r_-)=b-d=b(1-\alpha^2)$ is nonnegative and $r_-<1$. Since $\alpha\le4/5$ this gives $1-r_+\ge9b/25$. Thus $\|G_s\|_1\le2e^{-9bs/25}$.

## 3. Localizing the gain

Take $n$ an even square, $w=\sqrt n$, $I_j=[jw,(j+1)w)\cap\mathbb Z$ and $Y_j(m)=\sum_{x\in I_j} W_m(x)$. To estimate $Y_i(m+n)$ tilt every active gate with $\operatorname{dist}(x,I_i)\le Rw$ throughout this block. Write $E$ for the spatial complement of the tilted interval. Set $b=H/n$ and $d=\alpha^2 H/n$ with $H,R>0$ fixed for the moment. We will take $n$ large enough that $b\le1/8$ and $d q^8\le1/2$. By positivity $e_s\le(1+d)^sP^s e_0$. Applying the inhomogeneous recurrence from (2) gives the componentwise bound
$$
 e_n\le G_n*e_0+
 b\sum_{s=2}^n G_{n-s}*\big[{\bf1}_E(1+d)^{s-2} P^{s-2}e_0\big].
                                                               \tag{3}
$$
Indeed use zero past at row $-1$ in the homogeneous recurrence. The first-row forcing is nonpositive everywhere. At subsequent rows the forcing outside the tube equals $b e_{s-2}-dP e_{s-1}$ and inside is zero. Iterating by convolution with the nonnegative $G$ proves (3), even though (2) itself has a negative coefficient.

Sum over $I_i$. For any unit of entering mass the first term costs at most $2e^{-9H/25}$. In the second, from any $x\in E$ the kernel $G_{n-s}$ sends at most $(1+d)^{n-s}2e^{-R^2/2}$ into the target, by the simple walk tail bound. This bound follows from $(\cosh v)^k\le e^{kv^2/2}$ and exponential Markov for $k\le n$. Hence the total coefficient per entering site is bounded by
$$
 D_0=2e^{-9H/25}+2H e^H e^{-R^2/2}.
$$
For sites in $I_j$ far from $I_i$, bound both terms of (3) for a single input by dropping the restriction to $E$ and using heat-kernel domination. They then cost at most
$$
 D_{j-i}'=2(1+H)e^H \exp[-((|j-i|-1)_+)^2/2],
$$
using walks of length $n$ and $n-2$. Thus, under the tilted measure, the conditional mean of $Y_i(m+n)$ is at most $\sum_j A_{j-i}Y_j(m)$ where $A_k=\min(D_0,D_k')$. This argument takes minima of bounds on the same nonnegative columns of (3).

For example take $H=32$ and $R=12$. Then $D_0<1/20000$ by $e>2.7$, giving a contribution below $27/\sqrt{20000}$ from $|k|\le13$ to $\sum_k\sqrt{A_k}$. On each tail starting at $|k|=14$, the first $\sqrt{D_k'}$ is $\sqrt{66}\exp(16-169/4)<10^{-6}$ and successive ratios are below $1/2$. Thus $\sum_k\sqrt{A_k}<1/4$. Take $n=N_0 q^8$ for $N_0=2^{40}$, an even square. This ensures $b\le1/8$ and $d q^8\le1/2$. The number of changed gates is at most $(2R+3)n^{3/2}$. For the product density $\mathcal D$, independence and $\alpha\le2/q$ give
$$
 \mathbb E_{\rm Haar}\mathcal D^{-1}\le
 \exp\left(\frac{2(2R+3)H^2\alpha^4 q^8}{\sqrt n}\right)
 \le\exp\left(\frac{32(2R+3)H^2}{\sqrt{N_0}}\right)\le4
$$
since $32(2R+3)H^2/\sqrt{N_0}=27/32<1<\ln4$.

## 4. Iteration

Conditional Cauchy–Schwarz under the original Haar law, inserting $\sqrt{\mathcal D}$ and its reciprocal, gives
$$
 \mathbb E[\sqrt{Y_i(m+n)}\mid\text{past}]
 \le 2\sum_j \sqrt{A_{j-i}}\sqrt{Y_j(m)} .
$$
This holds for each $i$ with its own choice of tilt. The supremum over $i$ of the **original** expected square root thus contracts by a factor at most $1/2$ per block. At any remainder time $0\le m<n$, $\mathbb E W_m(x)=1$ on active sites by the untilted recursion, so the starting supremum is at most $\sqrt w$. For $t=m+kn$ this gives $2\sqrt w\,\exp(-(\ln2)t/n)$ as an upper bound at the central site, proving (1) with $c=(\ln2)/N_0$ and $C=2N_0^{1/4}$.

## Reproduction

Run `python -I -B -X utf8 check.py`. Rational tests compare the memory kernel recurrence to its positive coefficients and to heat-kernel domination. A finite tube test verifies the inhomogeneous convolution including the row-one correction. The general proof uses no simulation.
