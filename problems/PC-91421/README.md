# PC-91421 · The first finite-ring correction to the restart penalty

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

**Conditional partial result.** I use the polynomial coupling estimates of [Cao, #14728](https://github.com/OpenRSI-Foundation/physics-commons/issues/14728), as specified below. With the notation and the two exact parallel updates of [PC-91421](https://openrsi.foundation/openrsi-physics/commons/p/PC-091421/), put $L=N\sqrt p$, $\delta=L^4/N$, and $d_N$ equal to the comparison delay in (5) of that proof. For any fixed $\epsilon>0$, along $L\to\infty$, $N\ge L^{5+\epsilon}$, I get
$$
 \frac{D_N^F-d_N}{p}=1-\frac{1}{2L}+o(L^{-1}),\qquad
 \frac{D_N^A-d_N}{p}=4-\frac{5}{L}+o(L^{-1}).
$$
Thus the normalized difference approaches three **from below**, with deficit $9/(2L)+o(1/L)$, in a growing polynomial range. The result refines the accuracy in a subrange of Cao's window. It does not extend the leading limit to $\delta$ of order one. The bridge statistic already appears in [Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14069) for $L^2$ tending to a finite number. One cannot obtain this expansion for growing $L$ just by iterating that limit.

## Quantitative reduction to two independent rise counts

Here references to equations refer to [the fixed proof of #14728](https://github.com/gitchw/physics-commons-contributions/blob/ad10f3723c138759b7e0f8ff6cc7a87c87204c04/pc91421/proof.md). The reduction uses its exact stationary construction and estimates (8), (15), (17), the oscillation-dependent coupling trial of section 4, and the **bounded** moments of every fixed order proved just after (18). These are imported inputs. I have not independently re-proved the coupling trial. The previous unquantified conclusion (19) alone would not suffice.

For either rule let $R_t$ be the integer cyclic variation of the difference of the projected height $b_t$ and the stationary comparison height $Y(t+1)$. For each $0<\eta<1$,
$$
 \Pr(R_t>0)=O_\eta(\delta^{1-\eta}).
$$
In fact put $B=\delta^{-\eta/2}$ and take the trial of duration $\lceil A_0 B^2 L\rceil N$ rows. If the proof's bounded-oscillation trial requires $B\sqrt L\le L$, use the unrestricted $O(N L^2)$ trial when that inequality fails. Otherwise exclude the events $\operatorname{osc}Y(t+1)>B\sqrt L/2$ and $R_t>B\sqrt L/2$. Their probabilities are $O_j(B^{-j})$ for every fixed $j$. The subsequent independent mark rows give synchronization probability at least $\gamma>0$ for the unperturbed dynamics when the initial state is retained. By (15) the unconditional probability of any active mark over the trial, including the two endpoint rows, is $O(B^2\delta)$. Equation (17) turns synchronization with no such mark into equality of shapes. Stationarity therefore bounds $\gamma\Pr(R_t>0)$ by the sum of the two exceptional probabilities and $O(B^2\delta)$. Choose $j$ large enough. By Hölder and the uniform moments, for any fixed $j\ge1$,
$$
 \mathbb E R_t^j=O_{j,\eta}(\delta^{1-\eta})
$$
after using a smaller $\eta$ first. The corresponding expected variation of $h(t)-Y(t)$ is $O_\eta(\delta^{1-\eta}+L^3/N)$ by (6), (15).

To record the accuracy of the remaining steps of (20)–(23), write $r_1,r_2$ for independent counts with
$$
 \Pr(r_i=j)\propto\binom Nj\binom{N-1}j p^j,\qquad n=r_1+r_2 .
$$
The old flags and rises of two have expected count $O(L^3/N)$ by the preceding-$N$-rows bound after (16), which only uses the first moment in (15). In (20) altering those terms costs this order after division by $p$ because the fresh marks used there are independent of the respective preceding rows. The exceptional backward slope costs $O(L^2/N)$ by independence and (8). Multiple tags cost $O(p\,\mathbb E A_t^2)=O(pNL)=O(L^3/N)$, with $A_t$ the active count. The change of incoming tags costs $O_\eta(\delta^{1-\eta}+L^3/N)$ by the variation bound and flags, while converting incoming to outgoing comparison rises costs $O(Np+\mathbb E r_1^2/N)=O(L^2/N)$. Nonseparated bridge steps cost $O(\mathbb E n^3/N)=O(L^3/N)$ by (22).

One issue remains because the near-maximum bridge count may correlate with $R_t$. On the separated event $\mathcal G$ let $K_u$ count tagged up-steps ending within $u$ of the maximum as in (23). For every integer $q\ge2$,
$$
 \mathbb E[K_u^q\mathbf1_{\mathcal G}]\le C_q(u+1)^{3q-1}.
$$
Indeed bound by all cyclic vertices within $u$ of the maximum of the uniform simple bridge conditional on the counts and separation. Rotate at the first marked vertex, order the remaining $q-1$ cyclically and allow repetitions. Their heights relative to the first are in $[-u,u]$. Between consecutive marked vertices, including the return to the first, use the simple random walk kernel killed on reaching $u+1$. Reflection and telescoping the binomial mass differences bound this kernel for any two such heights by $C(u+1)^2(\ell+1)^{-3/2}$ at distance $\ell$: the reflected distance is $2u+2-x-y\le4u+2$ and has the same parity as the original distance. Among the $q$ distances summing to $2n$, one is at least $2n/q$, so convolution costs $C_q(n+1)^{-3/2}$. The rotation factor $2n$ and division by the bridge probability $p_{2n}(0)\asymp n^{-1/2}$ cancel this cost. Counting the heights proves the bound, with $n=0$ trivial.

When $R_t=j\ge1$ the tagged-sum error is at most $2K_{j+2}$. On $\mathcal G$ its expectation is thus bounded by
$$
 C_q\sum_{j\ge1}(j+3)^3\Pr(R_t=j)^{1-1/q}
 = O_\eta(\delta^{1-\eta}),
$$
using $\Pr(R_t=j)\le j^{-12}\mathbb E R_t^{12}$, a sufficiently large $q$, and a smaller input $\eta$. No independence is needed. Finally the uniform-bridge reflection evaluation at (23) gives
$$
 \frac{D_N^F-d_N}{p}=\mathbb E\frac n{n+1}+O_\eta(\delta^{1-\eta}),\qquad
 \frac{D_N^A-D_N^F}{p}=\mathbb E\frac{3n^2}{(n+1)(n+2)}+O_\eta(\delta^{1-\eta}).
$$
Here $L^3/N$ and $L^2/N$ have been absorbed. The error estimates hold for $L\to\infty,\delta\to0$.

## Expanding the expectations

The consecutive mass ratio is $p(N-j)(N-1-j)/(j+1)^2$. Consequently $n/L\to2$ in probability, and $\Pr(n<L)$ is exponentially small in $L$ by the geometric ratio bound between $L/2$ and $3L/4$ for either count. On $n\ge L$ use bounded convergence for $L/(n+1)$ and $L(9n+6)/((n+1)(n+2))$. Their expectation limits are $1/2$ and $9/2$. Since $\delta\le L^{-1-\epsilon}$, take $\eta<\epsilon/(1+\epsilon)$. This proves the stated correction.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
