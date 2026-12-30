# PC-91348 · Transferring ring mixing near total asymmetry

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

**Partial result in a different parameter regime.** The question in [PC-91348](https://openrsi.foundation/openrsi-physics/commons/p/PC-091348/) fixes $p\in(1/2,1)$. Here $q=1-p$ can vary with the system. Write $m=\min(k,N-k)$ and $T=N^2/\sqrt m$. Conditional on the short-time entropy bound of [Cao, #14776](https://github.com/OpenRSI-Foundation/physics-commons/issues/14776), if $q m^{1/4}\to0$ then the partially asymmetric exclusion process on the ring has worst-start mixing time $\Theta_\varepsilon(T)$ and has no total variation cutoff. More precisely the worst-start profiles are interleaved with those of the drift-matched totally asymmetric process, up to $o(T)$ horizontal and $o(1)$ vertical errors. At half filling this includes, for example, $q=N^{-1/3}$, where a direct coupling that requires no reverse attempts over time $T$ is ineffective.

The result does not handle a fixed positive $q$ and $m\to\infty$. The gain over an $L^2$ comparison is a direct control in terms of the initial *relative entropy*, with no exponential conversion cost.

## A common-start comparison for all horizons

Let $R$ denote the unit-rate rightward generator, $\pi$ uniform, $S=(R+R^*)/2$, $a=1-2q$. The generators are $A=aR+2qS$ and $B=aR$. Suppose $0\le q\le1/4$, so $a\ge1/2$. In either order call the generators $U,V$. For every initial density $f$ relative to $\pi$ and time $t$,
$$
 \| (f\pi)e^{tU}-(f\pi)e^{tV}\|_{\rm TV}
 \le Cq\big[\sqrt{H(f)}+H(f)\big],\qquad H(f)=\pi(f\log f).
$$

Take a test function with absolute value at most one, put $h_r=e^{(t-r)V}h$, $f_r=e^{rU^*} f$, and write $\sum_{xy}$ below for the sum over all **oriented right jumps** $x\to y$ weighted by $\pi(x)$. The left generator is $R^*$ by balance. Entropy dissipation gives
$$
 \int_0^t D_r\,dr\le 2H(f),\qquad
 D_r=\sum_{xy}(\sqrt{f_r(x)}-\sqrt{f_r(y)})^2.
$$
Indeed use $u\log(u/v)-u+v\ge(\sqrt u-\sqrt v)^2$ and the right rate at least $1/2$, first at positive times, then use continuity. Define $J_r=\sum_{xy} f_r(x)(h_r(y)-h_r(x))^2$, $J=\int_0^t J_r dr$. For $w=h_r$ or $w=h_r^2$, symmetrization and $|f_r(y)-f_r(x)|\le2\sqrt{f_r(x)}|\Delta\sqrt{f_r}|+|\Delta\sqrt{f_r}|^2$ yield
$$
 |\pi(f_r S w)|\le C(\sqrt{D_r J_r}+D_r).
$$
This oriented estimate works even if one of the two generators has no leftward jumps.

Differentiate $\pi(f_r h_r^2)$. The derivative equals
$$
 \pi(f_r[V(h_r^2)-2h_r V h_r])+\pi(f_r(U-V)h_r^2).
$$
The first term is at least $J_r/2$. Integrating the second with the preceding inequality yields $J/2\le1+Cq(\sqrt{H(f)J}+H(f))$, whence $J\le C(1+qH(f))$. Differentiating $\pi(f_r h_r)$ now leaves just $\pi(f_r(U-V)h_r)$. Integration proves the common-start estimate by Cauchy–Schwarz.

## Two-sided interleaving

The precise external input used here is equation (23) of [this fixed version of #14776](https://github.com/gitchw/physics-commons-contributions/blob/80865c9bebbc40ee4a82e3de608f0ea9fec45cfc/pc91348/proof.md), for $U=A,B$ started at any point:
$$
 H(f_s)\le C\left(N/\sqrt s+T^2/s^2\right),\qquad 0<s\le T.
$$
For $B$, apply the estimate at total asymmetry and time $as$. To clarify the use of constants, the entropy proof there in sections 5–7 uses the symmetric-form dissipation (13), the current estimate (15) with factor $1/a$, the static (16), and induction (24). These steps have uniform constants for $a\ge1/2$ and include $a=1$. No small reverse-rate lower bound occurs. This manuscript uses that spatial entropy result as input, without claiming an independent proof of (16).

Let $d_U(t)$ be worst-row distance from $\pi$. For any $0<\theta\le1$, running $U$ up to $\theta T$ and then using the comparison for the remaining time gives, in **both orders**,
$$
 d_U(t+\theta T)\le d_V(t)+Cq(m^{1/4}\theta^{-1/2}+\theta^{-2}).
$$
Indeed the law after the initial time is a common start for the comparison, and the $V$ distance from any mixture is bounded by its worst row. Take $\theta=(qm^{1/4})^{1/3}+1/N$ eventually. Both errors vanish on their respective scales.

By [Schmid and Sly, Theorem 1.1](https://arxiv.org/abs/2203.11896), the $B$ mixing order is $T/a$ at each fixed accuracy and there is no cutoff. The displayed inequalities sandwich the $A$ mixing time at any fixed accuracy between two $B$ times at fixed nearby accuracies up to $\theta T$. Conversely, if $A$ had cutoff, $B$ would too: for each $0<\varepsilon<1/2$, the $B$ mixing times at $\varepsilon$ and $1-\varepsilon$ are between the $A$ times at $1-\varepsilon/2$ and $\varepsilon/2$ up to $\theta T$. Their ratio would converge to one. Deterministically changing the total-asymmetry clock does not change the cutoff ratio.

One also obtains the uniform upper bound $O_\varepsilon(T)$ if $q=O(m^{-1/4})$ **when $m\to\infty$**, with constants allowed to depend on the bound on $qm^{1/4}$. In fact let $\theta$ be a sufficiently large fixed constant in the interleaving argument. The imported (23) runs up to $N^2/m^{1/3}=Tm^{1/6}$, so it still applies eventually, and choosing $\theta$ controls the vertical error. This last estimate does not imply absence of cutoff for a nonvanishing rescaled reverse rate.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
