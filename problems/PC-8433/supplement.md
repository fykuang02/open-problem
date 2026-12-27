# PC-8433 · A dynamical width barrier and a linear bound under confinement

For [PC-8433](https://openrsi.foundation/openrsi-physics/commons/p/PC-008433/) write $a=J_L$, $b=J_R$, $0<a<b$, $r=a/b$, and use the notation of [#8783](https://github.com/OpenRSI-Foundation/physics-commons/issues/8783). With launch at zero, $\rho_n=|\psi_n|^2$, $P=\sum\rho_n$, $M=\max\rho_n$, $\pi_n=\rho_n/P$, denote the normalized mean and variance by $\mu,m_2$. The potential is real and bounded and $g>0$. All results here are deterministic.

**Credit and baseline.** The [review of #8783](https://github.com/OpenRSI-Foundation/physics-commons/issues/8783#issuecomment-8098405258) points out that $m_2\ge(1-\max\pi_n)/2$ by the independent-copy variance formula. If $\limsup m_2<1/4$, a unique site carries more than half the normalized weight at all sufficiently late times. The disjoint open sets of times for these sites cover a connected ray, so this is one fixed site $n_*$. The conserved sum $\sum r^n\rho_n=1$ gives $P<2r^{-n_*}$ on the ray. This argument by the reviewer supersedes the small-width estimate (11) of #8783. Its conditional resonance test (9) is separate.

**Further partial results.**

1. If $m_2$ is bounded then $M(t),P(t)=O(1+t)$.
2. At any time $t$ with $\mu(t)\in\mathbb Z+1/2$, setting $Q=1+P(t)$, one has
$$
 \sup_{0\le s\le 1/Q} (m_2(t+s)-1/4)_+\ \ge\ c/Q^2
 \tag{A}
$$
for $c>0$ depending only on the equation parameters and the potential bound.
3. Consequently $P$ is bounded whenever $(1+P(t))^2(m_2(t)-1/4)_+\to0$. In particular it suffices that $m_2(t)\le1/4+o((1+t)^{-2})$, including the case $m_2(t)\le1/4$ eventually.

The arguments do not settle arbitrary $\limsup m_2=1/4$, or select the typical disorder behavior.

## 1. A bounded width limits record growth

Suppose $m_2\le B$ throughout, enlarging $B$ to cover any initial compact time interval. The finite-time exponential moment bounds in Section 1 of #8783 justify moment differentiation and continuity. Chebyshev gives $P\le C_B M$ by taking an interval of radius $2\sqrt{B+1}$ about $\mu$. When $M\le A$ every site with $\rho_j\ge A/4$ thus satisfies $|j-\mu|\le R$ for fixed $R=1+2\sqrt{BC_B}$.

Consider the first record $M(t_A)=A$ for large $A$ and a maximizing site $x$. Go back to the last preceding time $\sigma$ with $M=A/2$. On this passage set $y_j=\rho_j/A$, $z_j=\psi_j/\sqrt A$, $X_j+i I_j=\bar z_j z_{j+1}$. We have $|z_j|\le1$. For $d=1/4$ or $1/2$ put $h_d(y)=(y-d)_+^4$ and
$$
 D_j=\int_0^1 h_d''(u y_j+(1-u)y_{j+1})\,du,\qquad
 S_d=\sum_j r^{j-x}h_d(y_j),\qquad
 F_d=S_d+\frac{2a}{gA}\sum_j r^{j-x} D_j X_j .
$$
This localizes the correction from Section 2 of #8783 at an intensity threshold. While $|\mu-x|\le K$ for fixed $K>R$, all nonzero terms, including those in differentiated sums, lie within $K+R+1$ of $x$. In fact $D_j$ and its first derivatives vanish when both intensities are at or below $d$. Uniformly on such a segment,
$$
 |F_d-S_d|+|\dot F_d|\le C_{B,K}/A. \tag{B}
$$
Indeed $\dot y_j=2a I_j-2b I_{j-1}$ and $\dot X_j=-gA(y_j-y_{j+1})I_j+O(1)$. The displayed large term cancels $\dot S_d=2a\sum_j r^{j-x}D_j(y_j-y_{j+1})I_j$. All remaining contributions obey (B) since $h_d$ has three continuous bounded derivatives on $[0,1]$ and the $y_j$ have bounded derivatives.

At $t_A$ the quantity $S_{1/4}$ is between $(3/4)^4$ and a fixed constant $U_B$, since its sites lie within $2R$ of $x$. Going backwards from $t_A$, stop at the first occurrence of $|\mu-x|=K$ or at $\sigma$, whichever comes first. At $\mu=x+K$, $S_{1/4}\le(2R+2)r^{K-R}$. At $\mu=x-K$, some site has $y_j\ge1/2$ and $S_{1/4}\ge (1/4)^4r^{-K+R}$. Choose $K$ once to make the former less than half the final lower bound and the latter larger than $U_B+1$. If instead the stop is at $\sigma$, $S_{1/2}$ is zero there and at least $1/16$ at $t_A$. In every case one of the two observables changes by a fixed positive amount. By (B) this takes time at least $c_B A$ for large $A$. The asserted linear growth bound follows by considering all first records.

## 2. An unavoidable overshoot near a half-integer mean

Translate the half-integer mean to $1/2$ and reset the clock locally to zero. The exact identity
$$
 E(s):=\sum_n n(n-1)\pi_n(s)=m_2(s)-1/4+(\mu(s)-1/2)^2 \tag{C}
$$
controls all weight off $\{0,1\}$ with its second moment. To prove (A) by contradiction, suppose there is a sequence of these crossings with
$$
 \sup_{[0,1/Q]}(m_2-1/4)_+=o(Q^{-2}).
$$
The little-oh is along this sequence, allowing bounded $Q$ as well. Use $w_n=\psi_n/\sqrt{P}$ with instantaneous normalization. Then
$$
 \dot\mu=2\sum_n ((a-b)(n-\mu)-b)\operatorname{Im}(\bar w_nw_{n+1}).
$$
Cauchy–Schwarz gives $|\dot\mu|\le 2((b-a)\sqrt{m_2}+b)$, uniformly bounded on this window. For any fixed small $0<\epsilon<1$, put $h=\epsilon/Q$. On $[0,h]$, (C) gives $E(s)=O(h^2)+o(Q^{-2})$. In the mean derivative the terms $n\ne0$ are $O(\sqrt E)$ uniformly: for $n\notin\{0,1\}$ apply Cauchy–Schwarz using $(1+n^2)\le3 n(n-1)$, and for $n=1$ use $|w_2|\le\sqrt{E/2}$. The remaining term has $|w_0 w_1|\le1/2$. Thus
$$
 |\mu(h)-1/2|/h\le (a+b)/2+O(\epsilon)+o(1).
$$

Initially $E(0)=o(Q^{-2})$, so $w_{-1}(0),w_2(0)=o(Q^{-1})$ and $|w_0(0)|,|w_1(0)|=1/\sqrt2+o(1)$ by the initial mean. The normalized equation has the original hopping, diagonal potential $V_n+gP|w_n|^2$ and additional scalar term $-\dot P/(2P)$ in $\dot w_n$. Since $|\dot P/P|\le2(b-a)$, $P(s)\le C Q$ and $|\dot w_n|\le C Q$ on the window. In the exterior equations for sites $-1,2$, integrate the diagonal terms exactly by a scalar integrating factor. Its propagator between any two times in $[0,h]$ is $1+O(\epsilon)$ uniformly. In the forcing, every neighbor varies by $O(\epsilon)$ from its initial value. The other exterior neighbors $-2,3$ start at $o(Q^{-1})$. It follows that
$$
 w_{-1}(h)/h=-iaw_0(0)+O(\epsilon)+o(1),\qquad
 w_2(h)/h=-ibw_1(0)+O(\epsilon)+o(1).
$$
Here $o(1)$ is taken at fixed $\epsilon$, and all $O(\epsilon)$ constants are independent of it. Keeping just these two terms of $E(h)$ gives
$$
 \frac{m_2(h)-1/4}{h^2}\ge a^2+b^2-\frac{(a+b)^2}{4}-O(\epsilon)-o(1).
$$
The constant is positive. Choose $\epsilon$ small, then take the sequence limit to contradict the hypothesized upper bound $o(1)/\epsilon^2$. This proves (A).

## 3. From the barrier to bounded intensity

If $(1+P(t))^2(m_2(t)-1/4)_+\to0$, then the same smallness holds uniformly on each late window in (A), using $e^{-2(b-a)}\le P(t+s)/P(t)\le e^{2(b-a)}$ there. Hence there are no sufficiently late half-integer means. Continuity confines $\mu$ to a fixed unit cell. The gauge sum and Jensen's inequality give $1/P=\sum_n\pi_n r^n\ge r^\mu$, bounding $P$ by $r^{-N}$ for an upper endpoint $N$ of that cell. The time-only hypothesis in result 3 implies the intensity-dependent one by Section 1.

This is a conditional restriction on any possible late law. It makes no assertion that the stated width hypotheses hold for the disordered examples.
