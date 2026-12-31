# Normal speeds and physical time conditional on a long alternating run

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91149](https://openrsi.foundation/openrsi-physics/commons/p/PC-091149/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, source comparison, drafting and checks. Partial result for independent review.

Use the launch and constants in Xinglang Zhang and Zhiqing Cui [#10190](https://github.com/OpenRSI-Foundation/physics-commons/issues/10190). Let $g_n$ be the incoming normal speed at impact $n$ with $g_0=1$, $T_N$ the elapsed time through impact $N$, and condition on success through $N$. Write
$$
 s=-\log d/\log N,\quad t=\sqrt N\,\theta,\quad
 (U,V)=\sqrt{Nd}(u,v),\quad A(b)=\frac{b-p^2}{p-p^2}.
$$
Draw $(b,s,t,U,V)$ uniformly in Lebesgue measure on
$$
 p^2<b<1,\quad 0<s<1,\qquad
 q(U^2+V^2)\int_0^1e^{at^2x}\,dx<p A(b)^3 .
$$
Define $Y$ by
$$
 Y'=at^2Y+(q/p)(U^2+V^2)Y^2,\qquad Y(0)=A(b)^{-3}.
$$
The conditional rescaled launch converges in total variation to this draw. Jointly,
$$
 \frac{T_N}{d}\Longrightarrow\frac1{b-p^2},\qquad
 \frac{g_{\lfloor Nx\rfloor}}{p^{\lfloor Nx\rfloor}}\Longrightarrow
 A(b)\exp\left\{-\frac{\alpha t^2x/2+
 (1+1/p)(U^2+V^2)\int_0^xY(y)\,dy/(2p)}{p-p^2}\right\}
$$
in distribution, uniformly in $x\in[\eta,1]$ for each $\eta>0$ (equivalently use linear interpolation). Here $\alpha=(1+r)/2$. In particular the limiting time ratio has tail $[(1-p^2)y]^{-4}$ for $y\ge1/(1-p^2)$.

## Proof

Use [Zhang and Cui §§5–13,17](https://github.com/DelicateNorman/critical-rebounds/blob/6394cc611220fdab4da220e4478ce25515b21703/proof.md) and the probability asymptotic in Qingyun Qian [#10661](https://github.com/OpenRSI-Foundation/physics-commons/issues/10661). The launch Jacobian including density is $\log N/(8\pi N^{3/2})$. On the displayed region the success indicators tend to one pointwise, and by these inputs the total rescaled volume tends to the volume of this region. Hence convergence in $L^1$ by dominated convergence on the region and subtraction. Its $b$ marginal is proportional to $A(b)^3$ by the transverse area, yielding the asserted time tail once the deterministic limit is shown.

Fix a draw in this region. Use the notation of the cited sections,
$$
 P_n=g_{n+1}/g_n,\quad F(P)=\alpha-r/P,\quad
 L_n=(T_{n+1}-T_n)/g_n,\quad Y_n=P_n L_n/(d A(P_n)^3).
$$
There is strict slack so the bounded slow-variable estimates hold through the final step, with the next candidate ratio available. Uniformly $Y_n=Y(n/N)+o(1)$ and $P_n=p+O(\xi^n+1/N)$ for some $\xi<1$, in a compact subset of $(p^2,\infty)$. Using $P A(F(P))=pA(P)$ gives
$$
 \log\frac{g_m}{p^m}
 =\log\frac{A(P_0)}{A(P_m)}
  +\sum_{n<m}\log\frac{A(P_{n+1})}{A(F(P_n))}.
$$
By Zhang and Cui §§9–10 the summand is
$$
 -\frac{\alpha X_n^2/2+(1+1/p)W_n^2}{p-p^2}
 +O\left(\frac{\xi^n+N^{-1/2}+\sqrt d}{N}\right),
 \qquad X_n=\theta_{n+1},\quad W_n=\sqrt{L_n}u_n.
$$
Indeed the speed-ratio expansion is smooth and even under simultaneous sign change of $X,W$, with constant term exactly $F(P)$ for any small $g\sqrt L$. Evaluating quadratic coefficients at $(p,0)$ in $(P,g\sqrt L)$ costs the stated error. By §13, $NX_n^2\to t^2$ and $NW_n^2=Y(n/N)(U_n^*)^2/p+o(1)+O(\xi^n)$, alternating $U,V$. Pairing yields the displayed integral uniformly for partial sums. The prefactor converges uniformly away from zero.

For time, $g_n\le C p^n$ by this same product, and $L_n/d$ is bounded. At each fixed $n$, put $h_n=A(b)+(1-A(b))p^n$. The collinear limit gives $g_n\to p^n h_n$, $P_n\to p h_{n+1}/h_n$ and $A(P_n)\to A(b)/h_n$. Thus
$$
 \lim T_N/d=\sum_{n\ge0}\frac{p^n}{p h_n h_{n+1}}
           =\frac1{p(1-p)A(b)} .
$$
Subtract successive reciprocals of $h_n$ and use continuity at $A(b)=1$. Geometric domination justifies the sum. The pointwise joint limits transfer by the launch $L^1$ result using bounded continuous tests.

## Scope and verification

Uses the normalization from #10661 without an independent tail proof. The path convergence excludes the initial transient and gives no uniform integrability claim. Run `python check.py` in this directory with Python 3.10 or newer. The finite check is separate from the proof.
