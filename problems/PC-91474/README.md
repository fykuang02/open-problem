# A polynomial bound for stationary points of blackbody drag

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91474](https://openrsi.foundation/openrsi-physics/commons/p/PC-091474/). Related threads include [#14348](https://github.com/OpenRSI-Foundation/physics-commons/issues/14348) · [#15470](https://github.com/OpenRSI-Foundation/physics-commons/issues/15470) · [#15622](https://github.com/OpenRSI-Foundation/physics-commons/issues/15622) · [#15723](https://github.com/OpenRSI-Foundation/physics-commons/issues/15723).

## Result

For the exact sharp-line model
$$
 D(\eta)=-\sum_i c_i\int_{-1}^1\frac{u\,du}{\exp(x_i(\cosh\eta+u\sinh\eta))-1},
 \qquad 0<x_1<\cdots<x_n,\quad c_i>0 ,
$$
write $d$ for the largest number of $\log x_i$ in a closed unit interval. The number of **distinct** stationary points on $\eta>0$ satisfies
$$
                          N\le C n(1+d)^K .
$$
In particular there is an absolute polynomial bound without separation. This leaves the proposed bound of $n$ strict maxima open.

The [proposal](https://github.com/DelicateNorman/thermal-drag-peaks/blob/e5f832ed9c5c94be7616df75cebc18bbe01536fe/proof.md), [band argument](https://github.com/JRMark-Lab/openphysics/blob/4c5a55c4b44b0774104e151bfc97c6243a7f2a4b/PC-91474/proof.md) and [explicit band bounds](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91474/submission/proof.md) give context. My starting point is [Qingyun Qian, #15723, §§2–5](https://github.com/QingyunQian/OpenProblemHunter/blob/3332bd157caafddbdb51c41adaa670ea93d9ccbf/problems/statistical/PC-091474-subexponential-drag-peak-count/submission/solution.md), which gives $\exp(C\sqrt n)$ and $Cn\exp(Cd)$. I retain the reflected endpoint **inside** the moment comparison. This allows a test degree exponential in the propagated length instead of linear.

## The input from #15723

Set $Q(z)=z^2e^{-z}/(1-e^{-z})^2$, $a_i=c_i/x_i$,
$$
 \Phi(\eta)=\sum_i a_i[Q(x_i e^{-\eta})+Q(x_i e^\eta)],\quad
 R=(1-e^{-2\eta})\Phi'-(1+e^{-2\eta})\Phi .
$$
By §2 it suffices to count distinct zeros of $R$ above $1/2$, plus one. By §5 one needs only $O(n)$ intervals of a sufficiently small fixed length and $O(n)$ additional zeros. Indeed away from fixed translates of each $\log x_i$ the small-argument lines contribute negative terms with bounded relative slope and the large-argument lines contribute positive terms of strictly greater relative slope. Every zero in such a gap is increasing.

Use the one-sided cluster lemma of §3 and the beginning of §4, through their Eq. (3). If at least $2m+2$ zeros lie in such a short interval, normalize at the last zero as there ($\Phi=1$). For a sufficiently large absolute $K_0$ and large $H$ satisfying $m\ge e^{K_0H}$, there is $s>6H$ with
$$
 \Phi(s)\ge c,\qquad |R|\le \exp(-e^{10H})\quad\text{on }[s-6H,s].
$$
This is the substantial interpolation and analytic propagation input used here. With $A=\Phi(s)/(2\sinh s)$ the identity
$(\Phi/\sinh\eta)'=R/[(1-e^{-2\eta})\sinh\eta]$
then yields
$$
 \Phi(\eta)=A(e^\eta-e^{-\eta})+O(\exp(-e^{10H}))
 \quad (s-5H\le\eta\le s),
$$
since $\sinh\eta\int_\eta^s du/\sinh u$ is bounded for $\eta\ge1$.

Take $\tau=s-2H$, $v_i=x_i e^{-\tau}$, $w_i=x_i e^\tau$, $\alpha_i=a_i/(Ae^\tau)$ and $p=e^{-2\tau}$. Put $h=\lfloor e^H\rfloor$. On $1/2\le t\le 2h+1$ the last display at $\eta=\tau-\log t$ gives
$$
 \sum_i\alpha_i\{Q(v_i t)+Q(w_i/t)\}=t^{-1}-pt+O(\exp(-e^{9H})).
 \tag{1}
$$
Positivity at $s-5H$ gives the crucial budget
$$
                  \sum_i\alpha_i Q(w_i e^{-3H})\le C e^{-3H}. \tag{2}
$$
In particular the reflected sum at $1/2,1,2$ is negligible. The forward difference at $1,2$ is at least $1/3$. As in #15723 this implies
$\sum_{l\le v_i\le M}\alpha_i\ge c$
for absolute $0<l<M$. For small $v$ use $(Q(v)-Q(2v))/Q(v)\to0$ and for large $v$ use $Q(v)/Q(v/2)\to0$ to remove the two tails.

## A signed density for reflection

For $w>0,t>0$,
$$
 t^{-2}Q(w/t)=\int_0^\infty e^{-tr}\,g_w(r)\,dr,\qquad
            |g_w(r)|\le C(r+w r^2).
 \tag{3}
$$
To verify, use $Q(z)=\sum_{k\in\mathbb Z}z^2/(z+2\pi i k)^2$. After division by $z^2$ the sum has the poles and principal parts of $1/(4\sinh^2(z/2))$. Their difference is entire, periodic and tends uniformly to zero at both ends of a horizontal real-direction strip of imaginary width $2\pi$ (bound the sum by $O(1/|\Re z|)$). This proves the identity. The term $k=0$ contributes $r$ to the density. For $k\ne0$, put $a=w/(2\pi k)$. The corresponding transform is
$$
 \left(\frac1t-\frac1{t-ia}\right)^2 .
$$
Its inverse is the convolution of $1-e^{iar}$ with itself on the half-line, bounded by $C r\min(1,(ar)^2)$. Summing this bound, split at $|k|=wr$, proves (3) and justifies the exchange. Opposite indices pair to a real density.

Fix a large absolute $B$ to be chosen below. For $w_i\le Bh^2$ the sum of $\alpha_i$ is at most $C e^{-3H}$ by (2), since $Bh^2e^{-3H}\to0$. The sum of their weighted densities is therefore bounded in modulus by $C_B(r+r^2)$. For the remaining lines, uniformly in $1\le t\le 2h+1$,
$$
 Q(w_i/t)\le C e^{-Bh/8} Q(w_i e^{-3H})
$$
for large $H$. Indeed $Q(z)\le C e^{-z/2}$ and $Q(y)\ge e^{-y}$ on the positive axis, and $1/(2t)-e^{-3H}\ge 1/(8h)$. By (2) their total is exponentially small in $h$, with adjustable exponent. Neither estimate uses a bound on the unweighted size of the original strengths.

## Moment test and count

Define the positive measure of #15723
$$
 \mu=\sum_i\alpha_i v_i^2\sum_{k\ge1} k e^{-k v_i}
                 \delta_{e^{-k v_i}} .
$$
At $t=j+1$ its moment of order $j$ is the forward sum divided by $t^2$. Thus by (1)–(3), through degree $2h$ these moments agree up to $O(e^{-Bh/8}+\exp(-e^{9H}))$ with the moments on $0<u<1$ of the signed density
$$
 g(u)=\tfrac12 r^2-p-\sum_{w_i\le Bh^2}\alpha_i g_{w_i}(r),\qquad r=-\log u .
$$
In fact $u^jdu$ corresponds to $e^{-tr}dr$ after reversing limits. Consequently $|g(u)|\sqrt{u(1-u)}\le C_B$.

For $l\le v_i\le M$, use the same Chebyshev test as #15723 with $u_0=e^{-v_i}$,
$$
 K(u)=\sum_{j=0}^h T_j(2u_0-1)T_j(2u-1),\qquad P(u)=K(u)^2/K(u_0)^2.
$$
On this fixed interior range $K(u_0)\ge c h$ by summing squared cosines. Orthogonality gives $\int P|g|\le C_B/h$. The absolute coefficient sum of $P$ is at most $C_1^h$ with $C_1$ independent of $B$, by the Chebyshev recurrence (the next norm is at most six times the current plus the preceding). Choose $B>8(\log C_1+1)$. Since $P\ge0$ and $P(u_0)=1$,
$$
              \alpha_i v_i^2 e^{-v_i}\le\int P\,d\mu\le C_B/h .
$$
The lower bound for the sum of the strengths in this window now forces at least $c h$ lines in a log-frequency interval of fixed length. Thus $d\ge c e^H$. Taking $H=(\log m)/K_0$ for sufficiently large $m$ bounds the local zero count by $C(1+d)^{K_0}$. The reduction at the start proves the theorem. The constants are existential and may be large.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
