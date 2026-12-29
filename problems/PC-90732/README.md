# Joint limit of the Kramers waiting time and the energy on the downhill flight

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90732](https://openrsi.foundation/openrsi-physics/commons/p/PC-090732/) · Research extension · Pending independent review

## Conclusion and inputs

Use the **single well** of [#5716](https://github.com/OpenRSI-Foundation/physics-commons/issues/5716). Thus $dq=p\,dt$, $dp=(-U'(q)-\gamma p)dt+\sqrt{2\gamma\epsilon}\,dW$, $H=p^2/2+U(q)$, and the start is $(q_m,0)$. Keep all three hypotheses of that proposal, including linear or stronger confinement to the left. Write $E_b=U(q_b)$, $\Delta U=E_b-U(q_m)$, $\omega_0=\sqrt{U''(q_m)}$, $I=2\int_{q_-}^{q_b}\sqrt{2(E_b-U)}\,dq$. Let $\tau_y$ be the first passage to $y$ and $X_y=(H(Z_{\tau_y})-E_b)/\epsilon$ for fixed downhill levels $q_b<y\le q_b+\eta$.

The turnover **mean** was treated by [#6289](https://github.com/OpenRSI-Foundation/physics-commons/issues/6289) and [#6309](https://github.com/OpenRSI-Foundation/physics-commons/issues/6309). I take as inputs the trapping, coupling and loop estimates in the [proof of #6289](https://github.com/sultan11th/physics-commons-research/blob/b0e18c65d8cbb79d14229cbeb6852de7cdaf251a/pc-90732/proof.md), abbreviated P. I do not independently reprove those estimates. Related sources include [Lee, Ramil and Seo](https://arxiv.org/abs/2503.12610) and [Lelièvre, Ramil and Reygner](https://arxiv.org/abs/2206.13264).

Suppose $\delta_\epsilon=\gamma I/\epsilon\to\delta\in[0,\infty)$ with $\gamma>0$. Define
$$
 A(d)=\exp\left\{\frac{1}{2\pi}\int_{\mathbb R}
 \frac{\log(1-e^{-d(u^2+1/4)})}{u^2+1/4}\,du\right\},\qquad
 M=\frac{2\pi e^{\Delta U/\epsilon}}{\omega_0 A(\delta_\epsilon)},\qquad
 a_y=\int_{q_b}^{y}\sqrt{2(E_b-U)}\,dq .
$$
For every finite set of these levels the joint limit is
$$
 \left(\frac{\tau_y}{M},X_y\right)_y
 \ \Longrightarrow\
 \left(E,\ X_*+W'_{2\delta a_y/I}-\delta a_y/I\right)_y ,
$$
with $E$ a unit-mean exponential, $W'$ standard Brownian motion, and $E,W',X_*$ mutually independent. At $\delta=0$ take $X_*=0$. For $\delta>0$ it has the density
$$
 \frac{e^{-u}}{A(\delta)}\,P_\delta(u),\qquad
 P_\delta(u)=\mathbf1_{u>0}\Pr\{u+S_n<0\ \text{for every }n\ge1\},
$$
where $S_n$ has independent increments $N(-\delta,2\delta)$ and $S_0=0$. P Lemma 11 gives the normalization. Here $X_*$ describes a limiting mark in a representation of the downhill law. We do not identify it with the first crossing energy at the saddle itself.

## 1. Occupation and marked exits

Work along an arbitrary sequence $\epsilon\downarrow0$. Choose an auxiliary level $y$ strictly between the barrier and the smallest requested level. It can be taken in a full-measure set where P Proposition 2 and the marked version below hold for the whole sequence. Use integer choices of the sufficiently large constant $C_1$ in P §2, taking the countable intersection first. Put $B=\{q<q_b,H\le U(q_m)+C_1\epsilon\}$, $O=\partial B$, $R(q,p)=(q,-p)$, $h(z)=\Pr_z(\text{hit }B\text{ before leaving }q<y)$, with the incoming boundary convention of P. Write $J_y=\int_0^\infty p e^{-H(y,p)/\epsilon}h(y,-p)\,dp$. Let $\nu$ be the stationary capture law on $O$ in P Proposition 2 and $m=\mathbb E_\nu\tau_y$. P §§5–6 give $m/M\to1$ for both regimes, using $A(d)/d\to1$ at zero. In particular $m\gamma\epsilon\to\infty$.

For bounded tests $F$ and $b$ we need the identities
$$
\begin{aligned}
 \frac1m\mathbb E_\nu\int_0^{\tau_y} F(Z_t)\,dt
 &=\frac{\int_{q<y}F(Rz)h(z)e^{-H(z)/\epsilon}\,dz}
 {\int_{q<y}h(z)e^{-H(z)/\epsilon}\,dz},\\
 \mathbb E_\nu b(X_y)&=J_y^{-1}\int_0^\infty
 p e^{-H(y,p)/\epsilon} h(y,-p)
 b((H(y,p)-E_b)/\epsilon)\,dp .
\end{aligned} \tag{1}
$$
The first identity for a general test is P Proposition 2, steps (d)–(f), **retaining** the reversal on the test in step (e). The final statement of that proposition only quotes even tests. For the second, count captured visits to $q<y$ in the stationary confining extension of P. Attach the mark at the outgoing end. Counting this mark at first capture or at the end gives the same intensity by the unit-interval mass transport of step (d). At capture the strong Markov property gives the left side times the intensity of captures. At the end, time reversal turns this into an incoming crossing followed by capture, with unchanged kinetic energy. The area formula of step (b) with the extra boundary mark gives the right side times that same intensity. A countable determining class, for instance interval indicators with rational endpoints, suffices to take the exceptional set of levels independent of $b$. Finiteness follows from the unmarked formula.

For $\delta>0$ the push-forward of the second expression by $p\,dp=\epsilon\,dx$ converges to
$$
 \frac{e^{-x}}{A(\delta)}\,\mathbb E[P_\delta(x+\xi)]\,dx,\qquad
 \xi\sim N(-s_y/2,s_y),\qquad s_y=2\delta a_y/I.
$$
This follows from P Proposition 10 and its integrable envelopes in §5, unchanged by a bounded test. Substituting $u=x+\xi$ tilts the law of $\xi$ by $e^\xi$, turning its mean into $+s_y/2$. Thus the limit is the sum of $X_*$ and an independent $N(-s_y/2,s_y)$.

For $\delta=0$, the left-side argument for P (6.1) gives uniformly on $O$ that $\Pr(X_y>\kappa)\to0$ for each $\kappa>0$ and $\mathbb E\mathcal F(X_y)\to1$, where $\mathcal F$ is bounded and equals $e^x$ for $x\le1$. For $c>0$, $0<\kappa<1$ this implies
$$
 1-o(1)\le e^\kappa-(e^\kappa-e^{-c})\Pr(X_y\le-c)+o(1).
$$
Let $\kappa\downarrow0$ after taking the limit. The mark therefore tends to zero in probability.

## 2. Independence from the waiting time

Fix $u\ge0$ and a measurable $|b|\le1$. Consider the bounded function
$$
 F(z)=\mathbb E_z[e^{-u\tau_y/m}b(X_y)] .
$$
It is asymptotically constant throughout the compact bottom region
$D_0=\{q<q_b,H\le U(q_m)+\Delta U/2\}$. Here are the uniformity details.

* On $O$, repeat the short coupling in P Lemma 8, steps 2–3. For starting points within $C\sqrt{\gamma\epsilon}$ of a given point of $O$, the controlled path is joined exactly to the other trajectory at $t=\epsilon^{-1/3}$ unless the process leaves the $\epsilon^{1/3}$ neighborhood. The exit probability is $O_C(\epsilon^{1/3})$ and the change of path law in total variation is $o_C(1)$ from the energy-of-control estimate there. The good trajectories cannot hit $y$ before joining. The discounted continuation is bounded by one, so this gives an $o_C(1)$ error for the difference of $F$ at the two starts. For two arbitrary points on $O$ first follow one point for a bounded Hamiltonian travel time to the other. The Gronwall estimate of step 3 gives the required proximity with arbitrarily high probability by increasing $C$. The travel discount costs $O(u/m)$. Thus the oscillation on $O$ tends to zero.
* From outside $B$ in $D_0$, the time to $B$ or exit has mean at most $C/(\gamma\epsilon)$ by P Lemma 5. Exit first has probability $o(1)$ by P Lemma 6(ii). Inside $B$ the mean time to $O$ is at most $e^{C_1}/\gamma$ by P Lemma 8, step 1. Hence discounting to first arrival on $O$ costs $o(1)$, and the strong Markov property proves the stated flatness.

The right side of the first identity of (1) is concentrated in $D_0$ by P Lemma 7, and $RD_0=D_0$. If $L_b(u)=\int F\,d\nu$, the left side is therefore $L_b(u)+o(1)$. By the Markov property at time $t<\tau_y$ that very same left side is, for $u>0$,
$$
 \frac1m\mathbb E_\nu\int_0^{\tau_y}e^{-u(\tau_y-t)/m}b(X_y)\,dt
 =\frac{L_b(0)-L_b(u)}u.
$$
Thus $L_b(u)=L_b(0)/(1+u)+o(1)$. The flatness transfers this to the deterministic minimum, including the undiscounted mark. Taking bounded continuous $b$ gives joint convergence by uniqueness of the Laplace transform, first for the time marginal and then for each marked measure. This step avoids any assumption on a second exit-time moment.

## 3. Fixed observation levels

After crossing the auxiliary $y$, the momentum is positive with probability tending to one and converges to $\sqrt{2(E_b-U(y))}>0$ by tightness of $X_y$. On the downhill interval the deterministic trajectory of energy $E_b$ reaches every requested level transversally in bounded time. By local Lipschitz continuity on a compact neighborhood, stopping upon leaving it and applying Gronwall to the integral equation gives uniform convergence in probability to this trajectory up to a little past the last crossing. This holds uniformly for starting marks in compact sets using the fresh Brownian motion at $\tau_y$. In particular the additional passage times converge to their deterministic values.

Itô's identity after this stopping time is
$$
 dX=\gamma\,dt-(\gamma/\epsilon)p^2\,dt+\sqrt{2\gamma/\epsilon}\,p\,dW.
$$
Up to each crossing the integrated $p^2$ converges to the difference in $a$ between the two levels, since $p\,dt=dq$. The stopped martingale integrals converge in probability to the corresponding integrals with deterministic momentum against the fresh Brownian motion, by Itô isometry and boundedness after localization. The random terminal times can be replaced by their limits by the same stopped estimate. Thus increments between fixed successive levels have the independent Gaussian limits stated in the result and are independent in the limit of the history up to $y$. Their addition removes the auxiliary level. The sequence was arbitrary. The proof concerns finite collections of downhill levels and leaves the double-well marked process open.

The script checks the marked residual-life identity for a finite killed chain, the Gaussian tilt and the depopulation-factor normalization. These checks do not approximate the long-time dynamics by that chain.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. Requires NumPy and SciPy. See the [output](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, checks and writing. Earlier grades do not apply to these results.
