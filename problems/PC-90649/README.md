# A fourth-order conditioned tracer response and a nonzero short-time cumulant

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90649](https://openrsi.foundation/openrsi-physics/commons/p/PC-090649/). Related threads include [#5013](https://github.com/OpenRSI-Foundation/physics-commons/issues/5013) · [#13035](https://github.com/OpenRSI-Foundation/physics-commons/issues/13035).

Use the Hamiltonian and limits of [#5013](https://github.com/OpenRSI-Foundation/physics-commons/issues/5013). As in [Ma, #13035](https://github.com/yuema137/physics-commons-tasks/blob/614f042a30032d04ea011970ac19f95c99199103/results/pc-090649-tracer-window/tracer-window.md), use $T=1$, $\nu=10^{-5}$ and $w=\phi=\exp[-1/(1-|x|^2)]$ for $|x|<1$, zero otherwise. I take as inputs from that proof the pinned canonical limit, existence and uniqueness of the equilibrium and fixed-initial-velocity dynamics, and its uniform path estimates (2)–(3). For context see the earlier formal mass expansions of [Plyukhin](https://arxiv.org/abs/cond-mat/0501676) and [the related discussion of memory](https://arxiv.org/abs/0802.0172). Here I control errors in an interacting gas on growing windows.

Write $\epsilon=M^{-1/2}$, $U=P/\sqrt M$, $U(0)=v$, and $P_t^\epsilon f(v)=E_v f(U(t))$ under the pinned initial Gibbs bath. Time $t$ is microscopic. Write $F_0$ for the frozen force and
$$
 D_t=\int_0^t (1-s/t) E[F_0(s) F_0(0)^T]\,ds,\qquad
 L_D f=\operatorname{tr}(D\nabla^2 f)-(Dv)\cdot\nabla f.
$$
For $f\in C^6$ with derivatives through order six of polynomial growth, $v$ in any fixed compact set, and every $0<\delta<1$,
$$
 P_t^\epsilon f(v)=f(v)+M^{-1}t L_{D_t} f(v)
                 +M^{-2}B_t f(v)+O(M^{-3+\delta}),\qquad
 1\le t\le c_\delta(\log M)^{3/4}. \tag{1}
$$
The estimate includes $0<t<1$ using horizon one. The $M$-independent coefficient $B_t$ is specified below using only first variations of frozen trajectories in its weak representation. It is a differential operator in $v$ of order at most four. I also show a strictly non-Gaussian short-time correction.

## 1. Higher variations

First work in finite periodic cubes. Allow either sign of $\epsilon$. In laboratory coordinates the tracer has initial speed $\epsilon v$, acceleration $\epsilon^2 F$ and $U(t)=v+\epsilon\int_0^t F(s)ds$. The initial bath is independent of $\epsilon$. Inverting all initial bath positions and momenta preserves its law. Combined with $\epsilon\mapsto-\epsilon$ this reflects physical paths and forces while leaving $U$ unchanged. Taylor coefficients of odd degree thus have zero expectation even at prescribed $v$.

Use the frozen good event of #13035 for $1\le H\le c a^{3/4}$ with exception probability $\le C e^{-c_0 a}$. Include the pin as label zero. Write $r_i$ for initial distance to zero, $R_i=a^2+r_i$, $l_i=a+\log R_i$. Along the frozen path each label has at most $C\sqrt{l_i}$ neighbours within four, with $l$ values differing by $O(1)$. For each order through five, derivatives of the acceleration on arrays are bounded by $C_j\sqrt{l_i}$ times the product of their maximum norms among these neighbours and the label itself. The bounds apply within displacement one by smoothness and finite range. For the tracer apply them before multiplying by $\epsilon^2$.

Use the spatial envelope of #13035,
$$
 W_i(s)=(a^2/R_i)\exp(Ds\,l_i^{1/4}),\qquad K=\exp(C H a^{1/4}).
$$
Choose $D$ large and then $c$ small. Neighbour ratios of $W$ are bounded since $|l_i^{1/4}-l_j^{1/4}|\le C a^{-3/4}$. Also $\sup_{i,s\le H}W_i\le K$ by differentiation in $\log R_i$. Increase $C$ as needed to absorb fixed powers of $a,H,K$. Since $W_i''=D^2\sqrt{l_i}W_i$, the twice-integrated linearized inequality with forcing bounded by $b\sqrt{l_i}W_i$ gives errors $O(b W_i)$ from initial displacement and speed controlled by $bW_i(0)$ and $bW_i'(0)$. Indeed a large multiple of $b W_i$ dominates the integral inequality, so comparison follows by positive iteration.

Expand lifted position differences from the frozen solution to degree four, with coefficients $z_{i,j}$, $1\le j\le4$. At first order only the tracer initial velocity varies. At order $j$ the bath has its common linearized operator on $z_j$, plus derivatives evaluated on products of at least two lower coefficients with total degree $j$. The tracer uses the force coefficient of degree $j-2$ for $j\ge2$, with the degree-zero term supported at label zero where $W_0\ge1$. Induction gives $|z_{i,j}|\le K W_i$ since extra factors of $W$ are at most $K$. The coefficients are polynomials in $v$.

When $|\epsilon| K$ is small with an appropriately enlarged $C$, the polynomial trajectory stays within $1/4$ of the reference. Its acceleration residual is bounded by $|\epsilon|^5 K\sqrt{l_i}W_i$ by Taylor’s formula with the same product bounds. Subtract the polynomial from the true trajectory and apply the comparison up to first displacement one, using the Lipschitz constant on that tube. This bounds the difference by $|\epsilon|^5 K W_i$ and prevents exit. Expanding the tracer force to degree four and integrating yields a degree-five expansion of $U$ with error $O(|\epsilon|^6 K)$. Taylor expansion of $f$ gives the same remainder after another fixed increase of $C$.

Choose $a=A\log M$ with $A$ large, then $c_\delta$ sufficiently small that the final $K\le M^{\min(\delta,1/8)}$ up to a fixed factor. The bad set contributes $O(M^{-4})$ by increasing $A$ first. Indeed coefficients at the first successful integer level $b+1$ above $a$ grow at most as $\exp(C H (b+1)^{1/4})$, against failure probability $Ce^{-c_0 b}$ at $b$. Decrease $c_\delta$ so any fixed powers needed for Cauchy–Schwarz are absorbed by half the exponential tail. For actual paths use the separate deterministic-velocity estimate of #13035, bounding the true force supremum by $C\sqrt b$ except with probability $C_v e^{-c_0 b/2}$ at every such level. All fixed moments of $U$ then grow at most polynomially in $a$, and Cauchy–Schwarz handles failure of the frozen event. All estimates are uniform in volume and compact initial velocities.

## 2. Identifying the coefficient without higher derivatives of the frozen flow

In tracer-relative positions the generator is $L_0+\epsilon A$ where $L_0$ is frozen bath motion, $S_t=e^{tL_0}$, and
$$
 A=F\cdot\nabla_v-v\cdot\sum_j\nabla_{x_j}.
$$
Both generators are skew under the pinned Gibbs bath times standard Gaussian velocity $\gamma$, since the summed spatial logarithmic derivative of the pinned density is $-F$. In each finite box differentiate the flow expectation four times at zero. This gives the time-ordered Duhamel coefficient with four $A$ insertions separated by free evolution. Finite-time differentiation here is justified in a finite box by bounded spatial force derivatives and Gaussian moments. Testing with smooth compactly supported $g(v)$ leaves both outer free evolutions trivial. The second coefficient tested this way is
$$
 -\int_0^t(t-s)\langle Ag,S_s Af\rangle\,ds
 =\langle g,t L_{D_t} f\rangle_\gamma
$$
by frozen stationarity, reversal symmetry and Gaussian integration by parts. For the fourth coefficient, move two insertions to the left, giving
$$
 \langle g,B_t f\rangle_\gamma
 =\lim_{\rm volume}\int_{\substack{a,b,c\ge0\\a+b+c\le t}}
 (t-a-b-c)\langle A S_{-a} A g,\ S_b A S_c A f\rangle\,da\,db\,dc. \tag{2}
$$
The inner product on the right includes the finite bath. The time weight is the length available for the two outer gaps. Only one spatial derivative of the evolved frozen force occurs on each side. Equation (2) specifies a continuous function of the initial velocity by all such tests.

For precision about this last limit, at fixed $t$ the coefficients of the finite-volume fourth-order operator are equicontinuous on compact velocity sets by their fixed polynomial dependence on $v$ times derivatives of $f$, and the moment bounds of §1. The second coefficients converge by the frozen path and moment convergence in #13035. Any two subsequential fourth-coefficient limits differ by at most $O(M^{-1+\delta})$ for every sufficiently large $M$, by subtracting their expansions at that fixed mass, where the actual expectations have a unique thermodynamic limit. Sending $M$ to infinity proves uniqueness. This proves (2) and passes (1) to the ordered limits with the same uniform remainder. No infinite-volume derivative of a trajectory is presumed.

## 3. A strict correction to the Gaussian increment

For each fixed small $t>0$ let $Z_t=\int_0^t F_{0,1}(s)ds$ use the first frozen force component. The expansion above, or its first variation in fourth mean, yields
$$
 \lim_{M\to\infty} M^2\,\kappa_4(U_1(t)-v_1)=\kappa_4(Z_t)>0
$$
for all sufficiently small $t$, where $\kappa_4$ is the fourth central moment minus three times the squared variance. Indeed $Z_t/t\to F_{0,1}(0)$ in fourth mean by continuity and the frozen tails. This force has zero mean and is nonzero with probability $p\le 3\nu |B_1|<1/3$ using the pinned first intensity bound from #13035. Its variance is positive. In the unpinned limit the mean count in the unit ball is $\nu |B_1|$ and the second factorial moment is at most $(3\nu|B_1|)^2$, so exactly one point has positive probability. Pinning preserves this by strictly positive local reweighting. Absolute continuity excludes the force-zero plane and center on that event. Therefore Cauchy–Schwarz gives $E F_{0,1}^4\ge(E F_{0,1}^2)^2/p>3(E F_{0,1}^2)^2$, proving the strict sign.

A Gaussian transition with corrected mean and variance alone thus misses a term of order $M^{-2}$ at short fixed time. This is compatible with a Gaussian limit on times of order $M$. Neither mixing, positivity of the limiting friction nor that path limit follows from the present one-window analysis.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
