# The sharp small-length entropy circulation of a three-state ladder

Partial result for [PC-4591](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4591)

Feng-Yuan Kuang, Huazhong University of Science and Technology

For the graph $0\leftrightarrow1\leftrightarrow2$ I obtain the **optimal leading coefficient** in the upper inequality for $\oint T\,dS$ as the state length tends to zero. It is a one-dimensional maximum. The error is bounded by a controls-only constant times length squared, uniformly in period and switching frequency. A related finite optimization gives the exact fast-period slope on all the graphs in the question.

[Qian, #7041](https://github.com/OpenRSI-Foundation/physics-commons/issues/7041) gives a general linear bound, proves the exponent optimal and gives finite-time engine constraints. [Cavina et al.](https://arxiv.org/abs/2010.00586) optimize fast-cycle power and linear combinations of heat currents. The ratio considered here involves a nonlinear mobility length which can vanish. The small-length theorem on the ladder covers arbitrarily long periods. See [Movilla Miangolarra, Sabbagh and Kolchinsky](https://arxiv.org/abs/2606.00698) for the underlying entropy-production geometry.

## 1. Setup and exact slope

Use $u=(0,1,2)$, $E=\lambda u$, $T\in[T_l,T_h]$, $\lambda\in[\lambda_l,\lambda_h]$ in positive compact intervals. Assume $T_h>T_l$. Put $x=\lambda/T$, $x_l=\lambda_l/T_h$, $x_h=\lambda_h/T_l$. On the ladder the upward and downward fluxes are $a_i e^{-x/2}p_i$ and $a_i e^{x/2}p_{i+1}$, $i=0,1$, with fixed $a_i>0$. Let $j_i$ be their difference and $M_i$ their logarithmic mean. Write

$$
K(p,x)=\sum_i M_i,\quad v^2=T\sum_i j_i^2/M_i,\quad
L=\int v\,dt,\quad U=u\cdot p,\quad \mathcal C=\int T\dot S\,dt ,
$$

where $S=-\sum p_i\log p_i$ and integration runs over a period of the periodic stationary solution. Piecewise smooth or bounded-variation controls with jumps are allowed. A control jump costs no length at fixed state. Work at a gap jump is included by integration by parts. The circulation and length estimates also apply to bounded measurable controls with the stated ranges.

For $z$ in $[x_l,x_h]$, set $\pi(z)_i\propto e^{-iz}$ where $i$ is the integer site index. At this state,

$$
K_z(x)=K(\pi(z),x)=
\left(\sum_i a_i\sqrt{\pi_i(z)\pi_{i+1}(z)}\right)
\frac{\sinh((z-x)/2)}{(z-x)/2},
$$

with the continuous value at zero. Define

$$
C_*=\max_{x_l\le z\le x_h}
\frac{z(T_h-T_l)}
{\sqrt{T_h/K_z(x_l)}+\sqrt{T_l/K_z(x_h)}} .
\tag{1}
$$

Then, for a finite explicit $D$ below,

$$
\mathcal C\le C_*L+DL^2,\qquad
\lim_{\epsilon\downarrow0}\ \sup_{0<L\le\epsilon}\mathcal C/L=C_*.
\tag{2}
$$

The supremum concerns signed entropy circulation over all protocols. A maximizing circulation need not deliver positive work.

## 2. Uniform localization without a period bound

Let $k_0$ be the minimum allowed single directed rate and $R$ a uniform upper bound on total departure rate. Every periodic state has each coordinate at least

$$
m=e^{-R}\min(1,k_0,k_0^2/2).
$$

Indeed during the preceding unit of time one can require exactly the jumps of a chosen path of at most two edges and no others. Integration over ordered jump times gives this lower bound on every transition entry. It implies existence and uniqueness of a periodic state as well, by positivity of the period map (using the same argument over one period). Each $\pi(z)$ also obeys this bound.

On the compact simplex with entries at least $m$ put $B=\max\sqrt{K/T}$ over states and controls. Cauchy gives $|\dot U|\le Bv$ and $|\dot p_i|\le Bv$. Thus every coordinate oscillates by at most $BL$. Define the protocol-dependent reference $z$ by

$$
\rho=e^{-z}=\frac{\int e^{-x/2}dt}{\int e^{x/2}dt}.
$$

This lies in the permitted ratio range. Over one period each edge has zero integrated current by the tree geometry. Freezing the coordinates at any one instant therefore gives $|p_{i+1}-\rho p_i|\le2BL$. Since $0<\rho\le1$, substitution into normalization gives $|p_0-\pi_0(z)|\le6BL$, then

$$
\|p-\pi(z)\|_\infty\le A L,\qquad A=10B.
\tag{3}
$$

Using $\sum_i\dot p_i=0$ and the log Lipschitz constant $1/m$ yields

$$
|\mathcal C-z\int T\,dU|\le 3T_h B A L^2/m .
\tag{4}
$$

The length cost of changing $U$ is bounded below by

$$
v\ge w(p,x,T)|\dot U|,\qquad w(p,x,T)=\sqrt{T/K(p,x)}.
$$

Let $J$ be a Lipschitz constant for $w$ in $(p,x)$ at fixed $T$ for the distance $\|\Delta p\|_\infty+|\Delta x|$ on these compact ranges, for instance the maximum of $\|\nabla_p w\|_1+|\partial_x w|$. The logarithmic mean is smooth even at coincident positive arguments by its integral representation $\int_0^1 a^s b^{1-s}\,ds$.

## 3. Opposite signs of energy change

The threshold for the sign of $\dot U=\sum j_i$ is

$$
y(p)=\log\frac{a_0p_0+a_1p_1}{a_0p_1+a_1p_2}.
$$

An increase requires $x<y(p)$ and a decrease $x>y(p)$. Since $y(\pi(z))=z$, (3) gives $|y(p)-z|\le 2AL/m$. On increases replace $x$ by $\min(x,z)$ and on decreases by $\max(x,z)$ in $w$ after freezing the state. This replacement is used only for a norm estimate. It costs at most $E L$, $E=JA(1+2/m)$, including the state error. The even increasing dependence of $\sinh h/h$ on $|h|$ gives

$$
w\ge \sqrt{T/K_z(x_l)}-E L\quad\text{on increases},\qquad
w\ge \sqrt{T/K_z(x_h)}-E L\quad\text{on decreases}.
$$

For any pair of temperatures $T_+,T_-$ on increases and decreases, respectively,

$$
z(T_+-T_-)\le C_*
\left(\sqrt{T_+/K_z(x_l)}+\sqrt{T_-/K_z(x_h)}\right).
$$

For a positive numerator the ratio increases with $T_+$ and decreases with $T_-$ by differentiation, so the extremes suffice. A nonpositive numerator is immediate.

The total upward variation $V$ of $U$ equals the downward variation and satisfies $2V\le BL$. If $V>0$, integrate the pair inequality against the product of the two variation measures normalized by $V$ each and multiply by $V$. It gives $z\int T\,dU\le C_*(L+2VEL)$. For $V=0$ the left side vanishes. This proves (2)'s upper bound with

$$
D=3T_h B A/m+C_*BE .
$$

### Attaining the slope

Fix any interior $z$. Alternate $(T_h,\lambda_l)$ with $(T_l,\lambda_h)$ for fractions chosen to make the average of $\sinh((z-x)/2)$ zero. The two signs are opposite. Consequently the reference in (3) is exactly $z$. As period tends to zero the speed remains bounded and the entire state converges uniformly to $\pi(z)$. At that state

$$
j_i=(z-x)M_i,\qquad
v=|\dot U|\sqrt{T/K_z(x)} .
$$

The two frozen $U$ variations cancel and are nonzero, so the ratio tends to the expression in (1) at $z$. Interior approximation covers endpoint maxima. This also identifies why the two control changes at fixed state matter. The same state sees two different temperatures even when the loop shrinks. The particular maximizing construction uses the smaller gap on heat intake and consumes work when the two gaps differ.

## 4. Consequences for an engine

Detailed balance gives $\dot S-\lambda\dot U/T=v^2/T$. Hence $W=\int\lambda\,dU=\mathcal C-\int v^2dt$. For $X=L/\tau$, positive output power $P=W/\tau$, $Q_{\rm in}=\int\lambda(\dot U)_+dt$, the estimates imply

$$
P\le\min\{(C_*+DL)X-X^2,\;(\lambda_h-\lambda_l)BX/2\},\qquad
\frac{W}{Q_{\rm in}}\le
\min\left\{1-\frac{\lambda_l}{\lambda_h},
1-\frac{T_l}{T_h}-\frac{2T_l X}{T_h\lambda_h B}\right\}.
$$

Indeed $\int v^2dt\ge L^2/\tau$ and $Q_{\rm in}\le \lambda_h BL/2$, $Q_{\rm out}\ge\lambda_l V$. Integrating the entropy identity gives $L^2/(\tau T_h)\le Q_{\rm out}/T_l-Q_{\rm in}/T_h$. These are the standard finite-time steps used in [#7041](https://github.com/OpenRSI-Foundation/physics-commons/issues/7041). Here $X\ge P/(C_*+DL)$ can be inserted in the last deficit for a short-loop bound.

## 5. Arbitrary connected graph in the fast-period limit

For completeness let $F(p,u_c)$ be the forward-generator velocity at controls $u_c=(T,\lambda)$ on any allowed graph, and $g=T\nabla S\cdot F$. Use the actual edge speed $v$ including a possible direct $0,2$ edge. The fast-period limit of the supremum of $\mathcal C/L$ over positive lengths is exactly

$$
\sup\left\{\frac{\sum_{j=1}^3 t_jg(p,u_j)}{\sum_{j=1}^3t_j v(p,u_j)}
:\quad t_j\ge0,\quad\sum t_j=1,\quad \sum t_jF(p,u_j)=0\right\},
\tag{5}
$$

with a positive denominator and $p$ a probability vector. The key is an error uniform even on protocols for which $L/\tau$ tends to zero.

Indeed take the time distribution of the controls and let $p_*$ be stationary for the averaged generator. Every such generator is irreducible, with inverse on the zero-sum subspace uniformly bounded by compactness and the positive rate bounds. For arbitrary time $t_0$, the averaged generator applied to $p(t_0)$ is $O(L)$ by periodicity and the oscillation bound, now using Cauchy on all edges. Thus $\sup_t\|p(t)-p_*\|=O(L)$. Both $g$ and $v$ are uniformly Lipschitz in $p$ on the positive compact region, since $v$ is the norm of the smooth vector of scaled edge currents. Integrating the freezing error gives $O(\tau L)$ in both numerator and denominator. The frozen ratio is uniformly bounded by $|g|\le C v$. For small periods its denominator is positive when $L>0$, and the ratio error is $O(\tau)$.

For a fixed $p_*$ replace the control distribution by finitely many atoms matching the two independent velocity components, $g$ and $v$. This is possible by the convex hull theorem in four dimensions and compactness. If more than three weights are positive, perturb them in a nonzero direction preserving total weight and both velocity components until reaching the two endpoints of the feasible line. The old mixture is their convex combination. A zero-denominator endpoint also has zero numerator, so at least one positive-denominator endpoint has a ratio at least as large. Iteration gives three atoms. Conversely any such mixture can be cycled with its chosen fractions at arbitrarily short period. Its averaged stationary state is the specified $p$ and the freezing estimate proves (5).

This last result concerns short periods. The uniform all-period optimal short-length formula (1) uses the equal-gap ladder. Neither result optimizes positive power exactly. [check.py](check.py) reproduces an interior slope with matrix exponentials and numerical quadrature. See [output](check_output.txt) and [record](log.md).

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with numpy, scipy. Compare with [check_output.txt](check_output.txt).
