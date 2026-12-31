# Flat density starts and quantitative current obstructions to ballistic mixing

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90624](https://openrsi.foundation/openrsi-physics/commons/p/PC-090624/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

Liang Yan's [#5012](https://github.com/OpenRSI-Foundation/physics-commons/issues/5012) asks about stationary first density modes at fixed rates. Qingyun Qian [#5508](https://github.com/OpenRSI-Foundation/physics-commons/issues/5508) gives a diffusive contact criterion. Yue Ma [#13032](https://github.com/OpenRSI-Foundation/physics-commons/issues/13032) characterizes ballistic growth from starts with small first modes and gives a stationary obstruction to ballistic mixing. The [earlier proof](https://github.com/yuema137/physics-commons-tasks/blob/f82263718f4d8618475a6000d467482a04a706cc/results/pc-090624-ballistic-current/active-euler.md) emphasizes that its starts can have inhomogeneous density. Here we require **all** macroscopic density and orientation profiles to be flat, at a density selected by the current. We also quantify the mass of such densities in stationary local limits.

Write $U=L^{-2}\sum_x e^{2\pi i x_1/L}n_x$. Use Ma's bounded horizontal current
$$
 J=n_0-n_{e_1}+v\{n_{0,e_1}(1-n_{e_1})-n_{e_1,-e_1}(1-n_0)\}.
$$
For an infinite translation-invariant stationary law write $R$ for the limiting spatial density and $Q$ for the limiting space-time average of $J$, in mean square over growing squares and time intervals. They are invariant under both translations and time shifts. Indeed spatial averages converge by the mean ergodic theorem, then temporal averages of that projection converge by the same theorem on stationary paths. The two errors add by contraction. Density is already time invariant since in fixed time only boundary jumps change counts. The horizontal reflection sends $(R,Q)$ to $(R,-Q)$.

**Results.**

* A nonzero mean current in some translation-invariant stationary law is equivalent to positive ballistic growth of the first mode at some density $r\in(0,1)$ from deterministic starts with empirical measures of **each orientation** tending weakly to $(r/4)\,dx$ on the unit torus. The particle count is exactly $\lfloor rL^2\rfloor$.
* Suppose along a sequence at the card density $\rho$ we have stationary $\mathbb E|U|^2\ge\delta>0$ and total variation mixing time at tolerance $1/4$ at most $CL$. The first inequality follows with a reduced constant from separation by square symmetry. For any stationary local limit along that sequence,
$$
 \mathbb E Q^2\ \ge\ a=\delta/(2\pi m C)^2,\qquad 2^{1-m}\le\delta/2
$$
where $m$ is any such positive integer. Densities permitting the flat-start growth above have $R$-probability at least $a/(2(1+v)^2)$. The same estimates after rotation hold in the other direction. In particular the spatial density distribution of a local limit can be used to restrict the densities one must test for flat-start growth.

### Quantitative estimate

Use the stationary torus trajectory until $T=mCL$. Submultiplicativity of the worst pair distance bounds lag correlation in modulus by $2^{1-m}$, since $|U|\le1$ and its mean vanishes. Thus $\mathbb E|U(T)-U(0)|^2\ge\delta$. The continuity equation expresses this difference as
$$
 (e^{2\pi i/L}-1) T\cdot
 \frac{1}{TL^2}\int_0^T\sum_x e^{2\pi i x_1/L} J_x(t)\,dt
$$
plus a martingale of second moment $O(T/L^4)$ by bounded rates and jump size $O(L^{-3})$.

Replace each current in the average by its forward average over a square of side $b$ and time length $h$. The normalized error is $O(b/L+h/T)$ from spatial phases and time endpoints. By Jensen the replaced average has second moment bounded by that of a single such averaged current. First let $L$ tend to infinity at fixed $b,h$ along a locally convergent subsequence. The finite-time local convergence follows by the ordered-path estimate of [#13032](https://github.com/OpenRSI-Foundation/physics-commons/issues/13032). In particular the limiting process is stationary. Then take $b,h$ to infinity to obtain the claimed inequality. Thus the lower bound concerns **joint space and time** averages, including temporal cancellation.

### Disintegration and preparation

On the two-sided stationary trajectory, $R,Q$ have past-measurable versions by backward averaging. Disintegrate given them. Almost every resulting law remains stationary and translation invariant by invariance (first use countably many translations and rational times, then time continuity), and retains the forward dynamics by past measurability and the Markov property. Spatial averages of occupation in such a law tend in mean square to its fixed density $r$ by the ergodic projection, or by disintegrating along an almost surely convergent subsequence and applying mean ergodicity again. The mean current is its fixed $q$ by invariance and conditional expectation of the averages. If any original law has nonzero mean current some such $q\ne0$ exists. For the quantitative statement, $|Q|\le1+v$ gives probability at least $a/(2(1+v)^2)$ of $|Q|\ge\sqrt{a/2}$. Such samples have $0<r<1$ since the endpoints have zero current. Disintegrating first over $R$ shows the same lower bound for the mass of densities with positive conditional probability of these samples.

Fix one such law, reflecting so $q>0$. On the left half torus use its restriction and on the right an independent restriction of its reflection. Spatial orientation densities in either half converge to $r/4$. To see this, average the drift of each orientation over growing boxes. Boundary drift vanishes, martingale variance in fixed time vanishes, and rotation contributes $(4D_r/3)(r/4-R_s)$ in the limit for orientation density $R_s$. The resulting exponential relaxation and stationarity force equality. Rectangle averages with both sides growing proportionally obey the same argument. Step approximation gives weak convergence in probability of all four profiles.

Correct the count by changing $o_P(L^2)$ sites. To localize the corrections, reserve a vertical strip of fixed width fraction $\epsilon$ inside the left half, adding at vacant sites or removing particles only there whenever possible. Failure probability vanishes by the density convergence, and on failure use any exact-count configuration. The correction preserves weak convergence. Up to time $tL$ the expected current at sites farther than $VtL$ from seams and the strip equals $\pm q+o(1)$ by the same finite-speed estimate, with fixed sufficiently large $V$. Exceptional area fraction is $O(\epsilon+t)$. Hence uniformly until that time the expected weighted spatial current equals
$$
 q\int_0^1 e^{2\pi i u}\operatorname{sign}(\sin(2\pi u))\,du+O(\epsilon+t)+o(1)
 = 2iq/\pi + O(\epsilon+t)+o(1).
$$
Choose $\epsilon,t>0$ sufficiently small. The continuity equation gives a positive limiting lower bound for $\mathbb E|U(tL)|^2$ by Jensen. Restrict the starts to a vanishing tolerance of weak profile convergence having probability tending to one, and select a deterministic start with at least the restricted average. Conversely flat starts have vanishing first modes, so [#13032](https://github.com/OpenRSI-Foundation/physics-commons/issues/13032) implies a nonzero stationary current up to lattice symmetry.

No stationary separation or nonzero current has been established. The density selected by the current need not be $\rho$. The finite check tests the phase and averaging identities.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
