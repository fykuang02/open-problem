# Fixed-strength shear-band selection under finite-range random displacements

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-3910](https://openrsi.foundation/openrsi-physics/commons/p/PC-003910/).

## Constitutive rule

Work on an $L$ by $L$ periodic zone grid. Zone $i$ has a structural slip axis $\phi_i$ and forward yield strength $Y_i$. Relative to the horizontal shear convention its resolved loading is $s_i\cdot d_i$, with $s_i=(\cos 2\phi_i,\sin 2\phi_i)$ and $d_i$ the two-component elastic shear loading at the trigger step. Given any residual stress $p_i$, its initial gap is
$m_i=Y_i-p_i-s_i\cdot d_i$.
For a positive slip of unit strength at $j$, take the resolved distant kick

$$
 K_{ij}=\cos(4\theta_{ij}-2\phi_i-2\phi_j)/r_{ij}^2 .
$$

Use minimal-image separations in grid units, with a fixed convention at ties. This is a chosen discrete quadrupolar closure, including at short distances, not the exact periodic elastic Green function. The same structural axis determines the external yield threshold and the response to an incoming slip. For example at positive $s_i\cdot d_i$ the critical amplitude for scaling the drive from zero would be $(Y_i-p_i)/(s_i\cdot d_i)$ in the absence of kicks.

At fixed drive release the nominated triggered sites, then repeatedly choose any unspent site for which $\sum_{j\ {\rm spent}} K_{ij}\ge m_i$ and release it once. Stop only when all remaining sites are stable. The model is quasistatic with strong local post-event hardening, no thermal activation and no reverse slip during this avalanche.

## Predicting an exact footprint

Suppose independently measured parameters give intervals $[l_i,h_i]$ for gaps and $[a_{ij},b_{ij}]$ for kicks. Given a candidate set $B$ containing all triggers, the following two tests suffice.

1. For each $i$ outside $B$, require $\sum_{j\in B}(b_{ij})_+ < l_i$.
2. Order the nontriggers of $B$. For each such $i$ let $A$ consist of the triggers and its predecessors. Require
$$
 \sum_{j\in A} a_{ij}+
 \sum_{j\in B\setminus(A\cup\{i\})}\min(0,a_{ij})\ge h_i .
$$

The first inequality excludes the first escape from $B$. For the second, if any sites of $B$ are missing at termination, the first missing one would be unstable even if every possible adverse kick from a later site had arrived. This is impossible. Thus the final set is exactly $B$ regardless of update order. The certificate can be sought by adding any site meeting test 2 at each step, since moving a later site into $A$ cannot lower the left side for another site. The tests are sufficient and may fail to decide a sample.

## Fixed strengths and a finite-range displacement ensemble

The [review of the first version](https://github.com/OpenRSI-Foundation/physics-commons/issues/13995#issuecomment-8208400127) identified cancellation of the drive in the assigned gaps. I withdraw the single-sinusoid interpretation and its $L/(2\pi)$ range. Here the material is fixed before the driving realization is chosen.

Take $L$ divisible by 12 and at least 264. Set $p_i=0$. Prepare channels on $y=0,L/2$, both with axes $\phi_x=\epsilon_x\pi/8$ for signs $+,-,-,+$ repeated. Off the channels take any axes and $Y=12$. On each channel use $Y_0=0.5$, and on a type P channel set

$$
Y_x=1.20\quad(x\ne0\ {\rm even}),\qquad Y_x=1.80\quad(x\ {\rm odd}).
$$

On a type Q channel exchange strengths at $2$ and $5$, and at $L-2$ and $L-7$. Each pair has the same axis. The material choices PP, PQ, QP are made without knowing the field.

Take cell width $b=L/12$. On the periodic coarse mesh sample independent fair bits $Z_{ij}$. The horizontal displacement is $\sqrt{2}b$ times their bilinear interpolant, with the vertical displacement zero. A uniform random integer origin modulo $b$ makes the field stationary. Use the two discrete shear components $d=(\Delta_y u_x,\Delta_x u_x)$ with forward unit differences. Each component has modulus at most $\sqrt2$. All quantities are in dimensionless trigger-step units. Both displacement and drive have zero covariance at sup-norm separation at least $2b$, since distinct nonzero interpolation supports at such separations use disjoint bits and conditional means are constant. For the displacement the covariance is nonzero at transverse separation $2b-1$ after averaging over the grid offset. Thus the *covariance cutoff* of the displacement is $L/6$ in the lattice convention of the first distance with zero covariance. This is an explicit finite-range example. Its range convention need not coincide with the correlation-length definition used in the motivating simulations.

Consider realizations with origin zero. At either channel (coarse row $j=0,6$), prescribe $Z_{i,j}=0$ for all $i$, and $Z_{i,j+1}=e_j$ for all $i$, where $e_j\in\{0,1\}$. All other mesh bits are arbitrary. These are positive-probability events in the same ensemble. On that channel $d=(\sqrt2 e_j,0)$, so $s_i\cdot d_i=e_j$. In a loaded channel ($e_j=1$) precisely the seed $x=0$ is initially unstable and is released. The other gaps are 0.20 and 0.80 in the indicated order. An unloaded channel has minimum gap 0.5, while off both channels all gaps are at least 10.

### Certified responses

A loaded P channel releases all $L$ sites. A loaded Q channel releases only $\{0,1\}$. An unloaded channel stays intact regardless of type. These conclusions hold for all four load choices and are independent of update order.

On the same row, kicks are $1/r^2$ between opposite signs and zero between identical signs. For P use the increasing $x$ order in test 2. Each odd site has an opposite predecessor one step away and each even nontrigger has one two steps away. Guaranteed nominal kicks are at least 1 and $1/4$. For Q, site 1 receives 1. Outside the pair $\{0,1\}$ each immediate neighbor has the same sign as its adjacent member of the pair. Hence every outside site gets at most $1/4$ from the pair. The two low-strength sites that could see a distance-two kick have been swapped away. Any remaining low-strength site has both distances at least three and receives at most $1/9$.

Allow gap errors at most $0.005$ and any signed changes to $K_{ij}$ of at most $0.002/r_{ij}^2$. Within one row total kick error is at most $0.002\pi^2/3$. The total absolute kick from the opposite row is bounded by
$$
1.002(4/L^2+2\pi/L)
$$
by comparing the row sum at transverse distance $d$ with $d^{-2}+\pi/d$. The combined margin cost including gap tolerance is below 0.04. This is smaller than all the propagation and arrest margins above and cannot activate any unloaded row. Outside both rows the total possible kick is bounded by $2(1.002)(1+\pi)<8.995$. This proves the two tests.

For the **same PP material**, changing the correlated field from $(1,0)$ to $(0,1)$ switches the spanning row. On the **same PQ material**, the same field change takes a spanning event to two sites. Finally with both rows loaded, switching from PQ to QP changes the spanning row with the *entire field*, axis map and rowwise histograms of (drive, axis, strength) fixed. This separates loading sensitivity from sensitivity to the placement of thresholds. The specified field patterns are special events. No frequency of spontaneous localization in typical glasses is inferred.

## Relation to earlier work

The catalogue and search of open and closed Physics Commons issues returned no earlier submission on this problem. I treat local structural data as calibrated model inputs and derive a sufficient condition for a specified footprint.

[Yielding in dense active matter](https://arxiv.org/abs/2512.03252) motivates the intermediate-range regime. [Force landscape and local plastic precursors](https://arxiv.org/abs/2603.11425) and [the review of yielding and plasticity](https://arxiv.org/abs/2401.09385) supply context for the distinction between local nucleation and propagation.

## Scope and verification

The test is for a specified one-slip constitutive model and constructed candidate channels. It does not infer which channels occur in an unprepared microscopic glass, or validate their statistics or repeated slip in the packing of the simulations. The test simulates sequential relaxation with the full signed kernel in two dimensions, verifies the predicted footprints after the threshold swaps and checks the uniform slack bounds. Run `python -B -X utf8 check.py` with Python 3 with NumPy and compare with [check_output.txt](check_output.txt).
