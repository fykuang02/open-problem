# A quadratic tail outside histories with strong cancellation of collision impulses

[PC-91164](https://openrsi.foundation/openrsi-physics/commons/p/PC-091164/) · [Log](log.md) · [Checks](check.py) · [Output](check_output.txt)

## 1. Statement

Use unit masses and diameters, admissible uniform centers in $[-2n,2n]^3$, uniform combined velocity on the unit sphere and no walls after preparation. At a collision between $i,j$ write $r_e=x_j-x_i$, $w_e=v_j-v_i$, $a=-r_e\cdot w_e>0$ before impact and $h_e$ for the vector with entries $-r_e,+r_e$ at $i,j$. The impulse is $a h_e$. Ignore the usual null set of exceptional histories. We use almost-everywhere flow and volume preservation as in [Burdzy](https://arxiv.org/abs/2107.10362) and [Zhang and Cui, §§2–5](https://github.com/DelicateNorman/hard-sphere-collision-tails/blob/b184f753bb24df4789161cdf9a4409f86913106f/proof.md).

For a consecutive block $I$ on a group with no external hits during the block let $\lambda_e(I)$ sum the positive $a$ on each pair $e$, and $W_I$ be the net velocity change of the group. Define
$$
 R(I)=\frac{\|\lambda(I)\|_2}{|W_I|},\qquad
 \|\lambda(I)\|_2^2=\sum_e\lambda_e(I)^2 .
$$
Use infinity for a zero denominator on a nonempty block. This compares impulse accumulated within each pair with net vector change, independently of common speed scaling.

There are absolute $a_0,b_0,C>0$ such that for $1\le u\le\log n$ and all sufficiently large $n$,
$$
 \Pr\left\{N_n\ge 2^{\lfloor n/2\rfloor},
     \ R(I)\le e^u\ \text{for every nonempty isolated block}\right\}
 \le C\exp[-a_0 n^2/(1+u)].                                      \tag{1}
$$
For fixed $u$ this is the requested rate on a restricted event. More precisely outside an exceptional set with this bound on probability, any qualifying high-count history has a short isolated component of $k<b_0 n/(1+u)$ balls with at least $2^{n/4}/n$ hits. Some consecutive block inside it has
$$
 \log(1+ R(I))\ge c n/k.                                         \tag{2}
$$
It suffices to test cancellation in such components. No restriction is imposed on the smallest hit impulse.

The benchmark count is from [Burago and Ivanov](https://arxiv.org/abs/1809.02800). The [proposal #10458](https://github.com/OpenRSI-Foundation/physics-commons/issues/10458) uses a worst-case bound on all histories of the component. Here we bound the count using the actual nonnegative impulse vectors. We adapt the adjacent-block argument of [Shelley, Lemma 4](https://hexagonmath.org/pdf/2612.01653v1) in the Euclidean norm over pairs. The preprint's global collision bound is not needed.

## 2. Short geometric windows

By radial integration we may use velocities uniform in the unit ball for speed-invariant events, including (1). Below a short window means a time interval with the geometric and relative-speed properties proved here. Its existence, allowing a rescaled time, also transfers to the sphere. Take $R_0=4n^2$. Then $Y=X-tV$ for the full position and velocity vectors has norm at most $R_0$. It is constant in free flight, and the change of its squared norm at a hit is $-2ta$ by kinetic energy conservation.

As in the proposal take $\delta=2^{-n/8}$, equal intervals of length at most $\delta$ up to time one (use $\lceil1/\delta\rceil$ parts), and then $[s,(1+\delta)s]$ with $s=(1+\delta)^l$ for integers $l\ge0$. In any one interval, every pair hitting there is within $1+C R_0\delta$ distance throughout. For late intervals this follows by integrating $(r_e(t)/t)'=-(Y_j-Y_i)/t^2$ on each side of a contact and using continuity. Hence $|w_e|\le C R_0/s$ throughout. In time units $s$ the interval length is at most $\delta$, and the relative speeds of all hitting pairs are $O(R_0)$. Early intervals have the same bounds in original units. The directions $r_e$ of each such pair thus move by only $O(R_0\delta)$. At the interval start, disjoint radius-$1/2$ balls around the possible partners fit in a fixed radius ball. The degree of the hit graph is bounded by an absolute constant.

Fix a connected component of $k$ labels in this graph. The motion in the interval is isolated. Use the time units just chosen. In any subblock write $S=\sum_e\lambda_e$. Pairing the velocity change $W$ with the initial configuration centered on this component gives
$$
 S\le C k^{3/2}|W|.
$$
Indeed every jump direction has pairing at least $1/2$, and the component has diameter at most $2k$ initially. Subtracting the common center-of-mass velocity, all speeds are $O(k R_0)$ by paths in the fixed graph. Thus $|W|\le Ck^{3/2}R_0$ and $S$ is polynomially bounded in $n$. These estimates hold also for the time-reversed window.

## 3. A counting bound sensitive to cancellation

Put $L_*=\max(1,\max_I R(I))$ for the component in the window. In particular $L_*\le Ck^{3/2}$. Let $P,K$ be two adjacent collision lists, in that order, every pair hitting in $K$ also hitting in $P$. Define $A_e(B)=\sum_{f\sim e}\lambda_f(B)$ where $f\sim e$ includes $e$ itself and all pairs sharing a label with it. Bounded degree gives $\|A(B)\|_2\le C\|\lambda(B)\|_2$ by Cauchy–Schwarz.

Choose a regular time $t_0$ between the lists. For each $e$ hitting in $K$, at $t_0$
$$
 r_e(t_0)\cdot w_e(t_0)\ge -4A_e(P).
$$
After its last outgoing hit in $P$ this scalar starts positive, increases in flights and has jumps bounded by four times the corresponding adjacent impulse. At any hit of $e$ in $K$ at time $t$,
$$
 r_e(t)\cdot w_e(t_0)\ge r_e(t_0)\cdot w_e(t_0)-\delta A_e(K)^2 ,
$$
by integrating the relative velocity and using $|w_e(u)-w_e(t_0)|\le2A_e(K)$ and $x^2-2Ax\ge-A^2$. Summing with positive impulse weights and using kinetic energy conservation gives
$$
 -|W_K|^2/2=V(t_0)\cdot W_K
 \ge -C\|\lambda(K)\|_2\|\lambda(P)\|_2
       -C\delta\|\lambda(K)\|_2^3 .
$$
The final error is at most $|W_K|^2/4$ for large $n$ by the polynomial bounds in Section 2. Therefore
$$
 \|\lambda(K)\|_2\le C L_*^2\|\lambda(P)\|_2 .                    \tag{3}
$$

In any contiguous list $B$, call a contiguous piece full if it contains every pair used by $B$. Apply (3) to a full piece $P$ and the rest of $B$ on each side, reversing time on the left. This yields $\|\lambda(B)\|_2\le C L_*^2\|\lambda(P)\|_2$. Disjoint full pieces have squared norms summing to at most $\|\lambda(B)\|_2^2$ by componentwise nonnegativity. Thus there are at most $Q_*=\lceil C L_*^4\rceil$ disjoint full pieces.

If $H_m$ is the maximum length of a contiguous sublist using at most $m$ pairs, $H_0=0$. Greedily stop a piece as soon as all pairs of the chosen sublist have occurred, then restart. Deleting the last hit of each completed piece leaves sublists each using at most $m-1$ pairs, including the incomplete tail. Hence
$$
 H_m+1\le(Q_*+1)(H_{m-1}+1),\qquad
 \log(1+\#\mathrm{hits})\le C k\log(1+L_*).                      \tag{4}
$$
Here we used the bounded degree again. The proof never requires a lower bound for a singular value with signed coefficients.

## 4. Probability and the remaining obstruction

At each grid start the probability of prescribed tree edges on $k$ labels in shells of thickness $\eta=C R_0\delta$ above radius one is at most $\exp(O(n\log n))\eta^{k-1}$. Indeed the phase volume at that time is bounded by integrating over $|V|\le1, |X-sV|\le R_0$. For each velocity, integrate positions from the roots outwards using shell volume $O(\eta)$ for each child. Each root or unconstrained position costs at most $(2R_0)^3$. Divide by the initial allowed volume, whose position factor is at least $10^{-3n}$ by placing disjoint small cubes along a line, two units apart. The velocity factor cancels. Counting all labeled trees costs at most $\exp(O(n\log n))$.

For starts $s\ge2^{n^2}$ even one shell edge has probability at most $\exp(O(n\log n))s^{-3}$. In the unit-Jacobian coordinates $(Y,V)$ the relative speed of that pair is bounded by $(2+2R_0)/s$, so one velocity lies in a ball of this radius given the other. The velocity-ball volume in the denominator is at least $(2/\sqrt{3n})^{3n}$. The late sum is geometric with factor cost $O(1/\delta)$. There are at most $O(n^2/\delta)$ earlier windows. Outside the late event a qualifying count forces at least $2^{n/4}$ hits in one earlier window and at least $2^{n/4}/n$ in one component. Equation (4) now implies (2) up to absolute constants, since the maximal ratio can replace $L_*$ when the latter exceeds one.

The shell union bound for a component of size at least $b_0 n/(1+u)$ is at most $C\exp[-a_0 n^2/(1+u)]$ for any fixed small $b_0>0$ and corresponding $a_0>0$. The loss $O(n\log n)$ is absorbed uniformly through $u=\log n$. Choose $b_0$ small enough that (4) forces $R(I)>e^u$ in any smaller component carrying the required count. This proves (1) and the component alternative. The window argument was performed in the unit ball. The existence of a component with (2), the stated hit count and the stated short-window properties in some time units is invariant under common speed rescaling. Thus its complementary exception has the same probability on the unit sphere.

There is also a condition on positions alone at the start of each such window. Let $H_0$ have columns given by the edge vectors $h_e$ frozen at that start, without normalizing their lengths. Then
$$
 \sigma_+=\inf_{z\ge0,\ \|z\|_2=1}|H_0 z|,
 \qquad |W_I-H_0\lambda(I)|\le C R_0\delta\|\lambda(I)\|_2 .
$$
For the error use the bound on direction movement and Cauchy–Schwarz at each vertex of the bounded-degree graph. A uniform positive $\sigma_+$ on contributing components therefore suffices. For example, if the sum of the negative parts of off-diagonal entries in every row of $H_0^\top H_0$ is at most $2-\rho$ for fixed $\rho>0$, then $\sigma_+^2\ge\rho$ by $2z_i z_j\le z_i^2+z_j^2$ and the diagonal bound. This permits large *positive* overlaps. On the exceptional small components of (2) one needs $\sigma_+\le C e^{-c n/k}+C R_0\delta$.

A long collinear chain illustrates why packing alone does not give this condition. Constant nonnegative weights on consecutive contacts cancel at all interior vertices, giving a test value $\sqrt{2/(k-1)}$ for unit distances. This geometric example asserts no large collision count. Controlling histories with large impulse cancellation remains open. The restricted tail in (1) does not replace the proposal's unrestricted tail estimate.

Run `python -B -I -X utf8 check.py` in this directory with Python 3. It tests the combinatorial accounting and two exact contact configurations. There is no official checking program.
