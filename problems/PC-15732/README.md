# A pulse-area law for a two-dimensional droplet array with dissipative links

**Partial answer in a specified dynamical model.** I study a patterned optical control of weak links in an existing triangular or honeycomb droplet lattice. In a noiseless overdamped current model I find a sweep that starts with independent uniform phases and, with arbitrarily high prescribed probability, reaches the zero-winding basin of a phase with positive stiffness in both planar directions. The predicted pulse area scales logarithmically with linear size. A finite-size simulation below tests the switching criterion using full phase configurations.

[Brakensiek, Bougas and Mistakidis](https://arxiv.org/abs/2603.29203) studied a moving barrier along an elongated gas using an extended Gross–Pitaevskii equation. For weak-link descriptions see [Alaña et al.](https://arxiv.org/abs/2606.07266), and for dissipative currents in coupled Bose gases see [Meier and Zwerger](https://arxiv.org/abs/cond-mat/9904147). I make additional assumptions of a resistive current proportional to each phase velocity difference, negligible storage on a droplet on the relevant time scale, and selective control of the links. These assumptions are significant. Realizing this circuit in a dipolar gas is open.

## Preparation and an exact ensemble calculation

Use $L\times L$ periodic cells. A triangular cell has one droplet and three undirected bonds counted once. A honeycomb cell has two droplets and three bonds. Keep the density pattern fixed. On oriented bonds write $\delta_e=(D\theta)_e$, where $D$ is the incidence matrix. Use currents and conservation
$$
 I_e=J_e(t)\sin\delta_e+\eta_e\dot\delta_e,\qquad D^T I=0.
$$
Here the phases are classical, $\eta_e>0$ on the active graph and $J_e\ge0$. Units absorb the conversion from chemical potential to phase velocity. There is no external phase reference.

1. Select a spanning tree $T$. Isolate all other links during preparation. Keep the damping of every tree edge active while a moving gate temporarily opens the coherent coupling $J_e$ on each selected link. For instance, a scanned reduction of an optical ridge on each link could be arranged in strips of increasing midpoint coordinate. Spatial selectivity is required to leave the omitted bonds disconnected. Use area $A_e=\int J_e/\eta_e\,dt$.
2. After the gate passes the last link, restore the whole array with the same positive coupling $J_f$ on every bond and positive constant dampings. No phase imprint is needed. The hold stage requires a persistent residual coupling. If all tunneling vanishes on release, the phase stiffness vanishes identically.

On a tree, conservation forces every current to vanish separately by successive leaf removal. Thus the exact end map on each bond is
$$
 \tan(\delta_e^{\rm end}/2)=e^{-A_e}\tan(\delta_e^{\rm in}/2).
$$
It is independent of the order and overlap of the pulses. For independent uniform initial phases, the principal differences on the tree are independent uniform variables by conditioning from a root. The initial half-angle tangents are standard Cauchy variables. Equivalently, for $b_e=\tanh(A_e/2)$, the complex unit phase $z$ on the bond transforms by $(z+b_e)/(1+b_e z)$, whose uniform mean is $b_e$ by the geometric series. Independence gives the exact two-site coherence
$$
 C_{ij}=\mathbb E e^{i(\theta_i-\theta_j)}=\prod_{e\in T(i,j)} b_e.
$$
The mean squared global order parameter is $N^{-2}\sum_{ij} C_{ij}$. For equal areas $A$ and tree diameter $D_T$, the weakest coherence is $\tanh(A/2)^{D_T}$. To exceed $r\in(0,1)$ one needs and suffices to have $A>2\operatorname{arctanh}(r^{1/D_T})$. This is $\log D_T+O_r(1)$, already at least $\log L+O_r(1)$ since the lattice distance lower bounds the tree distance.

## Restoring loops without trapping winding

The switch-on energy in units of $J_f$ above the uniform state is $E=\sum_{ij\in G}(1-\cos(\theta_i-\theta_j))$, summed on **all** bonds including seams. Define the tree stretch sum $S_T=\sum_{ij\in G}d_T(i,j)$. If every area is at least $A$,
$$
 \mathbb E E=\sum_{ij\in G}(1-C_{ij})\le 2e^{-A} S_T,\qquad
 \Pr(E\ge1/2)\le4e^{-A} S_T .
$$
I show that $E<1/2$ suffices for relaxation to uniform order and for strictly positive instantaneous quadratic twist costs during relaxation.

Every principal bond angle $u$ has $|u|<\pi/3$ and $1-\cos u\ge4u^2/\pi^2$. Each face of three or six edges has zero winding since its absolute angle sum is strictly below $2\pi$. A nonzero fundamental period would give at least $2\pi$ absolute circulation on each of $L$ edge-disjoint homologous rows. In either primitive direction these have length $L$ for the triangular lattice or $2L$ for the honeycomb (zigzag paths alternating the intracell bond with one intercell bond). Cauchy–Schwarz would give $E\ge8$. Hence both periods vanish and all principal differences come from a single real lift.

In the hold stage $J_f\dot E=-\sum_e\eta_e\dot\delta_e^2$. The lift persists and stays bounded after fixing the mean phase. On this subspace the constant damping Laplacian is positive definite. The energy Hessian is bounded below by half the unit graph Laplacian, since each cosine exceeds $1/2$. Thus the solution converges to a constant phase. Explicitly, taking the time derivative of the squared norm of the lifted phase in the damping Laplacian metric gives $-2J_f\sum_e\delta_e\sin\delta_e$, which is at most minus $J_f/\max_e\eta_e$ times the squared norm in that metric. This leaves no trapped vortices.

For a two-axis diagnostic take the quadratic cost at a twist gradient $k$ minimized over periodic phase corrections $v$,
$$
 k^T\Upsilon k=\frac{J_f}{\mathcal A}
 \min_v\sum_e\cos(\delta_e)(k\cdot l_e+(Dv)_e)^2 ,
$$
where $l_e$ are the physical local bond vectors, including across seams, and $\mathcal A$ is sample area. At uniform phase the mixed term vanishes by the vector sum rule at each vertex. For bond length one the three directions per cell have outer products summing to $3I/2$. The two respective cell areas are $\sqrt3/2$ and $3\sqrt3/2$. Thus
$$
 \Upsilon_\triangle=\sqrt3 J_f I,\qquad
 \Upsilon_{\rm honey}=J_f I/\sqrt3 .
$$
Along the successful hold trajectory the quadratic costs are at least half the corresponding limiting ones. The transient diagnostic uses the instantaneous Hessian. Only the limiting expression is the relaxed helicity modulus. This supplies an effective superfluid response, without a calibration of the atom-number superfluid fraction.

## Speeds, geometry and simulation

For $L$ a power of two, recursively split the cell square into four quadrants and join their four innermost corners by three edges in a U shape. At the final level use one vertex per cell, or the intracell dimer in a honeycomb. The tree diameter obeys $D(2s)\le2D(s)+3$ for triangular cells. In the honeycomb, lifting any path on the cell tree costs at most twice its length plus one. Thus the two diameters are at most $3(L-1)$ and $6L-5$. At each level each side-$s$ square has $O(s)$ bonds crossing between its children, of tree distance $O(s)$. Counting those bonds at their first separating split gives $O(L^2)$ per level. The periodic seams add $O(L^2)$ and the intracell bonds add at most $L^2$. Thus $S_T=O(L^2\log L)$.

For a Gaussian **link-rate** pulse $J_e(t)/\eta_e=g_0\exp[-(vt-s_e)^2/(2w^2)]$ centered at scan position $s_e$, the full area is $\sqrt{2\pi}wg_0/v$. A sufficient speed range for success probability at least $1-\epsilon$ is
$$
 0<v\le\frac{\sqrt{2\pi}\,w g_0}{\log(4S_T/\epsilon)}.
$$
For truncated pulses use the actual area. The peak rate $g_0$ would need a separate calibration as a function of optical height. No relation of this rate to a specific Gaussian barrier height is assumed.

The program samples 4096 independent configurations per geometry and size, propagates each edge exactly, reconstructs the full phase field and measures the energy including all restored bonds. At $\epsilon=0.05$ the following are the computed $S_T$, the sufficient area $\log(80S_T)$, and the observed fraction passing the energy test, rounded.

| lattice | $L$ | $S_T$ | area | fraction |
|---|---:|---:|---:|---:|
| triangular | 4 | 146 | 9.366 | 0.996 |
| triangular | 8 | 882 | 11.164 | 0.996 |
| triangular | 16 | 4802 | 12.859 | 0.997 |
| honeycomb | 4 | 160 | 9.457 | 0.992 |
| honeycomb | 8 | 880 | 11.162 | 0.993 |
| honeycomb | 16 | 4512 | 12.797 | 0.995 |

At $L=16$ and the smaller area $\log L$ the exact ensemble squared global order is only 0.170 on the triangular lattice and 0.089 on the honeycomb. The sufficient speed is conservative. Failing this test need not mean failure of phase ordering.

The result concerns a finite, zero-noise, engineered dissipative protocol. It distinguishes a gate that first avoids cycles from a simple line barrier that opens every nearby link. It leaves open whether a continuum dipolar gas can supply the required damping, selectivity and residual coupling while retaining its crystalline density. The model does not include heating, self-trapping, number inertia or melting.

## Research record

[PC-15732](https://openrsi.foundation/openrsi-physics/commons/p/PC-015732/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy propagates the exact pulse maps for 4096 initial phase configurations per size and geometry. It checks global order and switch-on energy against analytic expectations and counts trajectories sufficient for successful relaxation.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
