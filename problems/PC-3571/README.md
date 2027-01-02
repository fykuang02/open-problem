# A rearrangement can overlap a low mode strongly while retaining a much smaller core

**[Updated version · 2027-01-02](revision-19338/README.md)** · [Revision log](revision-19338/log.md)

The harmonic examples below fail the shear test. See the corrected Hertzian study and the failed control.


I followed two finite soft-disk packings through athermal decompression. In one pressure cycle a displacement with effective size 2.84 projects almost half its squared norm onto the first three fixed-box modes, yet **no normalized combination of those modes can put more than 30.4% of its squared amplitude on the two particles carrying 83.6% of the rearrangement**. This obstruction persists under a fourfold change in pressure step. It illustrates a regime between decoupling and identification of the cores. It does not determine the fate of either population in the thermodynamic limit.

[Berthier et al.](https://arxiv.org/abs/1902.10494) and [Berthier, Biroli, Manning and Zamponi](https://arxiv.org/abs/2401.09385) give background on the connection to marginality. [Wang, Pan and Jin](https://arxiv.org/abs/2410.23797) study hard particles. [Shimada et al.](https://arxiv.org/abs/1804.08865) distinguish the unstable and stable parts of vibrations using energy. I use a kinematic core for a **change of minimum**, and compare to the best concentration over a low spectral subspace rather than restricting to individual eigenvectors.

## Reversible control and event definition

Use equal masses and half each of radii 0.5 and 0.7, one preparation per size, $N=32,64$. Initialize uncorrelated uniform fractional positions with NumPy generator seed 42 in a periodic square at area fraction 0.87. These are athermal random quenches, not thermally equilibrated glasses. With nearest image distance $r_{ij}$ minimize
$$
 H=\tfrac12\sum_{i<j}(R_i+R_j-r_{ij})_+^2+pL^2
$$
over scaled positions $y_i=L_0 x_i/L$ and box side $L$ by damped inertial descent with velocity mixing and adaptive time step (exact update in the script). Here $L_0$ is the initial side and $x_i$ denotes physical position. Start at $p=0.03$ and successively relax at $p_j=0.03\exp(-hj)$ through $hj=4$ with $h=0.1$ and $0.025$, each sweep independently restarted. The force tolerance on every coordinate, including the side, is $3\,10^{-10}$. The test uses a fluctuating area, fixed square shape. The box force is $\sum_{ij}\delta_{ij}r_{ij}/L-2pL$ for unordered contacts of overlap $\delta_{ij}$. It tests agreement with the virial pressure.

For steps with forward scaled displacement norm above 0.01, take a copy of the relaxed lower-pressure state and recompress to the preceding pressure. The main path always continues from the lower-pressure state. Recursively discard particles with fewer than three contacts in each state. On the common backbone of initial, lower and returned states compute the displacement from initial to returned in unwrapped scaled coordinates, remove its translation, and multiply by $L/L_0$ using the initial side at this step. Set the displacement outside this intersection to zero. Retain a cycle if this norm exceeds 0.01 **and** the enthalpy changes by more than $10^{-9}$ in absolute value at equal pressure. This suppresses reversible elastic drift and isolated rattler motion. It can miss weak events, and a cycle need not be a single barrier crossing. Either sign of the enthalpy change is possible. The cooled leg alone is not used as the event vector.

At each sampled pre-step the fixed-box Hessian sums the bond forms
$$
 (\hat r\cdot v_{ij})^2-\delta_{ij}(|v_{ij}|^2-(\hat r\cdot v_{ij})^2)/r_{ij}.
$$
After pruning, two translation eigenvalues are checked near zero and all others positive. I also check isotropic stability on that backbone. In physical units for the particle displacements around this state, the mixed derivative vector $b$ adds opposite $(r_{ij}-\delta_{ij})\hat r/L$ at the two ends, from differentiating the scaled position gradient. With positive fixed-box eigenpairs $(\lambda_a,e_a)$ I require
$$
 2p+\sum r_{ij}^2/L^2-\sum_a |e_a^T b|^2/\lambda_a>10^{-7}.
$$
This is the relaxed curvature for varying $L$ with the translations removed. These are numerical checks, with no test of unrestricted box shear.

## Measuring the ability of a band to carry a core

Normalize the cycle vector to $u$. At another pressure, restrict it to the current backbone, subtract its translation there and normalize again. The output records the squared weight retained before that normalization. Define
$$
 P(u)=\left(\sum_i |u_i|^4\right)^{-1},\quad
 a_j=|e_j^T u|^2,\quad W_3=\sum_{j=1}^3 a_j .
$$
$P$ counts effective particles. Also report the spatial overlap $\sum_i|u_i||e_{j,i}|$ at the strongest directional match $j=\arg\max a_j$, and $1/\sum_j a_j^2$ for the effective number of modes. For the two sites $S$ with largest $|u_i|^2$ define $F=\|u_S\|^2$. The largest possible two-site fraction in the first three modes is
$$
 C=\lambda_{\max}(E_S^T E_S),\qquad E=[e_1,e_2,e_3]
$$
where $E_S$ keeps the rows on $S$. This follows by writing any unit band vector as $Ez$ with $|z|=1$. It is unchanged by a rotation within the band. If $F>C$, Cauchy–Schwarz separately on and off the core gives the additional ceiling
$$
 W_3\le\left(\sqrt{FC}+\sqrt{(1-F)(1-C)}\right)^2.
$$
Indeed the right side before squaring increases with the test vector's core weight up to $F$, and maximizing its dot product with $u$ gives $\sqrt{W_3}$. The measured $W_3$ need not exhaust this ceiling. The output records the eigenvalue gap at the band cut.

## Observations

All eight retained fine-step events, using pre-step modes. $P_e$ refers to the best single mode, indexed from one in ascending frequency.

| $N$ | $p$ | $P(u)$ | $j$ | $P_e$ | $a_j$ | $W_3$ | $F$ | $C$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|32|0.011896|14.90|2|14.40|.671|.766|.273|.336|
|32|0.002934|2.84|2|14.64|.433|.500|.836|.303|
|64|0.011896|24.31|1|36.21|.664|.712|.191|.064|
|64|0.008176|23.10|4|34.25|.330|.215|.178|.189|
|64|0.007585|17.79|1|31.41|.837|.865|.265|.169|
|64|0.005907|19.66|1|15.31|.435|.733|.218|.288|
|64|0.005481|13.58|3|32.26|.381|.697|.305|.118|
|64|0.000952|27.31|7|22.20|.246|.415|.140|.089|

For the smallest effective event, step 93 at $N=32$, the common backbone has 31 sites, cycle norm 0.05028 and enthalpy change $-1.665\,10^{-6}$. The best mode has spatial overlap 0.742. Coarser step 23 at $p=0.003008$ gives $P(u)=2.86$, $F=0.833$, $C=0.303$, $W_3=0.506$. In the fine run the **same fixed cycle vector** has $W_3=0.0404$ at $p=0.004837$, then 0.620 at 0.003960 and 0.500 just before the jump. Just after, at 0.002861, its strongest carrier moves from frequency 0.140 to 0.274 and rank two to four. At 0.001779 the rank remains four and $W_3=0.382$. Thus the low-band coupling changes strongly even before the cycle, while the carrier of this localized pattern can involve many more particles.

The two pressure meshes yield two events each for 32 and five versus six for 64. The lower-pressure 64-site event appears on both meshes with $P(u)$ close to 27, far above the small event at 32. Neither a pressure power nor a size trend follows from these few histories. The three-mode band is a finite spectral diagnostic, with no separation of phonons from marginal modes. Direct tracking of an individual metastable defect to $p\to0$, identification with a specific elastic-tail excitation and a population-level hybridization verdict remain open. Floating-point implementations can select different minima in quenches. The output specifies the runs actually obtained.

## Research record

[PC-3571](https://openrsi.foundation/openrsi-physics/commons/p/PC-003571/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The NumPy script reruns the two quenches on both pressure meshes, checks backbone and box stability, and records all retained cycles plus their projections at nearby pressures.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
