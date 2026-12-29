# A basal-friction threshold for forward and reversed load support on a measured disk network

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4649](https://openrsi.foundation/openrsi-physics/commons/p/PC-004649/).

## Which part of the stress requires the plate?

At a fixed frame of an experiment record contact points, normals, particle centers, boundary forces and the weights $W_i>0$. Work in the plane with static Coulomb friction $\mu$ between grains. Stack two force components and one moment per disk. Let $A$ map all contact coefficients $x=(N_e,T_e)_e$ to this stack, inserting equal and opposite contact forces with their actual moment arms. Unknown wall tractions may also be columns with known normals. Require

$$
 x\in K=\prod_e\{N_e\ge0,\ |T_e|\le\mu_e N_e\},\qquad
 Ax+w+b=0.
$$

Here $w$ is the applied load and a plate with coefficient $\beta$ supplies arbitrary in-plane forces $|b_i|\le\beta W_i$ through the centers, with zero moment. Separate static holding from driving by a sliding plate. Known sliding tractions belong in $w$. To impose a measured stress component, append a row of its linear virial map to $A$, put minus the target in $w$ and zero in $b$. For instance, for a grain pair use branch vector times force, divided by area, with one consistent orientation and the same stress convention as the data. A projection on applied shear can also be tested directly via the boundary tractions.

For a dual vector $y$ let $v_i$ be its two translational entries. Retain the moment and stress multipliers in the following cone condition:
$$
 Y=\{y:(A^Ty)_{e,N}\ge\mu_e |(A^Ty)_{e,T}|\ \text{for all }e\},\qquad
 D(y)=\sum_i W_i|v_i| .
$$
Then the least plate coefficient, possibly infinite, is
$$
 \beta_*(w)=\sup_{y\in Y,\,D(y)\le1} y\cdot w.
$$
Indeed, $-w$ must belong to the sum of $AK$ and the plate set. The first is polyhedral in 2D contact mechanics and the second compact, hence the sum is closed. The infimum of a linear functional over that sum is $-\beta D(y)$ for $y\in Y$ and minus infinity otherwise. Separation gives exactly $y\cdot w\le\beta D(y)$ on $Y$. Rescaling proves the formula, including a possible positive witness with $D=0$. If the plate also supplies an independent moment bounded by $\beta W_i \rho_i$, add $W_i\rho_i|y_{i,\rm moment}|$ to each term of $D$. For a coupled force and torque set use its support function in the adverse direction.

Thus a measured snapshot at fixed normal loading $w_0$ gives two thresholds for $w_0\pm Lw_s$. If $\beta_+\le\beta<\beta_-$, the old network can statically support the forward load and **no redistribution on any subset of that network** can support the reverse load. This test uses a specified load change. A reversal of strain may first unload the old contacts and need not implement this load change immediately. When testing the same target shear magnitude of opposite sign, adjust the stress row too. For a continuous loading ray the feasible stress interval follows by intersecting the half-lines
$$
 L(y\cdot w_s)\le \beta D(y)-y\cdot w_0 .
$$
The upper endpoint, when feasible and bounded, is a nondecreasing concave function of $\beta$, as an infimum of affine functions for $y\cdot w_s>0$. A single witness certifies failure even with translational force errors $\epsilon_i$ if $y\cdot w>\beta D(y)+\sum_i\epsilon_i|v_i|$. Geometry errors change $Y$ and need separate treatment.

## Exact chain reconstruction

Consider an isolated straight sequence of disks. All noncontact loads act at the centers. Torque balance at the first disk sets its contact tangential force to zero. Induction sets them all to zero even for high intergrain friction. Let $(p_i,q_i)$ be the applied axial and transverse forces. Failure is immediate if $|q_i|>\beta W_i$. Otherwise put
$$
 c_i=\sqrt{(\beta W_i)^2-q_i^2},\qquad
 F_0=F_N=0,\quad F_i-F_{i-1}\in [p_i-c_i,p_i+c_i],
 \quad F_i\ge0 .
$$
Here $F_i$ is compression across cut $i$. Starting at $F_0=0$, add the increment interval at each step and intersect with the nonnegative half-line. At the last step require zero. Run backwards from zero, subtracting the intervals and enforcing nonnegativity. Intersect forward and backward intervals at each cut. These are the exact attainable ranges because any prefixes and suffixes meeting at the same value concatenate. A chain with strictly positive loads throughout exists precisely when all internal upper endpoints are positive in the feasible case. Average one witnessing solution for each cut.

For equal weights $W$ and opposite end loads only, let the left force be $L(\cos\alpha,\sin\alpha)$, $0\le\alpha<\pi/2$. Forward support needs and suffices to have $\beta W\ge L\sin\alpha$, using uniform compression $L\cos\alpha$. Reversing the end forces gives threshold $\beta W=L$ for feasibility. The left disk alone needs this much because the neighbor pushes it further left. At equality the end load can be supported entirely by the plate and the first contact cannot carry compression. For $\beta W>L$ a sufficiently small positive uniform compression is feasible. At $30^\circ$ the two thresholds differ by a factor of two. An image of a spanning chain alone does not reveal which threshold is met.

## Scope and prior work

This is an instantaneous static admissibility result for prescribed loads on a frozen graph with a specified plate wrench law. It can rule out support, but cannot infer dynamic stability, the occurrence frequency of such graphs or the trajectory selected by strain reversal.

[Zhao et al.](https://arxiv.org/abs/1904.10051) and [Pan et al.](https://arxiv.org/abs/2306.13416) motivate the reversal test. [The cyclic minimization study](https://arxiv.org/abs/2403.01834) reports spurious fragile states in a different, frictionless protocol with incomplete minimization. The present test allows genuine substrate reactions and uses exact equilibrium. It applies elementary convex separation to friction cones and adds a chain reconstruction and uncertainty tests.

No previous solution for PC-4649 was found in the Physics Commons catalogue or in an open and closed issue search.

## Check

Run `python -B -X utf8 check.py` with the Python 3 standard library. Compare [saved output](check_output.txt). The script compares both passes with exhaustive discrete load redistributions in small chains. Integer intervals attain the continuous extrema here by the same interval recursion.
