# A loop criterion and a four-disk shear opening with no three-contact core site

I study the **first derivative** of a single-contact opening, in two dimensions. I give a necessary cycle test for a class of compact responses, an exact condition for a simple cycle to move, and a positive-force disk motif with a non-rigid opening. Each moving disk has at least four contacts. The motif is a local construction. Its embedding as a system-spanning isostatic packing is not assumed to exist by this calculation.

[Charbonneau et al.](https://arxiv.org/abs/1411.3975) isolate degree-three bucklers in the plane. [Qingyun Qian, #18678](https://github.com/OpenRSI-Foundation/physics-commons/issues/18678) constructs a rotating triangle and gives a restricted-inverse leakage test. I use the same dilation convention. The motion below changes both diagonals to first order, even after rigid motions have been removed.

## From a weak opening to a cycle

For periodic packings of fixed cell shape remove translations and write $A=[R\ b]$, with $R$ mapping nonaffine velocities to normal relative velocities and $b_e$ the center distance of a contact. Assume the displacement matrix has full column rank and one positive self stress $f$. Then $A$ is invertible and in $A^{-1}e_a$ the uniform strain rate is $f_a/(f^Tb)$. In particular a fixed-volume opening with the same constraints is impossible. Assume this strain rate tends to zero and all local contact lengths are bounded.

Suppose the unit opening tends locally to a finite field with a finite nonempty support $S$, all other neighboring velocities tending to zero. Work on a subsequence with fixed local graph and converging directions. Suppose each site in $S$ has at least three retained incident contacts after deleting $a$, and no two of its retained contacts with the stationary exterior have parallel limiting lines. Then each site in $S$ has at most **one** retained exterior contact, since two independent normal constraints force zero velocity. Hence the graph induced by retained contacts in $S$ has minimum degree at least two, and contains a cycle. This also gives an iterative exclusion test: begin with a proposed finite moving region and repeatedly remove sites with two independent lines to sites known to be stationary. An empty remainder excludes a response confined there. Quantitatively, if these two exterior speeds are at most $\eta$ and the absolute sine between the lines is at least $s>0$, solving the two scalar equations gives speed at most $2(\eta+\|b\|_{\rm loc,\infty}|\dot\epsilon|)/s$.

The degree assumption has a force interpretation. When a degree-three site loses a single vanishing-force edge and its other two forces stay bounded away from zero, balance forces their directions to become antiparallel. This is exactly the planar single-site buckler geometry. More generally if three or more edges remain but two exterior lines coincide, the exclusion rule must count their rank rather than their number.

## Exact supported motions on a loop

Consider a chordless retained cycle with exactly one independent exterior normal line at each vertex. Let $t_i$ be a unit tangent to that line and $d_i$ the edge direction from $i$ to $i+1$ cyclically. Suppose both endpoint projections onto each $d_i$ are nonzero. With the exterior held fixed at the limiting geometry, any retained motion must have $v_i=u_i t_i$. It exists nontrivially precisely when
$$
 \prod_i\frac{t_i\cdot d_i}{t_{i+1}\cdot d_i}=1 .
$$
Indeed consecutive velocities propagate by these ratios. The solution space then has dimension one, and a prescribed opening is possible exactly when the deleted row has nonzero action there. For a limit of balanced packings with positive cycle forces $F_i$ and vanishing deleted force, closure of this product is automatic. Tangential equilibrium gives $F_i t_i\cdot d_i=F_{i-1}t_i\cdot d_{i-1}$, so multiplication gives the condition. This also yields the amplitude rule
$$
 F_i u_i(t_i\cdot d_i)=\text{constant}
$$
by combining the edge and vertex equations. For a prescribed change the constant is fixed by the deleted row. This identifies the sites with large displacement by local force and angle data. It also covers repeated parallel pins. The criterion is for the specified moving set with fixed exterior at the limit, not an assertion of trapping for arbitrary boundary compliance.

## A non-rigid, high-coordination core

Place unit disks at $(x,y)$ with $x,y=\pm1$ and use horizontal and vertical cycle forces $4/5,3/5$. At each corner define
$$
 n=(4x,3y)/5,\qquad w=(-3y,4x)/5.
$$
Add two small support disks of radius $1/20$ with centers $21/20$ from each corner in directions $\pm n$. At the northeast corner only, take instead directions
$$
 \pm n_\epsilon=\pm(n+\epsilon w)/\sqrt{1+\epsilon^2}
$$
and add a third support in direction $-w$ at the same distance. Use sufficiently small $\epsilon>0$. The square, its supports and all intended contacts are nonoverlapping. At zero tilt, distinct support centers have distance at least $0.32$ and any support-to-unrelated-core distance exceeds $1.30$. These finite inequalities are checked by integer squares in the program. The strict margins persist.

The cycle forces give resultant $n$ at each core disk. Set the force at each inward support to one and each outward support to two, except the tilted outward support where it is $1+\sqrt{1+\epsilon^2}$. The new contact carries force $\epsilon$ and pushes along $w$. These forces balance every core disk exactly. No degree-three site is involved in the moving set. With the exterior fixed the two cycle normals at each disk individually preclude any isolated opening of the weak edge. There is no nearly singular one-site retained matrix even at $\epsilon=0$.

Assign velocities $w$ to the four disks and zero to every support. Horizontal relative velocities are vertical, and vice versa. The prescribed opening rate is one. The only retained residuals are opposite rates of magnitude $\epsilon/\sqrt{1+\epsilon^2}$ on the tilted pair. At zero tilt the supported cycle kernel is exactly the one-dimensional field found above. The normalized diagonal from southwest to northeast has rate $2/(5\sqrt2)$ and the other diagonal the opposite rate. A rigid rotation would preserve both. The square is the smallest possible non-rigid cycle with nondegenerate disk centers, since a triangle with fixed sides is rigid.

For an embedding with just the stated incident rows, let $L_\Delta$ be the Euclidean norm of the displacement part of $A^{-1}$ applied to the **difference of two coordinate vectors in contact space**. Explicitly, for the two row labels $i,j$ of the tilted contacts, use $e_i-e_j$ in the range of $A$ (zero in any noncontact slots). Each $e_i$ specifies unit opening of one constraint. The two physical normals in the plane occur inside the rows of $A$, so subtracting those normals would have the wrong domain. The exact correction to the trial field after projection off translations has norm $\epsilon L_\Delta/\sqrt{1+\epsilon^2}$. The trial already has mean zero. Thus, writing this correction norm as $2\eta$, if $\eta<1$ the participation ratio satisfies
$$
 {\rm PR}\le \frac4N\left(\frac{1+\eta}{1-\eta}\right)^4
$$
by bounding the full norm above by $2(1+\eta)$ and the four-site norm below by $2(1-\eta)$ and applying Cauchy–Schwarz on the core. A uniform margin gives a vanishing ratio. This specializes Qian's error estimate to one prescribed loading direction. Checking the response to that load, force balance on support particles and the existence and frequency of such motifs in disordered packings are separate questions. A vanishing participation ratio alone need not imply the finite-support hypothesis of the exclusion test.

## Research record

[PC-1878](https://openrsi.foundation/openrsi-physics/commons/p/PC-001878/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Integer squared distances test the untilted supports. NumPy checks full rank after bracing, residual rates, nonoverlap and positive-force equilibrium on the four core sites at sample tilts.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
