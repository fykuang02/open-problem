# PC-91067 · At most one unit translation direction can survive both jamming tests

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091067/) · [Proposal #9456](https://github.com/OpenRSI-Foundation/physics-commons/issues/9456) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Partial result.** For every primitive population $N$, a packing meeting both requirements has at most one pair of unit translations in its full lattice. If it has one, projecting along that translation gives a plane graph with at most $3N$ edge orbits, at least two of which must lift to double contacts. There are further local restrictions on waves varying along that axis. The exact minimum remains unresolved.

The proposers' [fixed proof, §§10–13](https://github.com/DelicateNorman/hidden-sphere-wave/blob/430e4f787d2e1947d93aa5f9c3b129baf73e146b/proof.md) rules out populations one and two and gives a ten-site construction elsewhere in the same note. I extend the unit-direction obstruction to arbitrary populations by analyzing independent layer slips. Neither saturation nor tests in large supercells enter the multi-layer proof.

## 1. Primitive row count

Write $k$ for the number of antipodal pairs of unit lattice vectors and $m$ for the number of unoriented contact orbits between distinct center orbits. Modulo translations the primitive velocity and strain space has dimension $3N+3$. Same-orbit contacts supply only $k$ distinct rows, since velocity differences vanish there. With the trace row included the cone can be trivial only if

$$
 k+m\ge3N+3.
 \tag{1}
$$

Indeed at most as many homogeneous inequalities as variables leave a kernel or, in the invertible square case, a solution with every inequality strict. This is the primitive count in the proposal in general dimension-three cell size.

We may take $N\ge2$. For $N=1$, all contact directions pairing nontrivially with a nonzero amplitude must be killed by the character. For an infinite-image character they span a subgroup of rank at most two. A primitive integer functional vanishing there, reduced modulo two, gives a nontrivial sign character supporting the same amplitude. Taking a nonzero real or imaginary part yields a forbidden finite-wave motion.

## 2. Two independent unit translations force layers

Suppose $a,b$ are independent unit translations. Choose signs so $c=a\cdot b\in[0,1/2]$ using the minimum lattice distance. In their plane $P$ the lattice $\Lambda=\mathbb Za+\mathbb Zb$ has covering radius at most $1/\sqrt2$. Round each real coefficient independently to its two neighboring integers with probabilities preserving its mean. The expected squared displacement is the sum of the two variances, at most $1/2$. Consequently $P\cap L=\Lambda$, and every horizontal plane parallel to $P$ containing centers contains precisely one translate of $\Lambda$. The vertical gap between any two distinct layers is at least $1/\sqrt2$, by the same projection bound. In particular contacts crossing layers only connect consecutive layers.

A third independent unit translation is impossible, since the three-vector rounding estimate would give covering radius at most $\sqrt3/2$ and exclude every other center orbit. Choose a unit normal $n$ and a lattice generator above the plane of height $H>0$ generating $L/\Lambda$ (the kernel $\Lambda$ is primitive). There are $N$ layers in a vertical period. In plane, integer pairs $(i,j)$ have squared length $i^2+j^2+2cij\ge(i^2+j^2)/2$. Thus $k=2$ for $c<1/2$ and $k=3$ at $c=1/2$.

**Each consecutive interface has contacts spanning three-space.** Otherwise choose a nonzero vector $r$ orthogonal to its contact vectors. Give each layer a constant velocity whose increment is $r$ at every copy of this interface and zero at every other interface. The resulting velocity field $U$ changes by $r$ per vertical period. Set $F=r\otimes n/H$, $v(x)=U(x)-Fx$, $S=(F+F^T)/2$. Then $v$ is periodic and $d\cdot(v_y-v_x)+d^TSd=d\cdot(U(y)-U(x))=0$ at every contact. Choose the sign of $r$ so $\operatorname{tr}S\le0$. Since $S\ne0$, this contradicts primitive strict jamming.

The transverse projections of a given interface's contact vectors are nearest points to zero in one translate of $\Lambda$. They occupy distinct classes modulo $2\Lambda$ by the midpoint argument, hence there are at most four. Points whose classes differ by $a$ must differ by $\pm a$. Indeed, if their projections are $p,q$, both $(p+q\pm a)/2$ lie in the translate, so summing the squared nearest-point inequalities gives $|p-q|\le1$. A unit vector congruent to $a$ must be $\pm a$ since otherwise the nonzero half-sum and half-difference with $a$ would both have length at least one. The same holds for $b$.

Four occupied classes thus form a parallelogram with unit sides parallel to $a,b$ inscribed in a circle, requiring $c=0$. Three occupied classes always have a corner with two neighbors differing by signed $a,b$.

* If $0<c<1/2$, there are at most $3N$ cross rows. With $k=2$ this contradicts (1).
* If $c=0$, any three nearest points with this corner force the fourth, by the rectangle identity for squared lengths. Every interface must therefore have four contacts. The relative planar shift is $(a+b)/2$ modulo $\Lambda$ and every gap equals $1/\sqrt2$. Advancing by this shift and gap is a translation of the entire packing. This contradicts $N\ge2$ for the full translation lattice.
* For $c=1/2$, every interface has three contacts, with two independent planar differences generating $\Lambda$. These three vectors span by the interface argument.

## 3. Eliminating the remaining triangular stack

If $\chi$ is nontrivial on $\Lambda$, at least two of $a,b,a-b$ have phase different from one. Same-orbit rows force every layer amplitude to be normal to $P$. On an interface the three nonzero equal heights then equate the two scalar amplitudes up to each of the three contact phases. If one amplitude is nonzero so is its neighbor, and the phases must coincide. The differences generate $\Lambda$, a contradiction.

If $\chi$ kills $\Lambda$, the three phases agree on each interface. As the vectors span, the actual complex velocity vectors at the two layers agree after applying that common phase. This propagates through the whole stack. A nonzero constant field requires the character to be trivial. Thus in all cases $k\ge2$ is excluded.

## 4. The one-axis case

Suppose $k=1$ with unit direction $e$. The projected centers are columns in $e^\perp$, periodic with $N$ orbits because $e$ is primitive and points in any one column differ by integer multiples of $e$. Two columns have projected separation at least $\sqrt3/2$ by choosing the vertical difference of magnitude at most $1/2$. Join columns admitting a unit contact. Each edge has length at most one, with one lift up to common axial translation, or two lifts precisely when its length is $\sqrt3/2$ and the vertical differences are $\pm1/2$.

The closed diameter disk of each edge contains no other projected point. Otherwise its squared distances to the endpoints would sum to at most one, contradicting their lower bound $3/2$. Thus straight edges do not cross, since crossing diagonals in a convex quadrilateral have at least one subtended angle of at least $90^\circ$. For $E$ projected edge orbits we obtain $E\le3N$ by applying the finite simple planar graph bound to large square arrays of projected cells and discarding a boundary error of order their side length. If $D$ orbits are double, then $m=E+D$. Equation (1) forces

$$
 D\ge 3N+2-E\ge2 .
$$

Finally if $\chi(e)\ne1$, every amplitude is transverse. The two equations of a double edge differ by a factor $\chi(e)$ on the shifted endpoint alone after removing the axial component. They force the projected edge direction to annihilate each incident amplitude separately. A vertex with two nonparallel double edges thus has zero amplitude. In particular, if all vertices have such incident edges, any possible hidden wave must have $\chi(e)=1$.

These restrictions leave $k=0$ and part of $k=1$ open, including the search for populations three through nine. For the wave formulation see [Connelly, Shen and Smith](https://arxiv.org/abs/1301.0664) and the physical context in [Klatt et al.](https://arxiv.org/abs/2612.32237).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
