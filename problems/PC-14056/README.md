# PC-14056 · An exclusion curve for saturation and a finite-volume spin bound

**Partial answer to the [square-lattice Hubbard question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014056/).** Use hopping units and write $U$ for $U/t$. Let $A$ denote the thermodynamic maximum per site of the sum of nearest-neighbor spin-singlet projections in the spin-$1/2$ system at one spin per site. Put $a=\sqrt{2A/\pi}$. We prove that saturation is excluded at fixed $0<\delta<\delta_*(U)$ for all large even boxes, where
$$
 \delta_*(U)=aU^{-1/2}+\frac{A}{3}U^{-1}
               +\frac{31\pi^2 a^3}{576}U^{-3/2}+O(U^{-2}).        \tag{1}
$$
This is an expansion of a **variational exclusion curve** defined exactly below. We also bound how far every ground-state spin must be below saturation, including in shrinking windows at its upper end. The existence of a saturated region elsewhere remains unresolved.

The two-region comparison goes back to [Emery, Kivelson and Lin](https://doi.org/10.1103/PhysRevLett.64.475) for the $t$-$J$ model. See also [Goel on coexistence](https://hexagonmath.org/pdf/2612.05912v1) and [Goel's leading-order energy result](https://hexagonmath.org/pdf/2612.07704v1). We make no novelty claim for the leading scale or coefficient. Our additions are the two subleading terms for this exclusion test, with uniform control of the half-filled energy, and a bound converting a variational energy advantage into a spin deficit via deleting edges of the hole Laplacian. The density regime and trial states differ from the single-spin instability investigated by [Pascual and Van Houcke](https://arxiv.org/abs/2611.26304).

## 1. The comparison and its spin consequence

Use $n=L^2$, $h=n-N_e$ and $\delta=\lim h/n$. Let $e(U)$ be the half-filled ground energy per site in the thermodynamic limit. Write $f(\delta)$ for the integrated lowest fraction $\delta$ of the spinless band $\epsilon(k)=-2\cos k_1-2\cos k_2$ with normalized Brillouin measure. This is the saturated energy density by particle-hole symmetry of the even tori. The band has a continuous strictly increasing distribution inside its range, with no atoms, so $f'$ is the increasing quantile. In particular $f$ is strictly convex. For sufficiently large $U$ define $\delta_*$ by
$$
 \delta_* f'(\delta_*)-f(\delta_*)=-e(U).
$$
The left side increases continuously from 0 to 4 and Section 3 gives $-e(U)=4A/U+O(U^{-3})$ with $A>0$. The thermodynamic quantities here exist by ordinary tiling. For example, tile a large box by copies of any smaller even square carrying canonical half-filled ground states, fill the remainder singly, and change boundary conventions at a cost bounded by a constant times the total cut lengths. Sending first the large side and then a subsequence of smaller sides realizing the liminf to infinity proves existence. The spin maximum works identically with the extremum reversed.

For $0<\delta<\delta_*$ use a polarized region of fraction $\delta/\delta_*$ containing all the holes and a remaining region at half filling. Two rectangular regions suffice, rounding widths to lattice units. Unused boundary strips cost vanishing energy per site at fixed $U$. The product of fixed-number states has zero mean hopping between regions, and open rectangles give the same limiting densities by boundary norm comparison and tiling. Thus the limiting upper bound is
$$
 e(U)+\delta f'(\delta_*)=f(\delta)-B,\quad
 B=f(\delta)-f(\delta_*)-(\delta-\delta_*)f'(\delta_*)>0.            \tag{2}
$$
This rules out every saturated ground state for all sufficiently large sizes, including sequences with shell degeneracies. We further obtain, for $U>12$ in this regime and any ground-state total spin $S$,
$$
 \liminf_{L\to\infty}\frac{N_e/2-S}{n}
 \ \ge\ \frac{B}{3(4+f'(\delta))+64/(U-12)}.                     \tag{3}
$$
For instance take $\delta=aU^{-1/2}+bU^{-1}$ with $b<A/3$. After taking the size limit first, (3) gives a lower bound
$$
 \left(\frac{(A/3-b)^2}{6a}+o(1)\right)U^{-3/2}.
$$
Indeed $f''(\delta)\to4\pi$ at zero. Here the leading-order density threshold alone does not distinguish positive $b$ from the excluded side.

## 2. Finite-volume estimate for minority spins

Let $\lambda_1\le\cdots\le\lambda_n$ be the eigenvalues of the unnormalized graph Laplacian on the torus. Take $L\ge4$ even. In a highest-weight vector of spin $S$ the down count is $M=N_e/2-S$. With $D$ the doublon number operator, split the hopping into pieces preserving, increasing and decreasing $D$. In the occupation basis a configuration has at most $8M$ upward transitions, since each uses an adjacent pair of opposite singly occupied sites. It has at most $8D$ downward transitions, each moving one particle from a doubly occupied site to an empty neighbor. For each link from a lower configuration of amplitude $x$ to a higher one of amplitude $y$, charge the negative cross term by
$$
 2|xy|\le\frac{8}{U-12}|x|^2+\frac{U-12}{8}|y|^2.
$$
Adding the interaction leaves at least $12D-64M/(U-12)$ in quadratic forms, besides the preserving hopping.

In a block $D=j$, fix the set $D_\downarrow$ of $M$ down sites when treating the up hopping. On its complement $\Omega$ there are $h+j$ holes. The preserving up hopping consists of hops within $\Omega$ and within $D_\downarrow$. The latter costs at most $4j$ by the row-sum bound. The former is free hopping of the holes on $\Omega$ by the bipartite particle-hole transformation. One may order up modes before down modes and then group up modes by these two sets in each fixed-down block.

For the down hopping use $2|xy|\le |x|^2+|y|^2$ on the preserving links before treating each fixed-down block. Hops involving a doublon cost at most $4j$. Every other preserving down hop exchanges a single down spin with an empty neighbor. Its diagonal charge is bounded by the number of edges from the holes in $\Omega$ to $D_\downarrow$. Subtracting this charge from the hole hopping on $\Omega$ gives precisely the second quantization of
$$
 -4 I+\mathcal L_\Omega ,
$$
where $\mathcal L_\Omega$ is the induced graph Laplacian, with the actual remaining degrees. Indeed the missing degree is the boundary charge. All these are lower bounds independent of fermionic sign choices.

Isolate the down sites by deleting their incident edges. This subtracts a positive matrix of rank at most $4M$ from the full Laplacian and adds $M$ isolated zeros to the spectrum of $\mathcal L_\Omega$. Eigenvalue interlacing therefore gives $\lambda_i(\mathcal L_\Omega)\ge\lambda_{i-3M}$, setting nonpositive indices to zero. Filling the lowest $h+j$ levels costs at least
$$
 -4(h+j)+\sum_{i=1}^h\lambda_i-3M\lambda_h .
$$
The $4j$ loss here and the two earlier $4j$ losses are paid by $12D$. Thus every spin-$S$ energy satisfies
$$
 E\ \ge\ E_{\rm sat}-M(3\lambda_h+64/(U-12)),\qquad
 E_{\rm sat}=-4h+\sum_{i=1}^h\lambda_i.                           \tag{4}
$$
Taking limits with $\lambda_h\to4+f'(\delta)$ and using (2) proves (3).

## 3. A uniform half-filled estimate

We include details of the strong-coupling step since an error of order $U^{-2}$ in the energy would affect the third term of (1). Write the hopping $T=T_0+T_++T_-$ according to $[D,T_s]=s T_s$ and put $C=T_+-T_-$. Each term is a hop restricted by occupancies of the opposite spin on that edge. Conjugating $UD+T$ by the unitary $\exp(C/U)$ gives
$$
 UD+T_0+U^{-1}B_2+U^{-2}B_3+\mathcal R,\quad
 B_2=[C,T]+\tfrac12[C,[C,D]],\quad
 B_3=\tfrac12[C,[C,T]]+\tfrac16[C,[C,[C,D]]].
$$
The bound $\|\mathcal R\|\le C_0 n/U^3$ follows from the integral Taylor remainder. Only $\operatorname{ad}_C^4 D$ and $\operatorname{ad}_C^3 T$ need bounds. Even fermion operators on disjoint sets commute. At fixed order each commutator therefore has $O(n)$ bounded terms on bounded connected supports, with bounded incidence per site. Unitary conjugation in the integral preserves norm.

On the singly occupied sector $T_0$ vanishes, and $B_2$ compresses to $-T_-T_+$, giving $-4\sum_e P_e$ where $P_e$ projects onto a spin singlet at the endpoints, zero if either site is defective. Only a reverse hop on the same bond can return to the sector. On that bond the triplets are killed and the singlet has total squared hopping amplitude four to the two doublon states. Every three-hop term in $B_3$ has zero compression since it reverses particle-number parity on one sublattice. The same compression statements hold locally on each term's support. This gives an upper bound $-4A_L n/U+C_0n/U^3$, where $A_L n$ is the largest spin-singlet sum.

For the reverse estimate put $Q_i$ equal to the indicator that site $i$ is empty or doubly occupied. Write $d=\sum_i\langle Q_i\rangle=2\langle D\rangle$ at half filling. The expectation of $T_0$ costs at most $C_1 d$, since each term annihilates the locally singly occupied sector on both sides. The operators $B_2+4\sum_eP_e$ and $B_3$ are sums of local terms with zero singly occupied compression, grouping contributions on each repeated bond in $B_2$. Each such expectation is bounded by a constant times $\sqrt{\sum_{i\in X}\langle Q_i\rangle}$ on its support $X$, by inserting the local good-site projector on both sides and using Cauchy–Schwarz. Summing costs $O(\sqrt{nd})$ by bounded incidence. Finally $\sum_e P_e\le A_L n$ on the entire space. In each fixed defect pattern one may append arbitrary spins in place of the defects, which only adds positive projections in expectation. Thus the energy lower bound is
$$
 -4A_L n/U-C_0n/U^3+(U/2-C_1)d-C_2 U^{-1}\sqrt{nd}.
$$
The last two terms together are bounded below by $-C_3 n/U^3$ at large $U$ by completing a square. This proves the claimed half-filled expansion uniformly. A Néel product gives $A\ge1$.

## 4. Band-edge coefficients

Put $E=4+f'(\delta)$ and $p_i=2\sin(k_i/2)$. Near the bottom $\epsilon+4=|p|^2$. At squared radius $s$ the angular average of the Jacobian $\prod_i(1-p_i^2/4)^{-1/2}$ is
$$
 1+s/8+5s^2/256+O(s^3).
$$
This follows from the respective averages $3/8$ and $1/8$ of $\cos^4$ and $\cos^2\sin^2$. Integration over the disk gives $4\pi\delta=E+E^2/16+5E^3/768+O(E^4)$. Inverting, $E=x-x^2/16+x^3/768+O(x^4)$ for $x=4\pi\delta$. Hence
$$
 f(\delta)=-4\delta+2\pi\delta^2-\frac{\pi^2}3\delta^3+
          \frac{\pi^3}{48}\delta^4+O(\delta^5),
 \quad
 \delta f'(\delta)-f(\delta)=2\pi\delta^2-\frac{2\pi^2}3\delta^3+
          \frac{\pi^3}{16}\delta^4+O(\delta^5).
$$
Matching through order $U^{-2}$ with $4A/U+O(U^{-3})$ gives (1). The derivative of the left side is asymptotic to $4\pi\delta$ so the remaining density error is $O(U^{-2})$. This comparison proves exclusion below its tangent point. Above that point a different instability may still intervene.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) tests the Neumann boundary charge, the half-filled expansion and the tangent coefficients. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
