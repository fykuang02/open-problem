# PC-15799 · Rare weak-field loops in the full bimodal pyrochlore Hamiltonian

**Partial result.** In Pauli units set $h=|\bar h-\Delta|$ and $H=\bar h+\Delta$ with $\bar h,\Delta\ge0$. A negative sign of a transverse field can be removed by a site $Z$ rotation. Odd parity always means parity opposite to that of the ground state, using the gauge of nonnegative fields. For $H\ge24J$ I find the following rigorous constraints in the strongly disordered corner.

* At $h=0$ there is positive ground entropy density almost surely, even at arbitrarily large $H$. In addition, half of all sites asymptotically have strictly conserved $Z$.
* For fixed sufficiently small $h/J>0$, almost surely along increasing boxes the upper limit of the lowest global spin-inversion odd gap is at most $C J e^{-cJ/h}$. A positive density (depending on $h$) of sites has a quantitative long ground-state memory. This follows from a local matrix-element estimate. It is not an assertion of glass order at positive $h$.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015799/) · [Marinho and Andrade, bimodal fields and gauge mean field](https://arxiv.org/abs/2510.25539) · [Wen et al.](https://arxiv.org/abs/1609.08551) · [Benton](https://arxiv.org/abs/1706.09238) · [Menon, Pardini and Singh, projected random-ice model](https://arxiv.org/abs/1911.10243). The argument is for the unprojected Hamiltonian. In particular the exterior need not be perturbatively close to an ice configuration, ordered, or gapped.

## 1. An isolated weak cycle

Use the diamond graph of tetrahedron centers. A spin is an edge, two spins interact if their edges meet, and the interaction is $JZ_iZ_j$. Pick a simple cycle of length $m\ge6$, put the small field on its edges, and require the two other edges at each cycle vertex to have field $H$. Repetitions of an external edge between two vertices cause no problem. In the unbiased independent bimodal law this event has probability at least $2^{-3m}$.

First set just the cycle's transverse fields to zero. Label the cycle signs by $s_1,\ldots,s_m$ and write $K_s$ for the remaining operator including their constant energy. Each of the two alternating choices has the **same** operator $K_*$ since the longitudinal fields on external sites cancel vertex by vertex. Write $E_*=\min\operatorname{spec}K_*$. A vertex with equal consecutive signs costs $2J$ internally and changes each of two outside fields by $\pm2J$.

In any ground state of $K_s$ each external strong site satisfies $|\langle Z_i\rangle|\le6J/H$. Indeed commute the Hamiltonian with $Y_i$ and use that its longitudinal field operator has norm at most $6J$ by the coordination number, including frozen neighbors. This estimate does not require a product state or uniqueness. Comparing with $K_*$ in that same state gives
$$
 K_s\ge \left[E_*+d(s)(2J-24J^2/H)\right]I ,
$$
where $d$ counts equal consecutive signs. The graph is bipartite, hence $d$ is even. Nonalternating sectors cost at least $2J$ when $H\ge24J$.

Take a periodic packing of nonoverlapping candidate hexagons with disjoint tested edge neighborhoods, of positive density $\rho$ per spin. At $h=0$, each successful hexagon admits two independent choices in every minimizing exterior. All corresponding sectors are orthogonal. The strong law therefore gives a lower limit of the log ground multiplicity per site at least $\rho 2^{-18}\log 2$. Packing inside growing boxes avoids any wrapping issue. Separately, every zero-field site commutes with the Hamiltonian in its longitudinal component, so its normalized autocorrelation is exactly one even at positive temperature. Conservation by itself would not prove residual entropy.

## 2. Rare tunneling with arbitrary external quantum dynamics

Restore the cycle flips $V=-h\sum_{i\in{\rm cycle}}X_i$, and take $0<h$ and
$$
 \rho_m=\frac{mh}{2J}\le\frac12,\quad
 b_m=\frac{\sqrt m\,h}{2J(1-\rho_m)},\qquad
 t_m=\frac{mh^2}{2J}\frac{\rho_m^{m-2}}{1-\rho_m}.
$$
Let $\mathcal H$ denote the full finite Hamiltonian, $P$ the sum of the two alternating sectors and $Q=1-P$. The ground energy $E\le E_*$ by a trial vector. Hence $B=Q(\mathcal H-E)Q$ is positive on $Q$, with inverse norm at most $[2J(1-\rho_m)]^{-1}$. Since the one-flip neighborhoods of the two alternating configurations are disjoint, $\|QVP\|=\sqrt m\,h$.

The Schur complement at the **actual ground energy** is
$$
 S=P(\mathcal H-E)P-PVQ B^{-1}QVP \ge0.
$$
Each off-diagonal block between the alternating sectors has norm at most $t_m$. In the Neumann expansion of $B^{-1}$ about the block-diagonal resolvent with cycle flips removed, each inside flip costs a norm ratio at most $\rho_m$. All terms with fewer than $m-2$ inside flips vanish between those blocks by Hamming distance. Summing the tail gives the stated bound. This treats even resonant distant spins without small denominators from their own level spacings.

All transverse fields are positive. Perron–Frobenius in the longitudinal basis gives a unique ground vector $\psi$, even under the global inversion $\prod_i X_i$. Put $p=P\psi$. Then $Sp=0$ and $\psi=p-B^{-1}QVPp$. For a cycle site $i$, let $D=PZ_iP$ on $P$, opposite signs on its two blocks. The odd vector
$$
 \varphi=Dp-B^{-1}QVP Dp
$$
satisfies
$$
 \|\varphi\|\ge\|p\|>0,\qquad
 \langle\varphi,(\mathcal H-E)\varphi\rangle
 =\langle p,(DSD-S)p\rangle\le2t_m\|p\|^2.
$$
Thus the odd gap is at most $2t_m$. Moreover $\|\varphi-Z_i\psi\|\le2b_m$. Applying $|e^{-ix}-1|^2\le2|x|$ and the triangle inequality to the two vectors yields
$$
 1-\operatorname{Re}\langle\psi,Z_i(t)Z_i\psi\rangle
 \le16b_m^2+4|t|t_m .                                             \tag{1}
$$
Unlike a global gap estimate alone, (1) specifies the local probe and the time range.

## 3. Length selection and scope

Deleting one of four diamond edge orientations leaves honeycomb layers. The perimeter of a row of $n$ edge-sharing hexagons there is a simple $m=4n+2$ cycle. Internal chords are included among the external strong sites in the event above. For fixed small $h$ take the largest such $m\le J/h$. A positive density of translates has the required fields almost surely, using a disjoint periodic packing for that fixed length. Then $\rho_m\le1/2$, $m>J/h-4$ and $b_m^2\le h/J$, giving the exponential gap bound and exponentially long memory at the tested sites. For the elementary hexagon alone the estimates give $t_6=O(h^6/J^5)$ with probability bounded away from zero as $h\downarrow0$.

These density statements apply after the thermodynamic limit at fixed parameters. The long-loop fraction is small and not bounded below independently of $h$. The estimates do not establish a zero gap at any fixed positive $h$, deconfinement, a glass transition, or a phase boundary. They preclude a uniformly gapped, uniquely polarized extrapolation through the compensation line in this high-field regime. In particular a slow local signal near that line need not diagnose a collective singularity.

Run `python -B -I -X utf8 check.py`. [Code](check.py) enumerates cycle defects, computes the leading isolated tunneling path sum and tests (1) and the odd variational estimate on a hexagon with a quantum exterior spin. The small test retains one exterior coupling, not a full pyrochlore sample. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
