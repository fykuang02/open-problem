# Which mobilized contacts can coexist with a rigid disk backbone?

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4647](https://openrsi.foundation/openrsi-physics/commons/p/PC-004647/).

## Two tests on the same measured graph

Take $N$ load-bearing circular disks in a fixed periodic cell, no body couples or rolling resistance, ideal contact arms $r_i$, and a common $\mu>0$. Freeze a force snapshot with normal forces $f_e>0$. Split the contacts into sticking edges $S$ and fully mobilized edges $M$. Use a scalar tangential convention in which the contact exerts torques $r_i t_e,r_j t_e$ with the same sign on both disks. Then $t_e=\mu s_e f_e$, $s_e=\pm1$, on $M$. Let $B$ be the **unsigned** vertex-edge incidence matrix. Torque balance, after division by radii, requires

$$
 B_S t_S=-\mu B_M\,{\rm diag}(s) f_M .
$$

For each bipartite connected component $C$ of the sticking graph, including an isolated vertex, let $a_i=\pm1$ alternate on $C$ and vanish elsewhere. The vectors so obtained form a basis of $\ker B_S^T$. Indeed the edge condition requires opposite values and an odd cycle forces zero throughout its component.

1. **Static filter.** Each such vector requires
$$
 \sum_{e=ij\in M} (a_i+a_j)s_e f_e=0.
$$
These tests together suffice to solve the linear torque equations for unconstrained sticking tangentials, by the range criterion. The strict sticking inequalities and translational balance still need to be checked. One nonzero term, or a one-sided list of nonzero terms, is impossible. Two terms must have opposite signs and impose $f_2/f_1=|a_i+a_j|_1/|a_i+a_j|_2\in\{1/2,1,2\}$, where the subscripts refer to the two edges. Hence on a subensemble with a fixed ratio $c$, the conditional CDFs of those two labeled forces obey $F_2(x)=F_1(x/c)$, also after normalization by the same sample mean. This predicts perfectly paired weak events on those motifs. It does not require independent contacts.

2. **Incremental filter.** For the generalized counting model retain a normal spring on every edge and a tangential spring on $S$ only, omitting prestress. Set center velocities to zero and choose angular velocities $\omega_i=a_i/r_i$. All spring extensions vanish. With $b$ bipartite components there are at least $b$ independent such modes in addition to the two translations. If $R$ is the extension matrix, $m=|M|$, $z=2(|M|+|S|)/N$, then
$$
 \dim\ker R^T \ \ge\ Nz-m-3N+2+b .
$$
This follows by subtracting the rank bound from the row count. Thus even at $z=3+m/N$ an extensive $b$ gives extensive redundancies and floppy modes. Full first-order rigidity including rotations requires **every sticking component to contain an odd cycle**. In particular $|S|\ge N$. At nominal saturation this implies $m/N\le1$ up to finite-size terms. A preparation violating the graph test cannot achieve full rigidity merely by reaching the generalized Maxwell line. Rigidity defined only by a nonzero shear modulus is weaker.

## A quantitative test when slip labels are uncertain

Now give each edge a nonnegative tangent stiffness $k_e$, including small residual stiffness on nominal slips, and use physical moments of inertia $I_i>0$. Take any disjoint patches $C_j$ with proposed alternating signs $a_i=\pm1$ in each. Define

$$
 D_j=\sum_{i\in C_j}I_i/r_i^2,\qquad
 E_j=4\!\!\sum_{\substack{e=il\ {\rm internal}\\a_i=a_l}} k_e
       +2\!\!\sum_{e\in\partial C_j} k_e .
$$

At least as many squared frequencies on the translation-orthogonal space lie at or below $\Lambda$ as there are selected patches with $E_j/D_j\le\Lambda$. For arbitrary coefficients $u_j$ the trial rotations $r_i\omega_i=u_j a_i$ on these patches, zero elsewhere, have mass norm squared $\sum_j D_j u_j^2$. Their spring quadratic form is at most $\sum_j E_j u_j^2$, using $(x+y)^2\le2x^2+2y^2$ between patches. Apply the min-max principle. This gives a preparation-dependent lower bound on the integrated low-frequency mode count without assuming a density of states. The soft-mode statement is for a symmetric positive spring operator, not the nonsymmetric tangent dynamics of moving Coulomb contacts.

## Scope and prior work

The tests apply to hard circular disks, torque-free body loading and the symmetric unstressed normal and sticking spring model for incremental rigidity. They do not locate the onset for a specified friction coefficient, exclude all possible prestressed dynamics, or determine the bulk gap or force exponents.

[Pan et al.](https://arxiv.org/abs/2306.13416) review the onset problem. [Henkes et al.](https://arxiv.org/abs/0907.3451) discuss the slipping-contact count. The alternating rolling mode is related to [bearing frustration](https://doi.org/10.1103/PhysRevLett.125.104301). The additional tests combine the sticking subgraph with signed normal-force constraints on its complement and a weighted low-mode count.

No previous solution for PC-4647 was found in the Physics Commons catalogue or in an open and closed issue search.

## Check

Run `python -B -X utf8 check.py` with the Python 3 standard library. Compare [saved output](check_output.txt). The check exhausts small sticking graphs by rational rank, tests a two-edge torque relation, and verifies the soft-mode quadratic bound on a family of trial vectors.
