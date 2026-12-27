# PC-90704 · A uniform positive-temperature disorder bound and a tree formula for ground-state fluctuations

For the [specified Dirichlet random-phase height model](https://openrsi.foundation/openrsi-physics/commons/p/PC-090704/) write $A$ for the positive, unnormalized Dirichlet Laplacian and $G=A^{-1}$. Let $o$ be the center. The energy is $\psi^T A\psi$ without a factor $1/2$. For every $0<\beta<\infty$ we obtain
$$
 \mathbb E\langle\psi_o^2\rangle
 =\frac{G_{oo}}{2\beta}+\mathbb E\langle\psi_o\rangle^2,\qquad
 \mathbb E\langle\psi_o\rangle^2\le C(L+1).                              \tag{1}
$$
At zero temperature we give an exact decomposition over uniform spanning trees, in particular
$$
 G_{oo}/48\le\mathbb E[(\psi_o^*)^2]\le C(L+1).
$$
Here $G_{oo}=(2\pi)^{-1}\log(L+1)+O(1)$. The tree term carrying any super-logarithmic variance is identified below. Neither the logarithm-squared prediction nor a polylogarithmic upper bound follows.

The zero-temperature upper bound $\mathbb E[(\psi_o^*)^2]\le C(L+1)$ already follows by integrating the center tail of [Dembin, Elboim, Hadas and Peled, Theorem 1.2, Eq. (14), applied in Sec. 6.4.2](https://arxiv.org/pdf/2401.06768). The upper-bound extension here is to the disorder term at **positive temperature**, uniformly in $\beta$. The thermal piece in (1) is separate.

[Dario, Harel and Peled, Sec. 7.1](https://arxiv.org/pdf/2101.02199#page=36) and [Dembin, Elboim, Hadas and Peled, Sec. 6.4.2](https://arxiv.org/pdf/2401.06768#page=58) discuss this limiting activity. The latter's minimal-surface estimates motivate the energy comparison in Section 2. [Garban and Sepúlveda, Theorem B.3](https://arxiv.org/pdf/2002.12284#page=46) give a high-temperature thermal lower bound even for deterministic shifts. Our thermal identity uses uniform shifts and is a finite-volume statistical tilt identity, consistent with the separation of thermal and disorder effects in [Ristivojevic, Le Doussal and Wiese](https://arxiv.org/abs/1204.6221).

## 1. Exact thermal contribution

Write $F(r)=-\beta^{-1}\log Z(r)$ and $m(r)=\langle\psi\rangle_r$. At $\beta=\infty$ use minimum energy and its almost surely unique minimizer. The free energy is periodic separately in every shift. At finite $\beta$ differentiation gives
$$
 \nabla F=2A m,\qquad \nabla^2 F=2A-4\beta A\operatorname{Cov}_r(\psi)A .
$$
Gaussian tails justify the derivatives on compact sets at fixed size. Integrating the Hessian over the unit torus gives zero, hence the entire disorder-averaged thermal covariance matrix is $G/(2\beta)$. Symmetry gives zero annealed mean.

## 2. A free-energy difference with a prescribed support

At all temperatures including zero, comparison with the old distribution translated by $u$ gives
$$
 F(r+u)-F(r)\le 2 m(r)^T A u+u^TAu.                              \tag{2}
$$
At positive temperature this is Jensen applied to the partition sum ratio. At a ground-state tie any minimizer works. Taking $u=\pm e_i$ and using periodicity gives $|2(Am)_i|\le A_{ii}=4$. For any change of one coordinate, represent the change modulo one with absolute value at most $1/2$ and apply (2) in both directions. The oscillation is bounded by 3.

Now let $f$ be supported on $N$ sites and $a=f^TAf>0$. For any fixed real $t$, the difference $F(r+tf)-F(r)$ has conditional mean zero given all phases off that support, because addition modulo one preserves the law of the remaining phases. Each of their bounded-difference constants is at most 6. If $m^TAf\ge u>0$, put $t=-u/a$ in (2) to force a difference at most $-u^2/a$. Reversing the sign for the other tail and using the bounded-differences inequality yields
$$
 \Pr(|m^TAf|\ge u)\le 2\exp[-u^4/(18Na^2)] .
 \tag{3}
$$
Thus $\|m^TAf\|_{L^p}\le C p^{1/4} N^{1/4}\sqrt a$ for $p\ge1$. This controls a mean height tested against $Af$ even at very large finite $\beta$.

Apply (3) to the unit-level slices $f_j=\min(1,(g-j)_+)$ of $g=G e_o$, $j=0,1,\ldots$. By the maximum principle $g\ge0$ and $\sum f_j=g$. Since clipping is increasing and 1-Lipschitz, summing edge differences gives
$$
 f_j^TAf_j\le f_j^TAg=f_j(o)\le1.
$$
Moreover $g(x)\le C_1+(2\pi)^{-1}\log((L+1)/(1+|x|))$ for an absolute $C_1$. To check this, set
$$
 b(x)=\int_{[-\pi,\pi]^2}
 \frac{1-\cos(k\cdot x)}{4-2\cos k_1-2\cos k_2}\frac{d^2 k}{(2\pi)^2}.
$$
On the full lattice $A b=-e_o$. Inside the unit disk replacing the denominator by $|k|^2$ costs a uniformly bounded integral by Taylor expansion. Outside that disk the integral is bounded. The radial integral inside is $(2\pi)^{-1}\int_0^{|x|}(1-J_0(s))ds/s$, equal to $(2\pi)^{-1}\log(1+|x|)+O(1)$ by the small-argument expansion and $J_0(s)=O(s^{-1/2})$ at infinity. The harmonic extension of the boundary values of $b$, minus $b$, equals $g$. The boundary is at radii comparable to $L+1$, proving the estimate and the diagonal asymptotic.

Each nonempty slice has support size at most $C_2(L+1)^2 e^{-4\pi j}$ by the same bound. The moment triangle inequality and geometric summation prove
$$
 \|m_o\|_{L^p}\le C_3 p^{1/4}\sqrt{L+1}.                            \tag{4}
$$
This gives both upper estimates with no power of $\beta$ multiplying the disorder contribution.

## 3. A uniform tree decomposition of the ground state

Two classical ingredients underlie the argument. The Voronoi cell of the integer cut lattice is a zonotope, see [the discussion of zonotopal lattices and references there](https://arxiv.org/pdf/2004.07574). The dissection of a zonotope into parallelepipeds indexed by bases is due to Shephard and Stanley, see [Theorem 5 and Corollary 6 here](https://arxiv.org/pdf/1404.3876). The bases here are spanning trees. I include the argument to specify the cost-dependent translations needed for (5). The application to the ground-state second moment and its lower bound is the contribution of this section.

Wire the exterior boundary to one root, retaining parallel edges individually. Use any oriented reduced incidence matrix $D$, deleting the root row, and write $d_e$ for its columns. Then $A=DD^T$. Define the centered zonotope
$$
 Z=D[-1/2,1/2]^E.
$$
We claim $A\psi^*$ is uniform on $Z$. A real vector $x$ is minimal in its integer coset exactly when $|n^TAx|\le n^T A n/2$ for every integer $n$. If $Ax\in Z$, these inequalities follow by $|k|\le k^2$ on integer edge differences. Conversely taking $n=1_S$ gives all cut inequalities $|\sum_{i\in S}(Ax)_i|\le|\partial_E S|/2$, where $\partial_E S$ counts crossing edges. Decompose any real test vector with root value zero into positive and negative level sets and integrate. Edge by edge the sum of the level differences is its absolute difference. Hence
$$
 w^TAx\le \tfrac12\|D^Tw\|_1\quad\text{for every real }w ,
$$
the support inequalities of $Z$. The minimizers form a fundamental domain up to null ties. Integer translations preserve Lebesgue volume on each piece mapping the unit shift cube to this domain, proving the claim after the linear transformation.

Here is an explicit dissection. Fix a generic vector $c$ of edge costs. For each spanning tree $T$ with square reduced matrix $D_T$ and each off-tree edge set
$$
 \eta_e(T)=\operatorname{sign}\big(c_e-c_T^T D_T^{-1}d_e\big),\qquad
 z_T=\tfrac12\sum_{e\notin T}\eta_e(T)d_e .
$$
Choose $c$ avoiding all the finitely many zero reduced costs. Up to null sets the pieces of $Z$ are
$$
 z_T+D_T[-1/2,1/2]^T .
$$
Indeed in the fiber $Du=y$, $|u_e|\le1/2$, maximize $c^Tu$. At a vertex the unsaturated columns are independent. For almost every $y$ they must span, since lower dimensional images of box faces are null. Thus they form a tree, the bases of the reduced incidence matrix. Eliminating its variables shows that the remaining coordinates must be saturated at $\eta_e(T)/2$ since the tree coordinates are interior. Conversely this choice with interior tree variables is the unique maximizer by strict signs. This proves coverage and disjointness of interiors. Every tree determinant has modulus one by leaf expansion, so all pieces have equal volume.

Consequently choose a uniform spanning tree and then independent uniforms on its coordinates. With $w_e=d_e^Tg$ the exact answer is
$$
 \mathbb E[(\psi_o^*)^2]
 =\frac1{12}\sum_e \Pr(e\in T) w_e^2
   +\frac14\,\mathbb E_T\left(\sum_{e\notin T}\eta_e(T)w_e\right)^2 .       \tag{5}
$$
The first term is between $G_{oo}/48$ and $G_{oo}/12$. In fact $\sum_e w_e^2=G_{oo}$. Differentiating the weighted matrix-tree determinant in one edge weight at unit weights gives $\Pr(e\in T)=d_e^TGd_e$. This is at least $1/4$ by the Rayleigh quotient tested at a nonroot endpoint of degree four. The second term is nonnegative and independent of the generic choice of $c$ after averaging. Thus the zero-temperature exponent-two milestone is equivalent to that same exponent for the second term alone.

## 4. An alternative formula without an arbitrary choice of costs

Average (5) over independent standard normal costs. For $e\notin T$, write $b_e$ for the signed edge vector with value one at $e$, tree coordinates $-D_T^{-1}d_e$, and zero elsewhere. Conditional on $T$, the reduced costs are the projections $c\cdot b_e$. Two such projections have sign product mean $2\arcsin(u)/\pi$ with $u$ their normalized inner product, by the uniform polar angle in their plane, also valid on the diagonal. The last term in (5) is exactly
$$
 \frac1{2\pi}\mathbb E_T\sum_{e,f\notin T} w_e w_f
 \arcsin\!\left(\frac{b_e\cdot b_f}{\|b_e\|_2\|b_f\|_2}\right).
$$
Bounding the off-diagonal contributions for overlapping tree paths remains the difficulty. Equations (3)–(5) leave the super-logarithmic lower bound and all polylogarithmic upper bounds of the question unresolved.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) directly integrates a two-site fundamental domain and compares deterministic and averaged cost formulas, then checks the thermal identity on a separate phase grid. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
