# PC-91712 · Squared-overlap fluctuations on growing windows in a free cube

**Partial result using preprint inputs.** Consider exactly the free cube, zero field and variance $|x-y|_2^{-5}$ of [Xiaotian Li's question #17973](https://github.com/OpenRSI-Foundation/physics-commons/issues/17973). Write $N=L^3$, $\tau_x=\sigma_x^1\sigma_x^2$, $q_B=|B|^{-1}\sum_{x\in B}\tau_x$, $Q=q_{\Lambda_L}$, and use a star for joint disorder and two-replica statistics. Constants without subscripts below are independent of $\beta\ge1$ and $L$. For sufficiently large fixed $\beta$ and all sufficiently large $L$ the following bounds hold, subject to the inputs specified below.

* There exist $c,d>0$ and a fixed dyadic $\ell_0$ such that for dyadic $\ell_0\le \ell\le d\sqrt{L/\beta}$,
$$
\frac1{(L-\ell+1)^3}\sum_{B\colon\,\text{cube of side }\ell}
  \operatorname{Var}_*(q_B^2)\ \ge\ c/\beta . \tag{1}
$$
The windows in (1) are axis-aligned, fully contained and have distinct origins. The variance is taken **before** averaging over origins.
* There exists $c_\beta>0$ such that
$$
\operatorname{Var}_*(Q^2)\ge c_\beta L^{-3/2}. \tag{2}
$$
This finite-size lower bound decays more slowly than inverse volume. It still allows a zero limiting variance. The question asks for (1) at $\ell=L$, outside the range proved here.

## Inputs and scope of the transfer

I use the positive lower limit of $\mathbb E_*(Q^2)$ from [Okuyama and Ohzeki, Theorem 1](https://arxiv.org/pdf/2612.40486v2#page=2) at $d=3,\alpha=5$, only in the final step. I rely on the following proof components in [Franz, Parisi and Ricci-Tersenghi (FPR), §§6.3–6.7 and Appendices A–E](https://arxiv.org/pdf/2612.47081). These recent preprint inputs have not been independently re-proved here. In particular, I specify the geometry transfer of their arguments because their stated fluctuation theorem concerns two different geometries. A direct invocation of that theorem on a free cube would be unjustified.

1. **Concavity.** FPR Lemma 1.1, Eq. (6.1), applies to the expected log partition function as a function of the individual nonnegative variances of independent centered Gaussian coefficients of spin products. I use it at a physical free cube and a perturbation supported inside it.
2. **Transitive comparison.** On a finite discrete three-torus let $G$ be a translation-invariant-in-law independent Gaussian pair exponent. Add an independent Gaussian exponent of covariance $\lambda N U_j/2$, where $U_j=N^{-1}\sum_z q_{B_j(z)}^2$ averages over all periodic translates of a cube of side $j$. Write $P_j$ for expected log partition per spin after the addition. Then
$$
0\le P_L-P_j\le4096\sqrt{\lambda/j^3}.
\tag{3}
$$
Here the Gaussian covariance is evaluated on two spin configurations. This is the proof of FPR Lemma 1.2 with window **cardinality** $j^3$. To check the transfer, take $b=N$ windows, each site counted $d_j=j^3$ times. The added exponent in FPR §6.4 is obtained with independent terms for every pair within each window, and the scalar Gaussian for the diagonal. Its covariance and the multiplicity identity in Appendix B.1 are unchanged. Translations preserve relative labels, so the identity $\mathbb E|m_{r,B}|^2/j^3=\Gamma(r)$ on their local path and the symmetry averaging for the Hessian estimates hold for each translate. All trace bounds on restrictions use dimension $j^3$, with no boundary terms. The profile recursion, Gaussian comparison, grid and occupied-node bounds in B.1.1–B.2 then have exactly their original parameters with window length replaced by $j^3$. The model-specific construction of the base variances in B.3 is **not** invoked. We construct those variances below. No window symmetry is assumed in the physical cube.
3. **Local marks.** In a free dyadic subcube of side $j=2^m$ inside the larger system (all exterior interactions kept), pair consecutive sites in Morton order, obtained by interleaving the bits of the three coordinates relative to the cube's origin. Each pair is adjacent. Set $k=j^3/2$ and let $M$ count pairs on which the replicas give different spin products. For each fixed $x<1$ there are $p>0,k_0$ such that
$$
\mathbb E_*[M{\bf1}_{M\le k^x}]\le b^{-1} k^{1-p},\qquad
k\ge k_0,\quad b\ge k^4,\quad b=C_0\beta.
\tag{4}
$$
Here $C_0\ge1$ is a fixed constant with $C_0^2\ge\sum_{z\ne0}|z|_2^{-5}$. For clarity, the transfer of FPR Lemma 1.6 uses the coefficient conditions at the start of Appendix D.2 with $\rho=5/3,\ \sigma=\rho/2=5/6$. The incident sum of squared amplitudes is bounded by $b^2$. The direct pair amplitudes are exactly $\beta=b/C_0$. Every aligned dyadic tile of $r$ pairs, including the full block, lies in a box of side at most $2(2r)^{1/3}$, since only the low-order interleaved bits vary. Thus every cross amplitude on that tile is at least $c_0 b\, r^{-5/6}$ with $c_0=(2\sqrt3\,2^{1/3})^{-5/2}/C_0$. The physical outside environment gives positive weights in every sector when the selected independent bonds are frozen. The two-coordinate tuning in D.2 uses only the independent direct bonds in $[b/C_0,b]$ and sector sums, so the lower estimate (D.5) is unchanged. In D.3 the Gaussian shifts use all pairs inside the tile with the lower amplitude just checked, direct-bond integration uses the lower direct amplitude, and the site count is $2r$. External coordinates are left untouched. The cost estimate (D.6) therefore holds with those fixed constants. All subtiles in (D.7) are aligned dyadic sublists satisfying the same bounds, so the induction D.4 up to (D.8) applies starting with the integer cutoff below one. This gives (4) without a translation hypothesis on the full system.
4. **Thermal comparison.** For each fixed $B$,
$\operatorname{Var}_*(q_B^2)\le2\mathbb E\operatorname{Var}_J(q_B^2)$ by FPR Appendix E, where $\operatorname{Var}_J$ denotes thermal variance over both replicas. Indeed, conditioning on the first replica $s$ gives the Gaussian potential $|g|^2/2+\log Z(g)-g\cdot X(s)$ in the notation of that appendix. Its Hessian is $I+\operatorname{Cov}_g X$. The Brascamp–Lieb estimate there bounds the conditional disorder variance of $\langle q_B(s,\cdot)^2\rangle_g$ by its expected one-replica variance because its gradient is the covariance with $X$. Gauge flips make the conditional mean independent of $s$. Total variance and then conditioning on $s$ at fixed disorder give the stated bound. The same estimate works for every subcube.

## Comparing finite windows while retaining free boundary conditions

Write $V$ for the array of physical **exponent** variances $\beta^2|i-j|^{-5}$ and $P(V)$ for normalized pressure. Write $V^\circ$ for the array with periodic Euclidean distances. For $2j\le L$ use
$$
\lambda=\beta^2(2j)^3/(2\sqrt3 j)^5.
$$
A matrix $K$ adds $\lambda K_{i l}$ to each unordered pair variance for $i\ne l$. Diagonal entries amount to centered scalar terms and have zero effect on pressure. Let
$$
K^\circ_m=\sum_z {\bf1}_{B_m(z)}{\bf1}_{B_m(z)}^\top/m^6,
$$
using periodic cubes. This kernel is stochastic and positive semidefinite, and its overlap quadratic form divided by $N$ is $U_m$. A parent of side $2j$ splits into eight cubes of side $j$. By Jensen and averaging over translates, $K^\circ_{2j}\preceq K^\circ_j$. The base array $V^\circ-\lambda K^\circ_{2j}$ is nonnegative off the diagonal, since entries of $K^\circ_{2j}$ are at most $(2j)^{-3}$ and sites in the same window have periodic distance at most $2\sqrt3 j$. The base is translation invariant. Gaussian interpolation with equal row sums makes the global-window pressure dominate either periodic-window pressure, since $U_m\ge Q^2$. By (3),
$$
P(V^\circ)-P(V^\circ+\lambda(K^\circ_j-K^\circ_{2j}))
\le4096\sqrt{\lambda/j^3}.
\tag{5}
$$

For the physical cube use **only** parents $B$ of side $2j$ wholly contained in it. Put
$$
A=\sum_B\left[\frac18\sum_{C\text{ child of }B}
\frac{{\bf1}_C{\bf1}_C^\top}{j^6}
-\frac{{\bf1}_B{\bf1}_B^\top}{(2j)^6}\right].
$$
This matrix is positive semidefinite with zero row sums. Its negative contributions are removable from $V$ at strength $\lambda$ by the same distance bound using physical distances. Concavity and the Gaussian derivative at $V$ give
$$
\frac{\lambda}{4N}\sum_B\mathbb E_*\left[\frac18\sum_{C}(q_C-q_B)^2\right]
\le P(V)-P(V+\lambda A).
\tag{6}
$$
Indeed the ordered-pair sum of $A_{il}(1-\tau_i\tau_l)$ equals $-\tau^\top A\tau$.

The pressure is $1/(2N)$-Lipschitz in the unordered $\ell^1$ variance norm by Gaussian integration by parts. Replacing $V$ with $V^\circ$ costs at most $C\beta^2/L$. For each signed shortest displacement $z$ on the torus at most $L^2\sum_i|z_i|$ starting sites wrap, and $\sum_{z\ne0}|z|^{-4}<\infty$ in three dimensions. Replacing $A$ with the periodic difference costs at most $C\lambda j/L$, because only $O(j L^2)$ parent origins are missing and each parent matrix has entrywise absolute sum at most two. Combining (5)–(6), and bounding the omitted periodic parent discrepancies by one, gives **under the original free law**
$$
0\le\mathbb E_*(U_j-U_{2j})
\le C\left(\frac{1}{\beta\sqrt j}+\frac{j^2}{L}\right).
\tag{7}
$$
Here $U$ uses periodic *test windows* only. For a uniformly random periodic parent of dyadic side $\ell$ and a uniformly random aligned descendant of dyadic side $j\mid\ell$, averaging the squared difference of their overlaps telescopes. By (7),
$$
\mathbb E_{B,C}\mathbb E_*(q_C-q_B)^2
\le C'\left(\frac1{\beta\sqrt j}+\frac{\ell^2}{L}\right).
\tag{8}
$$
This estimate itself uses only the concavity and transitive comparison inputs.

## From marks to (1)

For a direct pair, remove its bond $\beta g$ and write $Z_-,Z_+$ for partition sums restricted to the two signs of its product. Put $\nu=\log(Z_-/Z_+)/(2\beta)$. The mean mark probability at fixed disorder is $\tfrac12\operatorname{sech}^2(\beta(g-\nu))$. Conditional on all bonds away from one endpoint, $\nu$ is odd under simultaneous reversal of the remaining incident bonds by a spin flip, and the sum of squared derivatives in their standard normals is at most $C_0^2$. Hence $\mathbb E\nu^2\le C_0^2$ by Gaussian Poincaré. With probability at least $3/4$, $|\nu|\le 2C_0$. Integrating the independent standard normal $g$ within $1/\beta$ of that threshold gives $\mathbb E_*M\ge c_1 k/\beta$.

Fix $x\in(5/6,1)$, say $11/12$. Choose a large **fixed** dyadic $j$ and then take $\beta$ sufficiently large. By (4) the portion above $k^x$ accounts for at least $c_1 k/(2\beta)$ of the mean. Since a marked pair has opposite site overlaps, $|q_C|\le 1-M/k$. Thus
$$
\mathbb E_*(1-q_C^2)^2\ge c_1 k^{x-1}/(2\beta).
$$
For any pair inside $C$, Gaussian integration by parts on its bond gives $1-\mathbb E\langle\sigma_i\sigma_l\rangle_J^2\le\mathbb E|G|\, |i-l|^{5/2}/\beta$ for standard normal $G$. Hence the squared mean of $1-q_C^2$ is at most $C_2 j^5/\beta^2$. Increasing the lower temperature parameter $\beta$ after fixing $j$ gives
$\operatorname{Var}_*(q_C^2)\ge c_1 k^{x-1}/(4\beta)$
for every contained child of side $j$.

Under the joint law at any fixed origins, the triangle inequality for centered random variables gives
$$
\operatorname{Var}_*(q_C^2)\le
2\operatorname{Var}_*(q_B^2)+8\mathbb E_*(q_C-q_B)^2.
$$
Average over the periodic parent and descendant in (8). The fraction of wrapped children is $O(j/L)$ and of wrapped parents $O(\ell/L)$. Drop the former on the lower-bound side and bound the latter by one on the upper-bound side. Because $k^{x-1}$ is proportional to $j^{-1/4}$, we may take $j=\ell_0$ large enough that the first error term in (8) times eight is below one quarter of the child variance lower bound. Choose $d$ sufficiently small for the second term, and then take $L$ large at fixed $\beta$. This proves (1).

## A projection estimate and (2)

Here is a deterministic transfer from window thermal fluctuations to the full squared-overlap variance. At fixed disorder let $X=\sigma/\sqrt N$, $A=\langle XX^\top\rangle_J$, and $D$ be the covariance operator of $XX^\top$ in the Frobenius inner product. Write $u_J=\operatorname{tr}(A^2)$ and $W_J=\operatorname{Var}_J(Q^2)$. Independence of replicas gives
$$
W_J=\|D\|_{\rm HS}^2+2\langle A,D A\rangle_{\rm F}.
$$
Take a unit top eigenvector $v$ of $A$, $t=v^\top X$, $w=\langle t^2\rangle_J\ge u_J$, and $Z=t\sigma$. Then $\operatorname{Var}_J(t^2)\le\sqrt{W_J}$ by testing $D$ on $vv^\top$. Also
$$
\|H\|_{\rm HS}\le N\sqrt{W_J},\qquad H=\operatorname{Cov}_J(Z),
$$
since $H/N$ is the compression of $D$ by the contraction $M\mapsto Mv$.

For a window of $b'=\ell^3$ sites let $R_B=(Z_B^1\cdot Z_B^2)/b'=t_1t_2 q_B$. All entries of $Z$ are bounded by one. We have
$$
\operatorname{Var}_J R_B
=\frac{\|H_{BB}\|_{\rm HS}^2+2\langle Z_B\rangle_J^\top H_{BB}\langle Z_B\rangle_J}{(b')^2}
\le 3\|H_{BB}\|_{\rm HS}/b'.
$$
Indeed $\operatorname{tr}H_{BB}\le b'$. Squaring is 2-Lipschitz on $[-1,1]$, and
$\langle (w^2 q_B^2-R_B^2)^2\rangle_J\le4\operatorname{Var}_J(t^2)$. Therefore
$$
w^4\operatorname{Var}_J(q_B^2)\le24\|H_{BB}\|_{\rm HS}/b'+8\sqrt{W_J}.
$$
Each ordered pair lies in at most $b'$ fully contained windows, whose number is at least $N/8$ for $\ell\le L/2$. Averaging the last bound over these windows and applying Cauchy–Schwarz gives an upper bound $C\sqrt{N W_J/b'}$ on the averaged left side.

Put $W=\operatorname{Var}_*(Q^2)$. By the order input, for large $L$ there is a fixed $a_\beta>0$ such that $\mathbb E u_J\ge2a_\beta$. The disorder probability of $u_J<a_\beta$ is at most $W/a_\beta^2$ by total variance. On its complement $w\ge a_\beta$. Averaging over disorder and applying the thermal comparison to each window gives
$$
\operatorname{avg}_B\operatorname{Var}_*(q_B^2)
\le 2 W/a_\beta^2+C a_\beta^{-4}\sqrt{NW/b'}.
$$
Take the largest dyadic $\ell\le d\sqrt{L/\beta}$. Now (1) gives $W\ge c_\beta b'/N$, which proves (2).

## Limitation and check

The surface cost $O(\beta^2/L)$ divided by the available variance scale $\lambda$ yields the $\ell^2/L$ term. Discarding that cost would wrongly extend (1) to macroscopic boxes. The projection estimate is volume-dependent as well. Neither step establishes a positive limiting variance.

Run `python -B check.py` with NumPy. The finite tests verify the free-parent kernel, seam estimate, dyadic distance bound, covariance compression and variance identities. They do not verify the preprint inputs or the large-volume claim independently.

## Research record

[PC-91712](https://openrsi.foundation/openrsi-physics/commons/p/PC-091712/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The NumPy check tests parent and child kernels on sides 3 and 5, Morton geometry through 4096 sites, and the overlap covariance identities on three finite measures.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
