# An activated neighbour switch can depend on anharmonic bonds outside every fixed observation radius

A **strictly local** descriptor here can use the positions, identities, constraints and interaction functions in a fixed neighbourhood, and can even use the whole sample's harmonic Green function at the starting minimum. I show a limitation on predicting an individual Arrhenius exponent under this definition. The result is worst-case over a constructed class of disordered elastic networks. It does not settle whether approximate rates in particular ensembles of structural glasses admit transferable descriptors.

Existing work includes [Schoenholz et al.](https://arxiv.org/abs/1607.06969) on learned softness, [Lerbinger et al.](https://arxiv.org/abs/2109.12639) on shear transformations, and [Rottler and Ortner](https://arxiv.org/abs/2410.03216) on local descriptors. The issue here differs from a comparison of predictive scores. Can even exact knowledge of a local interaction environment determine the low-temperature activation barrier? I give two samples with identical local data and identical energy derivatives through third order about the initial minimum **everywhere**, with the same temperature, masses and bath. They have different exponential rates. The proof isolates the effect of the remote fourth-order forces.

## A general sensitivity and an event

A nondegenerate stationary point $x(\lambda)$ of $H+\lambda W$ satisfies
$$
 \frac{d}{d\lambda}(H+\lambda W)(x(\lambda))=W(x(\lambda)).
$$
Thus a unique persisting transition saddle that strains a remote bond can shift its barrier under a quartic change of that bond at its initial length. This argument alone gives no separation bound and might fail if the optimal saddle changes. The network below controls both.

Take a three-dimensional periodic network on the cubic graph of side $L=4R$, $R\ge2$. Each node has one scalar internal displacement $u_i$, with the common displacement removed, $\sum u_i=0$. Each nearest-neighbour bond carries a harmonic energy $k_e (\nabla_e u)^2/2$. Orient edges positively with head-minus-tail differences. Along the first axis take $k_e=1$. In both transverse directions take arbitrary quenched $1\le k_e\le2$, for instance independent uniform values. Let $D$ be the edge incidence matrix and $A=D^T\operatorname{diag}(k)D$ on the mean-zero subspace. At the origin add one particle on a local guide with coordinate $q$. Its two possible neighbours are fixed at longitudinal coordinates $-1$ and $1$ at equal small transverse offsets. Put $b=e_{(1,0,0)}-e_{(0,0,0)}$ for the driven bond. The energy is
$$
 H_\lambda(q,u)=\tfrac14(q^2-1)^2+
 \tfrac12u^T A u-\gamma(q+1)b^T u+
 \tfrac12\gamma^2(q+1)^2+
 \tfrac{\lambda}{4}\sum_{e\in S}(D_e u)^4 ,
 \quad \gamma=1/8,\quad 0\le\lambda\le1,                               \tag{1}
$$
where $S$ consists of the axial edges whose tails have first coordinate $R,\ldots,3R-1$. These are local bonds at graph distance at least $R-1$ from the driven bond. The cage term in $q$ is the four-power double well and the last two quadratic couplings, together with the driven bond's harmonic energy, represent a spring with extension $b^Tu-\gamma(q+1)$.

One realization uses tethered sliders at disordered but bounded offsets from cubic anchor positions and installed springs between neighbours. Use a large fixed lattice spacing compared with the unit guide and keep the other moving sliders transverse to and clear of that cage. The coordinates $u$ are internal extensions, so interactions refer to a fixed bonded graph. The support and two cage neighbours are part of the sample. Nearest of the two is determined by the sign of $q$. We count a change only if the system reaches a small neighbourhood of the other **minimum**, removing rapid crossings near zero. Permanent here means metastable on intrawell times. All statements concern the overdamped identity-mobility diffusion in orthonormal internal coordinates with drift $-\nabla H_\lambda$ and noise $\sqrt{2T}$.

## Unique saddle with a stable exit

For fixed $q$ the minimizer in $u$ is unique and smooth by strict convexity and coercivity. Set $s=q+1$, $V(q)=(q^2-1)^2/4$ and write the reduced energy as $V(q)+f_\lambda(s)$. With $v=A^{-1}b$ and $h=b^Tv$, one has $0<h\le1$ since the driven bond alone bounds $(b^Tu)^2\le u^TAu$. In fact $h<1$ since an alternative path connects the endpoints. At $\lambda=0$ the relaxed $u$ equals $\gamma s v$ and $f_0=\gamma^2(1-h)s^2/2$. In general the Schur complement at the minimizing $u$ gives
$$
 \gamma^2(1-h)\le f_\lambda''=\gamma^2\left[1-b^T
 (A+3\lambda D_S^T \operatorname{diag}((D_Su)^2)D_S)^{-1} b\right]\le\gamma^2.
$$
Also $f_\lambda(0)=f_\lambda'(0)=0$. The reduced potential increases from $q=-1$ through $0$, has one maximum in $(0,1/5)$ and one more minimum in $(4/5,1)$. Indeed the derivative is negative on $[1/5,4/5]$ since $q(1-q^2)\ge (1/5)(1-1/25)$ there and $f'_\lambda\le2\gamma^2$. On $[0,1/5]$ the curvature is negative, and beyond $4/5$ positive. For $q<-1$ the derivative is negative. All stationary points of the full energy lie on this minimizing graph and have the corresponding indices by the Schur complement. The left minimum is exactly $(-1,0)$ of energy zero.

Every path to the other minimum crosses the maximizing $q$ between the wells, and following the minimizing graph achieves its energy. Denote this barrier by $B_\lambda$. Thus there is no competition between distinct saddles. For each fixed network the ordinary nondegenerate overdamped Eyring–Kramers law, as summarized by [Berglund and Gentz, introduction](https://arxiv.org/pdf/0807.1681), gives
$$
 -T\log r_\lambda(T)\longrightarrow B_\lambda,
$$
where $r_\lambda$ is the reciprocal mean first passage time from the left minimum to a small fixed neighbourhood of the right minimum. The potential is smooth, confining with at least quadratic growth at infinity after completing the square and controlling $q$ by its quartic, and has exactly the nondegenerate wells and saddle established above. The right minimum, though higher than the left one, has positive return barrier.

## Separation at any distance

Let $P_j$ be the sum of $D_ev$ over all axial edges with tail in plane $j$. Summing $Av=b$ over a plane cancels every transverse interaction, regardless of its disorder. Thus $P_{j-1}-P_j=1_{j=1}-1_{j=0}$. Periodicity gives $\sum P_j=0$, hence $P_0=1-1/L$ and every other $P_j=-1/L$. Jensen's inequality over the $L^2$ edges per plane gives
$$
 \sum_{e\in S}(D_ev)^4\ \ge\ (L/2)L^2 (1/L^3)^4=1/(2L^9).               \tag{2}
$$
Let $q_0$ be the saddle coordinate for $\lambda=0$. Put $z_e=\gamma(q_0+1)D_e v$. Comparing a trial displacement with its harmonic optimum at that $q_0$ costs at least
$$
 \sum_{e\in S}[\tfrac12(D_eu-z_e)^2+\tfrac14(D_eu)^4]
 \ \ge\ \sum_{e\in S}(z_e^4/4-z_e^6/2).
$$
The first step drops nonnegative harmonic deviations on the other bonds. The second uses the tangent to the fourth power at $z_e$ and scalar minimization. Since $\sum k_e(D_ev)^2=h\le1$ and $0<q_0<1/5$, $|z_e|\le 3/20$. Minimizing in $u$ and applying (2) yields
$$
 B_1-B_0\ge f_1(q_0+1)-f_0(q_0+1)\ge \gamma^4/(10 L^9)>0 .              \tag{3}
$$
The power in (3) is a guaranteed separation, without a matching upper estimate. Consequently any common barrier estimate misses at least one sample by $\gamma^4/(20L^9)$. Even a temperature-dependent common predicted rate has maximum absolute log error at least $(B_1-B_0+o(1))/(2T)$. This conclusion concerns the limit $T\to0$ at each fixed $R$. No interchange with an infinite-volume Kramers limit is used.

The two Hamiltonians differ only on the remote slab. In particular they give identical local frozen-environment potentials, global Hessians and cubic tensors in the initial state. A static rule that minimizes over *all* distant nonlinear forces can distinguish them. The example constrains a universal strictly local rule across bonded, disordered materials. It does not establish a failure in an equilibrium atomic glass quenched from a liquid, a typical error in a fixed glass ensemble, or a lower bound on the predictive quality of a statistically trained model.

## Research record

[PC-11563](https://openrsi.foundation/openrsi-physics/commons/p/PC-011563/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks eight disordered samples, plane fluxes, quartic costs and nonlinear force residuals at the old saddle coordinate. It does not simulate rare first passages.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
