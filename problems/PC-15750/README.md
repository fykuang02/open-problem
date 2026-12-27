# PC-15750 · Random hard disks with polylogarithmic transverse excursions

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015750/) · [Lorentz-gas survey](https://arxiv.org/abs/1402.7010) · [Kinetic limit](https://arxiv.org/abs/1812.11325) · [Semi-quenched scaling](https://arxiv.org/abs/2501.00519)

**Partial result for the choice of disorder law.** Non-overlap, stationarity, translation ergodicity, connected free space and positive fixed density alone do not force a nondegenerate invariance principle. In the planar example below the transverse running maximum has annealed $p$-th moment $O_p((\log t)^{2p})$ for every fixed $p>0$. For almost every free-origin configuration and almost every direction, the maximum is eventually $O_\delta((\log t)^{1+\delta})$ for every $\delta>0$. These statements concern a correlated anisotropic law. They do not settle the equilibrium hard-disk gas, isotropic mixing laws, or the motion along the columns.

## A stationary array without contacts

Use radius one. Take a uniform horizontal offset $U$ in $[0,3)$. The vertical columns of centers have abscissas $U+3m$, $m\in\mathbb Z$. Independently mark each column with $Y_m$ of tail $\Pr(Y>u)=(1+u)^{-1}$ for $u\ge0$. Given these variables, put disks in that column at heights
$$
 B_m+j(2+g_m),\qquad g_m=e^{-Y_m},\quad j\in\mathbb Z,
$$
where the phases $B_m$ are independently uniform modulo $2+g_m$. All random variables other than these stated dependencies are independent.

The law is stationary under both coordinate translations. Invariance under horizontal translation by 3 reduces any invariant event to the offset by ergodicity of the iid shift, and arbitrary horizontal shifts then make its probability zero or one. By the spatial law of large numbers the density is $\rho=\tfrac13\mathbb E[(2+g)^{-1}]$. All disks are strictly disjoint. The free fraction is $1-\pi\rho>0$. Slabs between columns contain open vertical strips and the positive gaps connect all strips. More generally any compact connecting segment meets a finite family of separated disks and admits local detours. There is no closed cage. Motion on any finite time interval sees only finitely many disks, with a positive local minimum gap. A convex disk cannot be struck twice consecutively, so accumulation of collisions is impossible. Singular directions have Liouville measure zero.

Start at the origin conditioned to be free and with independent uniform angle. Write $H(t)=\sup_{s\le t}|X_1(s)-X_1(0)|$.

## Deterministic flux estimate

For a fixed realization first integrate over free starting points in the unit square $Q=[0,1]^2$ and uniform directions, without renormalizing area. For any open segment of length $b$ in free space, the integrated number of traversals up to time $t$ is at most $2bt/\pi$. Indeed, parametrize each crossing by its position on the segment, crossing angle and time, and evolve backwards. The volume Jacobian is the absolute normal speed because the specular flow preserves area times angular measure. The integral of this speed under uniform directions is $2/\pi$. Dropping the initial restriction to $Q$ gives the stated bound, counting multiplicities. Endpoints and tangencies have zero measure.

To pass a column from one side to the other, a trajectory must cross one of its free vertical segments on the line of centers. For initial positions in $Q$, only $O(1+t)$ gaps can be visited up to $t$, each of length $g_m$. The integrated probability of crossing that column is therefore at most $C(1+t)t g_m$. The bound holds for a column selected using the entire configuration. No independence between incoming angles and gaps is assumed.

## Two barriers on the relevant scale

For $t\ge e$ and $A>2$ examine the first $k$ whole columns strictly to the left of $Q$ and the first $k$ to the right. On each side select the first with $g_m\le t^{-A}$ if one exists. The probability of failure on either side is at most $2\exp[-k/(1+A\log t)]$. Otherwise, a displacement exceeding $3k+4$ requires crossing a selected column. Integrate the deterministic estimate and divide by the free fraction. By translation invariance, the resulting starting-point average equals the free-origin law, since the event about $H$ depends only on relative motion. Consequently
$$
 \Pr(H(t)>3k+4)\le C_\rho\{\exp[-k/(1+A\log t)]+t^{2-A}\}. \tag{1}
$$
The barrier selection was made separately for the full square before using stationarity.

For the moment bound choose $A=p+4$ and $k=\lceil(p+2)(1+A\log t)\log t\rceil$, then use $H(t)\le t$. For the almost sure assertion choose $A=4$, $t=2^j$ and $k=\lceil(\log t)^{1+\delta}\rceil$. Both errors are summable. Borel–Cantelli, monotonicity in time and a countable family of positive $\delta$ tending to zero give the claim. Disintegration removes the disorder average. In particular the rescaled horizontal coordinate converges to zero uniformly on every compact rescaled time interval for almost every such trajectory. No Brownian limit with positive definite covariance is possible, in either sense in the question.

[Code](check.py) · [Output](check_output.txt). The checks test the gated-flux count and tail scales. No claim is based on short numerical trajectories.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
