# PC-15750 · Random hard disks with polylogarithmic transverse excursions

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015750/) · [Lorentz-gas survey](https://arxiv.org/abs/1402.7010) · [Kinetic limit](https://arxiv.org/abs/1812.11325) · [Semi-quenched scaling](https://arxiv.org/abs/2501.00519)

**Prior obstruction.** Failure of a universal diffusive Brownian limit under non-overlap, stationarity and ergodicity is already known. Place radius-one disks on a square lattice with spacing greater than two and translate by a uniform point in a fundamental cell. The full translation group acts transitively on this uniform torus of offsets, giving stationarity and ergodicity. The free space is connected and horizontal and vertical corridors give infinite horizon. Conditioning the origin to be free and choosing a uniform velocity angle gives the equilibrium phase law modulo the lattice. The periodic infinite-horizon limit has scale $\sqrt{t\log t}$, with a nondegenerate Gaussian limit in this geometry. See [Szász and Varjú, J. Stat. Phys. 129, 59–80 (2007)](https://doi.org/10.1007/s10955-007-9367-0) and the flow invariance principle of [Dolgopyat and Chernov, Russ. Math. Surv. 64, 651–699 (2009), Theorem 5](https://doi.org/10.1070/RM2009v064n04ABEH004630). Consequently the displacement divided by $\sqrt t$ is not even tight.

**Contribution.** The correlated, anisotropic example below suppresses motion across the columns. The transverse running maximum has annealed $p$-th moment $O_p((\log t)^p)$ for every fixed $p>0$. For almost every free-origin configuration and almost every direction it is eventually $O_\delta((\log t)^{1+\delta})$ for every $\delta>0$. Thus the diffusively rescaled transverse path converges to the zero path. Motion along the columns, the equilibrium hard-disk gas and isotropic mixing laws remain open here.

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

For the moment bound fix $p>0$ and choose $A=p+4$. For $8\le u\le t$ take $k=\lfloor(u-4)/3\rfloor$ in (1). Absorbing rounding into a constant gives a tail bounded by $C_\rho(e^{-u/[3(1+A\log t)]}+t^{2-A})$. Since $H(t)\le t$, integration yields
$$
 \mathbb E H(t)^p=\int_0^t p u^{p-1}\Pr(H(t)>u)\,du
 \le C_{\rho,p}\big(1+(1+A\log t)^p+t^{p+2-A}\big)
 =O_{\rho,p}((\log t)^p).
$$

For the almost sure assertion choose $A=4$, $t=2^j$ and $k=\lceil(\log t)^{1+\delta}\rceil$. Both errors are summable. Borel–Cantelli, monotonicity in time and a countable family of positive $\delta$ tending to zero give the claim. Disintegration removes the disorder average. For each fixed $S>0$ this gives
$$
 \sup_{0\le s\le S}\frac{|X_1(ts)-X_1(0)|}{\sqrt t}
 =\frac{H(tS)}{\sqrt t}\longrightarrow 0 .
$$
The convergence holds almost surely under the joint law and for almost every angle in almost every free-origin environment. This identifies a degenerate transverse limit, without establishing a two-coordinate limiting process.

[Code](check.py) · [Output](check_output.txt). The script uses midpoint quadrature for the mean normal speed $2/\pi$. At four values of $t$ with $A=4$ it checks $(1-p)^k\le e^{-kp}$ and $2t(t+3)t^{-A}/\pi<2t^{2-A}$. It does not simulate a billiard trajectory, count gate crossings or test the long-time limit. The flux bound and the transverse limit rely on the proof above.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
