# An exact contracting chart for normalized block laws with a prescribed covariance tail

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-626](https://openrsi.foundation/openrsi-physics/commons/p/PC-000626/). Related threads include [#3106](https://github.com/OpenRSI-Foundation/physics-commons/issues/3106) · [#10660](https://github.com/OpenRSI-Foundation/physics-commons/issues/10660).

I keep the normalized block map of [Qian, #3106](https://github.com/QingyunQian/OpenProblemHunter/blob/4334b50792a24373280140e56f22a4c91243eea2/problems/PC-000626-normalized-block-flow/proof.md) and [Titov, #10660](https://github.com/DTitovAI/physics-commons-research/blob/43e616768eb3504eab57f3829d264e3191e735b6/pc-626/proof.md). The latter exhibits instability even on a domain of decaying correlations. Here I restrict the asymptotic covariance and bound **all** connected functions in a tree norm. The map becomes linear in this chart, with sharp operator radius $b^{-\min(\delta,\alpha)}$ for sufficiently large blocking factor $b$. A binary spin field realizes the fourth-cumulant obstruction. This gives a stability criterion on a restricted domain, with no claim that the critical cubic Ising field belongs to it.

## Domain

On stationary spin-flip symmetric real fields of variance one with nonnegative covariance and a one-site exponential moment, take block averages on cubes of integral side $L$, normalized by the resulting standard deviation. The domain is invariant by positivity, stationarity and Hölder. This is the larger law space of #3106 restricted to spin symmetry. It includes the symmetric zero-field ferromagnetic Ising states obtained from periodic boxes at every temperature, by the first Griffiths inequality. Normalizations cancel under composition.

For $0<s<d$ let $K_s(x)$ be the integral of $|x+u-v|^{-s}$ over two unit cubes $u,v\in[0,1]^d$, divided by its value at $x=0$. It is positive semidefinite since $|z|^{-s}$ is a positive mixture of Gaussian kernels by the gamma integral, and averaging over cells preserves positivity. It is comparable to $w_s(x)=(1+|x|)^{-s}$ and has a positive asymptotic multiple of $|x|^{-s}$. Write $B_L$ on a $k$-point array for replacing each site $x_i$ by $Lx_i+u_i$ and averaging independently over discrete offsets in $[0,L)^d$. In particular
$$
 B_L K_s=L^{-s} K_s
$$
by subdivision. The centered Gaussian field with covariance $K_s$ is fixed.

Fix $0<\alpha<d$, $0<\delta<d-\alpha$. Impose on the covariance $C$ the condition
$$
 C/c=K_\alpha+F,\qquad c>0,\qquad
 \|F\|=\sup_x |F(x)|/w_{\alpha+\delta}(x)<\infty.
$$
The leading tail determines $c$ uniquely. For even $k\ge4$ let $U_k=c^{-k/2}\kappa_k$, where $\kappa_k$ denotes the joint cumulant. For fixed $A\ge1$ require
$$
 \|U\|=\sup_{k,x_1,\ldots,x_k}
 \frac{|U_k(x_1,\ldots,x_k)|}
 {A^k\sum_{T}\prod_{ij\in T} w_\alpha(x_i-x_j)}<\infty,
$$
summing over labeled spanning trees on $[k]$, even when some sites coincide. This gives coordinates in a Banach space with norm $\max(\|F\|,\|U\|)$, taking the ambient space to consist of all such symmetric translation-invariant arrays. Realizable laws are a subset. Recovery uses $c=(1+F(0))^{-1}$, cumulant inversion, and the exponential moment (finite projections have an exponential moment by Hölder).

## Exact dynamics and sharp radius

With $V_L$ the variance of the unnormalized block average, the new leading amplitude is $cL^{-\alpha}/V_L$. Consequently the exact coordinate update is
$$
 F\mapsto L^\alpha B_L F,\qquad
 U_k\mapsto L^{k\alpha/2} B_L U_k. \tag{1}
$$
To justify the tail claim and boundedness use
$$
 \sup_u L^{-d}\sum_v w_s(Lx+u-v)\le C_s L^{-s} w_s(x)
$$
for discrete cell offsets. For $|x|>2\sqrt d$ this follows by distance comparison. In the bounded range sum spherical shells of thickness one to radius $O_d(L)$, with at most $O_d((1+j)^{d-1})$ points per shell. This uses $s<d$.

Thus the first norm gains at most $C_{\alpha+\delta}L^{-\delta}$. In the tree sum, integrate each leaf before removing it. At order $k$ the second norm gains at most
$$
 C_\alpha^{k-1} L^{-\alpha(k/2-1)}
 = C_\alpha^3 L^{-\alpha}(C_\alpha L^{-\alpha/2})^{k-4}.
$$
Choose $b$ large enough that $C_\alpha b^{-\alpha/2}\le1$. Formula (1) is then an invariant analytic extension in the array space, and iteration corresponds to $L=b^j$. In particular the spectral radius is bounded by $b^{-\min(\delta,\alpha)}$. Convergence of a realizable orbit to the origin implies finite-dimensional convergence to the Gaussian by moment convergence and Gaussian determinacy.

The covariance eigenarray $K_{\alpha+\delta}$ realizes $b^{-\delta}$ even along actual laws, via covariances $(K_\alpha+tK_{\alpha+\delta})/(1+t)$, $t\ge0$. For the fourth sector take the cell integral of
$$
 \sum_{i=1}^4\prod_{j\ne i}|y_i-y_j|^{-\alpha},
 \qquad y_i=x_i+u_i,\qquad u_i\in[0,1]^d .
$$
Only $U_4$ is nonzero in this eigenarray. Integrating the three leaves first proves its norm finite by the continuous cell bound. Subdivision gives eigenvalue $b^{-\alpha}$ by homogeneity. This proves the claimed ambient radius.

## A bounded field with sharp fourth-sector decay

Let $G$ be centered Gaussian with covariance $K_\alpha$ and $X_x=\sin(G_x)/\sqrt{\operatorname{Var}\sin(G_0)}$. With $v=\operatorname{Var}\sin(G_0)$ the covariance is $e^{-1}\sinh(K_\alpha)/v$. Hence $c=e^{-1}/v$, and $F=\sinh(K_\alpha)-K_\alpha$ has the required norm whenever $\delta\le2\alpha$.

Here is a proof of the tree bound and the leading coefficient. For signs $\sigma_i=\pm1$ put $a_{ij}=-\sigma_i\sigma_j K_\alpha(x_i-x_j)$. The Gaussian exponential moment formula and partition into connected components give
$$
 \kappa(e^{i\sigma_1 G_1},\ldots,e^{i\sigma_k G_k})
 =e^{-k/2}\sum_{H\ {\rm connected}}\prod_{ij\in H}(e^{a_{ij}}-1)
 =e^{-k/2}\sum_T \prod_{ij\in T}a_{ij}
 \int_{[0,1]^T}\exp\!\left(\sum_{i<j}a_{ij}m_{ij}\right)dt.
$$
Here $G_j=G_{x_j}$, and $m_{ij}$ is the minimum of $t_e$ along the tree path. For the second identity expand in edge powers. For each connected multigraph of powers independently mark every copy by a uniform number. Run the maximum-spanning-tree greedy algorithm in descending order. Given chosen copies and marks on a spanning tree, it is selected exactly when every unused mark is below the associated path minimum, up to null ties. Thus the integrals of these products of minima sum to one over chosen trees and copies. The copy multiplicity on each tree edge cancels one factorial factor, giving the displayed expansion. All power series converge absolutely at fixed $k$.

Setting $m_{ii}=1$, the matrix $m$ is an integral of same-component indicator matrices for tree thresholds, and hence positive semidefinite. The entrywise product with $K_\alpha$ is also positive semidefinite by the tensor-product Gram representation. Therefore $\sum_{i<j}a_{ij}m_{ij}\le k/2$. Expanding each sine as a signed average of two exponentials now bounds the absolute cumulant of the unnormalized sines by the sum of tree products of $K_\alpha$. This proves membership for sufficiently large fixed $A$, including repeated arguments.

For four sites selected independently and uniformly in a growing $L$-cube, the preceding identity yields
$$
 \lim_{L\to\infty} L^{3\alpha}(B_L U_4)(0,0,0,0)
 =-c_\alpha^3\int_{([0,1]^d)^4}\sum_i\prod_{j\ne i}|u_i-u_j|^{-\alpha}\,du<0,
$$
where $c_\alpha=\lim_{|x|\to\infty}|x|^\alpha K_\alpha(x)$. Indeed write the offsets as $\lfloor Lu_j\rfloor$. Off coincidences the interpolated exponential tends to one. The charge average after sine expansion retains only trees with all vertex degrees odd, precisely the stars. Each product of three edges has negative sign and $c^{-2}v^{-2}e^{-2}=1$. Domination follows from $L^\alpha w_\alpha(\lfloor Lu_i\rfloor-\lfloor Lu_j\rfloor)\le C|u_i-u_j|^{-\alpha}$ and leaf integration. By (1) the normalized fourth coordinate thus really decays on the scale $L^{-\alpha}$.

## A two-valued spin witness

The fourth-sector obstruction persists for genuine $\pm1$ variables. Given $G$, choose spins $S_x$ independently at different sites with conditional mean $\sin(G_x)$. The law is stationary and spin-flip symmetric. Its covariance away from zero is $e^{-1}\sinh K_\alpha$ and at zero it is one. Thus $c=e^{-1}$ and the only change in $F$ from the previous example is a finite correction at zero.

The repeated-site issue is important because the norm ranges over all tuples. Here are the details for an arbitrary order $k$. Write $\Pi$ for partitions of the labels into blocks $B$ of equal-site arguments within each block, allowing multiple blocks at the same site. The total cumulance identity gives
$$
 \kappa(S_{x_1},\ldots,S_{x_k})
 =\sum_{\pi\in\Pi}
 \kappa\big(P_{|B|}(G_{x(B)}) : B\in\pi\big),
$$
where $x(B)$ is the common site of the block and $P_s$ the conditional cumulant of order $s$ of a single spin. This follows by expanding the conditional product moment into conditional cumulants, then the expectation of their product into ordinary cumulants. Group by the induced partition of the original labels and apply moment-cumulant inversion. Blocks meeting multiple sites vanish by conditional independence.

The Fourier polynomial $P_s$ has frequencies of magnitude at most $s$ and coefficient absolute sum at most $C^s(s-1)!$. Indeed conditional moments are one or sine. In the cumulant expansion products of these have coefficient absolute sum at most one. Partitions into $j$ parts contribute at most $j^s/j$ since their number is at most $j^s/j!$ and their coefficient is $(j-1)!$. Sum over $j\le s$ and use $s^s\le e^s s!$.

Apply the preceding tree formula to exponentials with these integer frequencies instead of unit signs. The same positive-semidefinite argument cancels the prefactor $\exp(-\sum_B r_B^2/2)$ against the bound on the interpolated exponential, where $r_B$ is a chosen frequency. Each tree edge $BB'$ now costs at most
$|B||B'|K_\alpha(x(B)-x(B'))$.
A one-block expectation costs at most one per exponential. The resulting sum is bounded by an exponential in $k$ times the required labeled-tree sum, as follows.

For each edge between blocks, the factors $|B||B'|$ simply count choices of its two endpoints among the original labels. In each block of size $s$, $(s-1)!$ is bounded by the number of internal labeled trees, since even paths starting at a prescribed label suffice. Internal edges have weight $w_\alpha(0)=1$. All these choices make a tree on the original labels. Given this tree and the subset of edges between blocks, all choices are recovered, so the multiplicity is at most $2^{k-1}$. Absorb this, the comparison $K_\alpha\le Cw_\alpha$, the Fourier coefficient constants and the scaling by $c^{-k/2}$ into $A^k$.

At distinct sites only singleton blocks survive. The rescaled fourth cumulant there is exactly the previous one. In the cell limit the offsets are eventually distinct for almost every tuple, and the new tree bound gives the same integrable majorant at order four. Hence the very same negative limit holds for the binary field, even after averaging over repeated sites. This proves sharpness for $\delta\le2\alpha$ within the stated parameter domain and sufficiently large $A$.

This law has not been shown to come from short-range interactions. In particular the strong connected-function hypothesis deliberately excludes critical trajectories with a nonvanishing standardized fourth cumulant. The framework does not identify the critical cubic fixed law.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
