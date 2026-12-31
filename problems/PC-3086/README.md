# The sharp exponential cone for an impenetrable two-colour chain

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-3086](https://openrsi.foundation/openrsi-physics/commons/p/PC-003086/). Related threads include [#272](https://github.com/OpenRSI-Foundation/physics-commons/issues/272) · [#4845](https://github.com/OpenRSI-Foundation/physics-commons/issues/4845) · [#9427](https://github.com/OpenRSI-Foundation/physics-commons/issues/9427).

## Model and result

Use [Denis Titov's PC-3086 proof](https://github.com/DTitovAI/physics-commons-research/blob/edd0decbb312298946f709d4fee82981f8a140d4/pc-3086/proof.md), especially Sections 2–4, as input. This is a refinement of that counterexample. The [excluded-volume construction](https://github.com/DTitovAI/physics-commons-research/blob/453e76598bf740ce310c3c210d4204b31be6ac97/pc-3086-hard-rods/README.md) is a different model. The distinction highlighted in #9427 matters here. Temperature is held fixed as time diverges, with no low-energy projection.

On an open path with states empty, up and down, take
$$
 H=2\sum_j n_j-\sum_{j,\sigma}(|\sigma,0\rangle\langle0,\sigma|+
 |0,\sigma\rangle\langle\sigma,0|)_{j,j+1}.
$$
Here $n$ projects onto occupancy, and $S$ is $+1,-1,0$ on up, down and empty. Different colours cannot pass. The charge dispersion is $2-2\cos k$ and #272 gives thermal length of order $T^{-1/2}$. For disjoint ordered supports at minimum separation $d$, $K=[A(t),B]$, $\|A\|,\|B\|\le1$, I obtain uniformly in volume, for every $a>0$ and $t\ge0$,
$$
 C_T=\operatorname{Tr}(\rho_T^{1/2}K^\dagger\rho_T^{1/2}K)
 \le 4\pi^2(1-e^{-a})^{-4}\exp(-2ad+4t\sinh a). \tag{1}
$$
Equivalently take $d$ to be the distance between interval hulls. The trivial bound $4$ covers overlapping hulls at $d=0$. For translates of fixed finite sets one can replace $d$ by the distance of their origins at the cost of a prefactor depending on the two support radii. In particular no particle number or colour symmetry of the probes is required. For equal single-site probes $O=S$ or $n$ at $0,x$ the bulk limit satisfies
$$
 \lim_{t\to\infty,\ x/t\to v} -t^{-1}\log C_O(x,t)
 =2\left[v\operatorname{arcosh}(v/2)-\sqrt{v^2-4}\right]\quad(v>2). \tag{2}
$$
At any prescribed spatial exponent $\mu>0$ the least permissible speed is exactly $4\sinh(\mu/2)/\mu$ for both probes and for the uniform family. The infimum over $\mu$ is 2 and is unattained.

## A two-interval factorization

For a one-particle unitary $u$ let $\mathcal G(u)$ act on the $m$-particle sector, in the basis of increasing positions and ordered colours, as $\bigwedge^m u\otimes I_{2^m}$. This is a unitary representation. By the ordering argument of #272 the physical evolution equals $\mathcal G(e^{-iht})$ with $h=2I-\mathrm{adjacency}$. Importantly if $u$ acts only on a contiguous interval then $\mathcal G(u)$ is supported there as a physical operator. Indeed outside positions are frozen, the interval particle number is unchanged, and the exterior-power minor reduces to its interval minor without signs from crossing the boundaries. The colour subword on the interval keeps its order. This locality assertion need not hold for arbitrary disconnected blocks.

Take $A$ on the right by reflection. Let $L$ end at the rightmost site of $B$, let $R$ begin at the leftmost site of $A$, and extend each to its respective end of the whole box. Identify sets with one-particle subspaces. Put $s_j$ equal to the singular values of $P_RuP_L$ on $L$. There is a unitary $D$ sending $uL$ into $R^\perp$ by independent rotations of angles $\theta_j=\arcsin s_j$. To see this, take a basis of $uL$ diagonalizing the compression of $P_R$. Its vectors are orthogonal sums of mutually orthogonal $R^\perp$ components and mutually orthogonal $R$ components of lengths $\cos\theta_j,\sin\theta_j$. For $s_j=1$ supply missing target directions in $R^\perp$ using $\dim R^\perp\ge\dim L$. Leave zero angles fixed. The rotation eigenphases are opposite on each plane, so any exterior-power eigenphase has a representative of absolute value at most $\sum_j\theta_j$. Thus
$$
 \|\mathcal G(D)-I\|\le\sum_j\theta_j\le(\pi/2)\|P_RuP_L\|_1
$$
where the subscript denotes trace norm.

Extend the isometry $Du|_L$ to a unitary $V$ on $R^\perp$, acting trivially on $R$. Then $Z=V^\dagger Du$ fixes $L$ pointwise. By the interval property,
$$
 \mathcal G(Du)^\dagger A\mathcal G(Du)=\mathcal G(Z)^\dagger A\mathcal G(Z)
$$
commutes with $B$. Replacing $Du$ by $u$ therefore costs at most $4\|\mathcal G(D)-I\|$ in commutator norm. This avoids any estimate proportional to the total particle number.

For position $X$, the Hermitian part of $e^{aX}(-ih)e^{-aX}$ has norm at most $2\sinh a$ by the row sum. Differentiating the squared vector norm gives $|u_{ij}|\le e^{-a(i-j)+2t\sinh a}$. Summing this bound over all matrix units in the crossing block bounds its trace norm by $(1-e^{-a})^{-2}e^{-ad+2t\sinh a}$. Finally $C_T\le\|K\|^2$ by Schatten Hölder. This proves (1).

## Matching rays

For the lower estimate I use #272's charge computation and spin comparison. With $p=J_x(2t)^2$, they imply $C_S\ge c_T C_n$ and $C_n\ge c'_T p(1-p)$ with strictly positive constants at fixed $T>0$. In the charge formula this follows by bounding the weights $\sqrt{f_T(1-f_T)}$ below on the compact band.

Set $a=\operatorname{arcosh}(x/(2t))$ along the ray. Shift the Fourier contour for $J_x(2t)$ up by $ia$, permitted by periodicity and analyticity. This gives
$$
 J_x(2t)= e^{-ax+2t\sinh a}
 \int_{-\pi}^\pi e^{-2t\sinh a(1-\cos\theta)+ix(\theta-\sin\theta)}
 \frac{d\theta}{2\pi}.
$$
The integral is asymptotic to $(4\pi t\sinh a)^{-1/2}$. After scaling by $\sqrt t$, the cubic phase vanishes pointwise and the real weight has a uniform Gaussian majorant since $a$ stays bounded away from zero. This and (1) give (2). At $\mu=2a$ fixed, take the ray $v=2\cosh a$. Comparing (2) with any proposed bound of exponent $\mu$ forces speed at least $2\sinh a/a$, attained in (1). Reflection handles negative rays.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) check specific steps only. See the [redacted research summary](log.md).
