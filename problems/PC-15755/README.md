# An absolutely convergent corridor formula for the free-flight prefactor

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-15755](https://openrsi.foundation/openrsi-physics/commons/p/PC-015755/) · Research extension · Pending independent review

## Result

Use a flat torus $X=\mathbb R^d/\Lambda$ and finitely many periodic compact strictly convex solid scatterers with $C^2$ boundaries and disjoint interiors. Let $Q$ be the complement of their interiors. Use normalized position on $Q$ and a uniform unit velocity. Let $m$ be the largest dimension of an affine lattice plane avoiding all interiors, and $p=d-m\ge2$. Suppose all maximal planes are incipient as on the card. Assume
$$
m\ge2,\qquad m-1<4p .
$$
Then $t^{p+1}F(t)$ has a positive finite limit. We identify it by a sum over **all** rational $(m-1)$-dimensional linear subspaces. No positive lower bound on the principal curvatures is required.

[Qingyun Qian, #7750](https://github.com/OpenRSI-Foundation/physics-commons/issues/7750) obtained sharp orders and the shell bound used below. The new step is a tightness estimate that makes it possible to take the limit in a countable corridor sum. For the original question see [Dettmann](https://arxiv.org/abs/1402.7010) and for non-incipient leading contributions and principal horizons see [Nándori, Szász and Varjú](https://arxiv.org/abs/1210.2231).

Set $r=m-1$, $k=p+1$, and let $s_j$ be the surface area of the unit $j$-sphere, including $s_0=2$. For a rational $r$-space $U$, write $\pi_U$ for orthogonal projection to $U^\perp$, also inducing projection to $Y_U=U^\perp/\pi_U\Lambda$. Put
$$
B_U=\{y\in Y_U:\pi_U^{-1}(y)\subset Q\}.
$$
The inverse image here is in $X$. Define $H_U(y,w)=1$ if $y+\theta w\in B_U$ for all $0\le\theta\le1$, and zero otherwise. Use Euclidean volume throughout, with $dy$ the induced volume on $Y_U$ and $dw$ on the vector space $U^\perp$, so distinct windings count separately. Our formula is
$$
\lim_{t\to\infty}t^k F(t)=
\frac{s_{r-1}}{s_{d-1}}\frac{|X|}{|Q|}
\sum_U\frac1{|Y_U|}
\int_{Y_U}\int_{U^\perp} H_U(y,w)\,dw\,dy .\tag{1}
$$
Each integrand accounts for whole transverse segments, even when the base is nonconvex. Closed bases may be used. Tangencies of an individual finite flight have zero initial measure.

## A single angular tube

Restrict first to $|\pi_U v|\le R/t$ for a fixed finite $R$. Write
$v=\sqrt{1-|w|^2/t^2}\,u+w/t$, $u\in S(U)$. Sphere probability in these coordinates, multiplied by $t^k$, is
$$
\frac{(1-|w|^2/t^2)^{(r-2)/2}}{s_{d-1}}\,dS(u)\,dw.
$$
This follows by the spherical area element, also for the two signs in dimension one. For almost every $u$ the flow along $u$ is dense on the tangent torus $U/(\Lambda\cap U)$ since no nonzero dual character annihilates $u$. For any nonempty open patch the time to hit it is bounded uniformly in the initial position. Indeed the inverse translates of the patch by nonnegative times cover the torus and admit a finite subcover.

For such $u$, the survival indicator with interiors forbidden tends pointwise to $H_U(\pi_U x,w)$. When $H_U=1$ the flight stays in $Q$ for every $t$. Otherwise some interior intersects a fiber over the transverse segment. In a local trivialization take a fixed nonempty open tangential patch inside the obstacle for a nonzero interval of rescaled times. This works even if the original witness was an endpoint. Over that interval the tangential trajectory moves along $u$ for an unbounded distance, so it enters the patch. Coordinates can be chosen by orthogonal lifting on the interval and only a constant tangential translation is involved.

Dominated convergence on the bounded $w$ ball and the disintegration of flat volume yield exactly the summand of (1) restricted to $|w|\le R$, including the global prefactor. Distinct fixed tubes have intersection mass $o(t^{-k})$. Indeed after scaling the first tube, simultaneous membership demands $u\in U\cap U'$ in the limit, a sphere-null condition. Hence the right side of (1), defined by finite partial sums and bounded cutoffs, is a lower bound for the liminf.

## Uniform tightness at the incipient planes

Here we detail the input from [Qian, §§1–3](https://github.com/QingyunQian/OpenProblemHunter/blob/3ee99c5e38913c68f625f37dcd7ae9804935046c/problems/PC-015755-result/proof.md). All surviving directions satisfy $|v_{W^\perp}|\le C/t$ for some $W$ in a fixed finite list of rational $m$-spaces. This uses descent by missed tangential balls on all larger-dimensional fibers and a finite cover. In each such $W$, away from the finitely many free transverse bases, another missed ball of fixed radius on a fixed positive fraction of the flight forces
$$
0\ne l\in(\Lambda\cap W)^*,\qquad |l|\le C,\qquad |l\cdot v|\le C/t.
$$
The dual vector is regarded as lying in $W$. Near a free base use initial and rescaled-time $\eta$ transverse coordinates, for fixed small $\eta>0$. In local lifts let $h/2<\max(|y_0|,|y_\eta|)\le h$ be a dyadic shell. By the inward normal covering and upper quadratic contact estimate in Qian §2, on a fixed fraction of this time there is a missed $W$-ball of radius $c\sqrt h$. Qian's Fourier obstruction (1) therefore gives the same dual condition with $|l|\le C h^{-1/2}$. The constants are independent of $h$. A zero shell is null.

For $0<\epsilon\ll1$ retain only shells $h\ge\epsilon$ and all away regions. Every retained flight belongs to a tube of the preceding section for
$$
U=W\cap l^\perp,\qquad 0<|l|\le C'\epsilon^{-1/2},
\qquad R=C'' .
$$
Indeed $|\pi_U v|^2=|v_{W^\perp}|^2+|l\cdot v|^2/|l|^2$, and the finitely many tangent dual lattices have a common positive lower length bound. There are only $O(\epsilon^{-m/2})$ such subspaces. For the discarded shells the product of the transverse endpoint Jacobian and the angular union bound from Qian (2) gives at most
$$
C t^{-p}\sum_{h<\epsilon} h^{2p}\min(1,t^{-1}h^{-(m-1)/2})
\le C' t^{-k}\epsilon^{2p-(m-1)/2} .
$$
The exponent on the right is strictly positive. Thus the limsup differs from the finite tube sum by at most $C'\epsilon^{2p-(m-1)/2}$. In particular it is finite by taking any one fixed cutoff. Comparing with the lower bound and letting $\epsilon\downarrow0$ proves (1), absolute convergence, and the same truncation bound on the coefficient. Positivity follows also by choosing a maximal free translate and cutting its tangent space by one nonzero tangent character. Choose a level avoiding the finitely many contact points. The resulting compact $(m-1)$-torus has positive clearance and its term in (1) is positive.

More generally, if the upper contact graph bound is of order $a>1$ as in Qian §2, the identical reasoning replaces $1/2$ by $1/a$ in the cutoff and $(m-1)/2$ by $(m-1)/a$ in the error. It gives (1) whenever $m-1<2ap$. This leaves open the prefactor at the logarithmic transition and above it.

The finite test uses a ball in a three-dimensional transverse chart, with segments constrained to that ball. Its exact coefficient before normalization is the squared ball volume. The test integrates the overlap polynomial, checks the spherical factor and bounds the finite-time angular error. It does not simulate the full obstacle array.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, checks and writing. Earlier grades do not apply to these results.
