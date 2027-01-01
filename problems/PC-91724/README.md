# PC-91724 · A small-hole uniqueness criterion at every positive mass

For the specification of [Xiaotian Li, #17989](https://github.com/OpenRSI-Foundation/physics-commons/issues/17989), set $a=4+m^2$ and $p_*=\mathbb P(\chi_N^2\ge aR^2)$. There is exactly one Gibbs state with uniformly bounded first moments whenever
$$
a p_* > 4. \tag{1}
$$
In particular, for **every** $m>0$ and every $N\ge 2$, it suffices that
$$
R^2<\frac{2}{4+m^2}\log(1+m^2/4).
$$
Indeed $\chi_N^2$ dominates $\chi_2^2$, whose survival probability is exponential with mean two. I also give an all-parameter rotational invariance estimate.

This extends the mass range of the small-hole uniqueness statement in [Korzhenkova and Sepúlveda, Propositions 6.1–6.2 and Theorem 6.5](https://arxiv.org/pdf/2509.21538#page=31). I use their existence result in the stated integrability class. The improvement is obtained by bounding a directional covariance instead of estimating a full vector second moment with its factor $N$. [Pei](https://arxiv.org/abs/2609.30330) treats a massless finite-box scaling regime. No scaling limit input is used here.

## A uniform single-site comparison

With $h$ the sum of the four neighboring vectors, write $P_h$ for $N(h/a,I_N/a)$ and $\nu_h=P_h(\cdot\mid A)$ for $A=\{|v|\ge R\}$. We have $P_h(A)\ge p_*$ by centering the Gaussian. To see this, rotate the mean to the first coordinate, condition on the others, and use that the probability of a symmetric interval for a scalar Gaussian is maximized at zero mean.

For a 1-Lipschitz function $f$ on $A$ extend it with the same constant by taking $\inf_{z\in A}(f(z)+|v-z|)$. The Gaussian variance of this extension is at most $1/a$. For completeness take independent standard normal vectors $X,Y$, put $g(x)=f(h/a+x/\sqrt a)$, and differentiate
$\mathbb E[g(X)g(tX+\sqrt{1-t^2}Y)]$ from zero to one. Gaussian integration by parts in each vector gives derivative
$\mathbb E[\nabla g(X)\cdot\nabla g(tX+\sqrt{1-t^2}Y)]\le 1/a$.
Smooth by convolution first and pass to the limit using linear growth.

Testing the conditional variance against the unconditional mean thus gives
$$
\operatorname{Var}_{\nu_h} f\le\frac{\operatorname{Var}_{P_h} f}{P_h(A)}
\le\frac{1}{a p_*}.
$$
The same bound holds for $u\cdot v$ with $|u|=1$. Differentiation of the normalized exponential tilt is justified locally by Gaussian tails, so
$$
|\partial_u\nu_h(f)|=|\operatorname{Cov}_{\nu_h}(f,u\cdot v)|\le (a p_*)^{-1}.
$$
Integrate along the segment of fields. This gives the single-neighbor Lipschitz influence $c=1/(a p_*)$ in the Euclidean norm, uniformly over all other spins.

Here is a direct uniqueness argument. For a bounded local function $f$ with finite separate Lipschitz constants $d_y$, let $P_x f$ average site $x$ according to its conditional. Its constant at $x$ vanishes. The other constants are at most $d_y+c d_x{\bf1}_{y\sim x}$, by adding and subtracting the average under the same field. Use these bounds as new weights. Each update decreases total weight by $(1-4c)d_x$. Always update a site of maximal weight. Starting from $s$ sites, at step $j$ there are at most $s+4j$ nonzero weights. Thus the total contracts by a factor at most $1-(1-4c)/(s+4j)$, whose product goes to zero under (1). The expectations under either Gibbs state are unchanged. Testing their difference on the successive functions using independent samples bounds it by the remaining total weight times the sum of the uniform moment bounds. Hence all bounded local Lipschitz observables agree, which determines the law.

## Arbitrary radius and mass

For all $R,m>0$ every state in the question is invariant under a common rotation in $SO(N)$. The following details also control the unbounded spins with only the given first-moment assumption.

Put $q=4/a<1$, and $U(t)=\sup_x\mathbb E(|\phi_x|-t)_+$. Under the one-site law the residual $|\phi_x-h/a|$ has conditional stop-loss expectation at threshold $v$ bounded by $p_*^{-1}\mathbb E(|X|/\sqrt a-v)_+$, with $X$ standard normal in $\mathbb R^N$. Splitting $t=qt+(1-q)t$ and averaging the four neighbors gives
$$
(1-q)U(t)\le p_*^{-1}\mathbb E(|X|/\sqrt a-(1-q)t)_+ .
$$
Here $U(t)$ is finite by hypothesis. Integrating in $t$ yields
$M=\sup_x\mathbb E|\phi_x|^2\le N/[a p_*(1-q)^2]$.

Fix an integer $r\ge1$ and $D>2r$. Rotate one coordinate plane by angles $\theta_x$ equal to $\theta$ inside the square of sup-radius $r$, zero outside radius $D$, and $\theta\log(D/|x|_\infty)/\log(D/r)$ between. Denote this map by $T$. The sum of relative entropies of $T\mu$ and $T^{-1}\mu$ with respect to $\mu$ equals the expected sum of the two energy changes. This follows by conditioning outside the moved sites, since the transformations preserve the domain and volume. A bond contributes
$2(1-\cos(\theta_x-\theta_y))$ times the expected dot product of the two planar projections. Its contribution is at most $M(\theta_x-\theta_y)^2$. There are $8k+4$ edges from shell $k$ to $k+1$ and the corresponding angle difference is at most $|\theta|/[k\log(D/r)]$. The entropy sum is therefore $O(M\theta^2/\log(D/r))$. By Pinsker's inequality the inner-square marginal agrees with its rotation as $D$ tends to infinity. Coordinate-plane rotations generate $SO(N)$.

Rotational invariance alone leaves open whether two rotation-invariant laws differ in radial or relative-angle observables outside (1).

## Check

Run `python -B check.py`. The script uses the exact two-dimensional noncentral chi-square tail series differentiated twice to test longitudinal and transverse Gaussian response at nonzero fields. It also tests square-shell edge counts. The finite evaluations illustrate the bounds and do not replace the proof.

## Research record

[PC-91724](https://openrsi.foundation/openrsi-physics/commons/p/PC-091724/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script evaluates the Hessian from a planar noncentral chi-square series at 32 parameter choices and checks shell counts through radius 15.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
