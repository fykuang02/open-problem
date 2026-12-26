# PC-5492 · A spatial cascade with an overlapping Gaussian fixed point and a uniqueness class

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005492/) · [Mailybaev and Moriconi](https://arxiv.org/abs/2602.24221) · [Titov, earlier construction #8848](https://github.com/OpenRSI-Foundation/physics-commons/issues/8848)

**Result.** There is an explicit stochastic fixed point already visible at the first coarse tick. Its centered innovations have variance $4/9$, axial neighbor covariance $1/9$ and diagonal neighbor covariance $1/36$. Every centered unit-variance i.i.d. finest law, including a two-point law, selects it weakly. I also classify the fixed points of the innovation recursion among stationary finite-range dependent fields of finite second moment. The previous [circle model](https://github.com/DTitovAI/physics-commons-research/blob/c7f83a641f63cbd2a9dee339621ef6ce829ad1f0/pc-5492-spatial-kernel/proof.md) uses disjoint aggregation, a conditional smoothing argument and a Haar limit. Here parent stencils overlap and covariance comes from common descendants. There is no total variation convergence from finite-valued innovations.

## Local dynamics

At level $n$ the positions and times are $2^{-n}i,2^{-n}k$ for $i\in\mathbb Z^2$, $k\in\mathbb Z_{\ge0}$. Work in dimensionless field coordinates $U_{n,k}(i)$, with physical values $2^{-3n/2}U_{n,k}(i)$. Let
$$
 (Su)_i=\tfrac12 u_i+\tfrac18\sum_{|e|_1=1}u_{i+e},\qquad
 (Bv)_i=\sum_{h\in\{-1,0,1\}^2}H(h/2)v_{2i+h},\quad
 H(x)=(1-|x_1|)_+(1-|x_2|)_+ .
$$
From deterministic initial fields evolve
$$
 U_{n,k+1}=SU_{n,k}+J_{n,k},\qquad
 J_{n,k}=8^{-1/2}B(J_{n+1,2k}+J_{n+1,2k+1})\quad(n<N).
 \tag{1}
$$
Only $J_{N,k}(i)$ are supplied externally and are i.i.d. These kicks vanish in physical mean square like $2^{-3N}$. At a coarser level the two inputs are exactly the child residuals $U_{n+1,l+1}-SU_{n+1,l}$ available after its two substeps. Thus no hidden source or nonlocal operation is needed. At coincident end times update from fine to coarse. The lattice heat step acts on the actual state, including accumulated fluctuations. The cascade is one-way across levels.

## Closed recursion on kernels

Let $K_N$ denote one coarse step on arrays of fields, padding unused levels by zero. Delete level zero of the input and keep the integer labels. This doubles space and time, multiplying the physical fields by $2^{3/2}$, hence leaving the dimensionless coordinates unchanged. On the shifted input $a'$ run two successive calls to $K_N$, giving arrays $v,w$. Output $w$ at levels one and higher, and at level zero output
$$
 Sa_0+8^{-1/2}B(v_0-Sa'_0+w_0-Sv_0).
$$
This defines $K_{N+1}=\mathcal R K_N$ for any fixed finest law. For a single innovation field its law recursion is the simpler map
$$
 \mathcal T(\mu)=\operatorname{Law}\{8^{-1/2}B(X+Y)\},\qquad
 X,Y\text{ independent with law }\mu .
$$
The child calls in the full recursion use the intermediate state. Independent marginal samples at each output level would give the wrong joint kernel.

## Selection and spatial correlations

For $M=2^N$, iterating (1) gives exactly
$$
 J_{0,k}(i)=M^{-3/2}\sum_{l=kM}^{(k+1)M-1}
 \sum_{z\in\mathbb Z^2} H(z/M-i)J_{N,l}(z).
 \tag{2}
$$
Indeed the one-dimensional hat is reproduced by linear interpolation on any dyadic refinement, and the bilinear formula is its tensor product. For a fixed list of coarse sites every linear combination is a sum of independent variables with maximum coefficient $O(M^{-3/2})$ and bounded total squared coefficient. The Lindeberg condition follows from the integrable squared tail. The covariance limit is the Riemann integral
$$
 C(i-j)=\int H(x-i)H(x-j)\,dx = c(i_1-j_1)c(i_2-j_2),\qquad
 c(0)=2/3,\quad c(\pm1)=1/6,
$$
and $c$ vanishes otherwise. The values follow by integrating $(1-x)^2$ on both halves of a hat and $x(1-x)$ on the overlap. Even at finite $M$ the one-dimensional sums divided by $M$ are $2/3+1/(3M^2)$ and $(1-M^{-2})/6$. This calculation uses one field shared across the stencil, with independent forcing at distinct fine sites.

For a joint version take scalar space-time Gaussian white noise $W$ of Lebesgue control measure, and define
$$
 J^*_{n,k}(i)=2^{3n/2}
 \int_{[2^{-n}k,2^{-n}(k+1))\times\mathbb R^2}
 H(2^n x-i)\,W(dt,dx).
$$
This is a representation of the limit. White noise is never supplied at intermediate levels in a finite run. Hat refinement gives (1) simultaneously at every level. White noise scaling and independence on successive half intervals give $\mathcal R K_*=K_*$ for the transition obtained from these innovations. To prove joint convergence, fix the finest **observed** level $r$. Its finitely many required ticks have independent innovations. Formula (2) applied at depth $N-r$ gives their joint Gaussian limit. Every coarser quantity observed in a finite time window is a continuous function of finitely many of these coordinates and the deterministic data, by (1). This proves convergence of all such distributions, including correlations across levels and times. Countable product weak convergence follows by tightness of each coordinate and a union bound with summable compact-set errors. From zero input the field itself at the first tick has covariance $C$.

## A uniqueness statement beyond independent sites

Let $\mu$ be a translation-invariant field law of finite second moment. Assume sets at lattice distance greater than some finite $R$ are independent, and the tick copies in $\mathcal T$ remain independent. Every fixed point is centered because a finite mean is multiplied by $\sqrt8$. For any centered input in this class set
$$
 v=\sum_z\operatorname{Cov}(X_0,X_z)\ge0.
$$
Nonnegativity follows from large square variances divided by area. In (2), grouping covariances by the finitely many relative shifts gives limiting covariance $v C$ since a fixed shift divided by $M$ vanishes.

For completeness truncate the site variables at height $A$ and recenter. The discarded part of any fixed linear combination in (2) has variance at most a constant times $\mathbb E[X_0^2\mathbf1_{|X_0|>A}]$, uniformly in $M$. This follows by Cauchy–Schwarz, finite dependence and the bounded sum of squared weights. For fixed $A$ color the lattice by both coordinates modulo an integer larger than $R$. Variables of a single color are jointly independent by finite dependence. In each time slice the squared weights sum to $O(M^{-1})$. For a fixed color, expansion of the fourth moment of the centered weighted sum leaves only quadruples or two pairs and hence gives $O_A(M^{-2})$. The number of colors is fixed, so the $L^4$ triangle inequality yields the same fourth moment order for a full slice. The $M$ independent slices therefore have fourth moments summing to $O_A(M^{-1})$. Lyapunov’s condition holds for positive limiting variance, and the zero case follows in mean square. Letting $A$ increase proves convergence to the centered Gaussian with covariance $vC$. Such Gaussians are fixed by the white-noise construction, including $v=0$, and have finite dependence. Thus these exhaust the fixed points in the stated class, with exactly one per integrated covariance since $\sum C=1$. This classification is for the innovation map. I make no assertion of uniqueness among arbitrary interacting space-time kernels.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
