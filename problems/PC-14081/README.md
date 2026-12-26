# PC-14081 · An exterior-pole exclusion and fixed-slope asymptotics for three replicas

For the [pinned problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014081/), I obtain a **partial result**. For integer $q\ge4096$, for every admissible sequence tending to a **fixed** $v_B<v<1$,
$$
 \widetilde E_3(v)=\widetilde E_2(v).
$$
There is also a $\delta(q)>0$ such that $\widetilde E_3(v)<\widetilde E_2(v)$ for $v_B-\delta(q)<v<v_B$. In both cases the coefficients are eventually positive. The large threshold simplifies estimates. I do not settle the coalescing saddle at $v_B$, the rest of the bound regime, small $q$, $n>3$ or the quenched problem.

I use [Zhou and Nahum, App. G](https://arxiv.org/abs/1804.09737) and credit [#7428](https://github.com/OpenRSI-Foundation/physics-commons/issues/7428), especially [§§1–2 of its solution](https://github.com/Schuture/physics-commons-solutions/blob/9e12ac91955b724750b01273f1e62b22d74632dd/swarm/PC-014081/solution.md), for the exact tilt, string reduction, core weights and critical identity. The added steps are a sharper first-column estimate, a phase-sensitive return bound for **complex** tilt and complex spectral parameter, and extraction of the pinned coefficients.

## Reduction and absolute convergence

Write $C=(123)$ and $K=q/(q^2+1)$. On each bond $(b,c)$ tilt the exact weight of output $p$ by $z^{|b|+|c|-2|p|}$. Equal inputs copy deterministically, distance-one inputs give either endpoint with untilted weight $K$. For distance two, the two endpoints, three common neighbours and the remaining permutation have weights respectively
$$
 (w_0,w_1,w_2)=
 \frac{(q^4-2q^2-2,\ q^2(q^2-1),\ -2(q^2-1))}
 {(q^2+1)(q^4-4)} .
$$
These follow by multiplication by the Gram matrix. At $z=q$ every signed local column sums to one.

Trim leading identities and trailing $C$ at each layer. The empty word is the pinned state. For an excursion of $j$ layers from empty ending at a run of $r$ identical transpositions ($r=0$ means empty), let $m$ count all trimmed copies of $C$. Each step produces one more letter before trimming. Thus $m+r\le j$, and the tilt telescopes to $z^{2j-2r-4m}$. For $r=0$ the displacement in the positive-tilt convention is $j-2m$ (reflection together with $p\mapsto Cp^{-1}$ interchanges the displacement conventions and preserves the local weights). Set
$$
 a=q^2/z^2,\qquad H_t(a)=\sum_x Z_{3,1}(x;t)q^{2x}a^{t-x}.
$$
This is the empty-to-empty transfer with every layer multiplied by $a$. A path as above acquires exactly $a^{r+2m}$ relative to the weights at $z=q$.

The runs of length $r\ge1$ stay in the three half-lines or hit empty. Their scaled diagonal is $h=K^2(q^2+a^2/q^2)$ and their two hops have weight $aK^2$. For $L$ outside the segment $h+2aK^2[-1,1]$, define $\mu$ by
$$
 L=h+aK^2(\mu+\mu^{-1}),\qquad |\mu|<1.
$$
The first-hit generating function from run $r$ is $\mu^r$ by the two-term random walk recurrence. Write $B$ for all other nonempty words. First returns then give, as a germ at infinity,
$$
 R(a,L)=\sum_{t\ge0}H_t(a)L^{-t-1}
 =\frac{1}{L-d(a)-3aw_1\mu-S(a,\mu,L)},\qquad
 d(a)=w_0(q^2+a^2/q^2).
$$
Here $S$ sums over paths entering $B$ from empty, staying there up to the last step and first exiting to a run or empty at step $j=\ell+1\ge2$. Each term is
$$
 p\,a^{r+2m}\mu^r L^{-\ell},
$$
with $p$ its real signed product at $z=q$. The first step into $B$ is always $C^{-1}$, of weight $w_2 q^{-2}$.

For clarity here are sufficient absolute estimates, with path multiplicities retained. At $q$ weight each word by the product of $W(I)=1,W(\tau)=q,W(C^{\pm1})=q^3$ on the core left after stripping the maximal terminal constant-transposition run. This assigns one to all exit states. Divide the weighted absolute column by its input weight. Split each core input factor equally over its two adjacent bonds. Before the last core bond the resulting factor is bounded by
$$
 F(b,c)=\sum_p |J_q(b,c;p)|W(p)/\sqrt{W(b)W(c)} .
$$
Equal letters give one. For $I,\tau$ it is at most $2/\sqrt q$, for $I,C^{\pm1}$ at most $2/q^{3/2}$, for $\tau,C^{\pm1}$ at most $2/q$ and for distinct same-parity nonidentity letters at most $6/q$.

At the last core bond $(u,R_0)$ divide only by $\sqrt{W(u)}$. If there is no suffix, $R_0=C$, $u=I$ or $C^{-1}$, and charge only $C^{-1}$ its full weight and all other outputs one. The two factors are at most $2$ and $8/\sqrt q$ respectively. With suffix $\tau^D$, $R_0=\tau$, $u\ne\tau$. Charge $\tau$ one and all other outputs their full weight, since the remaining suffix only outputs $\tau$ followed possibly by $C$, with total absolute factor one. For $u=I$, either cycle or another transposition the bounds are $1,2/\sqrt q,4/\sqrt q$ respectively. These inequalities follow directly using $K\le1/q$, $0<w_0,w_1\le q^{-2}$ and $|w_2|\le2q^{-4}$ (all at the stated $q$). Charging extra letters before trimming only increases the bound.

Every $B$ column therefore costs at most $\rho=4/\sqrt q$, but the **first** one costs at most $16/q^2$. Including the entrance weight times $W(C^{-1})$ gives
$$
 \sum_{\text{paths at }\ell}|p|\le 32q^{-5}\rho^{\ell-1}. \tag{1}
$$
This proves absolute analytic continuation of $S$ even in a neighbourhood of $|a|,|\mu|\le1$, $|L|\ge g_0=K^2 q^2$ (use $2m+r\le2j$). At $a=\mu=L=1$, all $B$ paths eventually exit in the signed sum by the contraction. Thus $d(1)+3w_1+S(1,1,1)=1$ exactly.

## Comparison on the whole Fourier circle

Take $a=s e^{i\phi}$, $0<s\le1$. Set $g(a)=h+2aK^2$. The segment lies in $|L|\le g(s)$, touching only at $a=\pm s$ and $L=g(s)$. Suppose $L=b e^{i\theta}$, $b\ge g(s)$ is a denominator zero with $|\mu|\le1$. Define
$$
 D=1-\cos\theta,\quad P=1-\cos(2\phi-\theta),\quad
 E=1-\Re(e^{i(\phi-\theta)}\mu),\quad X=b-g(s),
\qquad U=D+s^2P+sE+1-s+X.
$$
Comparing the projection along $L$ with the exact critical identity, the required excess over the direct terms is
$$
 X+(3w_1-2K^2)(1-s)+(w_0-K^2)(1-s^2)/q^2
 +q^2w_0D+s^2w_0 P/q^2+3sw_1E
 \ \ge\ U/(2q^4).
$$
This must equal $\Re(e^{-i\theta}S)-S(1,1,1)$.

For one return with $k=r+2m$, the projected phase product is
$(e^{i(\phi-\theta)}\mu)^r e^{im(2\phi-\theta)}e^{-i(j-r-m)\theta}$.
Its real-part deficit is at most $j[rE+mP+(j-r-m)D]$ by the squared triangle inequality for unit phases (use independent unit variables with mean $e^{i(\phi-\theta)}\mu$ for the $r$ factors). Multiplication by $s^k$ bounds this by $j^2(sE+s^2P+D)$. Also
$$
 |1-s^k b^{-\ell}|\le g_0^{-\ell}
 [2j(1-s)+\ell g_0^{-1}(X+1-g(s))].
$$
Since $1-g(s)\le1-s$, (1) bounds the total absolute change by
$$
 32q^{-5}U\sum_{\ell\ge1}\rho^{\ell-1}g_0^{-\ell} 4(\ell+1)^2
 <1024q^{-5} U .
$$
This is strictly too small unless $U=0$. The only possible contacts have $s=1$, $a=\mu=\pm1$, $L=1$. In particular no remote complex pole can dominate the positive edge for any $0<s<1$.

## Coefficient extraction

Fix $s\in(0,1)$. Near $a=s$, put $u=1/L$. The right endpoint $L=g(a)$ has
$$
 \mu=1-\sqrt{g(a)/(aK^2)}\sqrt{1-u g(a)}+O(1-ug(a)).
$$
At real $s$ the denominator there is positive by the same strict comparison with $\mu=1$. Its negative $\mu$ derivative $3sw_1+S_\mu$ is positive since $r>0$ terms carry at least one power of $s$ and (1) gives $|S_\mu|\le128s q^{-5}$. Hence $R(a,1/u)/u$ has negative nonzero square-root coefficient at $s$. The binomial coefficient asymptotics for this square root give
$$
 H_t(a)=g(a)^t t^{-3/2}(A(a)+O(t^{-1})),\qquad A(s)>0.
$$
The estimate is locally uniform in complex $a$. Indeed the segment away from that endpoint and all other possible singularities are separated in modulus at $s$ by compactness, (1) and the strict comparison. Near the endpoint the denominator stays nonzero in the square-root coordinate. This gives a common indented disk in $u g(a)$ with a wedge removed along the outward ray, and an analytic Puiseux expansion there. Off neighbourhoods of $\pm s$ on the circle the same comparison gives a uniform exponential saving by Cauchy integration.

For $v_t=x_t/t\to v>v_B$, take $s_t=q^2(1-v_t)/(1+v_t)$, so that $\partial_{\log s}\log g(s_t)=1-v_t$. In the angular Cauchy integral the quadratic coefficient of decay is half $B_t=\partial_{\log s}^2\log g(s_t)>0$. Both saddles add because $t-x_t$ is even. Expanding on $|\phi|\le t^{-2/5}$, with the rest of the local arcs exponentially suppressed in $t^{1/5}$ by the quadratic term, gives
$$
 q^{2x_t}Z_{3,1}(x_t;t)\sim
 \frac{2A(s_t)t^{-3/2}}{\sqrt{2\pi t B_t}}\,
 g(s_t)^t s_t^{-(t-x_t)} .
$$
Substitution gives precisely the two-replica annealed tension.

## A one-sided interval of binding

Now use the analytic denominator **with opposite sign** $f=d+3aw_1\mu+S-L$ after substituting the dispersion for $L$. At $(1,1)$,
$$
 f_\mu=3w_1+O(q^{-5}),\qquad
 f_a=3w_1-2K^2+2(w_0-K^2)/q^2+O(q^{-5}).
$$
Both errors are bounded by $512q^{-5}$ by termwise differentiation of (1). Both derivatives are positive. The unique analytic root $\mu_*(a)$ thus enters the physical sheet for real $a>1$ close enough to one. Its simple pole is at
$$
 p(a)=g(a)+aK^2(1-\mu_*(a))^2/\mu_*(a).
$$
Its spectral residue is positive since it equals $-L_\mu/f_\mu$. The log curvature of $p$ at one exceeds that of $g$ by $2K^2(f_a/f_\mu)^2$. Both curvatures stay positive nearby.

To check dominance for $s>1$ close to one, outside fixed small arcs at $\pm1$ use the compact gap at $s=1$. Inside these arcs any singularity near $L=1$ is on the segment or the locally unique root above, by continuity of the two quadratic branches at their common endpoint. Other points of $|L|\ge1$ at $s=1$ were excluded above, so shrinking the arcs and the annulus suffices. The segment has modulus at most $g(s)<p(s)$. The analytic root has $|p(se^{i\phi})|\le p(s)e^{-c\phi^2}$ on the small positive arc by strict log curvature and reflection, and analogously at the negative arc by evenness of $H_t$. For each fixed such $s$ the physical pole stays separated from the cut on a possibly smaller arc. There the residue replaces $t^{-3/2}A$ in the previous saddle argument. The saddle now solves $\partial_{\log s}\log p=1-v_t$, covering an open interval just below $v_B$. At this saddle $\log p(s)-(1-v_t)\log s$ strictly exceeds the minimum of $\log g(y)-(1-v_t)\log y$ over positive $y$. This proves the strict inequality claimed. Neither saddle estimate is uniform through the merger.

Run `python -B -I -X utf8 check.py` for exact local algebra, bound checks and a short independent pinned-transfer comparison. See [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
