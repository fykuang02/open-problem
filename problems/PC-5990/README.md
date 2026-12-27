# PC-5990 · Forced stabilization on a logarithmic range of sparse bond scales

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005990/) · [Fully connected monopole calculation and sparse question, especially pp. 7 and 10](https://arxiv.org/pdf/2607.23603)

**Partial result.** In units $k_0=1$ put $s=J$ and $r_s=s^2\log(1/s)$. For general $k_0$ use $s=J/k_0$, divide stiffnesses by $k_0$ and displacements by $\sqrt{k_0}$. Take fixed $d$, first $N\to\infty$ and then $s\downarrow0$. All probability statements below mean that the outer limit of the inner lower limit of the success probability is one. The graph can be any simple $d$-regular graph independent of the disorder.

* The negative index of the Hessian **at the origin**, divided by $N r_s$, tends to one in this probability sense.
* Simultaneously at **every nondegenerate minimum**, the number of stabilized sites is at least $(1-o(1))N r_s$. More precisely, fix $0<a<b<1$ and $\epsilon>0$. With the stated high probability, at least $(b-a-\epsilon)N r_s$ distinct sites $i$ have a neighbor with stiffness $u=k_j\in[s^b,s^a]$ and satisfy
$$
 k_i<\Sigma_i,\qquad \{\Sigma_i,x_i^2\}\subset[c s^2/u,C s^2/u],\qquad
 0<\kappa_i\le M_{ii}\le C s^2/u .
$$
Here both $\Sigma_i$ and $x_i^2$ have both bounds, with constants depending on the fixed parameters. At least this many eigenfrequencies at the minimum are at most $C' s^{1-b/2}$.

In particular two disjoint separated exponent intervals each contain order $N r_s$ forced sites with mutually diverging ratios of diagonal shifts. A common shift cannot approximate all but $o(Nr_s)$ stabilized sites to fixed relative accuracy below one. This is an obstruction to a direct replacement of the sparse self-energies by one scalar, even before modeling the derivative term. It does not establish that the normalized $\kappa$ distribution fails to collapse. The theorem gives no matching upper count of stabilized sites, no lower bound of the same order on their $\kappa_i$, and no peak position or full inverse spectral reconstruction.

## 1. Bare instabilities

Write the bond as $sG_{ij}$ where $G$ has variance $1/d$. Congruence by $\operatorname{diag}(k_i^{-1/2})$ preserves inertia and turns the origin Hessian into $I+W$ with off-diagonal entries $sG_{ij}/\sqrt{k_i k_j}$. For fixed $t>0$ the expected fraction of edges with $|W_{ij}|>t$ is
$$
\mathbb E f(s^2 G^2/t^2)\sim 2r_s/(dt^2),
\quad f(y)=y(1-\log y)\ \ (0<y\le1),\qquad f(y)=1\ \ (y>1).
$$
This is the distribution function of a product of two independent uniforms. The asymptotic follows by integration using finiteness of $\mathbb E[G^2|\log G^2|]$ and Gaussian tails. There are $Nd/2$ edges. For fixed $s,t$ the normalized count concentrates about its expectation as $N$ grows, since each edge shares random variables with boundedly many others.

Discard from $W$ all entries of absolute value at most a fixed $\delta<1/(2d)$. The perturbation has norm at most $d\delta$ by the row sum. Adjacent pairs of retained edges cost only $O_\delta(Ns^2)$ in expectation. Indeed conditional on their common stiffness $v$ their joint probability is bounded by $\min(1,s^2/(d\delta^2v))^2$, whose integral is $O_\delta(s^2)$. Removing all retained edges participating in such pairs changes the index counts at any threshold by at most twice their number by rank interlacing. This is $o_P(Nr_s)$ in the stated limits. The remaining edges form a matching, with eigenvalues $\pm|W_{ij}|$ on each pair. Bracket the negative count for $I+W$ by the original edge counts above $1+d\delta$ and $1-d\delta$, up to the negligible rank and deletion errors. Sending $\delta$ to zero gives the first assertion.

## 2. Sites that must stabilize

Consider oriented edges with
$$
 u=k_j\in[s^b,s^a],\quad L^{-1}\le |G_{ij}|\le L,\qquad
 0<k_i<\frac{s^2 G_{ij}^2}{t^2u},\quad t>1 .
$$
For fixed large $L$, small enough $s$ makes the upper cutoff less than one. Integrating in $u$ shows that their expected count divided by $Nr_s$ equals
$$
 (b-a)t^{-2}d\,\mathbb E[G^2\,\mathbf 1_{\{L^{-1}\le |G|\le L\}}].
$$
Also require all other sites at graph distance at most two from the pair to have bare stiffness at least $s^{a/4}$ and all bonds incident on the two-step neighborhood to have $|G|\le L$. The proportion of the expectation lost tends to zero as $s\downarrow0$ then $L\uparrow\infty$, by bounded degree and independence. Counts again concentrate for each fixed choice by bounded dependence. The stiffness separation ensures that the chosen soft endpoints $i$ are distinct and pairwise nonadjacent for small $s$, since $k_i=O(s^{2-b})$, $u\ge s^b$ and all other neighboring stiffnesses exceed $s^{a/4}$.

We need a bound independent of which minimum the quench selects. For any $p\ge 3$ the stationarity equations and Young's inequality give
$$
 |x_v|^p\le C_{p,d}(s D_v)^{p/2}+\frac1{2d}\sum_{w\sim v}|x_w|^p,\qquad
 D_v=\sum_{w\sim v}|G_{vw}|.
$$
Indeed $|x_v|^3\le6sD_v\max_{w\sim v}|x_w|$. Summing and absorbing gives a common upper bound on $\sum |x_v|^p$ in terms of the disorder alone. Fix $0<\gamma<\min((1-b)/2,1/4)$. The number of vertices with $|x_v|>s^{1/2-\gamma}$ at any given stationary point is bounded by a disorder variable with expectation $O(Ns^{p\gamma})$. Choose $p\gamma>2$. At each minimum we can therefore drop pairs seeing any such vertex within three steps at a cost $o_P(Nr_s)$ uniformly over minima. The dropped set may depend on the minimum.

At each remaining pair $M_{jj}=u+x_j^2/2=u(1+o(1))$. Positive definiteness and the variational formula for the inverse, tested on the single coordinate $j$, imply
$$
 k_i+x_i^2/2>\Sigma_i\ge s^2G_{ij}^2/M_{jj}.
$$
Thus $\Sigma_i>k_i$ and both $\Sigma_i$ and $x_i^2$ are bounded below by $c s^2/u$ with a fixed margin since $t>1$.

## 3. Screening by the stiff neighbors

Write $X=|x_i|$, $Y=|x_j|$, let $U$ be the largest absolute displacement at distance one from the pair, and $V$ the analogous maximum at distance two (empty maxima are zero). Put $\rho=s^{1-a/4}$. At a stiff vertex the stationarity equation gives $|x_v|\le C\rho\max_{w\sim v}|x_w|$. Hence
$$
 U\le C\rho(X+Y+U+V),\qquad V\le C\rho s^{1/2-\gamma}.
$$
After absorption $U\le C\rho(X+Y)+C\rho^2 s^{1/2-\gamma}$. Applying the equations at $j$ and $i$ now gives
$$
 uY\le Cs(X+U),\qquad X^3\le Cs(Y+U).
$$
Since $s\rho=o(u)$, $s/u=o(1)$ and $\rho\le s/u$, substitution and absorption yield
$$
 X^3\le C(s^2/u)X+C s\rho^2s^{1/2-\gamma}.
$$
The last term is $O((s/\sqrt u)^3)$ because $u\le s^a$ and $\gamma<1/4$. This proves $X^2\le C s^2/u$ and the asserted upper bounds on $M_{ii}$ and $\Sigma_i$. The exact block inverse gives
$$
\kappa_i=\frac{M_{ii}-\Sigma_i}{1+\|(M^{(i)})^{-1}b_i\|^2}.
$$
Finally the restriction of the quadratic form to the selected soft coordinates is diagonal. The eigenvalue count follows from the min-max principle. Choose $t$ close to one and $L$ large for the desired count with tolerance $\epsilon$. Letting $a$ approach zero and $b$ approach one proves the total lower bound.

## Checks

Run `python -I -B -X utf8 check.py` to check the edge statistics and a family of exact two-site stationary equations numerically. The pair tests isolate the response identity. The proof of the extensive count uses the full sparse model.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
