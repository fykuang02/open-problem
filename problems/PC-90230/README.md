# A large-disorder comparison uniform in the graph size

[PC-90230](https://github.com/OpenRSI-Foundation/physics-commons/issues/2338). Partial result at the endpoint moment $p=1/2$. Feng-Yuan Kuang (Huazhong University of Science and Technology), with AI assistance.

Use the graph, independent standard Cauchy potentials, resolvents and pinned field in the question. Write $k$ for the degree, $u=ak$, $D_0=d+u$, $x=D_0/t$ and $B=(1+x^2)^{-1}$. In particular $H=D_0 I-a\,\mathrm{Adj}$. For any fixed finite $D\ge0$, consider the entire family
$$
 t\to\infty,\qquad |x|\le D,\qquad u\le c t/\log t,
 \qquad c\ge0.
$$
Neither degree nor vertex count is bounded. For any fixed $r>0$ with $2c\sqrt{r/\pi}<1$ we have uniformly
$$
 \frac{A}{\sqrt B\log t}\ge \frac2\pi-o(1),\qquad
 \frac{S_r}{\sqrt B\log t}\le
 \frac{2\sqrt{r/\pi}}{1-2c\sqrt{r/\pi}}+o(1).
 \tag{1}
$$
Thus $S_r<A$ eventually if $2c<\sqrt{\pi/r}-\pi$. In particular the requested comparison holds strictly for **$c=1/6$ and $r=r_*(1/2)$**. For the one-vertex graph at $d=0$ both leading coefficients with $c=0$ are attained. So $1/\pi$ is the supremum of the constants $r$ admitting some positive $c$ in this large-$t$ comparison.

Indeed $\chi(v)=2/(1+\sqrt{1+v})$ is convex and decreasing on the positive axis by composition. At $p=1/2$, Jensen gives $\mathbb E\chi(4T)\ge\chi(2)=\sqrt3-1>2-4/\pi$. Hence $r_*<1/4$ by monotonicity in the pin multiplier, and $2\sqrt\pi-\pi>1/3$.

[Sabot](https://arxiv.org/abs/2611.27863) proposes the sharp comparison for all parameters and treats the single site. [Zhang and Cui, #2494](https://github.com/OpenRSI-Foundation/physics-commons/issues/2494) prove small-$t$ and bounded-$t$ estimates at fixed vertex count. We work at the other end and allow growing hopping. The proof uses Cauchy averaging and elimination in the positive matrix density (compare the [Sabot–Zeng family](https://arxiv.org/abs/1704.05394)). We do not establish the all-parameter comparison.

## 1. Deterministic estimates

Write $R_t=(H+i(1+t)I)^{-1}$, $b_t=\sum_j|(R_t)_{oj}|^2$ and $q_j=|(R_t)_{oj}|^2/b_t$. Let $l=|D_0+i(1+t)|$. The adjacency part has absolute row sum $u$. A geometric series gives, for every row,
$$
 \sum_{j\ne i}|(R_t)_{ij}|\le\frac{u}{l(l-u)},\quad
 \left|(R_t)_{ii}-(D_0+i(1+t))^{-1}\right|
 \le\frac{u}{l(l-u)} .
$$
As $l\ge t$, this implies
$$
 t^2 b_t=B(1+o(1)),\qquad \sum_j\sqrt{q_j}=1+o(1).
 \tag{2}
$$
The field pin at each vertex is $\alpha=2rt b_t$ and its positive edge weights are $w_{ij}=2rt^2|(R_t)_{ij}|^2$ for $i\ne j$. In particular
$$
 \log(1/\alpha)=\log t+O_{D,r}(1),\qquad
 \max_i\sum_{j\ne i}\sqrt{w_{ij}}\le \frac{\sqrt{2r}\,c}{\log t}(1+o(1)).
 \tag{3}
$$

## 2. Anderson side

Let $v$ be the column from the root to the remaining vertices, $\|v\|\le u$. Remove the root from $H+t\operatorname{diag}V$ to get $K$. Put $Y=v^*(K+iI)^{-1}v$. The Schur formula gives
$$
 -\Im(G_A)_{oo}=\frac{\eta}{(D_0+tV_o-\Re Y)^2+\eta^2},\qquad
 \eta=1-\Im Y\ge1 .
$$
We have $Y/t=o_{\mathbb P}(1)$ uniformly. For $\Im z>0$ the averaged resolvent of $K-zI$ equals the inverse of $H_{\bar o}-(z+it)I$, where $H_{\bar o}$ is the principal minor. Integrate each diagonal variable by closing in the lower half plane. The inverse is analytic and bounded by $1/\Im z$ there by dissipativity, and the Cauchy integral substitutes $-i$ for each standard potential. Stieltjes inversion gives the expected spectral measure in $v$ as a mixture of Cauchy laws of width $t$ of mass $\|v\|^2$, with density at most $\|v\|^2/(\pi t)$. Hence
$$
 \mathbb E|Y|\le\mathbb E\int\frac{d\mu_{K,v}(s)}{\sqrt{1+s^2}}
 \le\frac{u^2}{t}\left(1+\frac{2}{\pi}\operatorname{arsinh}t\right)
$$
by splitting at $|s|=t$. This proves the claim by the hopping bound.

Fix a small $\delta>0$. With probability $1-o(1)$, $|\Re Y|\le\delta t$ and $1\le\eta\le\delta t/4$. On this event integrate $s=D_0+tV_o-\Re Y$ over $[-\delta t,\delta t]$. Its conditional density is at least $(B-O(\delta))/(\pi t)$. Moreover
$$
 \sqrt\eta\int_{-\delta t}^{\delta t}\frac{ds}{\sqrt{s^2+\eta^2}}
 =2\sqrt\eta\,\operatorname{arsinh}(\delta t/\eta)
 \ge 2\operatorname{arsinh}(\delta t).
$$
The product increases in $\eta$ here since $\operatorname{arsinh}(z)>2z/\sqrt{1+z^2}$ for $z\ge4$. Divide by $\sqrt{b_t}$, use $B\ge(1+D^2)^{-1}$ and take $\delta\downarrow0$ after $t\to\infty$. This proves the first half of (1).

## 3. Pinned-field side

Use the question's density on positive definite symmetric matrices $M$ with off-diagonal entries $-w_{ij}$ and pin vector initially $\alpha\mathbf1$. On any remaining nonempty vertex set $I$, distinguish the **density pin** $\xi\ge\alpha\mathbf1$ from the **source** $\alpha\mathbf1$ in the observable $Y^I=M_I^{-1}\alpha\mathbf1$. The latter does not change at deletion.

Delete site $i$ and write $Q$ for the remaining matrix, $w=(w_{ij})_{j\ne i}$ on the remaining sites, and $s=M_{ii}-w^TQ^{-1}w$. The domain is $Q>0,s>0$ and the Jacobian is one. Block inversion gives
$$
 Y_i^I=\frac{\alpha+w^T Y^{I\setminus\{i\}}}{s},\qquad
 \gamma=\xi_i+w^TQ^{-1}\xi_{\bar i}\ge\alpha .
$$
Inverses are entrywise nonnegative by expanding around a sufficiently large scalar matrix. Given $Q$, the variable $s$ has density
$$
 f_\gamma(s)=(2\pi s)^{-1/2}\exp(-s/2-\gamma^2/(2s)+\gamma).
$$
The marginal law of $Q$ has density pin $\xi_{\bar i}+w$. Indeed the determinant splits as $s\det Q$, the inverse quadratic form as $\xi_{\bar i}^TQ^{-1}\xi_{\bar i}+\gamma^2/s$, and $\mathbf1^TM\mathbf1=s+w^TQ^{-1}w-2\sum_j w_j+\mathbf1^TQ\mathbf1$. Combining terms gives the asserted factorization. The scalar integral is one by the Gaussian integral with the substitution $\sqrt s-\gamma/\sqrt s$ (pair positive and negative values). Empty sums apply at the last vertex.

The ratio $f_\gamma/f_\alpha$ increases weakly in $s$, hence
$$
 \mathbb E(s^{-1/2}\mid Q)\le K_\alpha
 =\frac{e^\alpha}{\sqrt{2\pi}}\int_0^\infty e^{-s/2-\alpha^2/(2s)}\frac{ds}{s}
 =\sqrt{2/\pi}\log(1/\alpha)+O(1).
$$
On $[\alpha^2,1]$ replacing the exponential by one costs $O(1)$ by integrating $s/2+\alpha^2/(2s)$ against $ds/s$. Both tails are bounded, using the substitution $\alpha^2/s$ below $\alpha^2$.

Taking square roots in the recursion and using subadditivity bounds $\mathbb E\sqrt{Y_i^I}$ by
$$
 K_\alpha\sqrt\alpha+K_\alpha\sum_{j\ne i}\sqrt{w_{ij}}\,
 \mathbb E\sqrt{Y_j^{I\setminus\{i\}}}.
$$
Thus if $q=K_\alpha\max_i\sum_{j\ne i}\sqrt{w_{ij}}<1$, induction gives $\mathbb E\sqrt{\psi_i}\le K_\alpha\sqrt{\alpha}/(1-q)$ in the full system, uniformly in its size. Here $q\le 2c\sqrt{r/\pi}+o(1)$ by (3).

Finally $S_r\le1+\sqrt t\sum_j\sqrt{q_j}\mathbb E\sqrt{\psi_j}$, giving (1) by (2) and (3). No bound on the number of vertices enters this iteration.

## 4. Testing the leading constants

For one site at $d=0$, $b_t=(1+t)^{-2}$. In the integral for the Anderson moment, set $s=tV$. Then
$$
 A=\frac{2(1+t)}{\pi t}\int_0^\infty
 \frac{ds}{(1+(s/t)^2)\sqrt{1+s^2}}=\frac{2}{\pi}\log t+O(1).
$$
Use $[1,t]$ for the logarithm. Replacing the first denominator there by one costs at most $\int_1^t s/t^2\,ds$, and both tails are bounded. For the field, $\psi=\alpha/s$ with $s$ of law $f_\alpha$. Thus $S_r=\sqrt{t\alpha} K_\alpha+O(1)=2\sqrt{r/\pi}\log t+O(1)$, proving the sharpness statement for this restricted regime. The equality case at the limiting multiplier is not decided by the leading terms.

Run **python -B -I -X utf8 check.py** using the standard library. The checks cover the Schur update, the distinction between source and pin, the elementary constants, and both one-site asymptotics. Compare with [check_output.txt](check_output.txt). See [log.md](log.md) for sources and research milestones.
