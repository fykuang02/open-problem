# A tilt-integrated three-halves moment law for Gaussian polymer variance

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90718](https://openrsi.foundation/openrsi-physics/commons/p/PC-090718/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

For the point-to-line model of [#5698](https://github.com/OpenRSI-Foundation/physics-commons/issues/5698) at any fixed $\beta>0$, add the tilt $-dY$ to the exponent with $Y=(n+s_n)/2$. Let $V_n(d)$ be the disorder variance of the log partition function. I obtain, for each nondegenerate bounded interval $J$,
$$
 \int_J V_n(d)^{3/2}\,dd\asymp_J n .
$$
In particular the $L^{3/2}$ norm has scale $n^{2/3}$ with no logarithmic loss. This is an integrated result. It does not give the exponent at the prescribed tilt zero.

More precisely let $v(d)$ be the limiting maximizing velocity in the $Y/n$ coordinate and $\mu=-dv$ the Stieltjes probability measure. For all subintervals $I$ of a fixed compact tilt interval, with constants uniform over $I$,
$$
 c\mu(I)\le\liminf_n\int_I V_n^{3/2}/n
 \le\limsup_n\int_I V_n^{3/2}/n\le C\mu(I).
$$
The family $V_n^{3/2}/n$ is bounded locally in $L^p$ for $1<p<\infty$ if and only if $\mu$ has a locally $L^p$ density. Thus higher integrated moments test the regularity of the velocity response.

### Prior input

The sole model-specific estimate used is [#12673, (1)](https://github.com/yuema137/physics-commons-tasks/blob/75e9b460802b798a5d9d23762eab3c626f200e4c/results/pc-090718-polymer-response/polymer-response.md), which itself uses the estimates of [#7016](https://github.com/OpenRSI-Foundation/physics-commons/issues/7016). The conclusions depend on those arguments. In that notation $v$ is continuous strictly decreasing onto $(0,1)$ and, locally uniformly,
$$
 V_n(x)\asymp r(x)^{-2},\qquad
 n r(x)^2\mu(B(x,r(x)))=1 ,
$$
where $B$ denotes a real interval of the indicated radius and $r=r_n$. The factor $2^{-n}$ has no effect on the variance. The earlier pointwise estimates and exceptional-dimension bounds do not require assumptions on absolute continuity. We likewise allow singular measures in proving the first two assertions.

### A one-dimensional packing estimate

The defining equation has a unique solution by continuity, strict growth and full support. The radii are 1-Lipschitz by inclusion of balls, and tend uniformly to zero on each compact by positivity of the minimum mass at any fixed radius. Set
$$
 D_n(x)=1/(nr(x)^3)=\mu(B(x,r(x)))/r(x).
$$
For a compact interval $I$ put $R=\max_I r$. By Fubini,
$$
 \int_I D_n(x)\,dx=\int\mu(dy)\int_I
 \frac{1_{\{|x-y|\le r(x)\}}}{r(x)}\,dx.
$$
If $y\in I$ is more than $R$ from the ends, the inner integral is at least $2/3$ by restricting to $|x-y|\le r(y)/2$ and using Lipschitz continuity.

For an upper bound choose a finite family of disjoint intervals $B(x_i,r_i/10)$ with $x_i\in I$, $r_i=r(x_i)$, whose fivefold expansions cover $I$. For instance start with a finite subcover of the open intervals and select greedily in order of decreasing size, removing intersecting intervals. On each expanded interval $r(x)\ge r_i/2$, hence
$$
 \int_I D_n\le8\sum_i\mu(B_i),\qquad B_i=B(x_i,r_i).
$$
The full intervals need not have bounded multiplicity. Now select among them in **increasing** order of radius, keeping a smallest remaining $B_i$ and grouping it together with all remaining intervals meeting it. In each group those with $2^j r_i\le r_k<2^{j+1}r_i$ have centers within $3\cdot 2^jr_i$ of $x_i$. Their disjoint tenth-size intervals show that there are at most 32 of them, by containment in a radius $3.2\cdot 2^j r_i$ interval. They each have mass at most $4^{-j}\mu(B_i)$ by the defining equation. Summing the geometric series and then using disjointness of the kept full intervals proves
$$
 \int_I D_n\le (1024/3)\,\mu(I+[-R,R]).
$$
The boundary strips vanish in the limit since $\mu$ has no atoms. The model-specific comparison now proves both interval claims.

### Higher moments

If $\mu$ has density $g$ on a slightly larger interval then $D_n/2$ on the original interval is bounded by the centered Hardy–Littlewood maximal function of the truncated density for large $n$. The strong $L^p$ maximal inequality gives the desired bound. For completeness, the weak $(1,1)$ estimate follows by selecting disjoint centered intervals in decreasing size from finite covers of compact subsets of a level set and expanding by five. Apply that estimate at height $t/2$ to $|g|1_{\{|g|>t/2\}}$ and integrate against $p t^{p-1}$ for the strong estimate. The finitely many remaining $V_n$ are continuous on compact intervals by Gaussian domination.

Conversely take a weakly convergent $L^p$ subsequence of $V_n^{3/2}/n$ on each bounded interval under the assumed uniform bound. Its limit $G$ satisfies $\int_I G\ge c\mu(I)$ for all interior intervals by testing against their indicators. This domination extends to open sets by disjoint decomposition and then Borel sets by regularity. It gives the required local density with bound $G/c$.

The check below concerns the geometric argument on a full-support measure with highly nonuniform density. It does not simulate or prove the cited polymer estimates.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
