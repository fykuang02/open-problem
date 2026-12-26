# PC-15453 · Resistance domination with a bounded background and an unrestricted terminal edge

**Partial result.** On **every** finite square-lattice subgraph, let $g_e=\sinh^2 K_e\le 3/20$ individually on every edge except a possible edge joining the measured vertices $u,v$. That edge may have any finite magnitude. With independent fair signs, free boundary and zero field,
$$
 \frac{\mathbb E\langle\sigma_u\sigma_v\rangle^2}
 {1-\mathbb E\langle\sigma_u\sigma_v\rangle^2}
 \le C_{\rm eff}(u,v).
$$
If there is no direct edge then the stronger bound $Q\le0.87\,C_{\rm eff}/(1+C_{\rm eff})$ holds, with $Q=\mathbb E\langle\sigma_u\sigma_v\rangle^2$. In particular there is no restriction to series-parallel topology. The result leaves unrestricted magnitudes on general boxes open.

The [survey by Pei](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf) gives the cavity expansion in Lemma 9.6, resistance domination in Conjecture 11.13 and the series-parallel theorem in Section 11.5. Here a multiaffine bound permits reduction from arbitrary background conductances in the interval to constant conductances on arbitrary subgraphs. The final comparison is with the actual effective conductance, including when it is very small.

## 1. A multiaffine bound away from direct edges

Write $g=3/20$. First remove the direct edge if present. For disconnected terminals the correlation and conductance vanish. I claim that
$$
 Q\le P(\{g_e\})=(1+g)\sum_F\prod_{e\in F}\left[(1+g)^2 g_e\right],
$$
where $F$ runs over connected nonempty edge sets with odd-degree vertices precisely $u,v$.

For completeness, apply the squared-spin recursion to an even spin set $S$ initially $\{u,v\}$. Choose the first vertex $w\in S\setminus\{v\}$ in a fixed order and delete it. With $\mu$ the remaining Gibbs law and $h=\sum_{e=wy}\varepsilon_e K_e \sigma_y$, the correlation is the ratio $\mu[\sigma_{S\setminus\{w\}}\sinh h]/\mu[\cosh h]$ where set subscripts denote spin products. Lower bound the denominator by one and square. In the expansion of the numerator, averaging over the star signs kills cross terms between distinct subsets. The term of each odd incident subset $I$ gives the squared correlation on the remaining graph for $(S\setminus\{w\})\triangle\{y:wy\in I\}$ times
$$
 \prod_{e\in I}g_e\prod_{e\text{ incident to }w,\ e\notin I}(1+g_e).
$$
Iterate until the spin set is empty. An isolated selected vertex gives no contribution. The union of chosen edges has the stated odd boundary because every step toggles edge endpoints. After the initial deletion every chosen center was reached from a deleted vertex, so the set is connected. The chosen set determines its history since the edges from the prescribed center into the remaining graph that belong to the set must all be taken at that step. There are at most three unused incident edges at the first step and two thereafter. A history with $l$ edges has at most $l$ steps, proving the bound.

The same parity bookkeeping can be used for branching estimates in higher dimensions. Here only one Euler trail per set is needed, with the remaining work done by the electrical comparison.

## 2. Why endpoint conductances suffice

For fixed terminals the effective conductance is the minimum over potentials with boundary values one and zero of $\sum g_e(f_i-f_j)^2$. Hence it is concave, also at zero conductances. Since $s\mapsto s/(1+s)$ is increasing concave, $0.87\,C_{\rm eff}/(1+C_{\rm eff})-P$ is concave in **each coordinate**. Here the polynomial has each edge at most once. Taking one coordinate at a time, its minimum is attained with every $g_e$ either zero or $g$. This reduces the proof to unit-topology counts with common nonzero conductance $g$. The reduction is applied to the bound, so no concavity of the quenched correlation is needed.

## 3. A rational count on the square lattice

In the surviving graph let $d\ge2$ be the distance and put $q=g(1+g)^2$. Each connected set in $P$ admits an Euler trail from $u$ to $v$ using every edge exactly once. For instance join the endpoints by an auxiliary edge, trace and splice closed walks until every edge is used and remove the auxiliary edge. Choose one such trail for each set. The choices are injective and give nonbacktracking walks in the infinite square lattice with length $l\ge d$ of the same parity as $d$.

Write $M_l$ for the maximum count of length-$l$ nonbacktracking walks from zero to a single nonzero site. The first values $M_1,\ldots,M_6$ are $1,2,3,6,16,42$. The [exact arithmetic certificate](check.py) computes through 20. Start with the single walk at zero with no previous site. For every ordered state (current, previous), send its integer count to each of the four possible next sites except the previous site, marking the current site as previous. Sum over previous sites and take the largest nonorigin count. The tail starting at $j$ is bounded by $T_j=4(3q)^j/[3(1-3q)]$ from the total walk count.

At $d=2$ let $m$ be the number of two-step paths, either one or two. They are edge-disjoint. Use $m=1$ for all $d>2$. Retaining these paths (one shortest path if $d>2$) gives $C_{\rm eff}\ge mg/d$. For $2\le d\le11$ the checks are precisely
$$
 \frac{(1+g)(d+mg)}{mg}
 \left[T_{21}+
 \sum_{\substack{d\le l\le20\\l\equiv d\pmod2}} M_l q^l
 -\mathbf1_{d=2}(2-m)q^2\right]<\frac{87}{100}.
$$
The subtraction replaces the length-two term by its actual count. The largest ratio is below 0.861. For $d\ge12$ use $(1+g)(d+g)T_d/g$, decreasing from a value below 0.606 by the geometric ratio. This completes the comparison. Run `python -B -I -X utf8 check.py` with the standard library. [Output](check_output.txt) reports rounded values, all decisions use rationals. The walk coordinates are exact small integers represented by pairs of floating-point components.

## 4. Insert an arbitrary terminal bond

Let $x$ be the correlation at fixed signs before insertion, $y=x^2$, and $C$ the pre-insertion conductance. Each terminal has at most three remaining incident bonds if a direct square-lattice bond can be added. Conditioning on all spins except $u$ gives
$$
 y\le\tanh^2(3\operatorname{arsinh}\sqrt g)=243/368<2/3.
$$
With $a=\tanh^2 K_{uv}$ the new signed correlation is $(x\pm\sqrt a)/(1\pm\sqrt a\,x)$. Averaging over this sign gives
$$
 1-Q_{\rm new}=(1-a)\,\mathbb E\frac{(1-y)(1+ay)}{(1-ay)^2}.
$$
The fraction is at least $1-(1-a)y$ for $y\le2/3$. After clearing the denominator the excess is $ay[2-3y+ay+a(1-a)y^2]\ge0$. Using the weaker old bound $\mathbb E y\le C/(1+C)$ now gives
$$
 1-Q_{\rm new}\ge(1-a)\left(1-\frac{(1-a)C}{1+C}\right)
 \ge\frac{1-a}{1+(1-a)C}.
$$
The final inequality follows on multiplication by the positive denominators. This is exactly the desired comparison since the added conductance is $a/(1-a)$ in parallel.
