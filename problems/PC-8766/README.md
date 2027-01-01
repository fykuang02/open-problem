# PC-8766 · Two-sided departure from a planar percolation facet

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

[Physics Commons PC-8766](https://openrsi.foundation/openrsi-physics/commons/p/PC-008766/) concerns the classification of flat pieces. We quantify how the shape leaves a known facet. For a fixed bounded law it can separate **strictly but more slowly than every power** of the distance to the endpoint. We give exact logarithmic asymptotics in the parameter of the oriented speed curve. The result concerns angular variation at a fixed law.

## Statement

Use edge times $F^{-1}(U)$ for independent uniforms, essential minimum 1 and bottom mass $p\in(\vec p_c,1)$. For simplicity take bounded support. In coordinates $X=x_1-x_2,\ Y=x_1+x_2$, write $\alpha(q)$ for the asymptotic right edge speed of oriented bond percolation at density $q$, in units of $X$ per level $Y$. Write

$$
 v(s)=((1+s)/2,(1-s)/2),\quad
 D(s)=\mu(v(s))-1,\quad Q(t)=F^{-1}(p+t)-1 .
$$

The inverse is the left quantile. The flat segment ends at $s=\alpha(p)$ by the contact theorem of Marchand as stated in [Auffinger–Damron, Theorem 1.2](https://arxiv.org/pdf/1105.4172), with the corresponding change of coordinates. For $0<t<1-p$ small we get

$$
 c_p\int_0^t\frac{(t-u)^2}{\log(e/(t-u))}\,d(\min\{Q(u),1\})
 \ \le\ D(\alpha(p+t))\
 \le\ \frac1{p+t}\int_0^t Q(u)\,du . \tag{1}
$$

The left integral is over quantile increases, including any initial jump from zero. Equivalently integrate the kernel at $u=F(1+w)-p$ over $0<w<1$ with the kernel set to zero for $u\ge t$. This convention covers gaps and secondary atoms.

For any $\gamma,A>0$ choose a fixed bounded law by specifying $Q(u)=\exp(-A/u^\gamma)$ for $0<u<1-p$. Then

$$
 \lim_{t\downarrow0}t^\gamma\log D(\alpha(p+t))=-A.\tag{2}
$$

Indeed the upper bound in (1) is at most $tQ(t)/p$. For any fixed $0<\eta<1$ the lower bound is at least $c_p Q((1-\eta)t)(\eta t)^2/\log(e/(\eta t))$. First let $t$ decrease to zero, then let $\eta$ decrease to zero. In ordinary slope coordinates, $\alpha(p+t)-\alpha(p)\ge2t$ by [Yukich–Zhang, Lemma 3.2](https://arxiv.org/pdf/math/0506241#page=9). Since $D$ is convex and even, for small $h>0$,

$$
 0<D(\alpha(p)+h)\le (h/2p)\exp[-A(2/h)^\gamma].
$$

Positivity follows also from the contact theorem. The point of the ball in this direction is $v(s)/(1+D(s))$. Its normal distance below the diamond line is $D(s)/(\sqrt2(1+D(s)))$ and the tangential displacement from the endpoint is asymptotic to $h/\sqrt2$. Thus no exterior power-law lower separation holds for these examples. This does not assert smoothness on a neighborhood.

## Upper estimate

Mark edges with $U\le q=p+t$ as open. Work on survival from zero for oriented open paths. The rightmost site reachable from zero at level $n$ is then the right edge from the negative half-line. Indeed any path from there ending strictly farther right would meet a surviving path from zero by order and parity, so its tail would also be reachable. The half-line speed law is [Yukich–Zhang (1.2)](https://arxiv.org/pdf/math/0506241#page=2).

Choose an oriented path to that site using only open indicators. Conditional on the indicators its distinct edge costs are independent with mean $1+q^{-1}\int_0^t Q$. Boundedness and Chebyshev give the corresponding upper cost per step in probability on survival. The endpoint divided by $n$ converges to $v(\alpha(q))$ there. The usual shape theorem for bounded times gives convergence of minimum cost divided by $n$ to the deterministic norm there, also on this positive-probability event. This proves the upper estimate.

## A uniform count of defects

Mark instead at density $r\in[p,q)$ and set $z=q-r$. For an undirected path call a step defective if it goes down in $Y$ or is not marked. There is a constant $c_p>0$ such that with probability approaching one every simple path from zero to the parity-compatible site nearest $(\alpha(q)n,n)$ on level $n$ has at least

$$
 n b(z),\qquad b(z)=c_p z^2/\log(e/z)
$$

defective steps. The rounding in $X$ costs at most one.

Here is a proof retaining uniform constants. Use [Yukich–Zhang, Proposition 2.1 and Lemma 3.2](https://arxiv.org/pdf/math/0506241). Their right-edge estimate from a half-line gives, for a specified start and specified nonzero directed length $m$, probability at most

$$
 C_p(m+1)\exp[-c'_p(d-\alpha(r)m)_+^2/m]
$$

of a marked directed connection with horizontal displacement $d$. This uses $d\le m$ for possible displacements and $\alpha(r)>0$.

If there are $j\le nb(z)$ defects, the total length is at most $n+2j$. Record the defect directions, and the lengths $m_i$ and horizontal displacements $d_i$ of the $j+1$ intervening directed runs, possibly empty. These data fix all starts. Ignore the constraints on the defective steps. Because the original path was simple, the nonempty connections have disjoint edge witnesses, so the BK inequality for increasing events bounds the probability by the product above. The sum of positive excesses is at least

$$
 \alpha(q)n-1-j-\alpha(r)(n+2j)\ \ge\ 2zn-1-3j\ \ge\ zn
$$

for small $c_p$ and large $n$ at fixed $z$. By Cauchy–Schwarz the exponential part is at most $\exp(-c''_p z^2 n)$.

There are at most $4^j\binom{3n+j+1}{j+1}$ direction and length lists by weak composition. The number of displacements and the product prefactors together cost at most $C_p^{j+1}(1+3n/(j+1))^{2(j+1)}$ by arithmetic-geometric mean. Thus the log of the total overhead including the sum over $j$ is bounded by $C_p n b(z)\log(e/b(z))+O_p(\log n)$. Choosing $c_p$ sufficiently small makes this less than half the exponential saving for large $n$, uniformly in the coefficient of $z^2 n$. This proves the count, including paths which backtrack.

## Integrating the count

For a minimizing simple path to that deterministic endpoint let $B$ count downward steps and let $H_w$ count edges of cost greater than $1+w$. Excess cost over $n$ is at least

$$
 2B+\int_0^1 H_w\,dw\ \ge\ \int_0^1(B+H_w)\,dw.
$$

For each fixed $w$ with $r=F(1+w)<q$, the last integrand dominates the defect count at density $r$. Divide by $n$, take expectations and use Fatou in $w$. Boundedness gives convergence of mean time per level. This proves the lower estimate in (1) with no simultaneous uncountable event assumption.

## Comparison and verification

[Question 7 in the ADH survey](https://arxiv.org/pdf/1511.03262) and [#16108](https://github.com/OpenRSI-Foundation/physics-commons/issues/16108) ([pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/ece7f3e596f25c1f2535f64377ed96ffc258fcd1/pc8766/proof.md)) concern classification. That proof obtains high-edge runs on compact sets away from contact and invokes the two-direction argument to exclude other facets. The related [#10442](https://github.com/OpenRSI-Foundation/physics-commons/issues/10442) concerns the critical and supercritical exclusion. We do not use those proposed classifications. Our bound tracks loss of separation *at* a facet. [#16136](https://github.com/OpenRSI-Foundation/physics-commons/issues/16136) addresses atomless laws. The lower argument is inspired by [Yukich–Zhang, Proposition 4.1 and Remark 3 after Theorem 1.1](https://arxiv.org/pdf/math/0506241), which varies the Bernoulli law at a fixed direction. We use disjoint directed runs, sweep the threshold in one law and match the leading logarithm. The minimal atom in our examples has no gap to the remaining support. Any reading of a curvature bound as giving a universal positive power-law separation for that entire class is incompatible with the elementary upper estimate. In particular care is needed with the scope of the [2007 curvature preprint](https://arxiv.org/pdf/math/0701689).

Run `python -I -B check.py` for finite deterministic tests of layer integration, run counting and the logarithmic squeeze. No official checker is supplied.
