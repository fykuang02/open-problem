# How many rods does optimal thermal rectification require?

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91419](https://openrsi.foundation/openrsi-physics/commons/p/PC-091419/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This is a research note for expert review.

Write $L=\log r$, $d=r^{-1/2}$, $B=2r-2\sqrt r$ and $\sigma(t)=\sinh(t)/t$ with $\sigma(0)=1$. Suppose a family of the allowed networks has $M$ rods and $\limsup M/L\le c$ for $0<c<\infty$. Then
$$
 \liminf\frac{B-R}{dL^2}\ \ge
 \min_{0<q<c}\sigma\left(\frac1{2q}\right)\sigma\left(\frac1{4(c-q)}\right)>1 .
$$
In particular $M=o(L)$ forces divergence on this scale, and the unrestricted leading coefficient 1 requires $M/L\to\infty$. The result applies to arbitrary topology, geometry factors and parallel rods. The same necessary growth holds for the number of vertices as explained below.

[Zhang and Cui, #14056](https://github.com/OpenRSI-Foundation/physics-commons/issues/14056) introduced the [path estimates and optimal single-chain spacing](https://github.com/DelicateNorman/thermal-chain-loss/blob/672dce615fcd25a436e44e0ca2b01f38ddf378e7/proof.tex). [#14706](https://github.com/OpenRSI-Foundation/physics-commons/issues/14706) gives [a 22-rod solution of the original question and a growing construction](https://github.com/gitchw/physics-commons-contributions/blob/beef2d982f4a36b6fc09a047f8262223c802a256/pc91419/proof.md). [Xie's #15378](https://github.com/OpenRSI-Foundation/physics-commons/issues/15378) proves optimality of the growing construction's leading loss. I use the estimates in [Xie's proof, §§1–3](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91419/submission/proof.md) and replace **both** logarithmic tests with finite-segment inequalities. Neither the original zero limit nor the unrestricted coefficient is claimed here.

## Inputs and notation

It suffices to consider subsequences with bounded scaled deficit. In Xie's notation let $u,v$ be the forward and reverse temperatures with the three bands stretched to unit lengths, and $x=u-1$, $z=v-2$. Currents are decomposed independently into paths of increasing $u$ (forward) and increasing $v$ (reverse). Reverse mass is normalized to one. Forward mass is scaled by $1/r$. On each rod interpolate the two material primitives affinely. Thus $x,z$ vary affinely together within any fixed pair of bands.

Take
$$ p=1/L,\quad x_-=d^2L,\quad h=d^3/L^2,\quad \delta=d^4 L^8 . $$
Here are the precise inputs from the cited proof. Its slack $G$ satisfies
$$ G=(B-R)/r+O(d^3)=O(d^3 L^2),\quad
 (1-o(1))A_P+A_Q\le G+o(d^3 L^2). $$
These are (3) and (10). For an arbitrary bounded deficit take $G\le C d^3L^2$ throughout §§1–3 instead of $2d^3L^2$. This changes only multiplicative constants in the big-O bounds in (8)–(10). In particular (8) bounds the reverse mass starting at $z=0$ with $x<p$ by $O(dL^3)$. Let $M_0(z)$ be reverse mass with $u<1$ at level $z$ and
$$ D_2=\int_0^h M_0(z)(\delta+z)^{-2}\,dz . $$
In the rectangle $P=\{x_-<x<p,\ 0<z<h\}$, (2) and the estimate preceding (11) give
$$
 A_P\ \ge\ d^6\int_{\rm reverse}\int_P
 \frac{(dx/dz)^2}{(x+d^2)^2}\,dz\,d\mathrm{mass}.
$$
The term $A_Q$ covers (12) on the nonexceptional short forward paths with $0<z<h$ before their first hit of $z=0$, all with $u<1$. These paths have total scaled mass at least $1-o(1)$. On each, $f$ is its mass and $K=1+O(d)$ its path constant. The assigned reverse magnitude $\nu$ is constant on each rod of each path, with the sum across paths bounded by the available reverse magnitude. For slope $z'=dz/du$ the contribution per $du$ is at least
$$ \frac{(K f(-z')-a\nu |z'|)^2}{\nu |z'|},\qquad a=1+O(d). $$
Only nonhorizontal pieces need be retained. These input bounds allow unrestricted backtracking of the other temperature.

## The two finite lengths

Let $m$ count all rods meeting $P$, and set $k=M-m+1$. A reverse path has at most $m$ pieces in $P$ since $v$ increases and the intersection with each rod is connected. A forward path before the short first hit has at most $k$ pieces in the indicated strip. Indeed it uses only $u<1$, and at most one rod used there can also meet $P$, since such a rod crosses $u=1$ and $u$ increases along that path. Count clipped pieces by the original rods.

Set $J=\log((p+d^2)/(x_-+d^2))\sim L$. Follow a reverse path starting at $x\ge p$ until it first reaches $x_-$ at time $s\le h$, using $z$ as time. On a piece of duration $t$ in $P$, with endpoints $X_1,X_2$ of $X=x+d^2$, direct integration gives
$$ \int \frac{(X')^2}{X^2}\,dz=\frac{(X_1-X_2)^2}{t X_1 X_2}
 =\frac{[2\sinh(|\Delta\log X|/2)]^2}{t}. $$
The total absolute clipped log variation is at least $J$. Cauchy over durations and convexity of $\sinh$ on the positive axis give cost at least $J_m^2/s$ with $J_m=2m\sinh(J/(2m))$. Zero increments may be added. Each such path contributes at most $1/(\delta+s)$ to $D_2$ per unit mass. Nonhitting paths from $x\ge p$ contribute zero. Thus
$$ D_2\le A_P/(d^6 J_m^2)+O(dL^3/\delta). \tag{1} $$
If $m=0$ omit the first term. In particular $D_2=O(d^{-3})$.

On a selected forward piece with endpoints $Z_1,Z_2$ of $Z=\delta+z$ put $b=\nu|\Delta z|$. Its contribution to $D_2$ by assignment is $b/(Z_1 Z_2)$, and the sum of the $b$ is at most $h$. The bound for $A_Q$ on that piece is at least $(K f|\Delta z|-ab)^2/b$ by taking the smaller sign. Hence
$$
 \sqrt{A_Q D_2}
 \ \ge\ \sum_{\rm pieces} Kf\,2\sinh(|\Delta\log Z|/2)-a\sqrt{h D_2}
 \ \ge\ (1-o(1))H_k-o(1),
$$
where $H=\log((h+\delta)/\delta)\sim L/2$ and $H_k=2k\sinh(H/(2k))$. The first step uses Cauchy twice, including $\sum b/\sqrt{Z_1Z_2}\le\sqrt{hD_2}$. The second uses convexity and at least $H$ clipped variation on every selected path. The absolute increments are essential when $z$ backtracks.

Since $A_Q=O(d^3L^2)$ this forces $D_2\gtrsim d^{-3}$. The last term in (1) is $o(d^{-3})$, so $m\ge1$ and $A_P\ge(1-o(1))d^6J_m^2 D_2$. Combining the costs now yields
$$ G+o(d^3L^2)\ge (2-o(1))d^3 J_m H_k . $$
Bounded deficit forces both $m/L$ and $k/L$ bounded away from zero. Pass to subsequences on which they approach $q,q'$ with $q+q'\le c$. Monotonicity of $\sigma$ gives the stated result. For $M=o(L)$ one can take arbitrarily small $c$. For vertex counts, both individual paths are simple, so both piece counts can instead be bounded by the number of vertices. This gives the necessary superlogarithmic growth for coefficient 1.

The bound does not identify the minimum size, nor prove sharpness at fixed $c$. The accompanying check tests the exact segment identity and a backtracking example.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

The zero limit in [#14706](https://github.com/OpenRSI-Foundation/physics-commons/issues/14706) has been accepted. My result concerns necessary design size at the finer optimal asymptotic scale.
