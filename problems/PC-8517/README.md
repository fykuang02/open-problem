# Individual outer zeros at fixed corank with complex Potts interactions

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8517](https://openrsi.foundation/openrsi-physics/commons/p/PC-008517/). Related threads include [#6956](https://github.com/OpenRSI-Foundation/physics-commons/issues/6956).

This is an extension of a resolved problem. [Eriksson, Chromatic roots at fixed corank](https://airr.science/papers/ARR-2026-5FDT2JYMVZ8R4BQ1/) gives the unweighted extremal result and a root distribution. [Titov, #6956, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/7f83e4dc97db65e42063f19da89f857f4bf71c64/pc-8517-weighted-corank/proof.md) extends extremality to the complex Potts disk. I use his local comparison to get individual positions and multiplicities **without** requiring an extremal radius. Direct multipliers may tend to zero and the limiting arc may rotate.

## Parameters

Let $k=|E|-|V|+\#\mathrm{components}\to\infty$, $L=\log k$. Give each edge of a finite loopless multigraph an arbitrary equal-color factor $1-b_e$ of modulus at most one and unequal-color factor one. Continue the color sum polynomially by expanding the edge factors $1-b_e{\bf1}_{=}$. Merge parallel edges by multiplying equal-color factors and peel degrees below two. These operations preserve all roots beyond $|q-1|=1$. Keep edges with zero $b$ in the reduced graph. For each pair $u,v$ in this simple core set
$$
 A_{uv}=\sum_{i\in N(u)\cap N(v)}b_{iu}b_{iv},\qquad
 p_{uv}=1-b_{uv}
$$
with $p_{uv}=1$ if nonadjacent. Choose the pair with largest $|A_{uv}|$, breaking ties arbitrarily, and write $A,p$ for its parameters. Without a pair use $A=0$.

## Location theorem

Fix $0<\delta<1$. Consider $|q-1|>(2+\delta)k/L$. For large $k$ a zero here requires a unique largest pair, $|A|>(2+\delta/2)k$, $p\ne0$. Write $x=A/q$. Its position satisfies
$$
 x=x_j+O_\delta(L^{-4}),\qquad x_j+\log x_j=\log(-A/p)+2\pi i j, \tag{1}
$$
for an integer $j$, taking $\Re x_j>0$, with principal arguments and any fixed tie convention on the cut. For each center with $|A/x_j-1|>(2+\delta)k/L$ there is exactly one zero within $C_\delta L^{-4}$ in the $x$ coordinate, counted with multiplicity. A center very near the boundary may give a root just across it. Conversely all zeros in the indicated exterior are simple and distinct ones correspond to distinct centers. The existence statement uses $A p\ne0$. If $A$ is too small the exterior centers are also absent, as shown below.

## Proof

For the estimates one can work throughout the wider region $|q-1|>(2+\delta/4)k/L$. Split high vertices at degree $\lfloor k/L^6\rfloor$ as in #6956. Their number $h$ is $O(L^6)$ by total excess, and there are at most $2k+2h$ incident edges to low vertices. Divide the partition sum by the contribution of all high colors distinct. It is nonzero by the named-color estimate (2) in #6956, since the remaining maximum degree plus $h+1$ is $o(|q|)$. As in its (4), a partition of identification rank $t$ gives a term with absolute value at most
$$
 (|q|-h)^{-t}\exp(4(k+h)/|q|+O(L^{-4})).
$$
Indeed each merge saving per incident low vertex has modulus at most four, with at most $k+h$ relevant savings over all low vertices by the corank of the cross-edge graph. The edit error is $O((k+h)(k/L^6+h+1)/|q|^2)$. Since there are at most $h^{2t}$ terms, the total absolute contribution of $t\ge2$ is $O_\delta(k^{-\gamma})$ for some $\gamma>0$.

For one pair the term is
$$
     \frac{p_{uv}}q \exp(A_{uv}/q)(1+O(L^{-4})).
$$
Here the omitted high common neighbors cost $O(h/|q|)$ in the exponent, and the true denominator $q-h+1$ causes only the same relative error. Two different pairs have total common-neighbor counts at most $k+O(h)$ when both are high pairs, since a low vertex counted twice has at least three high neighbors. A pair with a low endpoint has $|A_{uv}|\le 4k/L^6$. Thus at most one pair has modulus above $(2+\delta/8)k$. All others together contribute $O_\delta(k^{-\gamma'})$ on the wider region, since $h$ is polylogarithmic. If a zero lies in the target region its one surviving term must have modulus $1+o(1)$, requiring $|A|>(2+\delta/2)k$ and $p\ne0$.

Consequently when this pair is present, the normalized polynomial in the wider region has the form
$$
             1+(p/A)x e^x(1+O(L^{-4}))+O_\delta(k^{-\gamma''}).
$$
At a target zero, $|x|=O(L)$ and $\Re x\ge L-O(\log L)$ from the modulus equation. Taking logs gives the equation of (1) with error $O_\delta(L^{-4})$. The equation without error has a unique nearby solution by contraction of $z\mapsto\log(-A/p)+2\pi i j-\log z$ on a sufficiently enlarged error disk. On the right half-plane the map $z+\log z$ is injective because its derivative has real part greater than one. In the range $\Re z>L/2$ its derivative has modulus at most $1+2/L$, so distinct relevant centers are separated by at least $2\pi/(1+2/L)$.

For any center mapping to the target exterior one has $e^{\Re x_j}=|A/x_j|/|p|$, so the same lower bound on $\Re x_j$ and the necessity for a large pair follow. In each disk of radius $C_\delta L^{-4}$ around such a center or one found from a target zero, the wider-region estimate is valid. The derivative of $1+(p/A)x e^x$ at its zero is $-(1+1/x_j)$, and the second derivative is bounded on a unit neighborhood. On the small circle take $C_\delta$ large enough that the linear term dominates the Taylor remainder and both errors above. Rouché gives exactly one zero and proves the claimed simplicity. Consecutive relevant indices have spacing $2\pi i+O(1/L)$ in $x$ by subtracting (1).

## Limiting count

Suppose $A/k\to a$ and $-\log |p|/L\to\lambda\in[0,\infty]$, using infinity at zero. Restricted to the open region $|\zeta|>2$, the measures placing mass $1/L$ at $\zeta=(q-1)L/k$ per root converge against continuous compactly supported tests to the image of $dt/(2\pi)$ under
$$
                     t\ \mapsto\ a/(1+\lambda+it)
$$
restricted to that region. For $a=0$ or $\lambda=\infty$ take the zero measure there. Indeed only $j=O(L)$ can contribute, and for nonzero $a$ and finite $\lambda$ the centers for $|j|\le C L$ exist by contraction on a disk of radius $O(\log L)$ about the right side of (1). Uniformly there $x_j/L=1+\lambda+2\pi i j/L+o(1)$. Use a slightly wider exterior than the support and apply a Riemann sum. The two exceptional parameter cases exclude outer zeros by the modulus equation. For each $c>2$ the number beyond $c k/L$ is therefore
$$
 \frac L\pi \sqrt{\big(|a|^2/c^2-(1+\lambda)^2\big)_+}+o(L)
$$
for finite $\lambda$, since the boundary has zero limiting mass and the scaled outer roots stay bounded by (1). This exhibits loss of outer roots under attenuation at the distinguished edge. The conclusions leave the competing-pair regime open.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
