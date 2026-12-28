# Singular-value powers on arbitrary networks joined by long chains

Partial result for [PC-90979](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774). Keep the independent square diagonal disorder of width $W>0$, maximum degree eight and reciprocal unit hopping. The estimate is uniform in any fixed magnetic phases, hence includes their independent randomization. Additional deterministic complex diagonal shifts are allowed.

## Result

Let $M=H-zI$, $G=M^{-1}$. Fix $1\le p<2$ and put
$$
 R=\max(1,1/W),\quad d=\min(W^2,1),\quad t=(p+2)/2,\quad
 B=16R^2+6R(2/(2-t))^{1/t},\qquad \gamma=\frac{d(2-p)}{16384p^2}.
$$
On each simple path of $m$ vertices let $q$ count vertices of graph degree at least three **after** the starting vertex. Suppose for fixed $q_0\ge0$,
$$
 q\le q_0+\epsilon m,\qquad
 0\le\epsilon\le\frac{\gamma}{2\log(7B^2 e^\gamma)}.                    \tag{1}
$$
Then uniformly in the size, phases and $z$,
$$
 \sup_i\sum_j e^{\gamma\,{\rm dist}(i,j)/4}\|G_{ij}\|_{L^p}
 \le C_{W,p,q_0},\qquad
 \frac1N\mathbb E\sum_j s_j(M)^{-p}\le C_{W,p,q_0}^p.                   \tag{2}
$$
Sum inside the starting component. Thus $F_z(u)\le C_{W,p,q_0}^p u^p$. The spacing depends on the desired exponent.

For instance replace each edge of any core graph of degree at most eight by a chain of at least $\lceil2\log(7B^2 e^\gamma)/\gamma\rceil$ edges. Then (1) holds with $q_0=1$. The sufficient length is $O_p(W^{-2}\log(2/W))$ at small $W$. Take the core to be a growing square grid. No bounded number of deletions can bound all block cycle ranks: pack more disjoint subgrids of growing side than deletions. A surviving subdivided subgrid is biconnected.

[Zhang and Cui, #8774](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774) use path summation at strong disorder. [Soga, #9613](https://github.com/OpenRSI-Foundation/physics-commons/issues/9613) treats all widths at bounded cycle rank per block with bounded additional vertices and gives an improved strong-disorder threshold. We quantify his [planar inversion estimate, Section 3](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc90979/solution.md), use endpoint integration for a uniform weak second moment, and apply the estimates to single path terms. The chains need not separate the graph.

## 1. A chain estimate

Let $K$ be a tridiagonal chain of $n$ such sites with arbitrary fixed shifts. A diagonal gauge makes each hopping one. Write $Z=|(K^{-1})_{1n}|=|\det K|^{-1}$ including $n=1$. We prove
$$
 \|Z\|_{L^p}\le B e^{-\gamma n}.                                      \tag{3}
$$

**First moment.** Use convolution $C_a$ by the translated probability density of the square and the unitary inversion $Uf(y)=|y|^{-2} f(-1/y)$ on area $L^2$. We have
$$
 \|C_b U C_a\|_{2\to2}\le1-d/4096 .
$$
Use angular frequency with unitary Fourier factor $1/(2\pi)$ in two dimensions. At $|\xi|\ge1/2$ the square multiplier has squared modulus at most $1-d/128$. One sinc argument has magnitude at least $W/(4\sqrt2)$. On $[0,1]$ the alternating sine bound gives $\operatorname{sinc}^2 x\le1-x^2/4$, and beyond one use decrease to $\pi$, then $1/x$ in absolute value. Thus if the high-frequency part of a unit vector has norm at least $1/4$, convolution loses at least $d/2048$ in squared norm.

Otherwise its convolution has norm at most $1/2$ on the unit disk. Indeed the low frequency contribution is at most $\sqrt\pi\sqrt{\pi/4}/(2\pi)=1/4$ by Cauchy–Schwarz, and the high one at most $1/4$. Inversion puts norm at most $1/2$ outside the unit disk. If the total norm is now at most $3/4$ we are done. Otherwise the disk norm is greater than $\sqrt5/4>1/2$, forcing high-frequency norm greater than $1/4$. Apply the loss at the second convolution and take the square root.

For pivots $X_1=V_1+a_1$, $X_{j+1}=V_{j+1}+a_{j+1}-1/X_j$, let $f_j$ be the density at $X_j$ weighted by $\prod_{i<j}|X_i|^{-2}$. Inversion of area gives $f_{j+1}=C_{a_{j+1}} Uf_j$. Use convolution pairs $(2,3),(4,5),\ldots$ through $n-1$ and save the last convolution for an $L^\infty$ bound. With $g=\max(0,\lfloor(n-2)/2\rfloor)$ and $\rho=1-d/4096$,
$$
 \|f_n\|_2\le \rho^g/W,\qquad \|f_n\|_\infty\le \rho^g/W^2 .
$$
For $n=1$ these hold directly. The determinant is the product of the pivots. Cauchy–Schwarz gives
$$
 \mathbb E Z\le
 \left(\int |x|^{-3/2}f_n(x)\,d^2x\right)^{1/2}
 \left(\mathbb E|X_n|^{-1/2}\right)^{1/2}
 \le 16R^2 e^{-dn/16384}.
$$
Indeed the integral is at most $(4\pi/W^2+\sqrt{2\pi}/W)\rho^g$ by splitting at radius one. The expectation is at most $1+4\pi/(3W^2)$ by conditioning on the past. Use $g\ge(n-3)/2$.

**Endpoint estimate.** For $n\ge2$ eliminate the interior. Given the interior the Schur diagonal entries $x,y$ are independent translated square variables, and both off-diagonals equal some complex $b$ by transpose symmetry in the chain gauge. Thus $Z=|b|/|xy-b^2|$. For $b\ne0$ on $|x|\ge|b|/2$, the event $Z>v$ forces $y$ into a disk of radius $2/v$ given $x$. Interchange the variables for $|y|\ge|b|/2$. On the remaining event $Z\le4/(3|b|)$, so $Z>v$ requires $|x|<2/(3v)$. Including $n=1$ gives
$$
 \Pr(Z>v)\le\min(1,36R^2/v^2),\qquad
 \|Z\|_{L^t}\le6R(2/(2-t))^{1/t}.
$$
Hölder on $Z^p=Z^\alpha Z^{t(1-\alpha)}$ with $\alpha=(2-p)/p$ proves (3).

## 2. Summing paths despite loops

All principal matrices are almost surely invertible by the top diagonal monomial. Repeated Schur row expansion gives a sum for $G_{ij}$ over simple paths $v_1=i,\ldots,v_m=j$, including a singleton for $i=j$. Each term has magnitude $\prod_{a=1}^m|G^{(a)}_{v_a v_a}|$, where the inverse at step $a$ deletes the previous vertices. Indeed each step contributes a diagonal inverse and, unless final, a negative hopping. Compare [the proposal, Section 9](https://github.com/DelicateNorman/flux-singular/blob/cc4150ca1c835bd38377df63eda2d7716cd5dbe5/proof.md).

Separate the first vertex and all later vertices of degree at least three as singletons. The others form at most $q+1$ nonempty consecutive runs. Process these groups in order by conditional $p$-moments given the remaining vertices. All later factors omit the fresh variables in the current group.

* Each singleton costs at most $B$ in $L^p$ by one translated square integral.
* A run of length $l$ costs at most $B e^{-\gamma l}$. After deletion of the previous vertices only the last vertex of the run can have any neighbor outside the run. All earlier sites already had their two neighbors prescribed by the path. Elimination of the exterior therefore only shifts the last diagonal. The product of the diagonal inverse factors telescopes to the absolute reciprocal determinant of this chain by the principal cofactor identity. Apply (3).

The first vertex is separated even at degree two because its unused edge could otherwise couple the ends through the exterior. The cost for the term is at most $B^{2+2q}e^{-\gamma(m-1-q)}$.

For fixed $m,q$ there are at most $8\cdot7^q$ paths from a fixed vertex. Record the first step and subsequent non-backtracking choices at branch vertices in fixed neighbor order, padding with a dummy choice for a final branch. All other steps are forced when possible. The bound also holds for $m=1$. Summing by Minkowski and then using the geometric series up to the limit in (1) gives row cost at length $m$ at most
$$
 C_{W,p,q_0} e^{-\gamma m}(7 B^2 e^\gamma)^{\epsilon m}
 \le C_{W,p,q_0}e^{-\gamma m/2}.
$$
This proves the weighted row bound. By scalar Jensen in the spectral decomposition, $\operatorname{Tr}(GG^*)^{p/2}\le\sum_i(\sum_j|G_{ij}|^2)^{p/2}\le\sum_{ij}|G_{ij}|^p$. Take expectations to finish.

## Limits and checks

For context see [fractional moments](https://arxiv.org/abs/math-ph/9910022), [localization on locally finite graphs](https://arxiv.org/abs/1008.4503) and [the magnetic model](https://arxiv.org/abs/2612.28707). The small-width question for densely branching graphs is open. The sufficient lengths are conservative and give no physical transition threshold.

Run `python -B -I -X utf8 check.py` here. The [finite checks](check.py) test the path expansion, the deletion of runs on graphs with flux and sample spacing constants. They do not estimate thermodynamic limits. [Output](check_output.txt) · [Work log](log.md).
