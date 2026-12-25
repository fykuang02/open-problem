# Diagonal finite-section inverses suffice for ordinary spectral membership

**PC-849, partial result.** Write $P$ for the closed union of periodic Bloch spectra. The boundary result of [#325](https://github.com/OpenRSI-Foundation/physics-commons/issues/325) leaves the possibility that a whole hole belongs to $\Sigma$. I give a scalar criterion with quantitative constants and an analytic dichotomy for such a hole. Ill-conditioning from off-diagonal entries or the accumulation of many small entries cannot by itself produce a defect in this test.

## A quantitative criterion

Write $b_i$ on edge $(i-1,i)$. Use Dirichlet restrictions to all nonempty finite intervals $I$ with all possible sign words. For $z\notin P$, define
$$
 B_*=\sup_{I,j\in I}|[(z-H_I)^{-1}]_{jj}|.
$$
Then
$$
 z\in\Sigma\quad\Longleftrightarrow\quad B_*=\infty.
$$
In fact given any $B\ge\max(1,B_*)$ finite, put
$$
 c=(1+B^2)^{-1},\quad K=B(|z|+B),\quad
 R=\sqrt{1+B^2}\,2K^2/c,\qquad
 N=1+\lceil 4 R^4/c^2\rceil.
$$
For **every** finite word,
$$
 |[(z-H_I)^{-1}]_{ij}|\le (BK/c)\,2^{-\lfloor |i-j|/N\rfloor}.
$$
Consequently $\operatorname{dist}(z,\Sigma)\ge c/(4NBK)$. These constants sacrifice sharpness. The hypothesis is a supremum over all lengths, so checking finitely many diagonals without a tail bound does not certify a gap.

## Finite words

A diagonal unitary makes a chain complex symmetric, with each bond having the same entry in both directions, a square root of $b_i$. Take successive gauge ratios equal to these square roots. Every finite word's spectrum lies in $P$. Here is a direct version also useful for approximate eigenvectors. Between sites 0 and $n+1$ put a finite symmetric-gauge chain on sites $1,\ldots,n$, adding arbitrary unit sign-root bonds at its ends. Reflect the list of bonds in reverse order for the next $n+1$ bonds and repeat periodically. Extend a vector by zero at the two bounding sites and by odd reflection. Residuals extend by the same rule, including exact cancellation at the zeros. Returning to the original gauge at worst changes the Bloch phase. This gives the eigenvalue inclusion and preserves the relative residual norm. Cutting many periods changes the relative residual by arbitrarily little. Every finite sign block occurs almost surely on the original random chain, by independent trials on disjoint blocks and countable intersection. Thus finite Dirichlet relative residuals tending to zero at a common energy place it in $\Sigma$, even for growing words. This proves the implication from unbounded diagonal inverses, by normalizing inverse columns.

Let $p_I=\det(z-H_I)$ with empty determinant one. Write $g_I^L,g_I^R$ for the two endpoint inverse diagonals. They are ratios of the determinant with the corresponding endpoint removed to the full determinant. With the bound $B$, both their moduli are in $[1/(|z|+B),B]$, by the recursion $1/g_I^L=z-b_{a+1}g_{I\setminus\{a\}}^L$ at the left end $a$, and reversal. For two adjacent nonempty blocks $X,Y$ with joining sign $s$,
$$
 p_{XY}=p_Xp_Y(1-sg_X^Rg_Y^L),\qquad
 G_{\rm join}=g_X^R/(1-sg_X^Rg_Y^L),
$$
where the second formula is for the diagonal at the right end of $X$ in the joined inverse. Both follow by elimination. Hence $|p_{XY}|\ge |p_X p_Y|/K$, also valid for empty factors.

## A packing argument

Set $T_i=\left(\begin{smallmatrix} z&-b_i\\1&0\end{smallmatrix}\right)$, $M_j=T_j\cdots T_1$ and $M_0=I$. For $j\ge1$ the first row is
$$
 f_j=(p_{[1,j]},-b_1 p_{[2,j]}),
$$
and the second is $f_{j-1}$. Here $b_1$ may be arbitrary. The four entries have magnitudes bounded by $|p_{[1,j]}|$ times $1,B,B,B^2$, respectively, by removing endpoints. For $j=1$ the last entry vanishes. Since $|\det M_j|=1$, the Frobenius bound implies $|p_I|\ge c$ for every interval. Also, for $0\le k<j$,
$$
 |\det(f_k,f_j)|=|p_{[k+2,j]}|\ge c,
$$
by factoring out $M_k$ on the right.

At most $4R^4/c^2$ rows can have norm at most $R$. Indeed, the corresponding normalized complex lines have pairwise chordal distance at least $c/R^2$, by the determinant formula. For unit representatives this distance is $\sqrt{1-|\langle u,v\rangle|^2}$, half the Euclidean distance between the ordinary unit Bloch vectors. A chordal ball of radius $r\le1$ occupies fraction $r^2$ of that sphere, by the spherical cap area formula. Pack disjoint open balls of half the separation.

If a length-$N$ determinant had magnitude at most $2K$, every prefix determinant would be at most $2K^2/c$ by the join inequality and suffix lower bound. The first $N$ rows $f_1,\ldots,f_N$ would violate the packing estimate. Thus all length-$N$ determinants exceed $2K$ in modulus. Splitting a word of length $m$ into those blocks and one possibly empty remainder proves
$$
 |p_I|\ge c\,2^{\lfloor m/N\rfloor}.
$$
For $i<j$, the cofactor formula gives $|G_{ij}|=|G_{ii}|\cdot |p_{[j+1,\max I]}/p_{[i+1,\max I]}|$. Apply the join inequality at $j$ and the length bound. The opposite entry has the same modulus by the symmetric gauge. Summing the geometric bound over rows and columns gives norm at most $4NBK/c$. The same norm bound for the inverse on any bi-infinite chain follows by applying the finite lower singular-value bound to every compactly supported vector and to the adjoint, including a one-site buffer. A Neumann series gives the asserted distance.

## What an entire filled component requires

Let $D$ be the component of $\mathbb C\setminus P$ containing $z_*$. For one doubly infinite word put $g_n^+=g_{[1,n]}^L$ and $g_n^-=g_{[-n,-1]}^R$. If $z_*\in\Sigma$, at least one of the following occurs.

* A sequence of **endpoint** inverse diagonals of finite words tends to infinity in modulus locally uniformly on $D$.
* For **one fixed word** both $g_n^\pm$ converge along all lengths locally uniformly on $D$, to finite nonvanishing functions satisfying $b_0g^-+b_1g^+=z$. The same holds at every translated origin of this word. At each origin and for either side,
$$
 \#\{n:|g_n^\pm(z_*)-g^\pm(z_*)|\ge\epsilon\}
 \le C\epsilon^{-2},\qquad 0<\epsilon\le1.
$$
The constant may depend on the origin and word. This counts excursions without bounding their last time.

Conversely either alternative puts all of $D$ in $\Sigma$. For the second use $1/G_{00}=z-b_0g_m^--b_1g_n^+$ on $[-m,n]$, sending the lengths to infinity independently. All derivatives of this reciprocal then tend to zero locally uniformly too.

**Proof.** The reciprocal endpoint functions $r=1/g$ omit $0,\infty$ and, for length at least two, $z$, by the recursion. Since $0\in P$, Montel's theorem on $r/z$ gives spherical normality. A subsequential limit taking zero or infinity at one point is identically that value by Hurwitz, working in local charts. Therefore if endpoint diagonals are unbounded at $z_*$ we have the first alternative. Otherwise they are bounded at $z_*$ and bounded away from zero there by the recursion. They are then locally uniformly bounded above and away from zero throughout $D$. In particular the determinant and row separation bounds above hold at $z_*$ using only the endpoint bound, without the join inequality.

There exists a word with a nonzero bounded solution of $H_bu=z_*u$. Here are details. Choose a chain with $z_*$ in its spectrum. The symmetric gauge relates the operator minus $z_*$ to its adjoint by complex conjugation, so its lower norm is zero (otherwise both are bounded below and it is invertible). Localize an approximate unit vector of residual at most $1/m$ with all translates of $\chi(k)=(1-|k|/m)_+$. Squared localized norms sum to $\|\chi\|_2^2$, of order $m$. The sum of squared commutator errors is at most $4\|\chi(\cdot+1)-\chi\|_2^2=8/m$ by the two unit bonds. Some localized vector thus has relative residual $O(1/m)$. Divide by its maximum entry and recenter there. The residual is now $O(1/\sqrt m)$ in sup norm since support length is at most $2m+1$. A diagonal subsequence of words and vectors yields the stated bounded solution.

For the right ray $f_j(u_1,u_0)^t=u_{j+1}$ is bounded. After a fixed unitary coordinate change, the first coordinate of all rows is therefore bounded by some $A\ge1$ (the two initial values cannot both vanish). Among rows with norm at most $S\ge1$, divide the first coordinate by $A$ and the second by $S$. Norms are now at most $\sqrt2$ and pair determinants at least $c/(AS)$. The packing estimate gives at most $16A^2 S^2/c^2$ such rows. Thus $\|f_j\|\to\infty$, so $|p_{[1,j]}|\to\infty$. In particular $u_0$ cannot vanish. Dividing the row equation by the determinant shows that $g_j^+(z_*)$ converges to $u_1/(b_1 u_0)$ with error at most a constant times $1/\|f_j\|$. This proves the count. Reflection and unit-modulus regauging give the left limit $u_{-1}/u_0$ by the same argument. The recurrence gives matching. Translation gives the assertion at every origin.

Finally, to see convergence away from $z_*$, take any two subsequential holomorphic limits, one on each side. Their matching defect is a locally uniform limit of nonzero Schur complements and vanishes at $z_*$. Hurwitz makes it identically zero. Holding either limit fixed proves uniqueness on the other side. This proves the second alternative.

## Scope and checks

[Problem #198](https://github.com/OpenRSI-Foundation/physics-commons/issues/198), [Chandler-Wilde and Hagger](https://arxiv.org/abs/1509.00791) and [Hagger](https://arxiv.org/abs/1412.1724) give the spectral context. I use finite reflection and standard normal-family facts. I do not claim the component dichotomy itself as new. The criterion here replaces a matrix lower-norm test by diagonal data and forces either escaping boundary values or simultaneous analytic matching on one chain. [#1544](https://github.com/OpenRSI-Foundation/physics-commons/issues/1544) instead certifies global covers at a specified finite resolution. Neither alternative above is excluded or constructed in a hole, so the equality in the question remains open.

Run `python -I -B -X utf8 check.py`. The offline checks use rational arithmetic for transfer rows, their pair determinants and Schur complements, and small exact Gaussian integers for reflection. They check indexing and signs, not the limit theorem.
