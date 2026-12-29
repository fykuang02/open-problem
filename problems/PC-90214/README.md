# Local reconstruction of hard-square charges from their transport error

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90214](https://openrsi.foundation/openrsi-physics/commons/p/PC-090214/) · Research extension · Pending independent review

## Result

On the independent rows of the $N$-cycle let $T[x,y]=[x\cap y=\varnothing]z^{|y|}$. Assume $z\ne0,-1$ and $N>2(d+2)$, $d\ge1$. Allow $Q_t$ to be any sum of projected operators of range at most $d$, varying arbitrarily in position and discrete time. Work modulo scalars. Consider the residual
$$
 \mathcal E_t = B(Q_t^{[R]})-J B(Q_{t+1})^{\mathsf T}J,\qquad
 B(K)=Z^{-1}K Z,\qquad K^{[R]}=(RKR^{-1})^{\mathsf T},
$$
where $Z[x,y]=[y\subseteq x]$, $R[x,x]=z^{|x|}$ and $J[x,x]=(-1)^{|x|}$. Transposes are linear. This equals $J B(T Q_t T^{-1}-Q_{t+1})^{\mathsf T}J$ since $T=ZJZ^{\mathsf T}R$ and $Z^{-1}=JZJ$.

The earlier [homogeneous exclusion #2348](https://github.com/OpenRSI-Foundation/physics-commons/issues/2348) by Vadim Borisov, [restrictions #2312](https://github.com/OpenRSI-Foundation/physics-commons/issues/2312) by Yuteng Chen and [inhomogeneous transport #2363](https://github.com/OpenRSI-Foundation/physics-commons/issues/2363) by Xinglang Zhang and Zhiqing Cui concern exact transport. [Qingyun Qian, #2416](https://github.com/OpenRSI-Foundation/physics-commons/issues/2416) gives many conserved charges at the exceptional point. See also [Fendley, Schoutens and van Eerten](https://arxiv.org/abs/cond-mat/0408497) and [Jonsson](https://doi.org/10.37236/1093).

**New conclusion using the local identities in #2363.** For homogeneous activity there is a **finite stencil** recovering the nonidentity coefficients of $Q_t$ from finitely many translates of the nonidentity coefficients of $\mathcal E_t,\ldots,\mathcal E_{t+h}$, simultaneously for every $N$ above the threshold. Its entries are Laurent polynomials in $z$ divided by a fixed power of $1+z$. The space and time radii and the polynomials depend only on $d$. There is no periodicity requirement on time.

Concretely, use the letters $I,U=|1\rangle\langle0|,D=|0\rangle\langle1|,X=|1\rangle\langle1|$. Keep legal words, meaning both sets of positions with letters in $\{U,X\}$ and $\{D,X\}$ respectively are independent. Delete exterior identities and index by starting position and word. The empty word is ignored. On widths $\le d+2$ these coordinates are unique by the gap condition and Boolean inclusion inversion on common occupied sites, as in §4 of #2363. Use $\|\cdot\|_p$ on these arrays. In particular for a static $Q$ and $1\le p\le\infty$,
$$
 \|\mathcal E\|_p \ge c_{d,M}|1+z|^{a_d}\|Q\|_p
 \quad (M^{-1}\le |z|\le M,\quad z\ne -1).
$$
The estimate also holds for the nonidentity coefficients of $TQT^{-1}-Q$ at $N>2(d+4)$, changing the constant, since $B$ itself acts by a bounded finite stencil. We do not assert this for the unscaled matrix norm of $[Q,T]$. The exponent from this proof need not be optimal. In particular if a charge at $-1$ persists with nonzero coefficient norm, it cannot have residual smaller than every power of $|1+z|$ even by choosing a different charge at each $N$.

## Symbol and its off-circle kernel

Work first on the integer line on coefficient arrays, with no scalar coordinate. By [#2363, §§4–6](https://github.com/DelicateNorman/pc-90214/blob/b4dc90067bd1c8c28cff7d6025e95e4d8b25f7e9/proof.md), abbreviated P, $B$ pads by at most one site on each end. Its rule replaces $U,D,X$ respectively by $U,D+I-U-2X,X+U$, and an identity adjacent to an original $D$ or $X$ by $I-U-X$. Discard illegal words. Its inverse is $K\mapsto J B(J K J) J$. Both descend modulo the empty word because $B$ preserves scalars. They remain inverses on line arrays: every coefficient of the composition uses only a bounded input interval, where it agrees with the calculation on an arbitrarily large cycle. These facts hold for arbitrary arrays, not only for summable ones.

Let spatial advance be $w$ and temporal advance be $v$. The symbol $A(z,w,v)$ of the displayed residual has columns indexed by all nonempty trimmed legal words through width $d$ and rows through width $d+2$. It is Laurent in $w,z$ and polynomial of degree at most one in $v$. A starting position displaced by $a$ in a replacement contributes $w^{-a}$. I claim
$$
 \ker A(z,w,v)=0\qquad(z\ne0,-1,\quad w\ne0,\quad v\in\mathbb C).
 \tag{1}
$$

For $v=0$ this follows from invertibility of the weighted transpose and $B$. For $v\ne0$ let a kernel vector give the formal coefficient array $q_{t,s}=v^t w^s q$. All identities below concern individual **nonempty** word coefficients. We explain why the local proof applies even when $w$ is not a root of unity or $|v|\ne1$. Merely testing finite cyclic eigenvectors would leave this step open.

* The middle identity of P (7) holds modulo scalars by the kernel equation. The third follows from the inverse of $B$, and the first from the middle by conjugating by $J$ and applying $B$. No scalar can enter a nonempty coefficient in these operations. Write $F_t=B(Q_t)$ and suppose $n$ is the maximal nonzero width of $Q_t$. We use the coefficient identities of P as input, including the width tests, the end table (8), and the path identities (10)–(15). They involve finite intervals, so an arbitrary segment of the formal array can serve as their input. The following describes the dependence on those identities.
* The two-sided growth test of P §4 forbids both $D,D$ and $U,U$ ends at width $n\ge2$. For $n\le2$ the three centered coefficients $UDU,UIX,XIU$ in P §4 and their weighted-transpose counterparts remove all flips. The remaining diagonal is a sum of $X$ letters. At each site the single $U$ coefficient of $B(Q_t^{[R]})$ equals that site's $X$ coefficient, whereas the transposed other side has none, by the replacement rule. This avoids testing a formal infinite row against the vacuum.
* For $n\ge3$ the mixed difference of P §4 gives width at most $n$ for $F_t$. At width three the adjacent-neighbor test in (9) removes the mixed ends, and at width four (10)–(11) use the zero second entry of $Z_1(-1,1)^{\mathsf T}$ to remove them. For $n\ge5$ take the column space $Y$ of the leading $UD\,u\,UD$ rectangle with the interior indexing of P §6. It is **the same space at every position and time** because all factors $v^t w^s$ are nonzero. Thus (15) reads
$$
 E_R(z)Y=\mathcal S Y,
 \quad E_R(z)e_y=e_{y01}-z e_{y00},\qquad
 (\mathcal S a)(x)=[x_1=0](\mathcal T a)(x_{3:m+2}),
$$
where $m=n-5$ and $\mathcal T$ is the open hard-square transfer on $m$ sites. P §3 (6) for the **one-element permutation** gives $Y=0$. This is the only use of the permutation lemma, on a finite index set. Reflection, which changes $w$ to $w^{-1}$, removes the opposite orientation.
* By (11) this eliminates the wider mixed arrays; (9) and the final $U,U$ projection in P §5 eliminate the remaining leading coefficients including $X,X$. These tests are local and use neither a cyclic summation nor a vanishing scalar. This contradicts maximality and proves (1).

## Polynomial inversion and stability

In the ring
$$
 \mathbb C[z,z^{-1},(1+z)^{-1},w,w^{-1},v]
$$
the maximal column minors of $A$ generate the unit ideal. Otherwise a maximal ideal containing them would give a complex point contradicting (1), by the weak Nullstellensatz applied with auxiliary variables for inverses. For each square row selection $S$ of full column size,
$\operatorname{adj}(SA)S A=\det(SA)I$.
Take the combination realizing 1. This constructs a polynomial left inverse $H$ in the indicated ring. It is effective even without a degree estimate: successively bound both exponents of spatial shifts, positive temporal exponents, the Laurent degrees in $z$ and the power of $1+z$ in a common denominator, then solve linear coefficient equations. Existence guarantees termination.

Substitute the actual shifts. The coefficient rules for the residual on the cycle agree with wrapping the line stencil, since no padded word reaches half the circumference. Wrapping the inverse may add terms at the same site, which only reduces the bound by the sum of absolute values. The identity $HA=I$ therefore reconstructs each time from its present and finitely many future errors. Clearing denominators and bounding the finitely many remaining coefficients on the annulus proves the estimate by the triangle inequality for shifts. This also bounds spacetime $\ell^p$ errors for two-sided arrays with finite norm. The argument uses a homogeneous activity throughout and leaves the best stencil size and the optimal order at $-1$ undetermined.

## Checks and disclosure

Run `python -B check.py`. The standard-library test constructs the moving symbol modulo 1009. It probes nonconstant modes through range five and checks that two modes survive in the homogeneous exceptional fiber. It does not replace (1). See the [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with research, derivation, checks and writing. Grades assigned to earlier work do not apply to this note.
