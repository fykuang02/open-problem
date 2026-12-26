# PC-11830 · String-length cost, a weak-field crossover and leakage of the true minimizer

[Physics Commons PC-11830](https://openrsi.foundation/openrsi-physics/commons/p/PC-011830/) · Partial result

Use the Hamiltonian in the question, with $g>0$ fixed (its sign can be changed by a product of $Z$ rotations), $h\ge0$. All operator norms below are normalized Hilbert–Schmidt unless otherwise indicated. Write $D O=i[H,O]$, $\lambda_N=\min\|DO\|^2$ on normalized, traceless Hermitian operators supported in $N$ sites. We can use the infinite chain, since this variational problem is unchanged as soon as the two outside sites are distinct and distant ends do not interact with the block.

I obtain two different kinds of control.

1. In the full **quadratic Majorana subspace** the squared minimum $\lambda_N^{(2)}$ obeys for sufficiently large $N$, up to positive factors depending only on $g$,
$$
\lambda_N^{(2)}\asymp_g
\begin{cases}
 N^{-4}&0\le h\le N^{-5/2},\\
 h^{4/3} N^{-2/3}&N^{-5/2}\le h\le N^{-1},\\
 \min(h^2,1)&h\ge N^{-1}.
\end{cases} \tag{1}
$$
At any fixed positive $h$, a normalized sequence with vanishing commutator must even stay a **positive distance** from this subspace. The mechanism is the field cost along the interior of a Jordan–Wigner string.
2. For the **unrestricted minimizer**, I bound the fraction of the initial motion escaping the block by the relative decrease of $\lambda$ on adding a site. In particular if $\lambda_N\sim aN^{-k}$ with $a>0$, $k>2$, then for every positive $t=t_N=o(N)$,
$$
1-\langle O_N,O_N(t)\rangle\sim\lambda_N t^2/2,\qquad
\|(1-P_N)O_N(t)\|^2=o(\lambda_N t^2), \tag{2}
$$
where $P_N$ projects onto operators within the original block. The entire leading loss of autocorrelation on these scales then comes from motion **inside** the block.

The power law in (2) is a hypothesis on the full minimum. Equation (1) neither determines it nor asserts optimality of quadratic operators at $h=0$.

## 1. The restricted problem

In Pauli strings the quadratic space consists of all $X_j$ and
$A_j X_{j+1}\cdots X_{l-1} B_l$ for $j<l$, $A,B\in\{Y,Z\}$. Write $Q$ for a normalized member. Under global $X$ inversion, $Q$ and its zero-field derivative are even, and its longitudinal derivative is odd. Thus the squared costs add. In the longitudinal derivative each $X$ or $Y$ in a string gives a factor of magnitude two and is replaced by $Y$ or $X$. All images from all choices are distinct. The support interval persists, and for length greater than one an interior replacement is recognized by the unique interior $Y$, an endpoint replacement by the endpoint $X$. Consequently

$$
\|DQ\|^2=\|D_0Q\|^2+4h^2\sum_w |Q_w|^2 n_{XY}(w),\tag{3}
$$

where $D_0$ uses $h=0$ and $n_{XY}$ counts $X,Y$. Define $\ell$ as the mean interval length under weights $|Q_w|^2$, so the sum is at least $\ell-2$. It also exceeds or equals the total weight except for strings $Z_j Z_{j+1}$.

### A two-coordinate uncertainty bound

Use Majoranas $a_j=(\prod_{r<j}X_r)Z_j$, $b_j=(\prod_{r<j}X_r)Y_j$, starting at a common left endpoint outside the block. Products of two have no left tail. Put $\gamma=(\ldots,a_j,b_j,\ldots)$ and identify $Q$ with a real antisymmetric matrix $M$ by $Q=(i/2)\sum_{a,b}M_{ab}\gamma_a\gamma_b$. The zero-field Hamiltonian matrix $A$ has entries $A_{a_j b_j}=g$, $A_{a_{j+1}b_j}=1$ and their antisymmetric partners. These follow from $i a_j b_j=X_j$, $i b_j a_{j+1}=Z_jZ_{j+1}$. The Majorana anticommutator gives

$$
\|Q\|^2=\|M\|_F^2/2,\qquad \|D_0 Q\|^2=2\|[A,M]\|_F^2 .
$$

In particular the zero-field generator has norm at most $4(g+1)$ on this space. Extend $M$ by zeros and Fourier transform with phases $e^{-i(pj+ql)}$ on its site indices. Acting on the two indices, the commutator is the sum of the two single-index actions of $A$, since $A^T=-A$. The symbol has eigenvalues $\pm i E(p)$, $E(p)=|g+e^{ip}|$. The smallest singular value of the sum is $|E(p)-E(q)|$, bounded below by
$c_g|\sin((p+q)/2)\sin((p-q)/2)|$ by taking the difference of squares.

Normalize the transformed squared Frobenius weight to a probability using Parseval. The region $|\sin((p+q)/2)|\le\epsilon/N$ has mass at most $C\epsilon$. Indeed at each $q$ the transform in $p$ uses at most $N$ frequencies, giving the bound by Cauchy–Schwarz. To bound the mass for $|\sin((p-q)/2)|\le\epsilon/\ell$, discard entries with $|j-l|>64\ell$. Their norm fraction is at most $1/8$ by the length moment. On fixing $p+q$ modulo $2\pi$, the remaining function of $p$ has at most $129\ell$ frequencies $j-l$. The region on each such circle has length $O(\epsilon/\ell)$, so its norm fraction for the full transform is at most $1/8+C\sqrt\epsilon$. Choose $\epsilon$ small enough that at least half the mass avoids both strips. We obtain

$$
\|D_0Q\|^2\ge c_g/(N^2\ell^2). \tag{4}
$$

There is a second lower bound $c_g\min(h^2,1)$. For a pure combination of nearest-neighbor $ZZ$ terms, the zero-field commutator norm is $2\sqrt2 g$ times its norm, by orthogonality of the $YZ,ZY$ outputs. If $Q$ is sufficiently close to that span, the bounded generator above gives a positive lower bound. Otherwise use (3). For $\ell\ge4$ combine (4) with $2h^2\ell$ and minimize over $1\le\ell\le N$. For shorter strings (4) already gives order $N^{-2}$ or larger. Together these prove the lower estimates in (1).

### Matching trial states

Let $1\le m\le N/8$. Take a scalar symmetric matrix on sites

$$
K_{jl}= f((j+l)/(2N)) u((j-l)/m)
$$

tensored with identity on the two Majorana types. Use fixed smooth nonnegative bumps, $f$ supported in $(1/3,2/3)$ and positive around $1/2$, $u$ even and supported in $(-1,1)$ and positive around zero. Set $M=AK+KA$. It is antisymmetric, supported within the block for sufficiently large $N$, and has squared norm comparable to $Nm$. For the lower estimate the $a,b$ entries include $2gK_{jl}$ plus nonnegative shifted entries, and $\|K\|_F^2\asymp Nm$. Now

$$
[A,M]=[A^2,K],\qquad A^2=-(1+g^2)I-g(S+S^{-1}),
$$

where $S$ is a one-site shift. The commutator with $S+S^{-1}$ takes the difference between shifting the first index both ways and shifting the second both ways. This factors into the difference of $f$ at offsets $\pm1/(2N)$ times the difference of $u$ at offsets $\pm1/m$. Each entry is $O(1/(Nm))$ and there are $O(Nm)$ entries. Normalizing and applying (3) bounds the cost by

$$
 C_g\left(N^{-2}m^{-2}+h^2m\right).
$$

Use $m$ comparable to $(Nh)^{-2/3}$ clipped to $[1,N/8]$, taking $N/8$ at $h=0$. For $h\ge1$ take one $ZZ$ instead. This proves (1).

### Distance from quadratic operators

Write an unrestricted normalized $O=Q+R$ by orthogonal projection to the quadratic space, without normalizing $Q$. Let $\mathcal F$ consist of the longitudinal images in (3), and weight the projection onto each such word of length $d$ by $d^{-1/2}$. Denote the resulting map by $W$. Then

$$
\|WDQ\|\ge c h\|Q-Q_{ZZ}\|,\qquad
\|WDR\|\le C_g(1+h)\|R\|. \tag{5}
$$

Here $Q_{ZZ}$ denotes the nearest-neighbor $ZZ$ part. The first bound holds since $n_{XY}/d\ge1/3$ away from that part. For the second, each output row of length $d$ receives at most $C d$ local commutators. Cauchy–Schwarz absorbs this factor into the squared weight. Each input in $R$ contributes to only a bounded number of such rows, as can be seen as follows.

* A $Z$ action preserves the interval. If both endpoints belong to $\{Y,Z\}$, a nonquadratic input of length greater than one has interior defects relative to all $X$. To reach an image with one interior $Y$ by an interior action, one of at most two interior $Y$ sites must change. If an endpoint is $X$, an interior action cannot yield the required all-$X$ interior of an endpoint image unless it removes the sole $Y$ there. Endpoint actions always have at most two choices.
* A nonzero $X$ or $ZZ$ commutator producing such a row has an input with only a bounded number of sites other than $X$ in its support interval. Indeed the output has at most three, and the action modifies at most two neighboring sites and can extend either end by at most one. Thus only boundedly many transverse fields or bonds fail to commute. Single-site cases have bounded counts as well.

This proves (5). Project also onto neighboring $YZ,ZY$. The zero-field action on $Q_{ZZ}$ is entirely there, with norm $2\sqrt2 g\|Q_{ZZ}\|$. The rest of $Q$ costs at most $4(g+1)\|Q-Q_{ZZ}\|$ in that projection by parity. The contribution from $R$ is at most $C_g(1+h)\|R\|$ by the same row and column count for bounded lengths. Thus for $h>0$,

$$
1\le C_g(1+h^{-1})\left(\|DO\|+(1+h)\|R\|\right).
$$

In particular at fixed positive field the true minimizer cannot approach the quadratic space. To see $\lambda_N\to0$ directly, weight the local energy terms $-Z_j Z_{j+1}+g X_j+hZ_j$ by a smooth envelope supported strictly inside the block on scale $N$, then normalize. Only adjacent energies have nonzero commutators, each proportional to a distinct $Z_jY_{j+1}$. The differences of weights cost $O(1/N)$ each and the unnormalized squared norm is of order $N$. This gives $\lambda_N=O_g(N^{-2})$.

## 2. Leakage for the unrestricted variational problem

Write $O=O_N$, $\lambda=\lambda_N$, $\Delta=\lambda_N-\lambda_{N+1}\ge0$. At the right edge put $B=i[Z_N,\cdot]$, $V=BO$, $b_R=\|V\|^2$, and define $b_L$ by reflection. Then

$$
\|(1-P_N)DO\|^2=b_L+b_R,\qquad
 b_R\le C_*^2\sqrt{\lambda\Delta},\quad
 C_*=(1+2(g+h+3))(1+1/(2g))+2 . \tag{6}
$$

The same estimate applies on the left. The minimum is positive. Indeed a strictly local conserved operator must commute with the boundary $Z$ by its exterior commutator. Its edge factors are then $I,Z$ and the transverse field forces the $Z$ part to vanish by inspecting the $Y$ component. Strip edges repeatedly.

For a traceless test operator $T$ in the enlarged block, the positive form $\langle D\cdot,D\cdot\rangle-\lambda_{N+1}\langle\cdot,\cdot\rangle$ gives, if $T$ is orthogonal to $O$,

$$
|\langle T,D^2 O\rangle|\le\sqrt\Delta\,\|DT\|. \tag{7}
$$

Let $D_i$ be the derivative generated by the open internal Hamiltonian of the $N$ sites. Then $\|D_i O\|\le\sqrt\lambda$. Project $D^2 O$ onto terms with identity on the left exterior and either $Y$ or $Z$ on the right exterior. The respective coefficients are

$$
 -2g V,\qquad -D_i V-BD_i O .
$$

Indeed the first derivative has exterior term $-V Z_{N+1}$ and the new transverse field rotates its $Z$ into $2gY$. The boundary interaction acting twice removes that exterior $Z$. For $T=U Y_{N+1}$ or $U Z_{N+1}$ one has $\|DT\|\le\|D_i U\|+c\|U\|$, $c=2(g+h+3)$, counting the left, connecting and right bonds.

Split $V$ by the singular frequencies of the skew-adjoint $D_i$ into $V_\le,V_>$ at threshold $\Lambda\ge1$. For the $Y$ test choose $U=V_\le$. For the $Z$ test choose $U=D_i^{-1} V_>$ with inverse on the high subspace. Then $|\langle U,D_i V\rangle|=\|V_>\|^2$ in the latter test by skew-adjointness. Equation (7) gives

$$
2g\|V_\le\|\le(\Lambda+c)\sqrt\Delta,\qquad
\|V_>\|\le(1+c/\Lambda)\sqrt\Delta+2\sqrt\lambda/\Lambda .
$$

Choose $\Lambda=(\lambda/\Delta)^{1/4}$, or let it diverge at zero gain. This proves (6). In particular $\Delta/\lambda=o(1)$ suffices for a vanishing leakage fraction of the initial derivative.

### Finite times

Assume now the power law preceding (2). Uniformly for $0\le s\le t=o(N)$, the average $W_s=(O+O(s))/2$ can be replaced by an operator supported in a block of $N+o(N)$ sites with errors $o(\lambda)$ both in norm and in derivative norm. Here are details to avoid using a possibly exponential operator norm of $O$.

Use the orthonormal Pauli basis and split the operator-space evolution into a part preserving each support interval and a part changing its endpoints. A nearest-neighbor term can move an endpoint by at most one site. Only the two bonds at or just inside each endpoint can change the interval. Between sectors the maps have norm at most two per bond, and the off-diagonal block matrix has bounded block row and column degree. Its norm is therefore bounded by an absolute constant $a$ by Cauchy–Schwarz. The block-diagonal part is skew-adjoint, even when its norm is large. In its interaction picture the ordered expansion through time $s$ gives a tail bound $\sum_{m\ge r}(as)^m/m!\le e^{eas-r}$ on the norm outside a padding of $r$ sites per side. This can be proved on open chains of arbitrary size before taking the infinite-volume limit. On shells with minimal padding $r$ the full derivative has norm at most $C_{g,h}(N+2r+2)$ times the shell norm by summing local commutators. Thus truncating beyond $\lceil eat+(k+6)\log N\rceil$ has both claimed errors by summing over shells. Orthogonal truncation preserves tracelessness.

Writing $N'$ for the padded length, the variational principle yields

$$
\lambda-\tfrac14\|DO(s)-DO\|^2
=\|DW_s\|^2\ge\lambda_{N'}\|W_s\|^2-o(\lambda).
$$

Here $\lambda_{N'}/\lambda\to1$ and $\|W_s\|^2=1-\|O(s)-O\|^2/4\ge1-t^2\lambda/4\to1$. Thus uniformly $\|DO(s)-DO\|=o(\sqrt\lambda)$. Integration gives $O(t)-O=tDO+o(t\sqrt\lambda)$. Equation (6) now proves (2).

For an exterior site $j$, the sum of the three squared local Pauli commutators equals eight times the squared weight of strings nontrivial there. It is at most eight times the escaping weight in (2). At the immediately adjacent right site the coefficient of $t^2$ in this sum is exactly $8b_R$. The autocorrelation alone counts both internal and escaped motion. In the window of (2) the leading internal motion is the rotation generated by the open block Hamiltonian in the sense that $O(t)-O=tD_iO+o(t\sqrt\lambda)$. No estimate of the later delocalization time follows from this argument.

## Context and checks

[Izotova, especially Sec. X](https://arxiv.org/pdf/2302.07995) asks how to separate apparent slow spreading from loss of autocorrelation. The bounds here concern individual local minimizers. They do not apply automatically to spatial sums of their translates. The actual crossover of the unrestricted minimum and its large-time delocalization exponent remain open.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [code](check.py) builds Pauli commutator matrices including both external bonds. It tests the exterior $Y$ coefficient and the gain bound for the full minimum through the step from four to five sites. It independently checks the exact diagonal longitudinal cost and computes restricted minima through 20 sites. The [output](check_output.txt) checks finite identities and illustrates the trial scales without fitting a limiting exponent. [Research log](log.md)

## Related submissions

Our [PC-12374, #7527](https://github.com/OpenRSI-Foundation/physics-commons/issues/7527) used local Pauli expansions for a thermalization diagnostic. Here I study the actual commutator minimum and its spreading in a different model setting.
