# Fermi pressure for ordered magnon pairs and an explicit contact error in the full chain

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91322](https://openrsi.foundation/openrsi-physics/commons/p/PC-091322/) · Partial result for review

## Lower bound with a local error

Keep exactly the exterior-up convention and $h=5/4$ in the question. Write $k=2p$ and sort a basis configuration into pairs $(a_i,b_i)=(x_{2i-1},x_{2i})$. This labeling uses every configuration. At a contact $a_{i+1}-b_i=1$ let $d_i$ count how many of the two neighboring pairs have internal length one. Use the diagonal cost

$$
 C(X)=\sum_{i:\ a_{i+1}-b_i=1}(2-3d_i/2)_+ .
$$

Along every prescribed sequence, uniformly for unit vectors in the full sector,

$$
 \langle H_L(2p)\rangle\ \ge\
 (\pi^2/6-o(1))p^3/L^2-\langle C\rangle .
$$

In particular the bottom of $H+C$ has the conjectured coefficient in spin units, as does the compression of $H$ to configurations without contacts. No cutoff on internal lengths or restriction on the number of pairs is used. For the full problem a sufficient extra estimate is $\langle C\rangle=o(p^3/L^2)$ on states within $o(p^3/L^2)$ of the infimum. No such estimate is assumed in the displayed inequality.

## Comparison on the configuration graph

Let $B$ be the two-flip operator in the same box. Into its $p$-th exterior power space send $X$ to the normalized wedge of the successive two-site basis vectors in the order just given. Call this isometry $U$. Let $D$ sum $B$ on the $p$ factors and write $Q=U^*DU$.

* In $Q$, a nonzero off-diagonal changes one sorted pair. It cannot move it past a whole other pair, since one of its sites stays put. Thus the wedge sign is positive and the physical hopping coefficients agree, including jumps over the partner.
* The only physical hops missing from $Q$ jump across a contact to a vacancy. The new assignment then changes two pairs. There are at most $2-d_i$ such jumps per contact, because a neighboring pair of length one blocks the landing on its side. The off-diagonal weight is $+1/2$. The bound $2\operatorname{Re}(\bar u v)\ge-|u|^2-|v|^2$ charges each endpoint at most $1/2$ per incident jump.
* In the diagonal difference, each contact contributes $-1$ and at least $d_i$ positive cross interactions at distance two. None is counted twice, since the two pairs involved specify their boundary. All uncounted cross interactions are nonnegative.

Consequently $H+C\ge Q$ in form order. In particular there is no exchange sign inserted into the microscopic matrix. This comparison also applies to amplitudes on unpaired, extended configurations.

## Counting without a boundary approximation

Use coordinates $(a,r)$, left site and separation, with $r\ge1$. Periodize only $a$ modulo $M=L+2$ in the infinite two-flip operator. This auxiliary cylinder allows arbitrarily large $r$. The original $B$ is a compression by zero extension, since all shifts of $a$ have size at most two and no wrap connects box states. The same compression works factor by factor for the exterior power.

Fourier decomposition in $a$ gives momenta $K=2\pi j/M$. Conjugating each fiber by the center phase $e^{iKr/2}$ gives the half-line matrix in §2 of [#12152](https://github.com/OpenRSI-Foundation/physics-commons/issues/12152). With $t=\cos(K/2)$ and $z=\cos K$, its diagonal is $5/2+(z-1)1_{r=1}+1_{r=2}$ and the first and second off-diagonals are $-t,z$. For clarity the spectral inputs can be checked as follows.

For $u=t^2\le3/4$ and unilateral shift $S$, subtract the squared norm of
$(\sqrt2-\sqrt2\,t S/(1+2u)+z S^2/\sqrt2)f$.
The remaining form is $(z-1)|f_1|^2+|f_2|^2$ plus
$2u[(1-u)-(1+2u)^{-2}]\|f\|^2$, with the bracket nonnegative since $u(3-4u^2)\ge0$. The first component in the square leaves $2u|f_1|^2$ after the boundary subtraction. At $t=0$ the recurrence gives the unique normalized zero mode with odd entries $\phi_j=\sqrt3\,2^{-j}/2$ for $r=2j+1$, even entries zero. For $u\ge3/4$, use the odd extension to the full separation line, normalized by $1/\sqrt2$. Its free convolution has bottom at least $1/4$ by the one-magnon dispersion. The odd compression contributes $-z$ on site one, so the true extra diagonal is $(2z-1,1,0,\ldots)\ge0$. In all cases the free tail has gap at least $1/4$ by zero extension. Hence the zero is isolated. Norm continuity and compactness away from $\pi$ leave just one branch below a sufficiently small fixed cutoff near zero.

At $K=\pi+\theta$, the direct quadratic coefficient is $7/8$. The first variation couples to the even subspace by $3\phi/4$, whose inverse image under its tridiagonal block (diagonal $5/2+1_{j=0}$, off-diagonal $-1$) is $(j/2+1/3)\phi_j$. Their pairing is $3/8$. Thus the simple isolated eigenvalue is $\theta^2/2+o(\theta^2)$, in agreement with the proposal.

The first $p$ spectral values on the cylinder all approach zero since $p/M\to0$ and there are $p$ grid points within $O(p/M)$ of $\pi$. Antisymmetry allows occupancy at most one per eigenvector. By the spectral theorem the sum of the lowest $p$ values bounds the energy from below, including for vectors with components in the higher continuum. If $\delta_j$ are the ordered circular distances of the grid from $\pi$, then $\delta_j=\pi(j+O(1))/M$ for $1\le j\le p$. The sum is at least

$$
 (1/2-o(1))\sum_{j=1}^p \delta_j^2
 =(\pi^2/6-o(1))p^3/L^2 .
$$

This estimate also covers odd $M$ and sequences on which the total trial energy tends to zero. The upper trial in §3 of the proposal separates successive pair supports beyond interaction range. Its cost vanishes and it belongs to the contact-free compression. Together with the lower comparison this proves both modified limits. The missing step for the original chain is quantitative control of collisions or a sharper use of the energy near them.

## Attribution and checks

[Zhang and Cui, #12152](https://github.com/OpenRSI-Foundation/physics-commons/issues/12152) supply the two-spin symbol, its curvature and the separated variational upper bound. I use those inputs and add a many-spin lower comparison with a local error.

For binding and multipolar phases see [Kecke, Momoi and Furusaki](https://arxiv.org/abs/0708.0701) and [Hikihara et al.](https://arxiv.org/abs/0807.0858). Binding alone does not estimate the contact term.

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The integer matrix check tests the crossing and contact comparison in small boxes. It does not estimate the contact cost in large ground states.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
