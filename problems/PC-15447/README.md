# PC-15447 · A factorial rare-region obstruction in the Gaussian spin glass

Consider the nearest-neighbor EA model with independent standard Gaussian bonds in free boxes of the cubic lattice. Put $x=\beta h$ and write $a_m(J)=[x^m]\log Z_\Lambda(x)$ for the coefficient in the **total** pressure with a uniform field. At every fixed $\beta>0$, including the high-temperature regime, I obtain
$$
 \liminf_{\Lambda\uparrow\mathbb Z^3}
 \frac{\operatorname{Var}_J(a_m(J))}{|\Lambda|}
 \ \ge\ (m!)^2 e^{-C_\beta m},\qquad m=8^j,\quad j\ge1 . \tag{1}
$$
Consequently the centered pressure per square root of volume admits no exponential-in-order uniform mean-square Taylor bounds even in the thermodynamic liminf. The lower bound comes entirely from terms involving distinct sites. The block estimate also holds in absolute first moment for individual mixed responses.

This is partial progress on the rare-region mechanism. The question concerns the **first disorder moment per volume**. In fact the part isolated in (1) has identically zero disorder mean, which makes the limitation particularly explicit. No conclusion about analyticity of that mean follows from a variance divergence. See [Pei, Open Problem 9.19](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf) for the distinction between expected rare-region behavior and established results.

## 1. The gauge component of highest order

Write $U_J(S)$ for the joint cumulant at zero field with one spin at each site of a set $S$. Introduce independent signs $\epsilon_i$ on the sites and replace $J_{ij}$ by $J_{ij}\epsilon_i\epsilon_j$. This leaves the law of the disorder unchanged. At fixed $J$ the new pressure is the old one in site fields $x\epsilon_i$. By multilinearity, for $|S|=m$, the Fourier coefficient of its order-$m$ Taylor coefficient on $\prod_{i\in S}\epsilon_i$ is exactly $U_J(S)$. All $m!$ orderings cancel the factorial, and even one repeated site makes this character impossible. Therefore
$$
 \operatorname{Var}_J(a_m)\ \ge\
 \mathbb E_J\operatorname{Var}_\epsilon(a_m(J^\epsilon))
 \ \ge\ \sum_{|S|=m}\mathbb E_J U_J(S)^2. \tag{2}
$$
We use only translates of a solid cube of side $L=2^j$. At fixed $m$ there are asymptotically $|\Lambda|$ such translates even if they overlap. Orthogonality in (2) removes any need for independence between cubes.

## 2. A tree which can transmit a high derivative

Let $T$ be a nearest-neighbor tree on the cube rooted at $o$. For each edge toward a child let $s_e$ be the number of vertices below it, including the child. For positive dimensionless couplings $K_e$ set $t_e=\tanh K_e$. Then at zero field
$$
 |U_T(S)|\ \ge\
 (m-1)!\,[z^{m-1}]\tan z \ \prod_e t_e^{s_e}. \tag{3}
$$
Here $S$ is the whole cube. To prove this, differentiate the root magnetization in all other fields, each once. Put imaginary fields $i z_i$ on those sites, zero field at the root, and divide the magnetizations by $i$. The bottom-up recursion starts with $\tan z_i$. Incorporating a child with value $b$ into the current value $a$ replaces $a$ by
$$
 (a+t_e b)/(1-a t_e b).
$$
This follows by summing the two child-spin weights, or by the hyperbolic addition formula. All series coefficients are nonnegative, since $\tan' z=1+\tan^2 z$. A factor $t_e^p$ always accompanies at least degree $p$ in the child subtree variables. For the square-free coefficient this forces $p\le s_e$. Setting every $t_e$ to one collapses the recursion to the tangent of the sum. This proves (3), including the alternating sign from imaginary substitution. The coefficient of $z^{2k-1}$ in $\tan z$ is at least $3^{1-k}$: the derivative recurrence has $k-1$ positive products for $k\ge2$ and $(k-1)/(2k-1)\ge1/3$.

There is a tree with
$$
 \sum_e \log^2(2+s_e)\le C m . \tag{4}
$$
Recursively split a cube into eight octants, construct their trees and connect their eight corners nearest the common center by a tree of seven edges on the central unit cube. The diameter satisfies $D_L\le 2D_{L/2}+7$, so $D_L\le7(L-1)$. For a rooted version, root each octant at its central corner except that the octant containing the global root is rooted at that root. On joining, only the path in the latter octant to its central corner and the seven joining edges can acquire larger descendant counts. Thus the maximum cost over roots satisfies
$$
 C_L\le8C_{L/2}+C L\log^2(2+L^3).
$$
Divide by $L^3$ and sum the convergent dyadic series. The construction concentrates expensive nearly rigid edges on sparse connections between scales.

On the event
$$
 1+\log(2+s_e)\le\beta J_e\le2+\log(2+s_e)
$$
for the tree and $0\le\beta J_e\le1$ for every other edge inside $S$, the probability cost is at most exponential in $m$ in the sense that the probability is at least $e^{-C_\beta m}$. Indeed each Gaussian interval costs at most $C_\beta[1+\log^2(2+s_e)]$ in negative log probability. Also $-s_e\log t_e$ is bounded by an absolute constant since $-\log\tanh u\le 3e^{-2u}$ for $u\ge1$.

First disconnect all edges leaving the cube. By (3) and **ferromagnetic** monotonicity of the alternating Ursell function on this isolated cube, adding the other internal edges does not decrease the magnitude. The precise input is [Camia, Jiang and Newman, corrected Theorem 1](https://arxiv.org/pdf/2611.09151), with statement also in [the original paper](https://arxiv.org/pdf/2207.12247). The correction matters because an intermediate inequality in the original proof was invalid. We obtain
$$
 |U_{J,\mathrm{cut}}(S)|\ge m! e^{-Cm}. \tag{5}
$$
No monotonicity across bonds of either sign or in the exterior is assumed.

## 3. Removing the artificial cut

There are $b\le6L^2$ boundary bonds. Freeze all other couplings including the arbitrary exterior. With $y_e=\tanh(\beta J_e)$ on the boundary, the tilt from the disconnected zero-field measure is proportional to $\prod_e(1+y_e\sigma_i\sigma_j)$. Write $D(y)$ for its expectation in that measure. Each moment is a multiaffine polynomial divided by $D$. Consequently
$$
 U_J(S)=P(y)/D(y)^m,\qquad
 \deg_{y_e}P\le m,\qquad P(0)=U_{J,\mathrm{cut}}(S).
$$
This follows term by term in the moment-cumulant formula. On the cube $|y_e|\le 1/m$ one has $0<D(y)^m\le e^b$. The density of each $y_e$ is bounded below by a positive $\beta$-dependent constant there.

For normalized uniform measure on $[-1/m,1/m]$, evaluation of a polynomial of degree at most $m$ at zero has an integral kernel bounded in absolute value by $(m+1)^2$. Indeed the rescaled Legendre polynomials, normalized by $\sqrt{2j+1}$, yield the reproducing kernel. The usual Legendre bound $|P_j(x)|\le1$ on the unit interval in absolute coordinates follows from the integral average of $(x+i\sqrt{1-x^2}\cos t)^j$ on $0\le t\le\pi$, or by summing its generating series. Tensorizing and inserting the density lower bound gives
$$
 \mathbb E_{\partial S}|U_J(S)|
 \ \ge\ \left(\frac{c_\beta}{m(m+1)^2}\right)^b
 |U_{J,\mathrm{cut}}(S)|.
$$
Since $b\log m=O(m^{2/3}\log m)=O(m)$, (5) and the probability of the internal event imply
$$
 \mathbb E_J|U_J(S)|\ge m! e^{-C_\beta m}
$$
uniformly in the enclosing box. Squaring by Jensen and inserting in (2) proves (1). The boundary integral avoids any requirement of exponentially tiny interactions at every boundary bond.

## 4. What cancels

For any nonempty distinct-site set the random sign character has mean zero. At order $2k$ the mean coefficient sees only tuples in which every site occurs evenly, hence at most $k$ distinct sites. In particular simply counting large connected responses, even at factorial size and even at every positive temperature, misses the parity sector of the desired singularity. The bounds here quantify that obstruction. They do not exchange a high-order derivative with any infinite-volume limit, nor establish a lower bound on the even-multiplicity sector.

## Reproduction

Run `python -B -I -X utf8 check.py` with the standard library. The script tests the octant tree and its cost, checks (3) using exact subset cumulants on a cube and verifies the highest gauge character against direct enumeration with signed couplings and a boundary bond. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
