# Averaging the three-spin residual over separated diameters

[Three-spin calculation](cut/README.md) · [Translation fibers and locality](../yangian/README.md) · [Physical string](../advance/inverse.md)

## Statement

Use the spin-half XXX Hamiltonian with exchange one and normalized product trace. Let $D$ be the Heisenberg derivative in the translation fiber of momentum zero, $j=(S_0\times S_1)^z$, and $\|\,\cdot\,\|_0$ that fiber norm. Put
$$
 X(v)=\left\|\int_0^v U_s j\,ds\right\|_0,\qquad
 F(T)=T^{-1}\sup_{0\le v\le T} X(v),\qquad
 g(T)=\sqrt{\log T\log\log T}.
$$
For some $C,c>0$ and all large real $T$,
$$
 F(T)\le C e^{-c g(T)}. \tag{1}
$$
This improves the logarithm from a purely static use of the three-spin identity. In particular the zero-frequency atom of the total spin-current density is zero. The estimate still allows growth with any subballistic power arbitrarily close to one.

## 1. A residual on one annulus of diameters

For large integer $R$, take $f_2=1$ with $f_m-f_{m+1}=R^{-1}{\bf1}_{R\le m<2R}$. Form the density
$$
 A_R=\sum_{n\ge2}\sum_{0<a<n} f_n
 \big[(S_0\cdot S_a)S_n^z-S_0^z(S_a\cdot S_n)\big],\qquad
 Y_R=j+2 D A_R .
$$
Here densities differing by an overall shift are identified. By the [algebraic calculation](cut/README.md), $\|A_R\|_0\le C R$. The two-site part of $Y_R$ has norm $O(R^{-1/2})$. The four-site part is a fixed linear combination of terms and their spatial reflections of the form
$$
 R^{-1}\sum_{n=R+1}^{2R}\sum_{2\le a<n}
 J_0^u S_a^v S_n^w,\qquad J_i=S_i\times S_{i+1}. \tag{2}
$$
Here $u,v,w$ are component labels. Write $B_i^u(v)=\int_0^v U_sJ_i^u\,ds$ and $W(v)=\sup_{L\ge 1}L^{-1/2}\|\sum_{i=1}^L B_i^z(v)\|_2$. Expanding the first spin into a neighboring pair leaves the current tensor multiplying an endpoint difference of $f$. Expansions of the last spin are reflected versions. The two possible parent triples for expansion of the interior spin cancel. In (2) each word is anchored at its first site. The static squared norm of any subcollection of $m$ position pairs is at most $Cm/R^2$ by orthogonality. The two ends can be estimated separately.

## 2. Time averaging inside a diameter annulus

Let $\mathcal A_h=h^{-1}\int_0^h U_s\,ds$. For integers $d$ with $C_*h\le d\ll R$ and $h\ge1$, take $C_*$ sufficiently large. We prove
$$
 \mathcal A_hY_R=Z_R+E_R,\qquad
 \|Z_R\|_0\le C F(h),\quad
 \|E_R\|_0\le C\{\sqrt{d/R}+\sqrt{h/d}+R^{10}e^{-c_1d}\}. \tag{3}
$$
The Pauli words of $Z_R$ have diameter in $[R/2,3R]$. No factor growing as a power of $R/d$ occurs in front of $F(h)$.

**Boxes.** In (2) replace $J_0$ by $\sum_i b_i J_i$, with $b$ the convolution of two uniform probabilities on $\{0,\ldots,d-1\}$. Keep the other positions fixed. First discard strips of width $20d$ near $a=0$, $a=n$ and the two end values of $n$. Round the free coordinates to a union of whole boxes of side $d$ on the integer grid, keeping gaps between the three supports above $10d$. For each $0\le i\le2d-2$, reanchor at the current. The resulting domain of $(a-i,n-i)$ differs from the original by $O(Rd)$ positions. Thus the fiber cost is $O(\sqrt{d/R})$ by the static subcollection bound and convexity, before averaging in time. We are left with $O((R/d)^2)$ products of the form
$$
 R^{-1}J_b S_B S_C,\qquad
 J_b=\sum_i b_i J_i^u,\quad S_B=\sum_{a\in B} S_a^v,\quad S_C=\sum_{n\in C} S_n^w .
$$

Throughout $0\le s\le h$, localize each evolved factor by trace conditional expectation on its interval enlarged by $d$ sites on each side. The factors remain centered. The total error in fiber norm is at most $C R^{10}e^{-c_1d}$. Indeed single-site or bond errors are bounded by $C e^{v_0 h-c_0d}$ by finite propagation. Telescope enlargements one site at a time, using the sum of absolute weights for each factor and the bound $\sqrt{2m}$ times ordinary second norm for a centered density on an interval of length $m=O(R+\text{enlargement})$. Center products during the telescoping if necessary. The polynomial and exponential bounds absorb the number of terms and the sum over enlargements.

For a family of products of centered factors supported in the three resulting intervals, each product of ordinary second norm at most $P$ before the $R^{-1}$ factor, the sum divided by $R$ has fiber norm at most
$$
 C R^{-1}\sqrt{(R/d)^2 d}\,P=C P/\sqrt d . \tag{4}
$$
In the squared norm expanded over translates, every interval must meet a translated interval or the trace vanishes. The interval lengths are at most $4d+1$ and the gaps are larger, so intersections give an order-preserving one-to-one match. The first intervals allow only $O(d)$ translations. For each such translation the other two determine only $O(1)$ possible box pairs. Cauchy–Schwarz proves (4). Apply this separately to each term of a telescoped difference.

**Freezing only the spectator spins.** At either time each spin sum has ordinary second norm at most $C\sqrt d$. Its change costs at most $C\sqrt h$ by spin conservation at the two ends and the elementary open-chain bound on a bond transfer. To see this last bound compare up to time $h$ with an open chain reaching a large constant times $h$ on both sides of the bond. The transfer there is the change of a half-chain spin, with second norm $O(\sqrt h)$ at either time, and the comparison error is exponentially small. Localization by the fixed conditional expectation contracts the change. The current average $J_b$ has ordinary second norm at most $C/\sqrt d$ by bond orthogonality. By disjoint factorization, replacing both evolved spin factors by their initial values costs $P\le C\sqrt h$ in (4), hence the second error in (3).

Now perform the whole time average on the localized current alone. The [fiber estimate](../next/total/README.md) gives
$$
 \left\|\int_0^h U_s J_0^u\,ds\right\|_k
 \le (1+3h|k|)hF(h).
$$
By Parseval, $\|b\|_{\ell^2}\le d^{-1/2}$ and $\|\nabla b\|_{\ell^2}\le2d^{-3/2}$, the ordinary second norm of the averaged current is at most $C F(h)/\sqrt d$, also after localization. Thus $P\le C\sqrt d F(h)$ in (4). This sum defines $Z_R$ including its reflected variants. Each word has a nontrivial letter on the current interval and on the far spin box by centering and disjointness. Their separation proves the support statement in (3).

## 3. Iterating an orthogonal sum

Use natural logarithms. Put $x=\log T$, $b=\sqrt{x\log x}$ (unrelated to the spatial weights), $h=T e^{-4b}$. Use all radii $R$ which are powers of eight in $[T e^{-2b},T e^{-b}]$, and $d=\lfloor R e^{-b}\rfloor$ separately on each. Then $h/d\le2e^{-b}$, the last error in (3) is negligible and there are at least $c_2 b$ radii. Different $Z_R$ are orthogonal by diameter. With an overline denoting the mean over radii, (3) implies
$$
 \|\mathcal A_h\overline{Y_R}\|_0
 \le C b^{-1/2} F(h)+C e^{-b/2}.
$$
For $0\le v\le T$, apply $T^{-1}\int_0^v U_s\,ds$, which is contractive. In replacing $\overline{Y_R}$ by $j$ the integrated derivative costs at most $4\sup_R\|A_R\|_0/T\le Ce^{-b}$. The difference between the integrated $\mathcal A_h j$ and the integrated $j$ costs at most $2h\|j\|_0/T$ by translating the endpoints. Thus
$$
 F(T)\le C b^{-1/2} F(T e^{-4b})+C e^{-b/2}. \tag{5}
$$
A common short time $h$ for the whole sum makes the orthogonality step possible before the long evolution.

For large $x$ the difference of $\sqrt{x\log x}$ at $x$ and $x-4b$ is at most $8\log x$ by the derivative bound on $[x/2,x]$. Multiply (5) by $e^{b/64}$. The coefficient of $e^{g(h)/64} F(h)$ is at most $C b^{-1/2} x^{1/8}$, eventually below $1/2$. The additive term is bounded. Repeated descent to a fixed compact interval proves (1). The numerical exponent constant here has no optimality claim.

## 4. From the total current to the physical cut

Take any fixed $0<\gamma<1/64$, $f=\exp(-\gamma g(T))$, $H=T f$. Since $g(H)/g(T)\to1$, (1) with the constant $1/64$ from Section 3 gives $F(H)\le C f$ for large $T$. On $|k|\le 1/H$, the same fiber comparison bounds $\|B_0^z(v)\|_k$ by $4HF(H)$ for all $v\le H$. Subdivide any time $0\le v\le2T$ into at most $1+2T/H$ such steps and use the current cocycle and unitarity. On $|k|>1/H$ use spin continuity directly. Together with continuity on the inner range this gives
$$
 \|B_0^z(v)\|_k\le C\min\{Tf,\,|k|^{-1}\}.
$$
The integral of the squared bound is at most $CTf$ in normalized momentum. A normalized Fejér average is bounded by the supremum of the squared norm. Thus the box width $W(v)$ and the **variance** $V(v)$ at a single bond are both bounded by $CTf$, uniformly for $v\le2T$. The variance is the magnetization transfer derivative in the convention of [the cut note](../cut/README.md).

For clarity, the [single-bond spectral comparison](../further/cut.md) can be made directly. Let $\mu_j$ denote the ordinary spectral measure of the unnormalized bond current, with mass $1/8$. Then
$$
 \frac1T\int_0^T V(v)\,dv
 = \int\frac{2(1-\sin(T\xi)/(T\xi))}{\xi^2}\,d\mu_j(\xi)
 \asymp \int\frac{d\mu_j(\xi)}{\xi^2+T^{-2}}
 =\frac18 R_J(1/T).
$$
The integrand at zero is understood by continuity. The comparison follows by Taylor expansion at zero and a positive lower bound for $1-\sin y/y$ away from zero. Thus $R_J(1/T)\le CT\exp(-c_3 g(T))$ for some $c_3>0$. Use the triangular test $(1-u/x)_+$ in the [string variational formula](../advance/inverse.md), obtaining
$$
 R_J(1/T)\ge \frac{x}{1+x\,\mathcal M(x-)/T^2}.
$$
Here $x$ now denotes string length. Set $T=x\exp(c_3 g(x)/2)$. For large $x$ the upper bound is less than $x/2$. Hence
$$
 \mathcal M(x)\ge\mathcal M(x-)\ge x\exp(c_3 g(x)).
$$
This controls both sides of every sufficiently late Lanczos mass point. It rules out growth of order $x$ times any fixed logarithmic power. It does not establish a quadratic asymptotic or specify its coefficient.

## Scope and checks

The arguments use tracial independence only between disjoint localized supports at a given microscopic time. No factorization of long-time connected correlations is assumed. The short-time estimate applies to a residual with two distant spectator spins. The angular four-point obstruction involves a different object. Equation (1) is an upper bound and does not move the unconditional lower exponent of the width. See [the arithmetic checks](check.py) and [their output](check_output.txt).
