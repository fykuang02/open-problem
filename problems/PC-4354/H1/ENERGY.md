# A surface bound for exact particle numbers

Use both spin species and fix only the total count. Let $E_L(m)$ be the minimum on the periodic square with $m$ particles, $V=L^2$, $L\ge4$. Write $e_L^{\rm co}$ for the lower convex envelope of the points $(m/V,E_L(m)/V)$. We prove
$$
 0\le E_L(m)-V e_L^{\rm co}(m/V)\le 32L+8. \tag{1}
$$
No finite-size convexity, unique ground state or clustering is assumed.

## Two copies with one unresolved rectangle

At a point of the envelope, choose contact counts $a\le m\le b$ and a common supporting slope $\lambda$. The two contact states minimize $K_\lambda=H-\lambda\mathcal N$ on the entire Fock space. Write $\Omega_L(\lambda)=\min K_\lambda$. If a contact equals the target the claim is immediate. Keep all periodic edges until their endpoints are separated. The hopping on an undirected bond including both spins has norm at most 2.

Maintain two identical active rectangles with counts $a\le m'\le b$. Initially $m'=m$. Bisect a longer side into floor and ceiling halves. Delete all bonds between the two smaller rectangles in each copy, including the wrap cut whenever the split direction still spans a full period. Count both cuts in the length. Each fragment retains every edge internal to it, so it can be a cylinder. This costs at most four times the cut length for the sum of the two energies. The bottom at a fixed count for a disconnected sample is the minimum of the sums of the two canonical energies over all splittings of this count. This follows by the orthogonal sum over local counts and the fermionic tensor product for even Hamiltonians. Choose such minimizers and denote the splits by $a_1+a_2=a$ and $b_1+b_2=b$.

* If $b_1+a_2\ge m'$, freeze rectangle 2 with counts $a_2,b_2$ in the first and second output layers. Continue in rectangle 1 with $a_1\le m'-a_2\le b_1$.
* If $b_1+a_2<m'$, freeze rectangle 1 with counts $b_1,a_1$ in the two layers. Continue in rectangle 2 with $a_2<m'-b_1\le b_2$.

This choice needs no ordering of the two counts on the frozen piece. Each piece is used once across the layers. At a single site choose counts $m'$ and $a+b-m'$, both between 0 and 2. The total number is unchanged. At most one extra double occupation could be created, costing at most 8.

After each pair of cuts the longest side is at most the ceiling of half its previous length. In fact the first cut shrinks a longest side, and if the other side still exceeds that bound it must be cut next. Thus the sum of ordinary cut lengths on the one active path is at most
$$
 2\sum_{j=0}^{\lceil\log_2 L\rceil-1}\lceil L/2^j\rceil \le 6L .
$$
On the single active path each direction incurs an extra wrap cut at most once, of length at most $L$. Rejoin both layers on the periodic square using product states with definite fragment counts. Every reinserted edge joins different fragments, so its hopping has zero expectation.

The total cost is at most $4(6L+2L)+8$. This gives (1) since the second output layer has energy at least $\Omega_L(\lambda)$, and $\Omega_L(\lambda)+\lambda m=Ve_L^{\rm co}(m/V)$.

## Infinite volume

Put $g_L(\nu)=\Omega_L(\nu)/V$. Tile a large square of side $R$ by full $L$-squares and leftover strips, remove bonds between tiles, and close the full tiles periodically. Up to $O_L(R)$ exceptional bonds this changes at most $4R^2/L$ bonds. The strips have $O_L(R)$ sites and bounded energy per site for fixed $\nu$. It follows that $\limsup_{R\to\infty}|g_R(\nu)-g_L(\nu)|\le 8/L$. Sending $L$ to infinity proves existence of $g(\nu)$, with $|g_L(\nu)-g(\nu)|\le8/L$ for **every** real $\nu$. Taking the supremum after adding $\nu n$ gives
$$
 e(n)=\sup_\nu (g(\nu)+\nu n),\qquad
 |e_L^{\rm co}(n)-e(n)|\le 8/L,\qquad 0\le n\le 2.
$$
The finite duality here is the supporting-line formula for a polygon. Uniform convergence and (1) identify $e$ with the exact canonical limit, including along varying counts with convergent density. Also $g(\nu)=\min_{n\in[0,2]}(e(n)-\nu n)$ by uniform convergence. In particular for $\rho=7/8$, $\mu\in\partial e(\rho)$ and $N=\rho V$,
$$
 0\le d_\mu:= E_L(N)-\mu N-\Omega_L(\mu)\le 48L+8. \tag{2}
$$
For any real $\nu$, $d_\nu/V$ converges to $r_\nu=e(\rho)-\nu\rho-g(\nu)$ with absolute error at most $48/L+8/V$.

## An elementary range for the slopes

The particle-hole map on both spins on even tori gives $e(2-n)=e(n)+8(1-n)$. Hence $4\in\partial e(1)$ and each supporting slope below half filling is at most 4. Dropping the positive interaction and filling all negative hopping levels gives $e(n)\ge-16/\pi^2$. At $n=1/2$ the one-spin sea has no interaction and gives $e(1/2)\le-8/\pi^2$. Indeed the negative part of $-2(\cos k_x+\cos k_y)$ integrates to $-8/\pi^2$ with normalized Haar measure, by symmetry and $\cos x+\cos y=2\cos((x+y)/2)\cos((x-y)/2)$. The doubled half-angle variables modulo $2\pi$ are Haar distributed and $|\cos|$ has period $\pi$. Zero modes can fill the boundary. The chord from $1/2$ therefore gives
$$
 -64/(3\pi^2)\le\mu\le4 . \tag{3}
$$
