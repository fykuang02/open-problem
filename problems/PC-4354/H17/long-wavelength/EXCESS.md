# H17 · Excess electrons across a partition

## 1. An adjacent-sector estimate on arbitrary regions

Let $\Lambda$ be the periodic square lattice of even side $L\ge4$, with real uniform nearest-neighbor hopping one. For every induced subgraph $A\subseteq\Lambda$ consider the centered Hamiltonian
$$
 H_A^c=\frac U2\sum_{x\in A}(n_x-1)^2-
 \sum_{\langle xy\rangle\subset A}T_{xy},\qquad
 T_{xy}=\sum_\sigma(c^\dagger_{x\sigma}c_{y\sigma}+c^\dagger_{y\sigma}c_{x\sigma}).
$$
Let $E_A(q)$ be its minimum at $|A|+q$ electrons, minimizing over spin. For $U\ge18$ put $z=U/2$. For all $1\le q\le |A|$,
$$
 \boxed{E_A(\pm q)-E_A(\pm(q-1))\ \ge\
 \gamma=\sqrt{z^2-8z-8}\ \ge 1.}
 \tag{1}
$$
Use the same sign for both arguments. Moreover $\gamma\ge U/4$ for $U\ge24$, since $3z^2/4-8z-8$ is positive and increasing for $z\ge12$. Particle-hole conjugation on both spins with alternating bipartite sign gives the negative-charge statement from the positive one. No regularity, connectivity, or minimum size of $A$ is needed.

See the [proof of (1) in the earlier submission](../submission/EXCESS.md) and [#10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312). This note extends that input to simultaneous measurements on every part of a partition.

## 2. A bound for every partition and a factorial tail

Fix total electron number $V-h$, $V=L^2$, $h\ge0$. From now on $H$ uses the ordinary onsite interaction $U n_\uparrow n_\downarrow$ and $E_h$ is its minimum. On this sector $H^c=H+Uh/2$. Let $\mathcal P$ be any partition into site sets, $b$ the number of unoriented edges crossing between them and
$$
Q_A=|A|-\sum_{x\in A}n_x,\quad X=\sum_{A\in\mathcal P}(Q_A)_-,\qquad
H_0=\sum_{A\in\mathcal P} H_A^c .
$$
The deficits $Q_A$ are signed and $(Q_A)_-=\max(0,-Q_A)$. $X$ counts uncompensated **excess electrons** at the scale of the partition. We claim the operator inequalities
$$
H_0-(E_h+Uh/2)\ge 2\gamma X,\qquad
H-E_h\ge2\gamma X-2b .
\tag{2}
$$
Indeed, in a joint count block with $X=k$, clear the negative deficits to zero and reduce the positive ones by a total of $k$. This is possible since their sum is $h+k$. The sum of the regional minima falls by at least $2\gamma k$ by (1). A product of the corrected regional ground states has the original total count and zero mean inter-region hopping. Its energy is an upper bound on the global minimum. This proves the first inequality. The norm of the deleted hopping is at most $2b$. In particular any state of energy excess at most $a$ satisfies
$$
\mathbb E X\le (2b+a)/(2\gamma) .
\tag{3}
$$
For a single set $A$ use the two-part partition to bound $\langle(Q_A)_-\rangle$.

There is a stronger tail bound for a spectral subspace. For $a\ge0$ let $P$ be the spectral projection of $H-E_h$ on $[0,a]$ in this number sector, $C_k=1_{\{X\ge k\}}$ for integers $k\ge0$, and $k_0=\lfloor a/(2\gamma)\rfloor$. Then
$$
\|C_kP\|\le\prod_{j=k_0+1}^k\frac{2b}{2\gamma j-a}\qquad(k>k_0).
\tag{4}
$$
In particular every ground state has $\Pr(X\ge k)\le[(b/\gamma)^k/k!]^2$. To see (4), let $A_0=H_0-(E_h+Uh/2)$ and $K=H-E_h$. The operator $Y=C_kP$ from the low spectral subspace into $\operatorname{ran} C_k$ obeys
$$
 A_0Y-YK=C_k(A_0-K)C_{k-1}P .
$$
Here $C_k$ commutes with $A_0$ and a cut hop changes $X$ by at most one. The restricted left spectrum is at least $2\gamma k$, the right one at most $a$. Integrating the right side conjugated on the left by $e^{-sA_0}$ and on the right by $e^{sK}$ from zero to infinity bounds $\|Y\|$ by $2b\|C_{k-1}P\|/(2\gamma k-a)$. Iterate from the trivial norm bound at $k_0$. These are finite estimates, with no external droplet hypothesis.
