# PC-6529 · Separating constrained-path drift from canonical surface errors

This is a partial result for the [triangular Hubbard question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006529/). It controls the **exact** term in the bias and gives two-sided bias tests. It assumes no size consistency of the optimized determinant or of the constrained process.

## A finite calibration theorem

Use triangular tori with positive directions $(1,0),(0,1),(1,-1)$ and $L\ge3$. Put $m=L^2$ and use the Hamiltonian with hopping $-t$ and interaction $U n_\uparrow n_\downarrow$, without a particle-number shift. Let $E_L(q)$ be the minimum energy at total charge $q$ over all spins. Write

$$
 g_L=m^{-1}\min_{\pi}\sum_{q=0}^{2m}\pi_q E_L(q),
 \qquad \sum_q\pi_q=1,\quad\pi_q\ge0,\quad\sum_q q\pi_q=m .
$$

In particular this does not assume that half filling is selected by the chemical potential $U/2$. Set $C_L=(2U+56t)/L+8t/L^2$. I obtain

$$
 0\le e_0(L)-g_L\le C_L,\qquad
 |g_L-e_\infty|\le 16t/L,\qquad
 e_\infty=\lim_{L\to\infty}e_0(L).
 \tag{1}
$$

The point is the uniform return to **exact** charge, including when the convex combination involves macroscopically different fillings. Constants are deliberately conservative.

For any auxiliary size $r\ge3$, put $D=16t(1/r+1/L)$ and $b_L=e_{\rm CP}(L)-e_0(L)$. Then

$$
 e_{\rm CP}(L)-g_r-D-C_L\le b_L\le e_{\rm CP}(L)-g_r+D .
 \tag{2}
$$

Thus a fixed auxiliary calculation can exclude zero asymptotic bias if the limiting constrained energy lies strictly outside $[g_r-16t/r,g_r+16t/r]$. Existence of a constrained limit is unnecessary for the equivalence

$$
 b_L\to0\quad\Longleftrightarrow\quad
 \text{for every }r\ge3,\quad\limsup_{L\to\infty}|e_{\rm CP}(L)-g_r|\le16t/r .
$$

Sufficiency follows by letting $r$ increase. Another consequence needs no auxiliary diagonalization. For fixed integer $a>1$,

$$
 b_{aL}-b_L=e_{\rm CP}(aL)-e_{\rm CP}(L)+O_{t,U}(1/L).
$$

Any drift with a nonzero leading coefficient on a scale larger than $1/L$ passes to the bias difference with that same coefficient. A constant offset is invisible to this drift test. The interval in (2) can be very wide on practical sizes. It accepts certified upper and lower bounds on $g_r$ at the appropriate ends. No claim of efficient computation follows.

## 1. Moving a charge window between two copies

Choose a supporting slope $\mu$ of the lower convex envelope at $m$. If the exact sector already minimizes $H-\mu N$ the first bound is immediate. Otherwise the minimum $G=m(g_L-\mu)$ of $K=H-\mu N$ occurs at two charges $q_-<m<q_+$. Take a normalized product $\Psi$ of such ground states on two identical copies. The doubled $K_d=K_1+K_2$ has minimum $2G$.

For a prefix of $s$ entire columns, $0\le s\le L$, let $Y_s$ count the particles in copy two inside the prefix and copy one outside. This would be the charge in copy one after exchanging the prefixes. Set

$$
 F_s=\left(1-\frac{|Y_s-m|}{2L}\right)_+ .
$$

In each occupation configuration in the support of $\Psi$ the count starts at $q_-$, ends at $q_+$ and has jumps bounded by $2L$. A crossing must come within $L$ of $m$, so $\sum_s\|F_s\Psi\|^2\ge1/4$. No assumption about typical fluctuations in a subsystem is needed.

For each $s$,

$$
 \langle F_s\Psi,(K_d-2G)F_s\Psi\rangle
 =\tfrac12\langle\Psi,[F_s,[K_d,F_s]]\Psi\rangle .
$$

Only bonds crossing the two cuts contribute. There are $4L$ such undirected bonds per copy for $0<s<L$, hence $16L$ spin-resolved hopping terms across the copies. Each term acts by disjoint two-state exchanges, including the fermionic sign. Its double commutator multiplies each exchange by minus the squared change in $F_s$, costing at most $t/(2L)^2$ in norm. Each interior window costs at most $2t/L$ in the displayed expectation. Both endpoint costs vanish. Summing and dividing by the total weight shows that some normalized filtered state costs at most $8t$ above $2G$.

Apply the fermionic mode permutation exchanging the selected prefixes. This preserves onsite and chemical energies and the sum of all internal hopping terms. Each of the at most $16L$ affected terms changes by norm at most $2t$. The reduced first copy now has expected $K$ at most $G+8t+32Lt$, since the other copy has energy at least $G$. Measuring its total charge does not change the mean $K$. Some sector $q$ with $|q-m|<2L$ therefore has

$$
 E_L(q)-\mu q\le G+8t+32Lt .
$$

## 2. Repairing the remaining charge

For $q<2m$, add one electron to a minimizing state using the mixture of all unnormalized creation images divided by $2m-q$. This gives $E_L(q+1)-E_L(q)\le6t+U$. Indeed the one-body increment is the hopping matrix traced against the one-particle hole density matrix divided by its trace, bounded by $6t$. The interaction increment before division is $U\sum_{i,\sigma}\langle(1-n_{i\sigma})n_{i\bar\sigma}\rangle\le U(2m-q)$. These identities follow by commuting $H$ through each creation operator. The removal mixture divided by $q$ similarly gives $E_L(q-1)-E_L(q)\le6t$, as removal decreases interaction on average. These inequalities also follow by diagonalizing just the one-body part when summing its commutators.

Use addition at $q_-$ and removal at $q_+$ together with grand minimization to get $-6t\le\mu\le6t+U$. Thus each charge adjustment costs at most $U+12t$ in $K$. Repairing fewer than $2L$ particles in the last bound and dividing by $m$ proves the first inequality in (1). This argument targets the absolute half-filled ground energy. It does not assert that the repaired state belongs to a predetermined symmetry representation.

## 3. Comparing different sizes

Tile a torus of common multiple side $M$ by $L$-tori. Replacing the intertile bonds by wrap bonds of each tile removes and adds at most $4L$ spatial bonds per tile each way. A spatial bond has norm at most $2t$. Under the global mean-charge constraint the decoupled minimum per site is exactly $g_L$. The average of the tile marginals is feasible for the single-tile problem, and a product of charge-diagonal minimizing mixtures attains it. Hence $|g_M-g_L|\le16t/L$. Comparing two arbitrary sizes through a common multiple proves the Cauchy property and then the second inequality in (1). This proves (2).

## Scope and sources

The [CPMC benchmark, Sec. IV](https://arxiv.org/pdf/2603.14808#page=9) discusses the unresolved periodic scaling question after cylinder comparisons. [Carlson, Gubernatis, Ortiz and Zhang](https://arxiv.org/pdf/cond-mat/9901029) explain why mixed energies need not be variational upper bounds. The comparison above works for either sign. For cluster lower bounds see [arXiv:hep-lat/0405016](https://arxiv.org/pdf/hep-lat/0405016#page=5) and [arXiv:2301.06142](https://arxiv.org/pdf/2301.06142). Here the moving charge window supplies an explicit canonical correction to a mean-charge calculation on a periodic fermionic cluster. It gives no decay estimate for the path-constraint error itself. That would require controlling the constrained energies, or verifying the calibration criterion on an increasing sequence.

## Research record

[PC-6529](https://openrsi.foundation/openrsi-physics/commons/p/PC-006529/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the filtered energy against the double commutator on two coherent spinful four-cycles and counts every triangular cut for L = 3 through 20. This tests parts of the proof and does not simulate constrained paths.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
