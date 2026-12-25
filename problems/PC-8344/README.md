# PC-8344 · Separating replica permutations with biased boundary cats

## Scope

We classify a family of replica boundary **experiments** and calculate the associated critical strip exponents. They apply to a measurement-only bulk with stored qubit pointers and classical access to the measurement schedule. The bias is chosen once per touched component. Thus the quantum readout is local on pointers but its addressing uses connectivity information. A classification of local boundary RG fixed points of arbitrary monitored circuits, as asked in the [full question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8344), remains open.

This extends [#3818](https://github.com/OpenRSI-Foundation/physics-commons/issues/3818). We use its [triangular site circuit and strip probability result, §§1 and 3, equation (9)](https://github.com/hmyuuu/OP/tree/main/problems/PC-008344-replica-boundary-monitored-criticality) as input. There the flat GHZ probe only sees the **number** of cycles of a relative permutation. Here at $q$ marked copies one fixed calibrated bias resolves all integer partitions of $q$ by distinct mean exponents. We also classify *all* complex matrices passing the uniform-label test on the enlarged probe family, count their pair responses, and determine what changes if arbitrary pure states are admitted. For physical context see [Kumar et al.](https://arxiv.org/abs/2310.03078).

## Physical preparation

At each vertex of a triangular lattice occupy independently with probability $1/2$. Use $|+\rangle$ on occupied vertices, measure every occupied edge parity $ZZ$, copy the computational value of every marked boundary vertex onto a separate fresh zero pointer by CNOT and close each bulk qubit in $X$. A sweep needs only the preceding and current row on the active 1D chain, since parities commute and closing can occur after the last incident edge. Interleaving the two rows gives bounded-range operations. The pointer register is stored outside the bulk dynamics.

At fixed nonzero Born record the computational strings in a connected component are fixed up to one global flip by the parity equations. All contributions have equal modulus and $X$ closures give signs. A touched component therefore leaves a factor $(|u\rangle\pm|\bar u\rangle)/\sqrt2$ on its pointers, with bitwise complement $\bar u$. Distinct components give a product. All of this holds for arbitrary finite graphs with this preparation.

Now, using the known schedule, choose one pointer per touched component, e.g. the earliest tap, and perform a two-outcome measurement on it with operators
$$
 \operatorname{diag}(\sqrt t,\sqrt{1-t}),\qquad
 \operatorname{diag}(\sqrt{1-t},\sqrt t),\qquad 0<t<1 .
$$
Completeness is immediate. Each outcome has probability $1/2$. Relabel the heavier or lighter branch as necessary to write the first amplitude as $\sqrt t$. By a local phase gate on that pointer, with the record available, produce any relative phase. The probe class consists of products of
$$
 |\psi\rangle=\sqrt t\,|u\rangle+e^{i\theta}\sqrt{1-t}\,|\bar u\rangle
$$
of arbitrary positive length, including either orientation and all phases and biases. All outcomes are retained. No connectivity probability is changed.

## Uniform-label theorem

A label is a complex matrix $M$ indexed by $x,y\in\{0,1\}^q$. Use $q\ge1$ integer copies of the normalized register, regrouped by site, and contract
$$
 W=\langle\psi|^{\otimes q}\left(\bigotimes_i M_i\right)|\psi\rangle^{\otimes q}.
$$
Here $\psi$ may be a product of components. A label passes when using it everywhere gives $W=1$ on the entire probe class. General matrix contractions can be estimated by linear combinations of Hermitian observables, or computed from the known records in this model. A permutation on one arc relative to the identity measures products of ordinary reduced density matrix moments.

Write $E_s=\{x:|x|=s\}$, $b_s=\binom qs$. The passing matrices are exactly the indicators of sets $T$ satisfying
$$
 T\subseteq\bigcup_{s=0}^q E_s^2,\qquad
 |T\cap E_s^2|=b_s,\qquad
 (x,y)\in T\ \Longleftrightarrow\ (\bar x,\bar y)\in T.                 \tag{1}
$$
For arc labels $T_j$ and a nonempty subset $J$ of touched arcs put
$$
 m_s(J)=\left|E_s^2\cap\bigcap_{j\in J}T_j\right|,\qquad
 w_J(t)=\sum_{s=0}^q m_s(J)t^{q-s}(1-t)^s.                              \tag{2}
$$
Then $W$ is the product of $w_{J(K)}(t_K)$ over touched components $K$ with biases $t_K$. All tuples are operationally distinguished precisely by the array $m_s(J)$ when arbitrary assignments on these probes are allowed.

**Proof.** On unflipped all-zero $u$ with $\theta=0,t=1/2$ and lengths $l=1,2,\ldots$, the powers of the entries sum to $2^q$ at every $l$. Newton's identities through $l=4^q$ force the entries to be $2^q$ ones and the rest zero. At a single site the Fourier factors of the summands are $\exp(i\theta(|y|-|x|))$ times positive amplitudes. Constancy for all phases forces every supported pair to have equal weights. The single-site test at every bias now gives $\sum_s |T\cap E_s^2|z^s=(1+z)^q$ with $z=(1-t)/t$, proving the counts. The flat probe $u=01$ forces $T$ to have full overlap with its complement image. Conversely for a general $u$ the local factors test either $(x,y)$ or its simultaneous complement. Only equal weights contribute, so phases cancel and the product is exactly (2). One component hitting precisely $J$ determines the polynomial, proving the assertion for tuples. These are finite tests in the bias and phase variables as well, since $2q+1$ equally spaced phases and $q+1$ distinct biases suffice for the two interpolations.

## Pair counts and the permutation spectrum

A single bias $t=1/(1+B)$, $B=2^q+1$, separates every distinct coefficient list in (2) by ordinary base-$B$ encoding, since every digit is at most $b_s<B$. For two labels $m_0=m_q=1$, $m_s=m_{q-s}$. Each $1\le s<q/2$ allows any integer $0,\ldots,b_s$ independently, since two size-$b_s$ subsets of $b_s^2$ cells can meet in any of these sizes. Use complements for the opposite layer. In the middle layer when $q$ is even the cells come in disjoint complementary pairs, and only even overlaps $0,2,\ldots,b_{q/2}$ occur, all possible by the same selection on pairs. Thus the number of distinct pair responses is
$$
 \prod_{1\le s<q/2}(1+b_s)
 \times
 \begin{cases}1+b_{q/2}/2&q\ {\rm even},\\1&q\ {\rm odd}.\end{cases}       \tag{3}
$$
In particular this is 20 at four marked copies.

For permutations $\pi,\sigma$ simultaneous incidence means that the binary word is constant on the cycles of $\pi^{-1}\sigma$. For cycle lengths $d_j$,
$$
 w(t)=\prod_j\big[t^{d_j}+(1-t)^{d_j}\big].
$$
Its coefficient polynomial is $\prod_j(1+z^{d_j})$. Recover the smallest length and its multiplicity from the first nonconstant term, divide those factors out and repeat. Hence the number of distinct permutation pair responses at the calibrated bias is the partition number of $q$. For example cycles $(3,1)$ and $(2,2)$ both give $1/4$ on a flat cat, yet give $27/81$ and $25/81$ at $t=1/3$. The corresponding reduced-state probes are $\operatorname{Tr}\rho^3$ and $(\operatorname{Tr}\rho^2)^2$.

## Strip exponents and the replica convention

Tap just the two straight sides of the upper half-annulus $r<|z|<R$, using the free triangular site approximations of #3818. Give all components the same bias. Every component hitting just one side contributes one by normalization. Thus the observed contraction is exactly $w^C$, with $w$ given by (2) for the pair and $C$ counting occupied clusters hitting both sides. This identity holds before the geometry average and for each allowed trajectory.

Use the percolation input specified above, based on [Jiang and Yao](https://arxiv.org/abs/1612.01803v3) and [Smirnov and Werner](https://arxiv.org/abs/math/0109120). In the mesh limit at fixed $u=\log(R/r)$ followed by $u\to\infty$ it gives
$$
 -u^{-1}\log\mathbb E W\ \longrightarrow\
 X(w)=\frac{3}{2\pi^2}\arccos^2\!\left(\frac{\sqrt{3w}}2\right)-\frac1{24},
 \qquad -u^{-1}\mathbb E\log W\ \longrightarrow\
 -\frac{\sqrt3}{4\pi}\log w .
$$
Here $0<w\le1$. The logarithm maps to width $\pi$, so these are in strip units. Strict monotonicity transfers both counts above to distinct mean exponents at the calibrated bias. Even the single-cycle family as $t$ and $q$ vary realizes every $w\in(0,1]$, since its minimum is $2^{1-q}$. Thus a continuum of probe exponents can result from changing a boundary measurement. This does not establish a continuum of local conformal boundary states.

For clarity the direct Born mean at fixed finite geometry ensemble can be written as the value at $k=0$ of $\mathbb E_{\rm geom}\sum_m p_m^{1+qk}W_m$ with zero records omitted. At positive integer $k$ this marks one $q$-copy group, using the remaining copies for normalization weights in $Q=1+qk$ replicas. Explicit probabilities give the continuation here. No uniqueness from integer values, interchange with the critical limit, or assertion about all BCC fields is required.

## Comparison with unrestricted pure-state probes

There is also a finite rigidity criterion useful when the bulk can supply arbitrary pure states of its boundary register. With this larger test family **only** permutation matrices on the copies pass, and tuples are identified exactly up to common left and right permutation multiplication. Register sizes through $2(q!)^2-1$ suffice, counting a constant as a size-zero test.

Indeed equality of two contractions for all $\psi$ at fixed size implies equality of the operators compressed on both sides to the global symmetric copy subspace. Expand in the monomials of complex amplitudes and their conjugates, using homogeneity to extend off the sphere. In the occupation basis the coefficients determine every compressed matrix entry. The symmetric projector is the group average of simultaneous permutations. Consequently a test with $a_j$ sites marked by $M_j$ determines
$$
 \frac1{(q!)^2}\sum_{\pi,\sigma}\bigotimes_j
       (P_\pi M_j P_\sigma)^{\otimes a_j}.
$$
These are all coordinate moments of a finite distribution on tuples, its uniform two-sided orbit. Two such distributions have combined support size at most $2(q!)^2$. A complex linear functional separating the finitely many points exists by avoidance of finitely many proper hyperplanes. Moments of that functional up to one less than the support size separate all masses by Vandermonde inversion. Equal experiments therefore force the same orbit, and the converse follows directly. Applying this to the identity proves the one-label assertion. This comparison concerns finite-register identifiability, without an assumption that a critical circuit realizes all such probes.

## Verification

Run `python -I -B -X utf8 check.py`. It enumerates the small layer sets, checks the exact bias encoding of permutation cycle types through $q=20$, and reports the example and counts. The continuum limit is an explicit dependency on #3818.
