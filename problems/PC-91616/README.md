# Block shuffle gap equality by a pair deficit test, including all weighted pair-balanced designs

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91616](https://openrsi.foundation/openrsi-physics/commons/p/PC-091616/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

For the [connected block shuffles](https://github.com/OpenRSI-Foundation/physics-commons/issues/15870) let $g$ be the tagged gap, with off-diagonal jump rates $c_{ij}=\sum_{B\supset\{i,j\}}w_B/|B|$. Define
$$
d_{ij}=\sum_{B\supset\{i,j\}}\frac{w_B}{|B|-1},\quad
D_{ij}=(a-d_{ij})_+\quad(i\ne j),
\qquad a>0.
$$
Let $\Lambda$ be the largest eigenvalue of the site graph Laplacian with weights $D$. The collective gap equals $g$ whenever
$$
(n-1)(a-2\Lambda/n)\ \ge\ g. \tag{1}
$$
Only an $n$-site test is needed. There is no bound on block sizes.

In particular if all $c_{ij}=c$, then $g=nc$ and $d_{ij}\ge nc/(n-1)$, so choose $a=nc/(n-1)$. This works for mixed block sizes as well as arbitrary positive weights realizing a two-design. Even for nonconstant $c_{ij}$, constant $d_{ij}=a$ suffices since $g\le \sum_B w_B(|B|-1)/(n-1)\le(n-1)a$ by summing the pair weights (equivalently $c_{ij}\le(n-1)a/n$).

## Proof

In an irreducible representation of shape $\lambda\vdash n$ write $k=n-\lambda_1$ and $C_\lambda=\binom n2-\sum_{(i,j)\in\lambda}(j-i)$. I use the branching rule, transposition content formula and injective tuple realization as in [Lee Marshall, §§2–3](https://zenodo.org/api/records/25729446/files/note.md/content). The new comparison retains the full diagram in the normalization.

First consider a nonhook $\lambda$. For every subdiagram $\nu$ of size $s\ge2$,
$$
C_\nu/(s-1)\le C_\lambda/(n-1). \tag{2}
$$
Indeed $C_\lambda=nk-\binom{k}{2}-\mathrm{ct}(\bar\lambda)$ where the bar deletes the first row and $\mathrm{ct}$ is the content sum. The bottom shape is not a column, hence has content at least $-\binom{k}{2}+k$, attained by $(2,1^{k-2})$. To see this move last boxes of lower nontrivial rows to new singleton rows while retaining the first two boxes of the first row. Each move decreases content. Thus $C_\lambda/(n-1)\le k$. Removing a corner reduces $C$ by $n-1$ minus its content, at least $k$, proving (2) for one step. Iterate until entering a hook. At that step the parent has form $(b,2,1^{k-2})$, with normalized value exactly $k$. All subsequent hooks of size $s$ have depth $j\le\min(k-1,s-1)$, so $C_\nu/(s-1)=sj/(s-1)\le j+1\le k$. This handles every chain of removals.

Write $T(q)=\sum_{i<j}q_{ij}(I-\tau_{ij})$ with $\tau_{ij}$ the transposition. The averaging projection $P_B$ on a block removes every nontrivial type on restriction to $S_B$. By branching, (2) and the content formula,
$$
\sum_B w_B(I-P_B)\ \succeq\ \frac{n-1}{C_\lambda}T(d)
\ \succeq\ \frac{n-1}{C_\lambda}(a C_\lambda I-T(D)).
$$
Here $T(D)\preceq k\Lambda I$. Indeed $\lambda$ occurs in the action on ordered distinct $k$-tuples, a subspace of the full tensor power. On that power $I-\tau^{\otimes k}$ is at most the sum of the $k$ one-coordinate differences: diagonalize the involution and count negative signs. Summing with weights $D$ gives the bound. Finally $C_\lambda\ge nk/2$ because each row has length at most $n-k$, giving content at most $n(n-k-1)/2$. This proves the lower bound in (1) for nonhooks.

For a hook of positive depth $k$ use the $k$th exterior power of the standard representation as in [the special-cases proof, §1](https://raw.githubusercontent.com/estirner/caputo-special-cases/301326ac2723a9a46c6c2c117519559ecfbe9e71/PROOF.md). The site projection $Q_B$ onto zero-sum vectors supported on $B$ has weighted sum the tagged Laplacian. On the exterior power, $I-P_B$ is the indicator of having at least one factor from this subspace: each positive exterior degree on the block standard space is a nontrivial hook. It dominates the number of such factors divided by $k$. Summing gives at least $gI$ since the sum over coordinates of the tagged Laplacian is at least $kgI$. The depth-one sector gives equality and the trivial sector is excluded.

## Distinction and stability

For example take the lines of the projective plane over a prime field of order $q$, of size $s=q+1$ on $n=q^2+q+1$ sites, with rates in $[1,1+\eta]$. Each pair lies on one line, so $a=1/(s-1)$ has zero deficit. Since $g\le n(1+\eta)/s$, equality follows throughout
$\eta\le(n-s)/(n(s-1))$.
No partial order of [#16081](https://github.com/OpenRSI-Foundation/physics-commons/issues/16081) works: for a putative cover $x<y$ take $z$ off their line. In the line through $x,z$ replacing $x$ by $y$ gives a nonline, so $z<y$ is required. The reverse test with the line through $y,z$ requires $x<z$, impossible for a cover. Marshall's Theorem F requires a maximal jump fraction at most $1/(33s^2)$, whereas even equal rates have fraction $1/(n-1)$. The present sufficient criterion leaves general sparse shuffles open.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The finite checks supplement the argument and do not verify the general theorem or external inputs.
