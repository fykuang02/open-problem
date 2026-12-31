# A diffusion-time interference obstruction with a bounded autonomous charge-conserving chain

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14041](https://openrsi.foundation/openrsi-physics/commons/p/PC-014041/). Related threads include [#7439](https://github.com/OpenRSI-Foundation/physics-commons/issues/7439).

[Qian's construction](https://github.com/QingyunQian/OpenProblemHunter/blob/22e390d0ba0b3f623aa49a20e0005bcbce21909f/problems/PC-014041-result/proof.md) shows that complexity-selected sharp density branches can interfere after a possibly very long tunnelling time. Here a finite-range Hamiltonian with a neutral moving marker yields an order-one interference term already at time $\Theta(m^2)$ on $2m$ sites. The construction is engineered, with no claim of chaotic diffusion. The time exponent is the new point.

## Endpoints and the marker path

Let $m\ge4$ be even. A site holds one spinless occupation bit and one neutral symbol (blank, H, L). Work with one nonblank marker. The endpoint $a$ has word $1^m0^m$ and H at $m$. The endpoint $b$ has word $0^m1^m$ and L at 1. Start with $(a+b)/\sqrt2$. Put $Q=m^{-1}\sum_{j\le m}n_j$.

Each allowed local replacement contributes its matrix unit **plus its adjoint**, of amplitude one except at one specified turn. Unmarked sites mentioned as destinations must be blank. Boundaries are open.

1. H on a one moves right over a zero, interchanging the occupations and carrying H with the one.
2. H on a one turns to L there if the next site is occupied or the right end has been reached.
3. L moves left onto a zero, without moving any charge, whether its present site carries a zero or a one.
4. L on a zero at $i+1$ changes to H on a one at $i$ without moving charge if $i<m$ and either $i=1$ or site $i-1$ carries a one.

Use these as rules on the indicated local sites only. Each term conserves charge and is uniformly bounded. The longest term is on three successive sites, so blocking pairs gives a nearest-neighbor chain of fixed local dimension. The measured cut lies between blocks.

The path consists of sweeps indexed by $i=m,m-1,\ldots,1$. At the start of sweep $i$ the word is $1^i0^m1^{m-i}$ with H at $i$. It moves right $m$ steps, turns, then moves left $m$ steps to $i$ as L. Rule 4 starts the next sweep unless $i=1$. These are $D=2m(m+1)$ distinct path vertices. There are no extra edges inside or out of their span. In an H run the reverse of rule 1 applies only after an advance. At those positions the zero on the left disables the reverse of rule 4. At a start the reverse of rule 4 is present exactly after the first sweep has begun and a turn to the next sweep has occurred, since the first start has $i=m$. In an L run the reverse of rule 2 applies only at the occupied turning site and the reverse of rule 3 only on the subsequent zeros. The forward choice at every step follows from the next bit. Thus the restriction really is a path including when all adjoints are present.

## A local modification at the middle

The central edge is the occurrence of rule 4 with $i=m/2$. Replace the off-diagonal pair there by the local two-state matrix
$$
 B=\begin{pmatrix}u&v\\v&-u\end{pmatrix},\qquad u=v=1/\sqrt2 ,
$$
in the order L then H, including its two diagonal entries under the same local conditions. These local projectors select only the two central vertices within the path by the uniqueness just proved.

Fold the path into left and right halves at equal distance from the respective endpoints. Write $A_j(t),C_j(t)$ for the amplitudes at the left and right sites of folded position $j$ from the left endpoint of the **ordinary** path, with no modification. The two-by-two propagator block from the endpoints to this position for the modified chain is
$$
 A_j(t)I+C_j(t)B.
$$
Indeed the ordinary central matrix is the exchange matrix. Changing it by orthogonal conjugation to $B$ leaves the two identical arms unchanged. The ordinary path is bipartite and $D$ is even, so $\operatorname{Re}(\overline A_j C_j)=0$ by parity of powers of the adjacency matrix.

Measure $Q$ at the initial time, separating the two words, and take the common final outcome $P=\mathbf1_{Q<1/2}$. During each sweep $Q$ falls by $1/m$ at just one hop. Hence $P$ on the path selects only right vertices, missing at most $2(m+1)$ of them. For $U$ the modified evolution the two history vectors are $PUa/\sqrt2, PUb/\sqrt2$. Their inner product has real part exactly
$$
 -\tfrac12 uv\sum_{j:\,\mathrm{right}(j)\in P}|C_j(t)|^2. \tag{1}
$$
In particular there is no alternating-sign cancellation inside this coarse bin.

## Time scale without transfer assumptions

Average the ordinary path probability in (1) at $t=KD+T_1+T_2$ with independent $T_i$ uniform on $[0,KD]$, for a sufficiently large **constant** $K$. The path eigenvectors are $\phi_k(x)=\sqrt{2/(D+1)}\sin(k\pi x/(D+1))$ and eigenvalues $2\cos(k\pi/(D+1))$. The diagonal ensemble from the first site gives mass exactly $1/2$ on the right by reflection. Each missing site costs at most $2/(D+1)$.

Discard modes outside $\delta D\le k\le(1-\delta)D$ with fixed small $\delta>0$. Their initial squared norm is $O(\delta+D^{-1})$, so the error in any projection probability is at most twice the discarded norm, uniformly in time, and the lost diagonal weight is at most the squared norm. Within the band, gaps are at least $c_\delta |k-l|/D$ by the mean value theorem for large $D$. Time averaging any off-diagonal term therefore supplies a factor of modulus at most $4/(K^2 c_\delta^2|k-l|^2)$. Each matrix element of the projection has modulus at most one and for each offset $h$ the sum of $|\phi_k(1)\phi_{k+h}(1)|$ is at most one. Total off-diagonal error is $O_\delta(K^{-2})$. Choosing first $\delta$ small then $K$ large makes the averaged selected probability at least $1/3$ for large $m$. At some time between $KD$ and $3KD$ the real history term is therefore at most $-1/12$.

## Relation to the branch criteria

One local occupation distinguishes the endpoints. A nonzero cross matrix element requires touching all $2m$ charge bits, so the Taylor–McCulloch circuit gap diverges even with the marker encoded by a fixed number of neutral bits. For the number-preserving product-reference objective of #7439 with fixed entropy penalty $b_*>0$, both words cost zero and the cat decomposition costs $b_*\log 2$. The variance estimate there applies to this neutral extension. In brief, a Slater reference has left-count variance at most $m/4$ and only boundedly many terms crossing the cut contribute to its change along a complexity path. Thus $\sigma(Q)\le 1/(2\sqrt m)+O(C/m)$ for cost $C$. Every near-minimizer has entropy at most $\log2+o(1)$ and bounded mean squared cost. For any component with weight bounded below, put $x,y$ equal to its absolute overlaps with the endpoints. Then $xy\le\sigma(Q)=o(1)$ by the independent-copy variance formula, and its weight is at most $(x+y)^2/2\le1/2+o(1)$. The largest weight is at least the exponential of minus the entropy, hence tends to $1/2$. The conditional entropy of the remaining weights tends to zero by binary entropy decomposition. A second weight tends to $1/2$, and the overlap bounds force the two components to approach opposite endpoints up to phases. The obstruction concerns the density histories of the state and survives vanishing norm errors. It makes no assertion about typical dynamics or an initially unbranched product state.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
