# PC-12327 · Sparse support is excluded throughout a fixed microscopic spectral window

## Result and scope

Use the complex Gaussian ensemble of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012327/). Set $M=W^2$ and $N=ML^2$ with $L$ in block units. Fix a compact bulk interval and $0<\epsilon<1/60$. Take an auxiliary integer side $S\le L$, put $V=S^2$, and suppose
$$
 M=o(\log V),\qquad \log V\le c_\epsilon M^2 ,
$$
where $c_\epsilon>0$ is sufficiently small. There is **no upper bound on the physical side** $L$ in terms of $S$. The following result uses intermediate estimates of the preprint by Fan, Lai, Yang and Yin, specified below and not independently verified here.

At any deterministic bulk energy $E$, take the centered interval $J$ with
$$
 0<|J|\le N^{-1}V^{1/3-4\epsilon}.
$$
Write $\Pi=1_J(H)$ and $P_D$ for projection onto a set $D$ of scalar coordinates. Then, for large parameters,
$$
 \Pr\left\{\sup_{|D|\le V^{1/6-3\epsilon}}
               \|P_D\Pi\|^2>V^{-\epsilon}\right\}
 \le C N|J| V^{-1/3+3\epsilon}.
 \tag{1}
$$
The norm is the operator norm. In particular the bound holds for **all normalized superpositions** in the spectral window and sets chosen after inspecting the sample. It also excludes a unit vector supported on such a set with $\|(H-E)v\|\le |J|/4$ on the good event. Such a vector would have $\|\Pi v\|^2\ge 3/4$ by the spectral theorem and $\|\Pi P_D\|=\|P_D\Pi\|$.

For $W/\sqrt{\log N}\to0$ one can take $S=\min(L,\lfloor\exp(c_\epsilon W^4/2)\rfloor)$. Thus (1) applies on the proposed Poisson side, including any fixed bounded interval in level-spacing units about a fixed bulk energy. If $\log L$ is much larger than $W^4$, it excludes support on up to $\exp(c'W^4)$ arbitrary coordinates. If $\log L=o(W^4)$ in this regime it excludes a power of the entire volume. This constrains proofs that would replace levels by localized quasimodes from small independent boxes. It does **not** decide the point process. Poisson statistics do not logically require localization on these sets. The estimate alone also gives no lower bound for a nonempty window.

## Inputs and difference from bulk counting

The polynomial-bandwidth universality result of [Dubova, Yang, Yau and Yin](https://arxiv.org/abs/2503.07606) and the lower bounds of [Lai and Yang](https://arxiv.org/abs/2609.24426) concern other width regimes. The input here is the complex comparison of [Fan, Lai, Yang and Yin, Lemma 12.2 (terminal estimates)](https://hexagonmath.org/pdf/2612.02012v2#page=202) · [§12.2.1 (comparison at two heights)](https://hexagonmath.org/pdf/2612.02012v2#page=206), with holding and four neighbor variances $1/(5M)$. Their Theorem 1.4 gives a bulk exceptional count within a restricted volume regime. A small **fraction** of exceptions on a fixed bulk interval can still account for every level in a specific microscopic window. [Our related PC-12326 note](https://github.com/fykuang02/open-problem/tree/f7106c24f98b1feb328d77317e223b60821772f7/problems/PC-12326) also counts over a bulk interval and requires a moment tail for transfer to arbitrary volumes. Here an independent Gaussian shift lets us pay for a trace error in proportion to the **requested window length** without any eigenfunction tail assumption.

For a fresh band torus $K$ of side $S$ and dimension $n=MV$, define
$$
 T_t(u)=\left(I+(K-u)^2/t^2\right)^{-1}.
$$
Fix $\delta=\epsilon/100$. We use the following precise input from (12.1)–(12.2), (12.8)–(12.9) and (12.14) in that preprint. Enlarge the fixed bulk interval slightly within $(-2,2)$, with a further fixed margin to the ends of their grid. At spacing between $\eta/2$ and $\eta$, where $\eta\asymp V^{-2(1-\delta)/3}$, with probability at least $1-O(V^{-4})$ every grid point $u$ in the enlargement has
$$
 T_\eta(u)=G_u+B_u,\quad G_u,B_u\succeq0,\quad
 \max_i(G_u)_{ii}\le C V^{-1/3+5\delta},\quad
 \operatorname{Tr} B_u\le n V^{-1+2\delta}.
 \tag{2}
$$
Indeed their $G_u$ is the narrow square root on both sides of a complementary projection. The other term is a positive contraction of rank at most $n h^{1-o(1)}$ for $h\asymp V^{-1+\delta}$. Choose their failure power sufficiently large before fixing $c_\epsilon$. The input is entirely on the small comparison torus.

## A weighted widening bound

Set $w=V^{-1/2+\epsilon}$, so $w/\eta\to\infty$. For $b_u=(1+|u-E|^2/w^2)^{-1}$ the scalar comparison in (12.12) gives
$$
 T_w(E)\preceq C\sum_u b_u T_\eta(u)+Cw^2 I,\qquad
 \sum_u b_u\le Cw/\eta.
$$
Indeed, an eigenvalue close to $E$ has a grid point within $\eta$ with comparable broad weight and narrow weight at least $1/2$. Eigenvalues at least a fixed distance away cost $O(w^2)$. Bound the sum by grouping points in intervals of length $w$.

On (2), define $G=C\sum b_uG_u+Cw^2I$ and $B=C\sum b_uB_u$. Write $A=T_w(E)^{1/2}$. Then
$$
 A^2\preceq G+B,\quad
 \max_i G_{ii}\le C V^{-1/6+\epsilon+5\delta},
 \qquad \operatorname{Tr}B\le C n V^{-5/6+\epsilon+2\delta}.
$$
We keep this weighted trace, without charging a full exceptional rank at every energy. Factor $A=G^{1/2}U+B^{1/2}Y$ where $U,Y$ are contractions. Indeed take the stacked matrix of $G^{1/2},B^{1/2}$, multiply on the right by $(G+B)^{-1}A$ and use $A(G+B)^{-1}A\preceq I$. Put $Q=Y^*B Y$. For any vector $v$,
$$
 \|P_D A v\|^2\le
 2|D|\max_i G_{ii}\|v\|^2+2\langle v,Qv\rangle,
 \qquad \operatorname{Tr}Q\le\operatorname{Tr} B.
 \tag{3}
$$
The first term uses the Hilbert–Schmidt norm. The construction is measurable, for example by choosing the first admissible projection in a countable dense list for each narrow comparison with a factor two relaxation of the diagonal bound.

## Conditioning separately on each square

Cover the physical torus by squares of side $S$, with centers spaced nearly $S/4$ apart (use $\lceil 4L/S\rceil$ nearly equally spaced centers in each direction). They have bounded multiplicity and their cores of sup radius $S/4$ cover. Use real scalar cutoffs $\chi$ valued in $[0,1]$, one on the core, vanishing beyond $3S/8$, with discrete slopes $O(1/S)$. Each acts on all orbitals and includes restriction to the square.

For each square let $s$ be the mean of its $n$ diagonal entries. It is Gaussian of standard deviation $\sigma=(\sqrt5 M\sqrt V)^{-1}$ and independent of all other variables after subtracting that mean on the square. Complete the square into a torus by independent periodic wrap edges of the correct law. Even when $S=L$, cut the wrap edges and use fresh ones. Replace the diagonal mean by a **fresh independent** $s'$ of the same law. This gives exactly the comparison matrix $K$, independent of the old $s$ for this square. No joint independence among different comparison matrices is needed.

Call the comparison good when (2) holds, $|s'|\le V^{-1/2+\delta}$, and all its off-diagonal nearest-neighbor blocks have norm at most $V^\delta$. These extra failures cost $O(V^{-4})$ or less by Gaussian tails, bounding each entry by $V^\delta/M$. The entry scale is $(\mathbb E|H_{ij}|^2)^{1/2}=1/\sqrt{5M}$ on a nonzero variance block. The threshold divided by this scale is $\sqrt{5/M}\,V^\delta$. The single-entry failure probability is at most $2\exp[-5V^{2\delta}/(2M)]$ for a real Gaussian or a circular complex Gaussian. Since $M=o(\log V)$, even a union bound over $O(V M^2)$ entries beats any fixed inverse power. A block has $M^2$ entries, so its Frobenius norm on this event is at most $V^\delta$. Also require $|s|\le V^{-1/2+\delta}$ for use of the comparison. On this joint event, for every unit $\psi\in\operatorname{ran}\Pi$, with $v=\chi\psi$,
$$
 \|(K-E)v\|\le
 \|\chi(H-E)\psi\|+C V^{-1/2+\delta}\|1_{\rm square}\psi\|.
 \tag{4}
$$
The error consists of the mean change and the nearest-neighbor commutator with the cutoff. The latter vanishes on the wrap and across the physical boundary because the cutoff is zero in a collar. Row and column sums of the block norms cost at most a constant times $V^\delta/S$.

By spectral calculus $\|v-A v\|\le\|(K-E)v\|/w$. Use (3) on $v$ itself and add this residual, **before** splitting into the two terms of the factorization. Sum over usable squares, using bounded multiplicity, $\|(H-E)\psi\|\le |J|/2$ and $|J|\le V^{-2/3-4\epsilon}$. On all remaining squares use only $\|v\|^2$. Thus for $|D|\le V^{1/6-3\epsilon}$,
$$
 \|P_D\psi\|^2\le C V^{-2\epsilon+5\delta}+C Z,\qquad
 Z=\sum_{\rm squares}\operatorname{Tr}(\Pi\chi^*Q'\chi\Pi),
 \tag{5}
$$
where $Q'=Q$ on usable squares and $Q'=I$ otherwise. The trace bound in (5) is simultaneous over all $\psi$ and $D$.

## Spectral averaging pays only for the target window

For the summand of a single square condition on the mean-subtracted physical matrix and that square's auxiliary draws only. Other comparison matrices may depend on the **original** mean $s$ of this square and are not conditioned on. Write $P$ for the full projection on this square, so $H=H_0+sP$. For every fixed positive $D_0=P D_0 P$,
$$
 \int_{\mathbb R}\operatorname{Tr}(D_0\,1_J(H_0+sP))\,ds
 \le |J|\operatorname{Tr}D_0.
$$
For completeness, at $z$ in the upper half-plane the compressed resolvent is $(sI-C_z)^{-1}$ on $P$ with $\operatorname{Im}C_z\succeq(\operatorname{Im}z)I$ by Schur complementation. Integrating its imaginary part over $s$ gives $\pi I$ by closing the contour in the lower half-plane, using the leading $I/s$ term on the semicircle. Integrate over energy, enlarge $J$ slightly and use Fatou and spectral inversion.

Apply this first with $D_0=\chi^*Q\chi$ on good comparisons, using the upper bound $C/\sigma$ on the density of $s$. A bad comparison costs at most $n$ in trace times its probability, since that event is independent of $s$. For the remaining failure $|s|>V^{-1/2+\delta}$ use the supremum of the Gaussian density **on this tail**, at most $C V^{-4}/\sigma$, and the identity in place of $Q$. Thus
$$
 \mathbb E Z\le C N |J|\sigma^{-1}
 (V^{-5/6+\epsilon+2\delta}+ V^{-4})
 \le C N |J| V^{-1/3+2\epsilon}.
$$
Here $M=V^{o(1)}$. There is no union bound over a possibly enormous number of physical squares. Markov's inequality and (5) prove (1), since the event on its left depends only on the physical matrix. This proof uses neither a local spacing assumption nor a conjectural implication between spatial extension and level repulsion.

## Research record

[PC-12327](https://openrsi.foundation/openrsi-physics/commons/p/PC-012327/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy tests 16 complex matrix factorizations, 48 restricted norm bounds, 48 compressed spectral integrals and 16 choices of exponents. These are finite checks and do not test the preprint input.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
