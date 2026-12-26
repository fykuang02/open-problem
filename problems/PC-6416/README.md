# PC-6416 · A slow WSK mode invisible to translation-invariant observables

**Finite-size theorem.** For [the even square torus](https://openrsi.foundation/openrsi-physics/commons/p/PC-006416/) in units of full WSK steps,
$$
 \frac{750000000}{49228609}<t_{\rm rel}(4)<\frac{1500000000}{98457217},
 \qquad t_{\rm rel}(6)>17.21348146.
$$
At side four the slowest nonconstant mode is simple, invariant under colour permutations and **odd under a one-site shift in either direction**. Its relaxation time is about $15.23504$. The translation-invariant sector has relaxation time below $7.54$. At side six the stated lower bound already holds in the shift-odd sector. The bounds do not settle uniformity as $n\to\infty$.

[Sokal, ` on algorithms, item (e)](https://arxiv.org/abs/cond-mat/0004231) and [the colourwise tensorization preprint](https://arxiv.org/abs/2607.10119) discuss the critical case. [Ferreira and Sokal, `3](https://arxiv.org/abs/cond-mat/9801079) considered integrated autocorrelations of squared observables. Even the square of a shift-odd observable misses the mode certified at side four by exact orthogonality. This is a spectral statement without a worst-start mixing estimate.

## A reversible walk on one colour class

The following reduction works on any finite nonempty bipartite graph with an edge. In a uniform proper three-colouring let $A_i$ be the set of vertices of colour $i$. All independent sets are possible. For independent sets $A,B$ put
$$
 W_{AB}=\mathbf 1\{A\cap B=\varnothing,\ V\setminus(A\cup B)\text{ independent}\},\qquad
 d_A=\sum_B W_{AB}=2^{\#\mathrm{components}(V\setminus A)}.
$$
Isolated vertices count as components. There is one colouring for each ordered compatible pair, so $D=\operatorname{diag}(d_A)$ and $K=D^{-1}W$ give the transition from $A_1$ to $A_2$, reversible with weights $d_A$.

Let $T_i f=f(A_i)$ be the isometric lift from this weighted probability space to colourings. Each fixed-pair WSK projection is $T_i T_i^*$ with $i$ the unused colour, since each component has exactly two equiprobable orientations. Thus the step operator is $TT^*/3$ with $T=(T_1,T_2,T_3)$. Its nonzero spectrum equals that of $T^*T/3$, whose diagonal blocks are $I/3$ and off-diagonal blocks $K/3$. For each eigenvalue $u$ of $K$ we get
$$
 (1+2u)/3\quad\text{once},\qquad (1-u)/3\quad\text{twice},
$$
discarding zeros. In particular $u\ge-1/2$ by positivity. The centered indicator of membership of any particular vertex gives $u=-1/2$, by conditioning on the first colour. For a connected WSK chain let $\kappa$ be the largest eigenvalue of $K$ on mean-zero functions. Then
$$
 t_{\rm rel}=\max\{2,3/[2(1-\kappa)]\}.
$$
The lift for the first branch is $\sum_i f(A_i)$, hence invariant under colour permutations, and it preserves the spatial character of $f$ when nonzero. All eigenvalues above $1/2$ lie in that branch.

## Exact certificates and the spatial character

[Code](check.py) · [Transcript](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` using only the standard library. The tests use no floating-point diagonalization.

1. For sides two and four form the full $W$. The number of eigenvalues of $K$ above $q$ equals the negative inertia of $qD-W$, by congruence with $D^{-1/2}$. Eliminate low-degree vertices with rational symmetric Schur complements, verifying each pivot is nonzero. At side four the negative counts are two at $0.801$ and $0.901542782$, one at $0.901542783$. This brackets $\kappa$ and separates a single nonconstant eigenvalue. The other modes have relaxation times at most $3/[2(1-0.801)]$.
2. For sides four and six quotient only by spatial symmetries preserving the parity of vertices, including parity-preserving translations. For each representative enumerate compatible second sets by complement-component flips. Count the destinations per orbit. The resulting rows $R_{ij}$ sum to $d_i$ and the weights are $w_i=|\mathcal O_i|d_i$. The script checks detailed balance and independently counts all masks and colourings by cyclic row transfer matrices. For side six the quotient has $19\,260$ rows, representing $2\,406\,862$ sets and $16\,448\,400$ colourings.
3. Start from $f(A)=(|A\cap V_{\rm even}|-|A\cap V_{\rm odd}|)^3$. It has mean zero by translation. Its odd character is preserved by $K$. Iterate $f_i\leftarrow(d_{\max}/d_i)\sum_j R_{ij}f_j$ in parallel, clearing denominators since degrees are powers of two. At step 60 compute the exact weighted Rayleigh quotient $u=\langle f,Kf\rangle_w/\langle f,f\rangle_w$. Some eigenvalue in this odd subspace is at least $u$. The lower bound $3/[2(1-u)]$ exceeds the left endpoint of the side-four interval and $17.21348146$ at side six. No convergence assumption about the iteration is used.

Step 1 therefore identifies the shift-odd eigenvalue from Step 3 as the unique slowest nonconstant mode at side four. At side six a slower mode in another sector has not been ruled out.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
