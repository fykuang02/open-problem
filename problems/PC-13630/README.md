# PC-13630 · A bulk lower bound on the density of misaligned dimers

For [Heilmann–Lieb Model I](https://openrsi.foundation/openrsi-physics/commons/p/PC-013630/) set
$$
 x=e^{-\beta a},\quad \gamma=(\lambda+a)/(2a)\ge2,\quad u=x^\gamma.
$$
Let $\rho_H$ count horizontal dimers per site, using a spatial mean. At fixed $\lambda\ge3a$, **every** translation-invariant Gibbs law satisfies
$$
 \liminf_{\beta\to\infty}\frac{\rho_H}{x^3}
 \ \ge\ \frac{c_\gamma-8/255}{\log 65536},
 \qquad
 c_2=\frac14,\qquad c_{\gamma>2}=\frac1\pi .                       \tag{1}
$$
The bound is uniform in the choice of law, extends to lower box averages of expected densities without invariance, and holds for vertical dimers by rotation. In a vertical phase it bounds the very defects that obstruct the use of a one-dimensional reference. The estimate does not decide whether they prefer one transverse parity.

[He, Section 6](https://arxiv.org/pdf/2511.23437) identifies the energies $3a$ and $(\lambda+3a)/2$ of isolated orientation and vacancy defects, and proves nematic order for $3a>\lambda$. A single energy cost does not imply a density lower bound, because changing one rod can require changing the vertical tiling far away. The argument below compares two bulk pressures. It retains the tiling constraint in one comparison and controls large connected sets by an auxiliary field in the other.

## 1. Runs and the pressure of columns

Use free rectangles and subtract the ground-state bulk contribution $\beta(\lambda+a)/2$ per site from log partition functions. In the normalized weight every vacancy contributes $u$, every maximal run of touching collinear dimers contributes $x$. This follows because a run of $k$ dimers has $k-1$ interactions. Also give each horizontal dimer a multiplier $e^{-h}$. Denote the normalized pressure per site by $p(h)$ and the vertical-only pressure by $p_V$. All thermodynamic limits used here exist by finite-range boundary comparison at each fixed $\beta,h$.

Write $Z_l$ for the vertical-only weight of a segment of length $l$, $Z_0=1$. Before the first vacancy there can be $k\ge0$ dimers with cost $x$ if $k>0$. A fully tiled nonempty segment has cost $x$. Thus
$$
 Z_l=x{\bf1}_{l\ {\rm even}}+\sum_{2k+1\le l}u x^{{\bf1}_{k>0}} Z_{l-2k-1}
 \quad(l\ge1).
$$
Let $y\in(0,1)$ solve $uy(1+xy^2/(1-y^2))=1$. Then $p_V=-\log y$ by the generating function of this renewal equation. Indeed the terminal series is $1+xy^2/(1-y^2)$ and the first positive pole gives the radius of convergence by nonnegativity. In particular
$$
 p_V\sim ux/2,\qquad Z_l\le 2x e^{lp_V}\quad(l\ge1)                  \tag{2}
$$
for sufficiently small $x$. For the second assertion put $F_l=y^lZ_l$ and $a_k=uy^{2k+1}x^{{\bf1}_{k>0}}$, so $\sum a_k=1$. Induct with $F_1=uy\le 2x$. For $l=2j$, $j\ge1$, the unused mass $\sum_{k\ge j}a_k=(1-uy)y^{2j-2}$ times $2x$ absorbs $xy^{2j}$. For $l=2j+1$, $j\ge1$, the term hitting $F_0$ costs $a_j$ and $a_j/\sum_{k\ge j}a_k=1-y^2\le2x$.

## 2. A strip lower bound on the full pressure

Take a strip of fixed even width $w$, free horizontally and periodic along an even vertical length tending to infinity. Ground-state normalization is unchanged, with a column tiled around the entire cycle paying no run factor. A row state $(P,b)$ records the previous row's nonvertical sites $P$ and the incoming vertical dimers $b$, disjoint subsets of the columns. For the next state $(D,b')$ require $b,b',D$ to partition the columns. Tile $D$ by horizontal dimers and vacancies. At $h=0$ add to the transfer entry
$$
 x^{|D\setminus P|+r_H}\,u^{m},
$$
where $r_H$ counts horizontal runs in this row and $m$ counts vacancies. Along each cyclic column the starts of nonvertical intervals count exactly the interrupted vertical runs. This includes the all-nonvertical column, where both counts vanish. Thus the trace of a power of the transfer $T$ counts the strip exactly. The log spectral radius per row gives its limiting pressure. For example, every state can reach the all-vacant row by using a row with no outgoing rods. From that all-vacant state one can prepare any incoming set and then any desired next state using vacancies. There is also a self-loop.

At $x=0$, $(P,b)$ goes to $(\varnothing,b^c)$ and $T_0^2$ acts on functions by the projection $Qf(P,b)=f(\varnothing,b)$. In the splitting into its image and kernel,
$$
 T^2=\begin{pmatrix}
 I+x^3 A+o(x^3)&O(x^3)\\
 O(x)&O(x)
 \end{pmatrix}.
$$
Indeed starting from empty $P$, a nonvertical row costs at least exponent three. Equality requires one horizontal dimer or, when $\gamma=2$, one vacancy. A subsequent nonvertical row costs at least one more power even if the interruptions overlap. This proves the upper blocks, and $T=T_0+O(x)$ proves the lower ones. On functions of the bit string $b$, $A$ has unit transitions
$$
 00\ \longleftrightarrow\ 11 \quad\text{on each adjacent pair},
 \qquad 0\ \longleftrightarrow\ 1 \quad\text{at each site if }\gamma=2 .
$$
The first or second row of a two-row step supplies the two directions. Eliminating the lower block at eigenvalues near one costs $O(x^4)$, so the eigenvalues near one are $1+x^3(\alpha+o(1))$ for the eigenvalues $\alpha$ of $A$, with multiplicities. This follows by rescaling the Schur complement characteristic equation, whose roots near one first satisfy $|z-1|=O(x^3)$. All other eigenvalues tend to zero.

For $\gamma>2$, flipping the even bits turns $A$ into nearest-neighbor particle exchange $01\leftrightarrow10$. On the $k$-particle sector it is the sum of the open path adjacency acting on the $k$ exterior factors. Hops into occupied sites vanish, and allowed hops never reorder the particles. The path sine modes have eigenvalues $2\cos(j\pi/(w+1))$. Hence the maximum over sectors is the sum of the positive modes. For $\gamma=2$ the constant unit vector gives a Rayleigh quotient $w+(w-1)/2$.

The strip pressure per site is $x^3\lambda_{\max}(A)/(2w)+o_w(x^3)$. Cutting the cyclic seam costs $O_\beta(w)$ in log weight by a boundary comparison. Juxtaposing free strips and forbidding crossing dimers gives a lower bound on the plane pressure since additional contacts are attractive. Taking the low-temperature lower limit at fixed $w$ **before** increasing $w$ gives
$$
 \liminf_{x\downarrow0}p(0)/x^3\ge
 \begin{cases} 1/\pi & \gamma>2,\\ 3/4 & \gamma=2.\end{cases}
$$
Subtracting (2) gives at least $c_\gamma$ for the scaled excess over $p_V$. No uniform strip expansion has been assumed.

## 3. Suppressing horizontal dimers at fixed field

In a free rectangle of width $W$ and volume $V$, fix the set of horizontal dimers and split its occupied sites into nearest-neighbor connected components. For a component $C$ let $H_C,G_C$ be the counts of occupied intervals along rows and columns, and $k_C$ the number of dimers. There are $H_C$ horizontal runs. Across all columns the number of nonempty remaining vertical segments is at least $\sum_C G_C-W$. Applying (2) to these segments bounds the weight after summing all vertical placements by
$$
 e^{Vp_V}(2x)^{-W}
 \prod_C (2x)^{H_C+G_C}e^{-hk_C}.
$$
Every component contains a horizontal bond and hence $H_C+G_C\ge3$. Its occupied set determines the tiling because every row interval is tiled horizontally from its left endpoint. The number of possible components of $2k$ sites containing a specified root is at most $4^{4k-2}\le256^k$, by a doubled spanning-tree walk. Dropping compatibility and using $1+z\le e^z$ gives
$$
 p(h)-p_V\le8x^3\sum_{k\ge1}256^ke^{-hk}.
$$
At $h=\log 65536$ this is $8x^3/255$.

Finally $h\rho_H\ge p(0)-p(h)$ by Jensen's inequality applied to the field weight. For a general Gibbs law condition on all edges outside the internal edge set of a box. The two conditional log partition functions differ from their respective free values by at most a constant times the perimeter at fixed parameters. For the lower bound one can leave a fixed-width inner border vacant where external dimers do not already cover it. For the upper bound drop the constraints imposed by crossing dimers and bound the boundary interactions. Average the conditional inequality and take the box lower limit. This proves (1).

The estimate concerns an average count. It does not bound the probability of seeing a defect in a given long column segment, since defects could cluster. It also supplies no upper bound on staggered correlations in the plane.

Run `python -B -I -X utf8 check.py` with NumPy. The [check](check.py) independently enumerates matchings across a cyclic seam, compares the two-row spectrum at both parameter choices, and tests the segment estimate. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
