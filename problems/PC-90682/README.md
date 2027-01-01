# Finite-temperature perimeter suppression and a strict Maxwell bound for the square t–J model

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090682/) [PC-90682, #5318](https://github.com/OpenRSI-Foundation/physics-commons/issues/5318).

## Results

Use $t=1$, $V=L^2$, $L\in4\mathbb N$, $L\ge16$, $N$ electrons and $P$ the diagonal number of electron-hole bonds. Put $J_*=15/4$, $d=8\cdot10^{-7}$, $\lambda=\min(1,J/J_*)$ and

$$
\kappa=\lambda J_*d/4+(J-\lambda J_*)/5-(1-\lambda).
$$

Let $a_L$ be the largest eigenvalue per site of the sum of singlet projectors at full filling. For **every $J\ge3.749998$** we obtain $\kappa>0$ and

$$
H(J)+Ja_L N\ \ge\ \kappa P. \tag{1}
$$

Thus $\delta_{\rm ps}=1$ in this range. The threshold change is small. The main additional result concerns **thermal** interfaces. Let $F_N$ be canonical free energy at inverse temperature $\beta$ and $f=F_V/V$. Put

$$
u=2^{30}e^{1-\beta\kappa},\qquad
B(u)=\tfrac43\frac{(3u)^4}{1-3u}.
$$

Whenever $3u<1$,

$$
\begin{aligned}
-\log2-V B(u)&\le\beta(F_N-N f)\le \beta J(L+1),\\
\langle P\rangle_{\beta,N}&\le \beta J(L+1)+\log2+V B(u). \tag{2}
\end{aligned}
$$

In particular both the perimeter density and $\beta$ times the absolute free-energy departure per site from the thermal endpoint chord are $O(e^{-4\beta\kappa})$ in the thermodynamic limit, uniformly in density. The bound is very low-temperature near the threshold. It does not imply a fixed positive-temperature coexistence interval or a unique droplet shape. The question at arbitrary $J>0$, including $J=0.4$, remains open here.

## Sources and exact input

The [original numerical study](https://arxiv.org/abs/cond-mat/9611195) discusses the Maxwell construction. For the rigorous large-exchange branch, [#5559](https://github.com/OpenRSI-Foundation/physics-commons/issues/5559) ([proof](https://github.com/QingyunQian/OpenProblemHunter/tree/958233cae4b7e1645fe0e07c1158e909721261ac/problems/PC-090682-result)) gave the perimeter cost at 8, [#5925](https://github.com/OpenRSI-Foundation/physics-commons/issues/5925) ([proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90682/tree/b7d094d0d2174811e70b98c517a2df75dbfb8675)) improved the threshold to $4000/627$ and obtained ground-state perimeter tails, and [#5899](https://github.com/OpenRSI-Foundation/physics-commons/issues/5899) ([proof](https://github.com/QingyunQian/OpenProblemHunter/tree/ba4d9466d4659f6ac13bf9df50348f6fa2dcd976/problems/PC-090682-ladders)) reached 6.05 with an external variational bound. [#6375](https://github.com/OpenRSI-Foundation/physics-commons/issues/6375) ([proof](https://github.com/Schuture/physics-commons-solutions/tree/d04f5de58580a5f9d54a10d89cf94edf7c5f89f6/PC-90682-tj-phase-separation)) reached 3.82 with a window and exchange decomposition. I use [#6827](https://github.com/OpenRSI-Foundation/physics-commons/issues/6827) ([proof](https://github.com/QingyunQian/OpenProblemHunter/tree/36ce0cff7de438104491c881ee9a046a785f7e9a/problems/PC-090682-tj-phase-separation-v2)), Sections 4–7, which reached 3.75. **Its computer-assisted local and spin bounds are external inputs. I have not independently replayed its large certificates.** The local check here concerns the new deductions.

For precision I spell out which intermediate statements are used. For a mask $S$ of occupied sites write $A(S)$ for the singlet-projector sum on occupied bonds and $T$ for projected hopping with its sign. For four nonnegative incident weights $v$ let $\alpha_\infty(v)$ be the maximum eigenvalue per site of the full spin sum with these four weights repeated on the horizontal even/odd and vertical even/odd matchings. Swapping either pair is a translation. Let $\alpha_\beta(v)$ denote the corresponding $(\beta V)^{-1}\log\operatorname{Tr}\exp(\beta\,\cdot)$.

The window certificate of #6827, divided by its $q=10^7$, provides a nonnegative residual weighted spin sum $R_*(S)$ on occupied bonds and a diagonal $D(S)$ such that

$$
H(J_*)\ \ge\ -R_*(S)-D(S). \tag{3}
$$

The right side is block diagonal over masks. To obtain (3), sum their positive window operators, cancel the telescoping shifts and write $R_*$ as $J_*A$ minus the exchange retained inside the windows. Thus $D$ is the sum of their distributed diagonal terms. Write $v^*_y$ for the incident weights of $R_*$ at $y$. Then

$$
\sum_{y\in S}\alpha_\infty(v_y^*)+D(S)
\le J_*a_L N-J_*(a_L-a_0)\#\{y\in S:\deg_S y<4\},\qquad
a_0=1.167579 . \tag{4}
$$

Here is the accounting behind the extra term. In Section 5, at each site convexity of $\alpha_\infty$ and the budgeted moves bound the residual value by $J_* b_y$ minus the credited move prices. For degree four the baseline is $b_y=a_L$, and for smaller degree it is the certified upper bound for that depleted pattern. This is the **site estimate before** applying the global chessboard inequality. Indeed each move is a fraction of the original incident vector changed to its prescribed weakened vector. The fractions sum to at most one by the budgets. Any further weight deletion only decreases the maximum eigenvalue. For full sites a lower bound $a_0$ can be used in the prices since the true baseline is $a_L$. The diagonal in Section 6 restores at most the credited prices and adds $J_*(a_0-b_y)$ per deficient site, zero for degree four. Equivalently their diagonal table uses $b_{15}=a_0$ for a full pattern. This proves (4) without replacing $a_0$ by $a_L$ at the deficient sites.

From their printed rectangle bounds it suffices to use the conservative inequality

$$
a_L\ge \frac{44.4424026613}{16}
-\frac{241941}{192000}-\frac{44795}{4\cdot32000}
=1.16757985383125>a_0+d.
$$

No upward rounding of this lower bound is needed. There are at least $P/4$ deficient occupied sites. For the original unit occupied weights $v_y^0$, the static tables of #6827 also give

$$
\sum_{y\in S}\alpha_\infty(v_y^0)\le a_L N-P/5 .
$$

In fact for degrees $0,1,2,3$ the respective upper bounds are $0,1/2,3/4,91524/96000$. Each deficit from $a_0$ pays at least $1/5$ per missing neighbor.

## 1. Retaining the spin degrees of freedom

The hopping satisfies $T\ge-P$ by the row sum bound in the occupation-spin basis. Interpolating (3) gives

$$
H(J)\ge -R(S)-\lambda D(S)-(1-\lambda)P,\qquad
R=\lambda R_*+(J-\lambda J_*) A .
$$

For incident weights $v_y$ of $R$, subadditivity and homogeneity of the maximum eigenvalue give

$$
\sum_{y\in S}\alpha_\infty(v_y)+\lambda D(S)+(1-\lambda)P
\le Ja_L N-\kappa P. \tag{5}
$$

The finite-temperature spin chessboard estimate is

$$
\beta^{-1}\log\operatorname{Tr}_{S} e^{\beta R(S)}
\le \sum_{y\in S}\alpha_\beta(v_y).
$$

To recall its proof, pad empty sites by uncoupled spins. Rotate one sublattice so every singlet projector becomes the projector onto $(|00\rangle+|11\rangle)/\sqrt2$, a sum of four real matrix units paired with themselves, divided by two. Bisect the torus across opposite bond cuts. The trace Trotter expansion in the nonnegative crossing couplings and Cauchy–Schwarz give a log partition function bounded by the mean of the two reflected ones, retaining the cut weights. Treat each site as carrying its four incident weights labelled by matching. Opposite ends agree, and reflections preserve matching labels. The column estimate follows by subtracting the mean of the constant-column log partitions and maximizing the remainder over allowed column words from the finite weight alphabet. Reflecting either half preserves maximality because the subtracted term averages exactly. A maximizing word with a longest constant run must be constant, by reflecting at the end of the run and duplicating up to half the ring. Repeat on rows of the disseminated patterns. This is the argument of Section 3 of #6827 at finite $\beta$. The padded sites contribute exactly $\beta^{-1}\log2$ on both sides and cancel.

Taking $\beta\to\infty$ gives (1) from (5). For a matching upper bound choose $N$ occupied sites in complete consecutive rows and part of the next, with $P\le2L+2$. Restrict a translation and square-symmetry averaged full spin ground state to this set. The hopping expectation is zero, and its $2N-P/2$ occupied bonds have the full mean. The excess is at most $JP/2$. This proves the endpoint chord in the thermodynamic limit by the existence of the limit stipulated in the question.

## 2. Thermal cost only at the interface

The key point is to compare with the **thermal** full spin pressure $-f=\alpha_\beta(J\mathbf1)$, rather than discard all spin entropy. At sites where $v_y=J\mathbf1$, the difference $\alpha_\beta-\alpha_\infty$ is exactly $-f-Ja_L$. Everywhere else it is at most $\beta^{-1}\log2$. There are at most $30P$ exceptional occupied sites. Indeed the certificate retains zero window exchange on a fully occupied window, so every exceptional site belongs to a mixed $4\times3$ window, including those with missing neighbors. Each mixed window contains a mixed edge by connectedness. The union of windows containing a given horizontal edge occupies at most $6\cdot5$ sites, and for a vertical edge at most $7\cdot4$. Consequently (5) and the trace estimate yield

$$
\beta^{-1}\log\operatorname{Tr}_{S} e^{\beta R(S)}
+\lambda D(S)+(1-\lambda)P
\le -N f-\kappa P+30\beta^{-1}P\log 2 .
$$

Now add the diagonal tilt $+P$ to the dimensionless exponent $-\beta H$. Monotonicity of trace exponential by the eigenvalue min-max principle and the mask decomposition give

$$
\operatorname{Tr}_N e^{-\beta H+P}\le
e^{-\beta Nf}\sum_{|S|=N}u^{P(S)} .
$$

No interchange of hopping with the perimeter operator is used. The dual disagreement edges form an even graph, since changes around any plaquette have even parity. A given edge set determines at most two binary masks on the connected torus. Decompose the graph deterministically into edge-disjoint simple cycles, allowing winding. Each has length at least four, and there are at most $4V\,3^{\ell-1}$ cycles of length $\ell$ by nonbacktracking counting. Dropping compatibility, the generating sum is bounded by twice the product of $1+u^{|\gamma|}$ over all cycles $\gamma$, hence by $2e^{VB(u)}$.

Finally restrict the full spin **Gibbs** state to the same row mask as above. Its entropy is at least $N/V$ times the full entropy. Indeed sum the entropy chain rule for all translations of the mask with one fixed site ordering. By strong subadditivity each conditional entropy is at least that conditioned on all earlier sites, and each site occurs $N$ times. By the variational principle $F_N\le Nf+J(L+1)$. The untilted trace is at most the tilted one, giving the other free-energy bound. Convexity of $\log\operatorname{Tr}_N e^{-\beta H+tP}$ bounds its derivative at zero by the increment up to $t=1$. This proves the remaining claim in (2).

## 3. Other even volumes in the thermal limit

For clarity the thermodynamic statement uses a limsup in size at each fixed $\beta,J$. It extends from (2) to all even sides without assuming convergence of thermal correlations. Let $M=4\lfloor L/4\rfloor$, $r=L^2-M^2=O(L)$. Replace the $L$ torus by the $M$ torus with $r$ extra isolated sites. Each exponent $-\beta H+tP$, $t=0,1$, changes in operator norm by $O_{\beta,J}(L)$ since only $O(L)$ bonds change. Thus the corresponding log traces at every $N$ change by at most that amount. In particular comparing full fillings gives $V f_L=M^2 f_M+O_{\beta,J}(L)$, including the $r$ free spins. The full spin free energies per site are bounded at fixed $\beta,J$ by the bond norms and spin dimension.

In the isolated-site system sum the tilted bound of Section 2 on the $M$ torus over exterior occupations $n$, with multiplicities $\binom r n 2^n$ for feasible $N-n$. Replacing $(N-n)f_M$ by $N f_L$ costs $O_{\beta,J}(L)$ uniformly. The multiplicities sum to at most $3^r$. Hence the same bound on the tilted log trace holds with $VB(u)$ and additive $O_{\beta,J}(L)$. The row-mask trial and convexity argument on the $L$ torus are unchanged. Dividing by $V$ and letting $L$ grow gives the stated uniform thermal limsup bounds.

## Reproduction

Run `python -I -B check.py` with Python 3.10 or newer. The exact tests check the threshold arithmetic and window union counts, then enumerate all 65,536 masks on a four-square torus to test parity, multiplicity and row perimeters. They do not recheck the earlier large certificates. The output in [check_output.txt](check_output.txt) is a local check. This problem uses expert review.
