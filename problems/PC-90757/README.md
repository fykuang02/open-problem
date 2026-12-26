# PC-90757 · A controlled scaling limit of the ANNNI domain walls

The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090757/) asks for a massless interval at **fixed** $\kappa>1/2$. Here is a partial result near the multiphase point for the original two-dimensional classical Gibbs measures. Set
$$
 z=e^{-2\beta},\qquad \kappa=\tfrac12+\frac{u z}{4\beta},\qquad
 K(r)=\frac{2(1-r)}{\pi}\sin\frac{\pi r}{1-r},\qquad
 F(u)=\max_{0\le r\le1/2}\{ur+K(r)\}.
$$
Take the thermodynamic limit first, then $\beta\to\infty$ at fixed $u>0$. Write $r_u$ for the unique maximizer. Denote a horizontal wall by $w_x=(1-\sigma_{x,0}\sigma_{x+1,0})/2$.

* The dimensionless pressure per site is $\beta(2-\kappa)+z F(u)+O(z^{3/2})$. In any translation-invariant Gibbs state, $\mathbb E w_0\to r_u$, $\mathbb E w_0 w_1=O(z^{3/2})$ and the probability of a vertical disagreement is $z K(r_u)+o(z)$.
* The full limiting row of walls is obtained by decoding a determinantal point process on a shorter lattice, as specified below. For $0<u<4$ the **limiting row** spin correlations have no Bragg atom at any momentum. For $u\ge4$ the limiting walls alternate. Neither assertion locates a phase boundary at fixed positive temperature.

The wall hopping picture is classical, including the Villain–Bak treatment discussed by [Chandra and Dasgupta](https://arxiv.org/abs/0705.0601) and the compressed free-fermion calculation for the **quantum** effective Hamiltonian by [Rieger and Uimin](https://arxiv.org/pdf/cond-mat/9604051#page=7). [Hu and Charbonneau](https://arxiv.org/abs/2012.09747) and [Keiser and Machta](https://arxiv.org/abs/2606.00882) study the phase diagram numerically. The contribution here is control of the thermodynamic approximation in the classical model, its consequences for every invariant Gibbs state, and a spectral conclusion for the limiting row.

## 1. Bracketing the pressure by strips

In a periodic row put $R=\sum_x w_x$, $A=\sum_x w_xw_{x+1}$. Relative to the constant-spin weight, the row factor is exactly
$$
 D=z^A e^{zu(R-A)}
$$
since the horizontal energy difference is $(2-4\kappa)R+4\kappa A$. A vertical disagreement costs a factor $z$. For later derivatives allow the independent replacements $z^A\mapsto(e^b z)^A$, vertical weight $z\mapsto a z$ with $a$ near 1, and multiply the row factor by $e^{zs\sum_x f_x}$, where $f_x=f(w_x,\ldots,w_{x+d-1})$ is any fixed bounded real word test. Denote the resulting pressure after subtracting the constant-spin baseline by $p(z,u,a,b,s)$.

Cut the horizontal direction into strips of $m=\lfloor z^{-1/2}\rfloor$ spins. Work first at widths divisible by $m$ and 4. The pressure exists for these bounded finite-range interactions at fixed parameters by the usual box tiling argument, since cutting a boundary costs at most a constant times its size. For an upper bound use open strips, dropping the factors involving a seam. Every deleted $e^b z$ penalty is at most one. The deleted terms in the other horizontal exponentials cost at most $Cz$ in log weight per seam per row. In particular the upper error is $O(z/m)$ even though $\beta$ diverges. For a lower bound require both end spins of every strip to be $+$ in every row, and forbid adjacent walls inside. Across all seams the wall is then zero and the discarded word terms cost at most $Cz$ as well. These comparisons hold before taking the vertical thermodynamic limit.

In a strip sum only terms fully inside. Its transfer matrix, restricted to the selected rows in the lower bound, is
$$
 T=D_s^{1/2}\left[\bigotimes_{i=1}^m(1+a z X_i)\right]D_s^{1/2},
$$
where $X_i$ denotes a spin flip acting on its factor and $D_s$ includes the deformations. Its contribution is $m^{-1}\log\lambda_{\max}(T)$ by taking arbitrarily many rows. Let $P$ project onto $A=0$. In the upper comparison the diagonal multiplier $D_s^{1/2}$ on $1-P$ has norm $O(\sqrt z)e^{O(zm)}$. The flip product differs from identity by $O(zm)$ and its terms of order two and higher have norm $O((zm)^2)$ by binomial expansion. Thus
$$
 PTP=P+z P\big[uR+s\textstyle\sum f_x+a\sum X_i\big]P+O((zm)^2),
 \quad
 \|PT(1-P)\|=O(\sqrt z\,zm),\quad
 \|(1-P)T(1-P)\|=O(z).
$$
All errors are in operator norm. The last block has top eigenvalue below the first for small $z$, and the off-diagonal bound is already $O((zm)^2)$ at this width. The same first-order formula holds for the lower restriction. Removing the two endpoint flips costs at most $2a$ in the first-order operator.

Write $H_m(s)$ for the bracket compressed to $A=0$ with only interior flips. Dividing the pressure by $z$, the bounds are
$$
 m^{-1}\lambda_{\max}(H_m(s)|_{++})-C\sqrt z
 \ \le\ p/z\ \le\
 m^{-1}\lambda_{\max}(H_m(s))+C\sqrt z.                         \tag{1}
$$
Here $++$ denotes fixed positive endpoints. The log expansion error divided by $mz$ is $O(mz)$, as required. The constants are uniform on compact parameter ranges with $a>0$.

## 2. The strip spectrum and pressure derivatives

Inside the allowed states a projected interior flip moves one wall by one bond, provided adjacent walls do not result. Indeed it toggles the two adjacent bonds, with $00\to11$ forbidden. Fix the first spin. With $k$ walls at positions $j_1<\cdots<j_k$ in $1,\dots,m-1$, send them to
$$
 y_i=j_i-(i-1)\quad\text{in }1,\dots,M,\qquad M=m-k.
$$
This is a bijection onto ordinary $k$-site subsets. Hops go precisely to nearest-neighbor hops into vacancies. At fixed positive endpoints one takes even $k$. The hopping matrix on the open chain is the sum of the one-body adjacency on the $k$-th exterior power since a hop never crosses another occupied site. Consequently the largest eigenvalue at $s=0$ in sector $k$ is
$$
 u k+2a\sum_{j=1}^k\cos\frac{\pi j}{m-k+1}.
$$
After division by $m$ this is $ur+aK(r)+O(1/m)$ uniformly in $r=k/m$ by a Riemann sum. Even $k$ alone approximate every density with $O(1/m)$ error, so (1) proves
$$
 p(z,u,a,b,0)=z\max_{0\le r\le1/2}(ur+aK(r))+O(z^{3/2}).        \tag{2}
$$
The derivatives $K'(0)=2$, $K'(1/2)=-4$ and $K''(r)=-2\pi\sin(\pi r/(1-r))/(1-r)^3$ give strict concavity and the asserted threshold at $a=1$.

For any of the linear log-weight parameters, an invariant Gibbs expectation of the corresponding local coefficient is a subgradient of pressure. Indeed apply Jensen to the conditional partition function ratio in a box at fixed exterior, then average the log inequality in the Gibbs state. Replacing boundary conventions on either side costs $O(|\partial\Lambda|)$ at fixed parameters. Translation invariance gives the assertion upon division by volume and passage to the limit. This also works for $\log a$. Apply it to $b$ using (2) at two fixed displacements of opposite sign to obtain $\mathbb E w_0w_1=O(z^{3/2})$. Apply it to $u$ and $\log a$ using uniqueness of the maximizer and then vanishing displacements. This gives the wall and vertical probabilities claimed above. In particular for fixed $u>0$,
$$
 \mu(\sigma_{0,0}\sigma_{0,y})
 \ge 1-2|y|[zK(r_u)+o(z)]
$$
by a union bound. This controls a growing range of separations.

## 3. Every fixed wall word

Define $\nu=r_u/(1-r_u)$. Take stationary binary occupations $n_j$ on the integer line whose all-occupied probabilities on any finite set are principal minors of
$$
 Q_{ij}=\frac{1}{2\pi}\int_{-\pi\nu}^{\pi\nu}e^{i(i-j)t}\,dt .
$$
Decode each zero as the symbol $0$, and each one as the two symbols $10$. To sample a physical origin, weight the occupation configuration by $(1+n_0)/(1+\nu)$ and choose uniformly among the symbols decoded from site zero. Equivalently, for a wall-word test $f$, let $g_f$ be the sum of its evaluations starting at the one or two symbols of block zero. Then the limiting answer is
$$
 \lim_{\beta\to\infty}\mathbb E_\mu f=(1-r_u)\mathbb E_Q g_f.       \tag{3}
$$
Here $\mu$ can vary with $\beta$. We give the argument since the free-fermion energy alone does not imply the word law without a uniqueness step.

First consider any sequence of normalized states of $H_m(0)$ in fixed wall sectors whose energy per original site tends to $F(u)$, with $a=1$. The sectors may vary with $m$. Equation (2)'s sector calculation forces $k/m\to r_u$ and the compressed hopping energy per compressed site tends to $2\sin(\pi\nu)/\pi$. Average the compressed fermion states over origins in the open chain, extending by empty sites outside. Every subsequential local limit is translation invariant, by the endpoint error, with density $\nu$. Its one-particle density is a positive contraction by the CAR and a Fourier multiplier $q(t)$ by translation invariance. Hopping energy is $\int 2\cos(t) q(t)\,dt/(2\pi)$. Under $0\le q\le1$ and fixed integral this is maximized uniquely a.e. by the indicator of $[-\pi\nu,\pi\nu]$, by subtracting the threshold $2\cos(\pi\nu)$. The limiting energy attains that maximum.

Such a projection covariance uniquely fixes the whole fermion state. For an empty mode its annihilator kills the cyclic vector, and for a filled mode its creator does so, by the squared norms. Split each test vector into these two parts and use the CAR to move the killing operators to their respective ends. The resulting pairing recursion gives the quasi-free moments and in particular the displayed minors. This argument applies also at full filling. Compactness here can be obtained by diagonal selection of all finite matrix expectations. Hence convergence holds for all fixed local tests.

The finite inverse map decodes exactly $m$ symbols, with the appended last zero deleted to leave $m-1$ bonds. Accordingly $\sum_x f_x$ differs from the sum of the compressed local $g_f$ by $O_f(1)$ in norm at the ends. Dividing by $m$ gives the right side of (3) on every such near-maximizing sequence.

Finally bound the subgradient at $s=0$ by secants at $\pm h$ using (1)–(2). Take $h=z^{1/4}$. An upper-strip maximizing vector at either displacement can be chosen in a fixed wall sector with fixed first spin, and is within $O(h+1/m)$ in energy density of the unperturbed maximum. Its word expectation therefore converges as just proved. For the upper secant at $h$, the displaced maximum minus the undisplaced maximum is at most $h$ times the sum of word expectations in that vector. At $-h$ the corresponding bound after division by $-h$ goes in the opposite direction. The strip errors cost $O(\sqrt z/h)$, which vanishes. The subgradient sandwich proves (3).

## 4. Absence of spin Bragg atoms in the limiting row for $0<u<4$

Spin products on a row are determined by wall parity. For calculating them one can choose the initial spin by a fair sign. The decoded law with weighted origin is stationary by shifting the summation over block symbols by one position. Here $0<\nu<1$. Put $N_j=\sum_{i=0}^{j-1}n_i$. The projection kernel gives
$$
 \operatorname{Var}N_j=2\sum_{r\ge1}\min(r,j)|Q_{0r}|^2
   =\pi^{-2}\log j+O_\nu(1)
$$
by the bounded partial sums of $\cos(2\pi\nu r)$ and $Q_{0r}=\sin(\pi\nu r)/(\pi r)$. The minors expansion yields $\mathbb E t^{N_j}=\det(1+(t-1)Q_{[0,j)})$. For $|t|=1$ its modulus is at most $\exp[-(1-\Re t)\operatorname{Var}N_j]$, by applying $|1+(t-1)p|^2=1-2(1-\Re t)p(1-p)$ to each eigenvalue.

At momentum $k$, start at a block boundary with spin $+$. Write $t=-e^{ik}$ and $G_j=e^{ikj}t^{N_j}$. The Fourier sum of the spins in block $j$ is $G_j(1-e^{ik}n_j)$. If $t\ne1$ this is a fixed linear combination of $G_j,G_{j+1}$. Since the absolute expectation of $G_{j+h}\overline G_j$ tends to zero with $h$ by the determinant estimate, the first $m$ blocks have Fourier sum of mean square $o(m^2)$. For $t=1$ the sum uses $(-1)^j(1+n_j)$, with bounded mean and variance $O(m)$ by summability of the occupation covariances $-|Q_{0h}|^2$ for $h\ne0$.

For $L$ physical sites take $m=\lfloor L/(1+\nu)\rfloor$. The squared length discrepancy between $m+N_m$ and $L$ has expectation $O(1+\log L)$. Since the spins have modulus one, this change and shifting the start within a block are negligible after normalization by $L$. Weighting the origin has bounded density and preserves convergence to zero in mean square. Thus the normalized spin Fourier sum has vanishing mean square at every fixed $k$. By spectral representation and bounded convergence this is exactly absence of atoms in the limiting correlation measure.

This conclusion takes the scaling limit **before** the long-distance test. It supplies neither pointwise decay for every Gibbs measure at fixed parameters nor a power-law lower bound for unbounded vertical distances at one fixed temperature. The existence of the requested interval remains open.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) compares strip matrices with the compressed spectrum and tests the decoded correlations. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
