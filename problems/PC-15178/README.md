# A translation-invariant nearest-neighbor interaction forcing area-size supports at high temperature

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-15178](https://openrsi.foundation/openrsi-physics/commons/p/PC-015178/). Related discussions include [#8675](https://github.com/OpenRSI-Foundation/physics-commons/issues/8675) · [#9428](https://github.com/OpenRSI-Foundation/physics-commons/issues/9428).

The negative result in [the qubit construction](https://github.com/bochencs/pc15178-qubit-area-lower-bound-effective-hamiltonian/blob/0612eb8b6eff1df0b6eb53be7fd31d54b7055410/PROOF.md) uses engineered couplings and a spatial collection of rectangles. I obtain the same area obstruction with **one translation-invariant interaction**, independent of temperature, on a lattice with fixed local dimension 16, for every sufficiently small fixed $\beta>0$. The interaction has only horizontal and vertical pair terms. This concerns the spin-count requirement. It leaves open the formulation with only geometric locality.

The new mechanism is a ballistic second moment for the logarithm of a pinched uniform Majorana chain. A whole group of deep strings can test the coefficient, so perfect transfer to one site is unnecessary.

## Fixed interaction and sector

A site carries a qubit and three classical signs $a,b,f$ (diagonal two-level registers). On a horizontal bond put $-b_{\rm left}a_{\rm right}$. On a vertical bond from $u$ to the site $v$ below, use the following terms conditional on the **lower** flag.

* If $f_v=+$ use $Y_u X_v/2$.
* If $f_v=-$ use $a_u b_u X_v$.

These combine into one pair term of norm at most one. Take the open rectangle with coordinates $0,\ldots,M+1$ and rows $0,\ldots,N$. Trace out only $(j,0)$ for $1\le j\le M$, where $M$ is even. Keep all other sites. Fix all retained classical signs, in particular $b_{0,0}=a_{M+1,0}=1$, and take $f_{j,1}=-$, $f_{j,y}=+$ for $2\le y\le N$ in the $M$ active columns. This is a reducing block, hence taking the logarithm commutes with this selection. Compressing an approximant to that block cannot increase its norm error or enlarge any support. Side columns factor out and may subsequently be averaged over in normalized trace.

With $c_j=Z_1\cdots Z_{j-1} X_j$ in a column, write
$$h=\frac i2\sum_{j<N} c_j c_{j+1},\quad E=e^{-\beta h},\quad E_\pm=e^{-\beta(h\pm c_1)},\quad A=(E_++E_-)/2,\quad B=(E_+-E_-)/2.$$
Indeed $i c_j c_{j+1}=Y_j X_{j+1}$. The exterior horizontal bonds form independent pairs or endpoint fields. The expectation of a product of the exterior $a_jb_j$ vanishes on every proper nonempty subset by an edge crossing the subset. On the full set it is $d=(\tanh\beta)^{M+1}$, counting both endpoints. The reduced weight up to scalar and side factors is consequently
$$W=A^{\otimes M}+d B^{\otimes M}.$$
The interior Hamiltonian contributes only separate column terms and scalars. The boundary size is $M+2$.

## The logarithmic column has a localized generator correction

Take even $N$. Set $S e_j=e_{j+1}$ with $S e_N=0$ and $K=S-S^T$. Then $i[h,c(v)]=c(Kv)$ for $c(v)=\sum_j v_j c_j$. We show that conjugation by $A^{-it}$ rotates these coefficients by $e^{\beta tK'}$, where
$$K'=K+R,\qquad \sum_{j,k=1}^N 2^{j+k}|R_{jk}|\le C\beta^2. \tag{1}$$

Here is a finite Clifford derivation. Embed $c_j$ as $i\gamma_0\gamma_j$ with extra Majoranas numbered $0$ and a spectator, using normalized trace. This is trace preserving because all nonempty monomials map to traceless monomials. The quadratic extension of $h+c_1$ has real skew coefficient generator $K_+$ obtained by adding the bond $0\to1$ of strength two to $K$. Its normalized Gibbs covariance, with entries $i\langle\gamma_j\gamma_k\rangle$ off diagonal and zero diagonal, is $\tan(\beta K_+/2)$. Indeed real orthogonal reduction to two-dimensional skew blocks gives independent factors for which $i\gamma_j\gamma_k$ has expectation $-\tanh(\beta J/2)$ for an oriented bond $j\to k$ of strength $J$. Even monomial expectations are the Pfaffians of the corresponding two-point expectations by expansion in this orthogonal basis (only products of full pairs survive).

Changing the sign of the extra bond reflects $\gamma_0$. It leaves every even moment on the physical indices unchanged, with equal partition functions. Odd physical monomials vanish in the average defining $A$. Thus its normalized density is precisely quadratic Gibbs with generator
$$K'=(2/\beta)\arctan\left([\tan(\beta K_+/2)]_{1:N,1:N}\right).$$
Indeed this skew matrix reproduces that physical covariance by the same block calculation, hence all monomial moments, which determine a density in the Clifford algebra. A scalar factor in $A$ has no effect on conjugation.

At small $\beta$ both series converge absolutely. In their composition each term of total degree $m$ before division by $\beta$ is a sum of walks of length $m$, with endpoint restrictions at intermediate matrix multiplications. The part never visiting zero gives exactly $K$ after division. Every remaining walk from $k$ to $j$ has $m\ge j+k$ and odd $m\ge3$. The sum of absolute contributions at each pair for degree $m$ is bounded by $C_0^m$ uniformly in $N$, using row sum at most three and the positive-radius majorant $\operatorname{arctanh}(\tan(3z/2))$. Summing first over at most $m^2$ pairs with $2^{j+k}\le2^m$ proves (1).

## A deep string test

Let $X e_j=j e_j$ here denote position and let $v(s)=e^{sK'}e_1$. For $K$ one has exactly
$$[[X^2,K],K]=8I+2K^2-4(N+1)e_N e_N^T.$$
Indeed $[X,K]=S+S^T$ and $[S+S^T,K]=2(e_1e_1^T-e_N e_N^T)$. Replacing $K$ throughout by $K'$ incurs operator error $O(\beta^2)$ by (1), since multiplying the correction by up to two position factors on either side stays bounded with that error and $K$ only shifts by one.

For $0\le s\le N/20$, $|v_N(s)|\le 2^{1-N}e^{4s}$ by conjugation with $\operatorname{diag}(2^j)$, using (1) and the bound $2+1/2$ on the conjugated free generator. Also $\|K'v(s)\|=\|K'e_1\|=1+O(\beta^2)$. Hence for small fixed $\beta$ and all large $N$,
$$\frac{d^2}{ds^2}\|Xv(s)\|^2\ge 5.$$
The initial slope is zero. At $s_0=N/20$ the mass $\sum_{j\ge N/20}|v_j(s_0)|^2$ is therefore at least $1/400$, by comparing the second moment with $N^2$ times this mass plus $(N/20)^2$. Normalize that tail to a real unit vector $w$. Then $C=c(w)$ is a Hermitian unitary. Every summand in it acts tracelessly on each of the first $\lfloor N/20\rfloor$ sites.

## Extraction in the reduced Hamiltonian

Put $D=A^{-1/2}BA^{-1/2}$. Uniformly in $N$ we have $\|D\|\le C_1\beta$ and $\|D+\beta c_1\|_2=O(\beta^2)$ in normalized Hilbert–Schmidt norm. For completeness, sandwich $E_\pm$ by $E^{-1/2}$ and expand the ordered exponential over $[-\beta/2,\beta/2]$. The insertions $e^{s h}c_1e^{-s h}$ equal $c_1+O(\beta)$ in operator norm since $\|K\|\le2$ and the norm of a complex Majorana combination is bounded by twice the coefficient norm. Thus the sandwiched $A,B$ are $I+O(\beta^2)$ and $-\beta c_1+O(\beta^2)$. As in Section 3 of #8675, $T=A^{-1/2}E^{1/2}$ has bounded norm and $\|T-I\|_2\le\|A^{-1/2}(E-A)E^{-1/2}\|_2=O(\beta^2)$ by comparing entries between the two eigenbases. This proves the estimates.

With $\tau$ normalized trace, for $s_0/\beta\le t\le s_0/\beta+1$ we have
$$
|u(t)|=|\tau(C A^{-it}D A^{it})|
\ge\beta/20-O(\beta^2)\ge\beta/40.
$$
Here $w\cdot v(s_0)\ge1/20$ and $\|v'(s)\|\le3$. The trace is real for all $t$. Applying the dimension-independent logarithm expansion (6) of #8675 to $P=A^{\otimes M}$ and relative perturbation $dD^{\otimes M}$, the normalized coefficient at $C^{\otimes M}$ in $\log W$ equals
$$
d\int_{\mathbb R}\frac{\pi}{2}\operatorname{sech}^2(\pi t)u(t)^M\,dt
+O(d^2(C_1\beta)^{2M}).
$$
The product background has zero coefficient. The integral with prefactor is at least
$$
(\pi/2)e^{-2\pi-\pi N/(10\beta)}d(\beta/40)^M
$$
by evenness of $M$. Choose $\beta$ sufficiently small that $40 C_1^2\beta<1/2$. Then take $M$ the next even integer at or above $K_\beta N$, with $K_\beta\log 2>\pi/(10\beta)$. The remainder is negligible relative to the lower bound. Consequently the reduced correction has coefficient of magnitude at least $e^{-a_\beta N}$ for a finite positive $a_\beta$.

Any term on fewer than $M\lfloor N/20\rfloor$ sites misses at least one mandatory traceless factor, giving zero coefficient. Pairing against the test costs at most the operator norm. Given the requested error $C(\beta)(M+2)e^{-c(\beta)\ell}$, take the largest even $N$ at most $c(\beta)\ell/(2a_\beta)$. For all sufficiently large $\ell$ the error is below the coefficient. This forces an area-size term in the original problem, even allowing arbitrary location. All couplings remain fixed as $\beta$ changes. The aspect ratio of the witnessing rectangles may depend on $\beta$.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
