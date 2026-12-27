# PC-91077 · A faster finite-size bound for the full critical Ising curvature

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091077/) · [Zhang and Cui, #9551](https://github.com/OpenRSI-Foundation/physics-commons/issues/9551) · [Earlier full-band submission #10322](https://github.com/OpenRSI-Foundation/physics-commons/issues/10322) · [Checks](check.py) · [Output](check_output.txt) · [Work log](log.md)

**Quantitative extension.** For even $N\ge4$, with the finite-size coefficients and the constant of the question, I obtain
$$
 |b_N-c_*/2|+|c_N-c_*|\le C N^{-1/5}\log^2(2N).                       \tag{1}
$$
This improves the power $1/6$ in the [rate supplement by bochencs](https://github.com/bochencs/pc91077-critical-ising-stabilizer-curvature/blob/ee56db6faa108e32c0335061ca6b6877f74f8b77/RATE.md), whose bound is $O(N^{-1/6}\sqrt{\log(2N)})$. The ratio tends to zero. No sharpness or better small-size numerical constant is claimed. I use the convergence proof and moment estimates from [the same submission](https://github.com/bochencs/pc91077-critical-ising-stabilizer-curvature/blob/ee56db6faa108e32c0335061ca6b6877f74f8b77/PROOF.md), denoted by P below, and denote its rate supplement by R. The convergence assertion itself is due to that submission. This note does not rely on the unproved endpoint estimate in [my original partial approach](https://github.com/fykuang02/open-problem/tree/a417e057060ea503d3fa66a6e9277c2ca0ac9e59/problems/PC-91077).

Two improvements enter. First, the grid pairing with a determinant twist requires **exactly one** coordinate to shift by $2N$. Estimating both complementary coefficients removes a loss from counting possible lifts. Second, a comparison of circle moments with Gaussian moments only needs Jack diagrams with a long first column. This matters most when the two Fourier indices are very different.

## 1. Reduction and inputs

Use the normalization of [Zhang and Cui, Sections 2–5](https://github.com/DelicateNorman/ising-curvature/blob/9a7890c128ec14961ae3bf25a3c334b4022d2b63/proof.md). The size $n$ ensemble has weight $|\Delta(x)|^4/Z_n$ where $\Delta$ is the Vandermonde and $Z_n=(2n)!/2^n$. The reference measure is the product uniform measure on the $2n$-th roots of unity (grid $g$) or the product uniform measure on the unit circle ($c$). At $n=N$, let $V=(x_i^k)_{1\le i\le N,\,0\le k<N}$, $L=V^{-1}\operatorname{diag}(x_i^N)V$, $\bar k=N-1-k$, $t_k=(4N)^{-1}\cot(\pi(k+1/2)/N)$, $T=\operatorname{diag}(t_k)$. The finite-size formula and limit from P are
$$
 b_N=-2\operatorname{tr}T^2-8\mathbb E_g(\operatorname{tr}LT)^2
           +2\mathbb E_g\operatorname{tr}((LT)^2),\qquad
 c_N=4b_{2N}-2b_N,\qquad b_N\longrightarrow c_*/2.
$$
All three terms use the full band. For $k,l<N/2$ write
$$
 u=k+1,\quad v=l+1,\quad w=\max(u,v),\quad m=\min(u,v),\quad
 H_s=\log(2s),\quad B_s=s^{-1/4}\sqrt{H_s}.
$$
Let $F_{kl}$ be $\Delta$ times the determinant replacing column $k$ of $V$ by the powers $x_i^{N+l}$. Put $X_k=F_{kk}$ and $Y_k=(\prod_i x_i)^{2N-2}\overline{X_k}$. For these polynomials use unweighted product inner products divided by $Z_N$, linear in the first argument, and their induced norms. Cramer's rule gives
$$
 \langle X_k,X_l\rangle_g=\mathbb E_g L_{kk}\overline{L_{ll}},
 \qquad \langle X_k,Y_l\rangle_g=\mathbb E_g L_{kk}L_{ll}.
$$
On the grid $\operatorname{tr}LT=2i\sum_{k<N/2}t_k\Im L_{kk}$. Thus these pairings suffice for the squared trace.

Here are the quantitative inputs used below.

* By P (1), $\|L_{ij}\|_{L^2(\mathbb P_g)}\le C B_{\max(d_i,d_j)}$ for $d_i=1+\min(i,\bar i)$. Also $\|X_k\|_c,\|X_k\|_g\le C B_u$ by P Sections 3–5. For the diagonal term take $q=N-1-k$, $p=k$, $D=N$ in P (5) and (6). The factor $\sqrt N/\sqrt{N-k}$ stays bounded for $k<N/2$, so the diagonal estimate extends to the cutoff $K$ below. For $k,l\le N^{1/2}$, $F_{kl},F_{\bar k,l}$ have both norms at most $C B_w$, also for the reflected Laurent polynomial $(\prod_i x_i)^{2N-2}\overline{F_{kl}}$, by R Section 1.
* Let $e_j,h_j$ denote elementary and complete symmetric polynomials respectively, and $\mathcal G$ the expectation with independent centered circular Gaussian power sums of variance $j/2$. We use the comparison from [Jiang and Matsumoto, (4.1), (4.3), Lemma 4.2](https://arxiv.org/abs/1102.4123) as in P Section 3. On homogeneous holomorphic symmetric polynomials of degree $s<n/2$, the weighted circle form at $n$ particles is obtained by multiplying each orthogonal Jack component of the Gaussian form by
$$
 R_\lambda(n)=\prod_{(i,j)\in\lambda}\left(1+\frac1{2n+j-2i}\right).
$$
In particular all multipliers are bounded above by an absolute constant, and differ from one by $O(s/n)$.
* For indices with $i+j<n/2$ use R (R3), (R6),
$$
 \mathbb E_{c,n}|e_i e_j|^2
 \le \frac{C\log(2+\min(i,j))}{\sqrt{(i+1)(j+1)}},\qquad
 \mathcal G(|e_i h_j|^2)\le\frac{C}{\sqrt{(i+1)(j+1)}}.                 \tag{2}
$$
For instance, inside $|W_d\overline{e_i}h_j|^2$ one can replace $\overline{e_i}$ by $e_i$ pointwise before applying the holomorphic degree comparison. Here $W_d$ is defined just below.

It suffices to consider large $N$. The diagonal cutoff will be $K=\lfloor N^{4/5}\rfloor$ and the cutoff for the trace of the square will be $J=\lfloor N^{1/2}\rfloor$. Assume $4K+4<(N-1)/2$ throughout.

## 2. One-coordinate coefficient bounds

For any alphabet write $P(z)=\prod_i(1-zx_i)$, $W_d=[z^d]P(z)^2$. First, if $d+i+j<n/2$, then
$$
 \mathbb E_{c,n}|W_d e_i h_j|^2
 \le C(d+1)\sqrt{\frac{i+1}{j+1}}.                                   \tag{3}
$$
By the bounded Jack comparison it suffices to prove this under $\mathcal G$. In variables $t,a,b$ use the generating function $P(t)^2P(a)/P(b)$. The generating function paired with its coefficientwise conjugate in $T,A,B$ is
$$
 \frac{(1-tB)(1-bT)(1-aB)^{1/2}(1-bA)^{1/2}}
 {(1-tT)^2(1-aA)^{1/2}(1-bB)^{1/2}(1-tA)(1-aT)} .
$$
This follows by Gaussian pairing. Take exponents $(d,i,j)$ on both sides. Write $q$ for the exponent in $aA$, $r$ for that in $bB$. For fixed choices of the two linear numerator terms, the two half-power numerator exponents are $j-r$ or $j-r-1$, determined by the $b,B$ counts. The remaining exponents are then determined by $a,A,t,T$, with incompatible choices discarded. The double pole in $tT$ costs at most $d+1$. The sum over $0\le q\le i$ of the half-pole coefficients is at most $C\sqrt{i+1}$. The half-power coefficients are $O((1+s)^{-3/2})$ at degree $s$, so the sum over $r$ costs at most
$$
 C\sum_{r=0}^j(r+1)^{-1/2}(j-r+1)^{-3}\le C(j+1)^{-1/2}.
$$
This gives (3).

Single out one coordinate $y$ and let the remaining $N-1$ variables have Vandermonde $\Delta'$ and product $e'$. All symmetric polynomials below refer to these remaining variables. Denote the coefficient of $y^{2N-1+r}$ in $X_k$, divided by $\Delta'^2 e'$ and a common sign, by $U_{k,r}$. For $r\ge0$,
$$
 U_{k,r}=(-1)^k\overline{e_k}[z^{k-r}]P(z),                          \tag{4}
$$
with the convention that a negative coefficient is zero. For $r\ge1$,
$$
 U_{k,-r}=(-1)^k\overline{e_k}
        \sum_{a=0}^k W_{a+r}h_{k-a}
       -W_{r-1}\sum_{i=0}^{k-1}(-1)^i\overline{e_i}h_{i+1}.           \tag{5}
$$
Indeed the interpolation identity in P Section 7 gives $X_k=(-1)^{N+1}\Delta^2(\prod_i x_i)\sum_{i=0}^k(-1)^i\overline{e_i(x)}h_i(x)$ on the circle. This also follows by polynomial division as in P Section 4. Insert
$e_i(x)=e_i+y e_{i-1}$ and $h_i(x)=\sum_{a=0}^i y^a h_{i-a}$. Cancellation leaves
$$
 (-1)^k\overline{e_k}\sum_{a=0}^k y^a h_{k-a}
 -y^{-1}\sum_{i=0}^{k-1}(-1)^i\overline{e_i}h_{i+1}.
$$
The remaining $y$ factor after removing $\Delta'^2 e'$ is $y^{2N-1}P(1/y)^2$. The nonnegative side (4) uses $P^2/P=P$.

Let $|\!|\!|\cdot|\!|\!|$ denote the weighted $L^2$ norm on the remaining circle variables. Equations (2)–(5) imply, for $k<K$,
$$
 \sum_{r=0}^k |\!|\!|U_{k,r}|\!|\!|
 \le C\sqrt{u H_u},\qquad
 |\!|\!|U_{k,-r}|\!|\!|\le C u\sqrt{r+1}\quad(0\le r\le K).           \tag{6}
$$
For the first inequality sum $C\sqrt{H_u}\,u^{-1/4}(k-r+1)^{-1/4}$. For the second, $r=0$ is immediate. The last term of (5) costs at most $C k\sqrt{r}$ by (3). If $r\ge k$, use (3) for each summand of the first term to bound its total norm by
$C\sqrt{r+1}\,u^{1/4}\sum_{a=0}^k(k-a+1)^{-1/4}\le C\sqrt{r+1}\,u$.
If $1\le r<k$, replace the sum in that term by
$$
 [z^{k+r}]P(z)-\sum_{a=0}^{r-1}W_a h_{k+r-a}.
$$
After multiplication by $\overline{e_k}$ the first piece is bounded by (2) and the other pieces cost at most $C\sum_{a<r}\sqrt{a+1}\le C u\sqrt{r+1}$ by (3). This proves (6).

## 3. Grid pairings of diagonal entries

Every exponent of $X_k$ lies in $[0,2N-1+k]$ and its total degree is $N^2$. On the grid the pairing with $Y_l$ tests frequency sums in $X_k X_l$ congruent to $2N-2$ in each coordinate. All sums are nonnegative, and their total exceeds $N(2N-2)$ by $2N$. Hence exactly one coordinate has sum $4N-2$ and all others have sum $2N-2$. For the special coordinate the two powers must be $2N-1+r,2N-1-r$. In the other coordinates we are extracting ordinary coefficients, so the remaining integral uses circle measure. The residual Vandermonde factor is
$\Delta'^4(e')^2(e')^{-(2N-2)}=|\Delta'|^4$.
It follows that
$$
 \langle X_k,Y_l\rangle_g=
 \frac1{2N-1}\sum_{r=-l}^k\mathbb E_{c,N-1}[U_{k,r} U_{l,-r}],        \tag{7}
$$
since $NZ_{N-1}/Z_N=1/(2N-1)$ and the two common signs cancel. Apply Cauchy–Schwarz and (6) separately on the two sides of zero. For $r\ge0$ the bound before division by $2N-1$ is $C\sqrt{u H_u}\,v\sqrt u$ and for negative $r$ interchange the indices. Thus
$$
 |\langle X_k,Y_l\rangle_g|
 \le C\min\left(\frac{uv\sqrt{H_N}}{N},\,B_u B_v\right).              \tag{8}
$$
The corresponding circle pairing is zero by degree. With weight $1/(uv)$ the sum of (8) for $uv\le K$ is at most $CK H_N^{3/2}/N$, by counting pairs. For $uv>K$ it is at most $C K^{-1/4}H_N^2$ by summing $H_N(uv)^{-5/4}$ over $u,v\le K$ with $v>K/u$.

For $\langle X_k,X_l\rangle$, split each polynomial into a box part and a high part, according as every exponent is below $2N$ or some exponent is at least $2N$. At most one exponent can be high, since only one row uses the replaced column. After folding modulo $2N$, the box part has total degree $N^2$ and the high part has total degree $N^2-2N$. The two parts are therefore orthogonal on the grid as well as on the circle. Box pairings agree exactly. The high part $X_k^>$ has
$$
 \|X_k^>\|_c^2 = \frac1{2N-1}\sum_{r=1}^k|\!|\!|U_{k,r}|\!|\!|^2
 \le C H_u/N,\qquad
 \|X_k^>\|_g^2\le (k+1)\|X_k^>\|_c^2.
$$
The first estimate uses the individual summands of (6) squared. The second is the folding count of R Section 1. The special coordinate has residue below $k$, and at most $k$ other rows can have such a low exponent since their distinct powers from the first Vandermonde must already be below $k$. Thus there are at most $k+1$ possible lifts. Orthogonality also bounds each high norm by $C B_u$. The total weighted pairing error is consequently at most
$$
 C\left(\sum_{u\le K}\frac1u\min\{B_u,\sqrt{uH_u/N}\}\right)^2
 \le C N^{-1/3} H_N,
$$
splitting the sum at $N^{2/3}$.

## 4. The circle comparison on long columns

In the circle pairing $\langle X_k,X_l\rangle_c$ the common factor of modulus one cancels and the remaining expectation is $\mathbb E_{c,N} C_k\overline{C_l}$, with
$$
 D_i=(-1)^i\overline{e_i}h_i,\qquad C_k=\sum_{i=0}^k D_i
$$
now on all $N$ variables. We claim
$$
 \left|\mathbb E_{c,N} C_k\overline{C_l}
     -\mathcal G(C_k\overline{C_l})\right|
 \le C\left(\frac{u+v}{N}+\frac{(uv)^{3/2}}{N^2}\right).            \tag{9}
$$
The term $D_i\overline{D_j}$ pairs $h_i e_j$ with $e_i h_j$ up to sign. Only Jack components in common enter, and each has length at least $\max(i,j)$. Indeed $h_i e_j$ vanishes in fewer than $j$ variables. The Jacks of length at most $j-1$ are linearly independent after restriction to $j-1$ variables, and the others vanish there, by their triangularity in the monomial basis. This is the usual Jack basis property, see [Jiang and Matsumoto, Section 4](https://arxiv.org/abs/1102.4123) and [the Jack polynomial definitions](https://www.symmetricfunctions.com/jack.htm). The same argument applies to $e_i h_j$ using $i$. A zero index imposes no restriction.

Let $\zeta_s=R_{(1^s)}(N)$ be the single-column multiplier of size $s=i+j$, with $\zeta_0=1$. Any diagram in the common support is obtained from that column by moving at most $\min(i,j)$ boxes. For a moved box the change of logarithm of the factor is at most $Cs/N^2$ by the denominator formula in Section 1. Since both products are bounded,
$$
 |R_\lambda(N)-\zeta_s|\le C ij/N^2.
$$
By orthogonality and (2) the resulting error in a single term is at most $Cij/(N^2\sqrt{(i+1)(j+1)})$. Summing gives the second term of (9).

For the scalar comparison, write $S_{ij}=\mathcal G(C_i\overline{C_j})$. By P Section 7,
$$
 S_{ij}=\sum_{r=0}^{\min(i,j)} a_{i-r}a_{j-r}a_r^2,\qquad
 a_s=4^{-s}\binom{2s}{s}.
$$
In particular $S_{ii}\le C H_{i+1}/(i+1)$ by the harmonic sum, so $|S_{ij}|\le C$. The Gaussian pairing of $D_i,D_j$ is the mixed backward difference of $S_{ij}$, taking negative indices as zero. Put $f_s=\zeta_s-1$. The recurrence $\zeta_{s+1}/\zeta_s=1+1/(2N-2s-1)$ implies $|f_s|\le Cs/N$, $|\Delta f_s|\le C/N$, $|\Delta^2 f_s|\le C/N^2$ for the forward differences in this range. Summation by parts in both indices bounds
$$
 \left|\sum_{i\le k,j\le l}f_{i+j}\mathcal G(D_i\overline{D_j})\right|
 \le C\left(\frac{k+l}{N}+\frac{k+l}{N}+\frac{kl}{N^2}\right),
$$
from the upper corner, the two edges and the interior. This proves (9).

Sum (9) with weights $1/(uv)$ first where $uv\le N$. Its cost is $O(K H_N/N+N^{-1/2}H_N^2)$. On $uv>N$ bound each original pairing by $C B_u B_v$ using Section 1 for the circle norms and the displayed diagonal estimate for the Gaussian norms. The weighted cost is $O(N^{-1/4}H_N^2)$. Combining with Section 3 proves the required diagonal comparison within $O(N^{-1/5}H_N^2)$.

## 5. Remaining terms and removal of the cutoffs

The contribution omitted from the squared trace at cutoff $K$ costs $O(K^{-1/4}\sqrt{H_K})$ by the $L^2$ tail bound of P Section 1. The trace of the square has much smaller tail, so it is important that we can use the different cutoff $J$. Its omitted terms cost at most
$$
 C\sum_{w>J}w^{-3/2} H_w\sum_{m\le w}m^{-1}
 \le C J^{-1/2}H_J^2
$$
by P (1). Both estimates also apply to the infinite Gaussian tails by fixed-band convergence in P Section 7, taking limits of each term's truncated sums separately.

For clarity, at cutoff $J$ the grid-to-circle estimate for the trace of the square follows directly from R (R2)–(R4). The pairings use $F_{kl}$ against the reflected $F_{lk}$, and $F_{\bar l,k}$ against $F_{\bar k,l}$. Their grid replacement errors per pair are at most
$C N^{-1/2}w^{1/2}m^{-1/4}\sqrt{H_wH_m}$.
The weighted sum is $O(\sqrt{J H_J/N})$, since $\sum_{m\ge1}m^{-5/4}\sqrt{H_m}<\infty$. The reflected circle pairing vanishes by total degree. The other circle pairing uses holomorphic hooks of degree $k+l+1$, with bounded Gaussian norms by P (6). The multipliers of Section 1 then give circle-to-Gaussian cost at most $C J H_J^2/N$ after summing. All invoked estimates hold for this smaller cutoff.

Finally $|t_k|\le C/u$, and for $k<K$ Taylor's formula gives
$t_k=(2\pi(2k+1))^{-1}(1+O((K/N)^2))$. Thus the replacement by limiting weights costs at most $C(K/N)^2 H_K^2$ by bounded second moments. The pure $\operatorname{tr}T^2$ term has error $O(1/N)$ by the exact cotangent square sum. The limiting sum is $c_*/2$ by P Section 7. Collecting the estimates yields (1) for $b_N$ and then for $c_N$ by the two-size identity. All constants can be enlarged to include the finite initial range.

The exact checks cover the two coefficient formulas, the one-coordinate extraction and the long-column multipliers on small examples. The proof of the exponent is analytic. The estimates do not determine the first nonzero term in the finite-size expansion.
