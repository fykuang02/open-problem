# PC-90889 · Polynomial relaxation without refreshment

**Partial result.** For the continuous-time circle process as posed, with $\gamma=0$, I obtain a universal upper bound
$$
 t_{\rm rel}^{(n)}\le C n^4,\qquad n\ge3.
$$
This is for the **non-averaged** semigroup in the full joint $L^2$ space. It leaves a gap to the conjectured quadratic scale and to the $n^{3/2}$ lower bound of [Eberle and Lörler, Theorem 4](https://arxiv.org/pdf/2511.23453). Their Theorems 6 and 7 give upper bounds for dynamics with extra jumps. The argument below works directly with the degenerate rates. I use the Gaussian projection idea from their work and prove all quantitative estimates needed here independently.

The difficulties are that a bond can have arbitrarily small conductance and that the configuration of bad bonds can depend on the function being tested. I first control concentration on thin strips around the zero-rate hyperplanes using transport. The resulting estimate controls the oscillation of the test function on every block scale. The second step pairs this variation against a Gaussian corrector by summing the corrector over intervals of the ring.

## 1. Norms and domains

Write $x=\ell\in\mathbf1^\perp$, $D_i=\partial_{e_i-\mathbf1/n}$, $v_i=e_i-e_{i+1}$, $d_i=x_i-x_{i+1}$, $K=\sum_i v_i v_i^\top=-\Delta_n$. Throughout, inverses are on $\mathbf1^\perp$. Write $\mu=N(0,K^{-1})$ and denote integration against $\mu$ by $\mathbb E$. The inner product is linear in the first argument. Use $\|\cdot\|$ for joint norm with site average and $\|\cdot\|_\mu$ for Gaussian norm with the usual Euclidean or Frobenius norm on tensor values. The generator is
$$
 L f_i=D_i f_i+\sum_{j\sim i}q_{ij}(f_j-f_i),\qquad q_{ij}=(x_i-x_j)_+ .
$$
Here $L f_i$ denotes the $i$th component of $Lf$. The joint measure is stationary as in [Eberle and Lörler, Lemma 1](https://arxiv.org/pdf/2511.23453), and
$$
 L^* u_i=-D_i u_i+\sum_{j\sim i} q_{ji}(u_j-u_i).
$$
This follows by Gaussian integration by parts and $\sum_j(q_{ij}-q_{ji})=(Kx)_i$.

It suffices to prove generator inequalities on compactly supported Lipschitz vectors. Here are domain details. The speed is bounded by one and all rates are locally Lipschitz. The semigroup maps this class to itself at each finite time. The support enlarges by at most the elapsed time, and on each enlarged ball one can use a common Poisson clock of bounded rate and a common uniform mark to decide the jumps of two copies starting at the same index. Until a discrepancy their displacement is constant, and the probability of any discrepancy is bounded by a time-dependent constant times that displacement. This proves the local Lipschitz bound, which suffices by compact support. The first-jump expansion gives the displayed generator in $L^2$ by bounded convergence on an enlarged compact set and almost-everywhere directional differentiation. This dense invariant domain is a core. Indeed for data in it the resolvent integral $\int_0^\infty e^{-s}P_s f\,ds$ is approximated by Riemann sums in graph norm since $L P_s f=P_s L f$, and the resolvent maps dense data to a graph-dense subset of the domain. For centered data use centered members of the class, dense by subtracting an appropriate multiple of a fixed compactly supported Lipschitz function of integral one.

Fix real $\omega$ and take such a complex centered $f$ with $\|f\|=1$. Write $g=(i\omega-L)f$ and $\eta=\|g\|$, assumed at most $1/n$ (otherwise the bound to be proved is automatic). Constants below are numerical. All bounds will be uniform in $\omega$.

## 2. A thin-strip estimate from transport

For bounded real Lipschitz multipliers $a_i(x)$,
$$
\begin{aligned}
2\,{\rm Re}\,\mathbb E\sum_i a_i\overline{f_i}g_i
 =\mathbb E\sum_i\bigg[
  (D_i a_i)|f_i|^2+
  \sum_{j\sim i}(a_i-a_j)q_{ji}|f_i|^2+
  \sum_{j\sim i} a_i q_{ij}|f_i-f_j|^2\bigg]. \tag{1}
\end{aligned}
$$
Indeed integrate $-a_i D_i|f_i|^2$ and use $2\,{\rm Re}\,\overline{f_i}(f_i-f_j)=|f_i|^2-|f_j|^2+|f_i-f_j|^2$. In particular, for $\delta_i=f_i-f_{i+1}$,
$$
 \mathbb E\sum_i |d_i|\,|\delta_i|^2\le 2n\eta. \tag{2}
$$

First choose $a_i=\sum_j \tanh(x_i-x_j)$, summing over all sites. Then $|a_i|\le n$, $D_i a_i\le n$ and $a_j-a_i\ge 2\tanh(x_j-x_i)$ whenever $x_j\ge x_i$, by termwise monotonicity and the two endpoint terms. The middle term in (1) is nonpositive. On a bond with $|d_i|\ge1$ its negative controls $|d_i|$ times the squared value of $f$ at the lower endpoint. Its total integral in absolute value is $O(n^2)$ by (1) and (2). The higher endpoint costs at most twice the lower squared value plus twice $|\delta_i|^2$. This gives
$$
 \mathbb E\sum_i |d_i|\, b_i\le C n^2,\qquad b_i=|f_i|^2+|f_{i+1}|^2. \tag{3}
$$

We need a sharper bound for the **net** force $F_i=(Kx)_i$. For $|a_i|\le1$, the jump term before rearrangement in (1) satisfies
$$
 \left|2\,{\rm Re}\,\mathbb E\sum_{i,j\sim i}a_i q_{ij}\overline{f_i}(f_j-f_i)\right|
 \le C(n^2)^{1/2}(n\eta)^{1/2}\le Cn
$$
by Cauchy–Schwarz with (2) and (3). Thus integration of the transport derivative alone gives
$$
 \left|\mathbb E\sum_i (D_i a_i-a_i F_i)|f_i|^2\right|\le Cn.
$$
With $a_i=\tanh F_i$ the derivative is at most two. Since $|t|\le C+t\tanh t$, this proves $\mathbb E\sum_i |F_i|\,|f_i|^2\le Cn$. By rescaling the multipliers it follows that
$$
 \left|\mathbb E\sum_i (D_i a_i)|f_i|^2\right|
 \le Cn\max_i\|a_i\|_\infty.
$$
For $0<s\le1$ take $a_i$ equal to $d_i$ clipped to $[-s,s]$. Then $D_i a_i=\mathbf1_{|d_i|<s}$ almost everywhere. Repeating with $x_i-x_{i-1}$ gives
$$
 \mathbb E\sum_i b_i\mathbf1_{|d_i|<s}\le C s n. \tag{4}
$$
This controls concentration even though no uniform bound on $f$ has been used.

**Oscillations at a specified scale.** Suppose $\eta>0$. If $\eta=0$, (2) gives site independence almost everywhere and all the oscillation estimates below are automatic. For any collection of disjoint intervals $B$ of lengths at most $l$, I claim
$$
 \mathbb E\sum_B \operatorname{osc}_B(f)^2
 \le C n\sqrt{\eta}\sqrt{1+\log l},\qquad
 \operatorname{osc}_B(f)=\max_{j,k\in B}|f_j-f_k|. \tag{5}
$$
Put $\sigma=\sqrt{\eta}$ and call a bond middle if $\sigma/l\le |d_i|\le l\sigma$. The lower and upper cutoffs depend on the **block size**. For bonds internal to $B$ define
$$
 V_B=\sum_{i\ {\rm middle}} |\delta_i| (|f_i|+|f_{i+1}|),\qquad
 Z_B=\sum_{i\ {\rm other}}|\delta_i|^2 .
$$
Then $\operatorname{osc}_B(f)^2\le C(V_B+l Z_B)$. Indeed start at a point of maximum modulus $M>0$ and walk within $B$ toward a point at distance at least $\operatorname{osc}_B(f)/2$ in value from the start. Truncate at the first modulus below $M/2$ if encountered. The endpoint difference still has modulus at least $\operatorname{osc}_B(f)/4$ since $\operatorname{osc}_B(f)\le 2M$. Every traversed bond has an endpoint of modulus at least $M/2$. Summing increments and using Cauchy–Schwarz yields
$$
 \operatorname{osc}_B(f)/4\le 2 V_B/M+\sqrt{l Z_B}.
$$
Multiply by the oscillation and absorb the last term by the quadratic inequality. The result is immediate if $M=0$.

For $|d_i|<\sigma/l$ use $|\delta_i|^2\le 2 b_i$ and (4), and for $|d_i|>l\sigma$ use (2). This gives $l\,\mathbb E\sum_B Z_B\le C n(\sigma+\eta/\sigma)$. For middle bonds,
$$
 \mathbb E\sum_{i\ {\rm middle}} b_i/|d_i|\le C n(1+\log l)
$$
by dividing the interval of ratio $l^2$ into dyadic ranges and applying (4) below one and normalization above one. Thus $\mathbb E\sum_B V_B\le C n\sqrt{\eta(1+\log l)}$ by Cauchy–Schwarz with (2). This proves (5). In particular, with $\phi=n^{-1}\sum_i f_i$ and $r_i=f_i-\phi$,
$$
 \|r\|^2\le C n\sqrt{\eta(1+\log n)}
$$
by taking the full ring in (5).

## 3. An interval estimate for the Gaussian corrector

Put $A=\sum_i D_i^*D_i$ and $u=A^{-1}\phi$ on centered functions. Diagonalizing $K$ and using the Gaussian Hermite basis shows that the gap of $A$ is $4\sin^2(\pi/n)$. Indeed in each independent standardized coordinate the eigenvalues are its precision eigenvalue times the nonnegative Hermite degree, and the degrees add with these weights. Gaussian integration by parts and the commutator $[D_i,D_j^*]=K_{ij}$ give
$$
 U:=\|\nabla u\|_\mu\le Cn\|\phi\|_\mu,\qquad
 \|\nabla^2 u\|_\mu^2+\|K^{1/2}\nabla u\|_\mu^2
 =\|Au\|_\mu^2=\|\phi\|_\mu^2. \tag{6}
$$
Also $\|u\|_\mu\le Cn U$. One can first use finite centered Hermite expansions and then pass to the limit by (6) and the estimates below.

Let $h=L^*(D_i u)_i$. Then $\sum_i h_i=Au$. For an interval $I=[a,b]$ of consecutive sites write $H_I=\sum_{i\in I} h_i$. Put $w_i=K^{-1}v_i$. These satisfy
$$
 w_i-w_{i-1}=e_i-\mathbf1/n,\quad
 |w_i|^2\le n,\quad v_i^\top K^{-1} v_i\le1 .
$$
The first follows by applying $K$. The last follows because $[v_i^\top K^{-1}v_j]_{ij}$ is an orthogonal projection. Thus consecutive coordinates of $w_i$ differ by the entries of the projection $I-\mathbf1\mathbf1^\top/n$, and the zero-mean vector has range at most one, proving the middle bound.

**Block estimate.** For any collection of $M$ disjoint arcs of fixed lengths and relative positions, translated by the same uniform rotation of the ring (denote this average by $\mathbb E_R$),
$$
 \mathbb E_R\sum_I \|H_I\|_\mu^2
 \le C(1+M)\|\phi\|_\mu^2. \tag{7}
$$
No rotation symmetry of $u$ is needed.

To prove this, begin with
$$
 B_I=-\sum_{i\in I}D_i^2 u+\sum_{i\in I} d_i D_{v_i}u,\qquad D_v=\partial_v.
$$
Here the second sum uses edges indexed by their left endpoint. In $h$, edge $i$ contributes $-(-d_i)_+ D_{v_i}u$ at $i$ and $(d_i)_+D_{v_i}u$ at $i+1$. Thus $H_I-B_I$ consists only of boundary terms at $a-1,b$, bounded in modulus by the sum of $|d_j D_{v_j}u|$ there. For each $j$, integration by parts along $w_j$ gives
$$
 \|d_j D_{v_j}u\|_\mu^2
 \le 2\|D_{v_j}u\|_\mu^2+4 n\|\nabla D_{v_j}u\|_\mu^2 .
$$
Indeed apply $\mathbb E[d_j F]=\mathbb E[D_{w_j}F]$ to $F=d_j|D_{v_j}u|^2$ and absorb half the left side. Summing over $j$ costs $C n\|\phi\|_\mu^2$ by (6) and $\|K\|_{\rm op}\le4$. Uniform rotation therefore gives boundary cost $C M\|\phi\|_\mu^2$.

Let $\nabla^*$ denote Gaussian divergence, the adjoint of the gradient. Set $X_I=\sum_{i\in I}w_i D_{v_i}u$. By telescoping,
$$
 X_I=\sum_{i\in I}(e_i-\mathbf1/n)D_i u+w_{a-1}D_a u-w_bD_{b+1}u,
 \quad
 B_I=\nabla^*X_I+D_{w_{a-1}}D_a u-D_{w_b}D_{b+1}u. \tag{8}
$$
In the second identity use $\nabla^* X=(Kx)\cdot X-\operatorname{div}X$ on the hyperplane. The two last terms have total squared cost at most $C M\|\phi\|_\mu^2$ after rotation, since each squared term is bounded by $n|\nabla D_j u|^2$ at its boundary index $j$. By the same commutator as in (6),
$$
 \|\nabla^* X_I\|_\mu^2
 \le\|K^{1/2}X_I\|_\mu^2+\|\nabla X_I\|_\mu^2,
$$
where the derivative cross term is bounded by the squared Frobenius norm. The sum of the first terms is at most $\sum_i\|D_{v_i}u\|_\mu^2$ by the projection bound and disjointness. For the second use the telescoped representation in (8). The bulk part costs at most $\|\nabla^2u\|_\mu^2$ after summing, since projection onto the hyperplane is contractive. Each boundary is estimated as above. This proves (7), also for the full ring by the same formulas.

## 4. Pairing and frequency bound

We claim
$$
 \left|\mathbb E\sum_i (f_i-\phi)\overline{h_i}\right|
 \le C n\eta^{1/4}\|\phi\|_\mu . \tag{9}
$$
Use a binary partition of an ordered ring with a uniformly chosen starting site, splitting each interval of length at least two into nearly equal halves, leaving singletons unchanged. At level zero approximate $f$ by $\phi$, and at level $j$ by its mean on each block. The final approximation is $f$ after $J=\lceil\log_2 n\rceil$ levels. At one refinement the change on each child is bounded by the oscillation on its parent. Thus the sum of squared changes over child blocks is bounded by twice the sum of squared parent oscillations. The parents have lengths at most $\lceil n/2^{j-1}\rceil\le 2^{J-j+1}$, so (5) bounds the expectation of this sum by $C n\sqrt{\eta}\sqrt{1+J-j}$.

Pair the changes with the corresponding child sums $H_I$, average over rotations and integrate. By Cauchy–Schwarz and (7) the cost at level $j$ is at most
$$
 C\,2^{j/2}\sqrt n\,\eta^{1/4}(1+J-j)^{1/4}\|\phi\|_\mu.
$$
Sum with $d=J-j$ using convergence of $\sum_{d\ge0}2^{-d/2}(1+d)^{1/4}$ and $2^J<2n$. This proves (9). In particular the logarithm for large blocks has not produced a logarithmic loss in (9).

View $u$ also as a site-independent test function. Since $L^*u=-(D_i u)_i$ and $\sum_iD_i u=0$,
$$
 |\omega| U^2\le \eta \|u\|_\mu+n^{-1/2}\|r\|U.
$$
Indeed $\langle\phi,u\rangle_\mu=U^2$. Testing $Lf=i\omega f-g$ against $(D_i u)_i$ now gives
$$
 \left|\mathbb E\sum_i f_i\overline{h_i}\right|
 \le \sqrt n U\big(|\omega|\|r\|+\eta\big)
 \le C n^{3/2}\eta+\|r\|^2 ,
$$
using $\|r\|\le1$ and (6). These tests hold first for the polynomial correctors by integration by parts and then by graph approximation of $u$ for $A$, using the singleton estimates for $h_i$.

Since $\sum h_i=\phi$, subtract the error controlled in (9) and add $\|r\|^2$ to conclude
$$
 1\le C\big(n^{3/2}\eta+n\sqrt{\eta(1+\log n)}+n\eta^{1/4}\big). \tag{10}
$$
For $\eta\le c_0 n^{-4}$ the right side is strictly below one if $c_0$ is a sufficiently small absolute constant. Thus
$$
 \|(i\omega-L)f\|\ge \frac{c}{n^4}\|f\|
$$
for all centered domain vectors by homogeneity and the core argument. The estimate includes high temporal frequencies.

## 5. Non-averaged decay

For a centered domain vector $f$ extend $F(s)=\sin(\pi s/T)P_s f$ from $[0,T]$ by zero. Its weak derivative has no endpoint atoms. Fourier transformation commutes with $L$ here by graph-norm integration. Plancherel and the preceding bound, writing $\lambda=c/(n^4)$, give
$$
 \lambda^2(T/2)\|P_T f\|^2
 \le \lambda^2\int\|F\|^2ds
 \le\int\|(\partial_s-L)F\|^2ds
 \le \frac{\pi^2}{2T}\|f\|^2.
$$
Take $T=e\pi/\lambda$ and use density. This proves the announced upper bound. A bound at zero frequency alone would not justify this conclusion, as the distinction between singular gaps and non-averaged relaxation in [Eberle and Lörler](https://arxiv.org/pdf/2607.10801) illustrates.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy. The [output](check_output.txt) checks the multiplier algebra with complex vectors, the signs of the adjoint, the interval divergence and boundary identities and the multiscale pairing on finite rings. These are independent checks of the algebra, without a simulation or extrapolation of relaxation times. The proof leaves both the conjectured upper bound and its matching lower bound open.
