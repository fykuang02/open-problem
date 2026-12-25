# From windows to interval entropy

Let $A$ be an interval of length $1\le\ell\le L/2$, $\chi$ its coordinate projector, and $T_*=1+\gamma t$. Use pure-state complement symmetry for longer proper intervals. For $\alpha>0$ let $S_\alpha$ denote Rényi entropy with natural logarithm, using von Neumann entropy at one. Our mean bound for every fixed $\alpha>1/2$ is
$$
 \mathbb E S_\alpha(A,t)\le C_{\alpha,J/\gamma}
   \big[1+\log\min(\ell,T_*)\big]. \tag{12}
$$
We prove it directly here using [W3](windows.md). For stronger probability estimates see [tails.md](tails.md). At the endpoint $1/2$ an additional argument below gives a squared logarithm with the same time cutoff.

## I1. Singular values across a cut

Let $x_i$ be the eigenvalues of $P_A=\chi P\chi|_A$. The trajectory entropy is $\sum_i h_\alpha(x_i)$, where
$$
 h_\alpha(x)=\frac{\log(x^\alpha+(1-x)^\alpha)}{1-\alpha}
$$
with the continuous limit at one. To see it, diagonalize $U^T\chi U$ by rotating the occupied orbitals. Their restrictions on each side become orthogonal, with squared norms $x$ and $1-x$. The nonzero spectra of $U^T\chi U$ and $P_A$ agree. Expanding the Slater product in the resulting pairs of modes gives orthogonal Schmidt factors with product Bernoulli weights. Zero and one modes add no entropy.

The nonzero squared singular values of both $Y=(I-\chi)P\chi$ and $Z=Q\chi P$ are the nonzero $x_i(1-x_i)$. For the first, use $Y^TY=P_A-P_A^2$ on $A$. For the second use $U^TZ^TZU=U^T\chi U-(U^T\chi U)^2$. For $1<p<\min(2,2\alpha)$, $h_\alpha(x)\le C_{\alpha,p}[x(1-x)]^{p/2}$ by the two endpoint asymptotics and continuity. For $\alpha=1/2$ one has $h_{1/2}(x)=\log(1+2\sqrt{x(1-x)})$.

## I2. Summation without a power of the number of scales

Choose a fixed smooth nondecreasing $g$ equal to zero up to $1/2$ and one from $1$ onwards. Number the sites in $A$ from $1$ to $\ell$. Put
$$
 \phi_n(j)=g(j/n)g((\ell+1-j)/n)
$$
in $A$ and zero elsewhere. Then $\phi_1=\chi$. For dyadic $n$ up to $n_*=2^{\lfloor\log_2\ell\rfloor}$ use windows $f_n=\phi_n-\phi_{2n}$ below the top and $f_{n_*}=\phi_{n_*}$. Each difference is supported within distance between $n/2$ and $2n$ of one of the two ends (measuring the end site as one). Thus they have bounded overlap, sum to $\chi$ and have first and second differences $O(1/n), O(1/n^2)$ by the smooth zero extension. The two pieces of a window may be far apart. Only the cardinality of the support enlarged by two sites and the difference bounds enter F3 and W1, so the estimates apply unchanged. The last window has support size at most $2n_*$.

Pointwise $\chi\le K\sum_n f_n^2$ by bounded overlap. Hence
$$
 YY^T\le K\sum_n Y_nY_n^T,\qquad
 Y_n=(I-\chi)P f_n=(I-\chi)[P,f_n].
$$
For positive matrices $B_i$ and $0<q<1$ one has ${\rm Tr}(\sum_i B_i)^q\le\sum_i{\rm Tr}(B_i^q)$. Indeed, in the power integral use
$$
 \sum_i {\rm Tr}\big(B_i(sI+\sum_j B_j)^{-1}\big)
 \le \sum_i{\rm Tr}\big(B_i(sI+B_i)^{-1}\big)
$$
by order reversal under inversion. Trace monotonicity follows from eigenvalue monotonicity. Thus
$$
 \|Y\|_p^p\le K^{p/2}\sum_n\|[P,f_n]\|_p^p,\qquad 0<p<2. \tag{13}
$$
For $p>1$ as in I1, (10) bounds the mean at each scale by $C_p\min(1,(T_*/n)^{p-1})$. Above $T_*$ these form a bounded geometric sum. This proves (12). At $p=1$ use (11) to obtain $\mathbb E S_{1/2}\le C(1+\log\ell)^2$. We next remove the large-size dependence at bounded time.

## I3. An oblique projection and an effective rank cutoff

For the occupation-basis start, we show
$$
 \mathbb E\sum_{j>R}\sigma_j(Z)\le C\exp(C'\gamma t-cR) \tag{14}
$$
for decreasingly ordered singular values and every integer $R\ge0$. This estimate does not assert spatial localization of the orthogonal projector $P$.

Let $W$ here denote a single-particle propagator, and write $B_j$ for the physical Brownian motions. With $\rho_j=P_{jj}$ it satisfies
$$
 dW=\left(F-\tfrac{\gamma}{2}I+2\gamma\sum_j\rho_j E_j\right)W\,dt
        +\sqrt\gamma\sum_j E_jW\,dB_j,\qquad W(0)=I .
$$
The exterior power applied to the initial occupied state is proportional to the trajectory. In fact it has noise $\sqrt\gamma\,n_j$ and drift given by the one-body lift, with no cross drift since two factors hitting the same rank-one range wedge to zero. Multiply by the scalar process starting at one with relative noise $-\sqrt\gamma\,\rho_j$ and relative drift $-\gamma\sum_j\rho_j^2/2$. The cross Itô term changes the coefficient of $\rho_j n_j$ from two to one, giving the original normalized equation. All coefficients use the actual adapted trajectory. The matrix is invertible as can be verified by solving the inverse equation with drift $W^{-1}(-F+3\gamma I/2-2\gamma\sum_j\rho_j E_j)$ and noise $-\sqrt\gamma W^{-1} E_j$.

Set $K=W P(0)W^{-1}$. Its range is the occupied space, so $KP=P$ and $QK=0$. Product differentiation gives
$$
 dK=\left([F+2\gamma\sum_j\rho_j E_j,K]
       +\gamma(K-\sum_j E_j K E_j)\right)dt
       +\sqrt\gamma\sum_j [E_j,K]\,dB_j .
$$
For $a_{ij}=\mathbb E|K_{ij}|^2$ the bounded diagonal coefficients and nearest-neighbor hopping give
$$
 \partial_t a_{ij}\le C\gamma\left(a_{ij}+
 \sum_{\pm}(a_{i\pm1,j}+a_{i,j\pm1})\right)
$$
by $2|uv|\le |u|^2+|v|^2$. These finite-dimensional linear equations with bounded adapted coefficients have finite moments on compact times, also obtained by stopping and Gronwall. Initially $a_{ij}\le{\bf1}_{i=j}$. Multiply by the exponential of ring distance and take a maximum. Each neighboring weight ratio is bounded by $e$, so the integral Gronwall inequality gives
$$
 \mathbb E |K_{ij}|\le \exp(C\gamma t-{\rm dist}(i,j)/2).
$$

Now $Z=Q[\chi,K]P$. Keep the rows of $[\chi,K]$ within distance $b$ of the four sites incident to the cuts. This has rank at most $4(2b+1)$. Every omitted nonzero entry joins opposite sides of the cut at distance greater than $b$. At distance $l$ there are at most $4l$ ordered opposite-side pairs, by the two directions and two cuts. The expected trace norm of the omitted part is bounded by the sum of these entry estimates, hence by $C\exp(C\gamma t-c b)$. Compression cannot increase it. The trace norm error of any rank-$R$ approximation bounds the singular-value tail (by the singular-value min-max inequality). Take $b$ proportional to $R$ with the rank restriction, increasing the constant for small $R$ where the whole matrix estimate suffices. This proves (14).

## I4. The time cutoff at order one half

Take $R=\lceil C_0 T_*\rceil$ with $C_0$ large, so the tail in (14) has bounded expectation. Let $n$ be a dyadic integer between $T_*^2$ and $2T_*^2$. If $\ell< 2n$, I2 suffices. Otherwise split
$$
 Z=\sum_{a<n,\ a\ {\rm dyadic}} Q f_a P+Q\phi_n P .
$$
The sum of the trace norms of the first terms is bounded in expectation by $C(1+\log T_*)^2$, by (11) and $QfP=Q[f,P]P$. The long plateau $\phi_n$ need not have support $O(n)$, but its first and second differences have such support and obey the bounds of F3. Therefore (3) still holds, as does (5), which precedes localization. At $s=1$ the initial potential is $O(1/n)$ and dropping dissipation in (5) gives $\mathbb E\Phi_1\le C T_*/n$. Bounded operator norm then gives $\mathbb E\|Q\phi_n P\|_{\rm HS}^2\le C T_*/n$ after removing the correction. The sum of its first $R$ singular values has mean at most $C\sqrt{RT_*/n}=O(1)$. Apply the triangle inequality for the sum of the first $R$ singular values to the split above and add the tail. We have proved
$$
 \mathbb E S_{1/2}(A,t)\le C[1+\log\min(\ell,T_*)]^2 . \tag{15}
$$
No constant area bound follows from this estimate.

## I5. Lower positive orders

For $0<\alpha<1/2$ write $p=2\alpha$. This time (13) and a rank truncation give
$$
 \mathbb E S_\alpha(A,t)\le C_{\alpha,J/\gamma}
  \min\{\ell^{1-p},\, T_*^{1-p}(1+\log T_*)^p\}. \tag{17}
$$
Indeed $h_\alpha(x)\le C_\alpha[x(1-x)]^{p/2}$. For every individual scale-$a$ window,
$$
 \mathbb E\Psi_s([P,f_a])\le C/\sqrt{s}\qquad(s>0)
$$
in the notation of [the proof of (T13)](tails.md). This follows from (9) and the rank and Hilbert–Schmidt bounds for the correction, using the log determinant comparison there. For $s>1$ the estimate at one and bounded operator norm even give $C/s$.

For any matrix $B$, put $N_s(B)=\sum_j\sigma_j(B)^2/(s+\sigma_j(B)^2)$. Bound its expectation for the individual commutator by $\min(C a,C/\sqrt{s})$ using rank and $N_s\le\Psi_s$. Integrating against $s^{p/2-1}$ gives $C_p a^{1-p}$ by splitting at $a^{-2}$. Summing (13) yields the first bound of (17).

To see the time estimate when $\ell>T_*$, take $n$ dyadic between $T_*^2$ and $2T_*^2$. Use the decomposition up to that size as in I4 if $\ell\ge 2n$, and otherwise use the full decomposition of I2. There are $O(1+\log T_*)$ windows including at most one long plateau. Split $Y=Y_{\rm near}+Y_{\rm plat}$ by replacing the rightmost $\chi$ by the sum of ordinary windows and by the plateau, respectively, with the latter zero if absent. By bounded overlap the square of that sum of windows is at most a constant times the sum of their squares. The same comparison as for (T13) therefore gives
$$
 \mathbb E\Psi_s(Y_{\rm near})\le C(1+\log T_*)/\sqrt{s}.
$$
By I4, $\mathbb E\|Y_{\rm plat}\|_{\rm HS}^2\le C/T_*$, since $(I-\chi)P\phi_n=(I-\chi)[P,\phi_n]$. For $R$ as in I4, increased by a fixed factor if necessary, we get
$$
 \mathbb E\sum_{j\le R}\frac{\sigma_j(Y)^2}{s+\sigma_j(Y)^2}
 \le \min\left(R,\frac{C(1+\log T_*)}{\sqrt{s}}+\frac{C}{T_*s}\right)
$$
using log determinant subadditivity and the squared sum inequality. Integrate again. The term with $1/\sqrt{s}$, capped at $R$, contributes $O_p(R^{1-p}(1+\log T_*)^p)$ and the other, separately capped, contributes $O_p(R^{1-p/2}T_*^{-p/2})$. For the remaining indices, (14) applies also to $Y$ since it has the same nonzero singular values as $Z$. Thus $\mathbb E\sigma_j(Y)^p\le(\mathbb E\sigma_j(Y))^p\le C_p e^{-c_p j}$ for $j>R$. This completes (17).
