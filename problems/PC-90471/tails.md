# A concentration bound for the monitored chain

This proof uses the frame equation in [frames.md](frames.md), the pointwise drift and noise in [dissipation.md](dissipation.md) and the localization estimate in [windows.md](windows.md). It applies at each deterministic time to the occupation-basis initial state in PC-90471. No independence between scales or use of a stationary distribution is needed.

Write $\ell=|A|$ for an interval with $1\le\ell\le L/2$. Throughout this note time is in units of $\gamma^{-1}$, so $t$ below means $\gamma t_{\rm phys}$. Set
$$
 T=1+t,\qquad M_*=1+\log\ell,\qquad M_T=1+\log\min(\ell,T).
$$
For any fixed $\alpha>1/2$, let $S_\alpha$ be the Rényi entropy of the interval with $S_1$ the von Neumann entropy, and set $\beta=\min(\alpha,1)$. We obtain constants $c,C>0$ depending only on $J/\gamma$ and $\alpha$ such that
$$
 \mathbb E\exp\left(\frac{c(S_\alpha(t)-C M_T)}{M_*^{1-\beta/2}}\right)\le 1.
 \tag{T1}
$$
In particular the von Neumann bound has a square root of the logarithm in the denominator. For $q\ge1$ we can also truncate the denominator depending on time and confidence,
$$
 \mathbb P\left\{ S_\alpha(t)>
 C\left[M_T+q\min(M_*,M_T+q)^{1-\beta/2}\right]\right\}\le e^{-q}.
 \tag{T2}
$$
These are upper tails above a deterministic envelope. They do not imply fluctuations of this size around the mean or a constant area law. The bounds are uniform in the choice of deterministic time and do not bound a trajectory supremum over time.

## 1. Exponential estimates at one scale

Below $c,C$ may vary from line to line. Let $f$ denote both a real function on the ring and its diagonal matrix. Let $X(f)=f+i[h,f]/\gamma$ with $h$ in physical units in the real gauge. We keep the notation of the earlier calculation and write
$$
 M_f=U^T X(f)V,\quad F_s(f)=\log\det(I+M_f^T M_f/s),\quad
 N_s(f)=\operatorname{Tr} M_f^T M_f(sI+M_f^T M_f)^{-1}.
$$
The use of $F_s$ here is unrelated to the hopping generator $F$. Fix $0<s\le1$, and use $b_s=1+\log(1/s)$. For a window of scale $n$ we need support on at most $C n$ sites and the bounds $C,C/n,C/n^2$ on its value and its first and second differences. The support may have several pieces since only the cardinality of the support and its two-site enlargement enter the estimates in F3 and W1. All the estimates are unchanged on replacing $f$ by $1-f$, as $M_{1-f}=-M_f$. Thus the support condition can instead hold for $1-f$.

Use the singular frame of $M_f$ with singular values $z_k$. At site $j$ put $u=U^T e_j$, $v=V^Te_j$ in that frame. Define
$$
 A_{jf}=\sum_k\frac{z_k^2 u_k^2}{s+z_k^2},\qquad
 B_{jf}=\sum_k\frac{z_k^2 v_k^2}{s+z_k^2},\qquad
 H_{jf}=A_{jf}+B_{jf},\qquad
 D_f=\sum_j(A_{jf}^2+B_{jf}^2).
$$
Also let $R_f=X(f)-f$ and $t_{jf}=R_f e_j$. Equations (2)–(5) and (7) give the following pointwise bounds on drift and Brownian coefficients.
$$
\begin{aligned}
 dF_s(f)&=a_f\,dt+\sum_j \sigma_{jf}\,dW_j,\\
 a_f&\le \frac{C}{ns}-c D_f,\qquad
 D_f\ge c N_s(f)^2/n,\qquad N_s(f)\le F_s(f)\le C b_s N_s(f),\\
 |\sigma_{jf}|&\le C\big(H_{jf}+s^{-1/2}\|t_{jf}\|\big),\qquad
 \|R_f\|_{\rm HS}^2\le C/n .
\end{aligned} \tag{T3}
$$
Indeed the drift estimate in (5) is pointwise after summing over sites. The noise coefficient is
$2\operatorname{Tr}((sI+M_f^TM_f)^{-1} M_f^T(Z_j+R_j))$ in the notation of (2), hence equals $2(B_{jf}-A_{jf}+\alpha_j-\beta_j)$ with the two error terms of D1, each bounded by $\|t_{jf}\|/(2\sqrt s)$. No differentiating of the singular frame is involved.

We have $\sum_j\sigma_{jf}^2\le C(D_f+1/(ns))$. For a small constant $\theta_0>0$, any $0<\theta\le\theta_0$, and a deterministic starting time $r$, set
$$
 y(s,v)=\theta^{-1}\log \mathbb E[\exp(\theta F_s(f;v))\mid\mathcal F_r],\qquad v\ge r .
$$
Here and below a conditional estimate can equivalently be proved starting the diffusion from any fixed frame at $r$. The orthogonal group is compact. At fixed ring and $s>0$, all stochastic integrals used for these exponential tests are true martingales on bounded time intervals. Itô's formula for the exponential, with the quadratic variation absorbed into the negative term in (T3), yields
$$
 \partial_v y\le \frac{C}{ns}-\frac{c}{n}
 (\mathbb E_\theta N_s(f;v))^2
 \le\frac{C}{ns}-\frac{c}{n b_s^2} y^2 .
 \tag{T4}
$$
The expectation $\mathbb E_\theta$ is tilted, conditionally on $\mathcal F_r$, by $\exp(\theta F_s(f;v))$. We used Jensen and $\mathbb E_\theta F_s\ge y$, the latter from convexity of the log moment generating function.

For arbitrary initial frame and $v>r$ comparison in (T4) gives
$$
 y(s,v)\le C\left(\frac{b_s}{\sqrt s}+\frac{n b_s^2}{v-r}\right).
 \tag{T5}
$$
Indeed above a sufficiently large multiple of $b_s/\sqrt s$ the derivative is at most $-c y^2/(n b_s^2)$, and after crossing this level downwards the solution remains below it. For $r=0$ and the specified occupation-basis start we also have
$$
 y(s,0)\le C n\log(1+C/(n^2 s))\le C/\sqrt s,\qquad
 y(s,t)\le C\min\left(\frac{b_s}{\sqrt s},\frac{T}{ns}\right).
 \tag{T6}
$$
The initial bound follows by concavity from rank $O(n)$ and squared Hilbert–Schmidt norm $O(1/n)$. Then use (T4) both with and without the negative term.

## 2. A family of partitions that includes both sides of the cut

Take $n_i=2^i$, $0\le i\le m=\lfloor\log_2\ell\rfloor$. Choose a fixed smooth nondecreasing $g$ equal to zero on $(-\infty,1/2]$ and to one on $[1,\infty)$. For $D=A,A^c$ let $r_D(j)$ denote the position $1,\ldots,|D|$ along $D$. With zero extension outside $D$, put
$$
 \phi_{i,D}(j)=g(r_D(j)/n_i)\,g((|D|+1-r_D(j))/n_i).
$$
Put $f_{i,D}=\phi_{i,D}-\phi_{i+1,D}$ for $i<m$ and $f_{m,D}=\phi_{m,D}$. For each $i$ form the following partition of unity on the ring,
$$
 \mathcal P_i=\{g_i\}\ \cup\
 \{ f_{k,D}:i\le k\le m,\ D=A,A^c\},\qquad
 g_i=1-\phi_{i,A}-\phi_{i,A^c}.
$$
Windows are indexed with multiplicity and zero windows are harmless. In particular $g_0=0$. Every window is nonnegative and each site is in the support of at most $K_0$ members for an absolute constant $K_0$. For $k<m$, a nonzero value of $f_{k,D}$ requires distance from an end, measured starting at one, in $(n_k/2,2n_k)$ for at least one end. The two final windows and the single central window add only a bounded number. All windows satisfy the scale assumptions above, with $g_i$ of scale $n_i$. For the final window on $A^c$ use $1-f_{m,A^c}$ for the support bound since $\ell<2 n_m$. All difference estimates follow from those of the smooth cutoffs, including at the ends by smooth zero extension. This construction also works for $\ell=1$.

We use the nonnegative potentials
$$
 Q_i(s)=\sum_{f\in\mathcal P_i} F_s(f),\qquad
 D_i(s)=\sum_{f\in\mathcal P_i} D_f .
$$
Time arguments will appear as $Q_i(s,v)$ when needed. The extra central window $g_i$ is useful even though the entropy estimate only involves the windows on $A$.

## 3. Joint quadratic variation with no loss in the number of scales

For each partition $\mathcal P_i$ we claim
$$
 \sum_j\left(\sum_{f\in\mathcal P_i}\sigma_{jf}\right)^2
    \le C s^{-2}(D_i(s)+1/n_i).
 \tag{T7}
$$
The proof is deterministic at a fixed time. In this section sums over $f$ range over $\mathcal P_i$. Let
$$
 G_{jf}=\|[P,X(f)]e_j\|^2,\qquad
 W_{jf}=\|[P,f]e_j\|^2,\qquad
 E_{jf}=\|[P,R_f]e_j\|^2.
$$
The off-diagonal blocks of $[P,X(f)]$ in the occupied and empty frames are $M_f,-M_f^T$. Hence
$$
 s H_{jf}\le G_{jf}=\sum_k z_k^2(u_k^2+v_k^2)\le C H_{jf}.
$$
We also have $G_{jf}\le 2W_{jf}+2E_{jf}$ and $W_{jf}\le 2G_{jf}+2E_{jf}$. Let $\mathcal I_j$ be the at most $K_0$ windows nonzero at $j$. For any sites $j,k$, nonnegativity and the partition identity imply
$$
 \sum_{f\notin\mathcal I_j}|f(k)-f(j)|^2
 \le \left(\sum_{f\notin\mathcal I_j} f(k)\right)^2
 =\left(\sum_{f\in\mathcal I_j}(f(j)-f(k))\right)^2
 \le K_0\sum_{f\in\mathcal I_j}|f(j)-f(k)|^2 .
$$
Multiplying by $|P_{kj}|^2$ and summing over $k$ gives
$\sum_f W_{jf}\le(1+K_0)\sum_{f\in\mathcal I_j}W_{jf}$. Consequently
$$
 \sum_f H_{jf}\le \frac{C}{s}
 \left(\sum_{f\in\mathcal I_j}H_{jf}+\sum_f E_{jf}\right).
$$
The first sum on the right has bounded length. Also
$\sum_{j,f} E_{jf}\le4\sum_f\|R_f\|_{\rm HS}^2\le C/n_i$
by a geometric series. Squaring and summing thus yields
$$
 \sum_j\left(\sum_f H_{jf}\right)^2
 \le C s^{-2}(D_i(s)+1/n_i^2).
$$
For the remaining terms in (T3), Minkowski gives
$$
 \sum_j\left(\sum_f\|t_{jf}\|\right)^2
 \le\left(\sum_f\|R_f\|_{\rm HS}\right)^2\le C/n_i .
$$
This proves (T7), allowing fully correlated noises across scales.

The drift of $Q_i$ is bounded above by $C/(n_i s)-c D_i(s)$ by (T3) and the geometric sum. Applying the exponential test and (T7), for some $\theta_1>0$ depending only on $J/\gamma$ and the fixed cutoffs and every $0<\theta\le\theta_1 s^2$,
$$
 \mathbb E\left[
  e^{\theta(Q_i(s,v)-Q_i(s,r))}\mid\mathcal F_r\right]
 \le \exp\left(C\theta (v-r)/(n_i s)\right),\qquad v\ge r .
 \tag{T8}
$$
Indeed, dividing the drift of $e^{\theta Q_i}$ by $\theta e^{\theta Q_i}$ gives the drift of $Q_i$ plus $\theta/2$ times its quadratic variation rate. By (T7) the extra term absorbs at most half the negative drift and adds $O(1/n_i)$ to the positive drift.

## 4. Successive conditioning at deterministic times

Fix $s$. Write $Q_{m+1}=0$, and let $B_i(s,v)$ be the sum of $F_s$ for $g_i,f_{i,A},f_{i,A^c}$ at time $v$. At $i=m$ we have $Q_m=B_m$. For $i<m$ the next partition adds the nonnegative term $F_s(g_{i+1})$, so for $0\le i\le m$,
$$
 Q_i(s,v)\le B_i(s,v)+Q_{i+1}(s,v).
$$
Set $t_0=t$ and $t_{i+1}=\max(0,t_i-n_i\sqrt s\,b_s)$. For a small fixed $c_0$ and $0<\theta\le c_0 s^2$ we claim
$$
 \mathbb E\big[e^{\theta Q_i(s,t_i)}\mid\mathcal F_{t_{i+1}}\big]
 \le \exp\left(\theta Q_{i+1}(s,t_{i+1})+
                C\theta b_s/\sqrt s\right).
 \tag{T9}
$$
Apply conditional Cauchy–Schwarz to the two terms on the right of the preceding inequality for $Q_i$. For $B_i$ apply conditional Hölder with three equal exponents, so each window uses tilt $6\theta\le\theta_0$. If $t_{i+1}>0$, the lag is precisely $n_i\sqrt s\, b_s$, and (T5) controls each conditional log moment divided by its tilt by $C b_s/\sqrt s$. If $t_{i+1}=0$ use (T6). For $Q_{i+1}$, use (T8) with $2\theta\le\theta_1s^2$ and lag at most $n_i\sqrt s\, b_s$. Its cost divided by the tilt is at most $C b_s/\sqrt s$ since $n_{i+1}=2n_i$. This last step is vacuous at $i=m$. This proves (T9).

The coefficient of $Q_{i+1}(s,t_{i+1})$ is still $\theta$ after Cauchy–Schwarz. We can therefore iterate without diminishing the tilt. Stop when $i=m+1$ or $t_i=0$, whichever comes first. At the latter endpoint the remaining potential is at most $C/\sqrt s$ by (T6) and
$$
 \sum_{k\ge0} n_k\log(1+C/(n_k^2s))\le C'/\sqrt s .
$$
To see the series bound, multiply by $\sqrt s$ and split where $n_k\sqrt s$ reaches one. On the smaller side sum $O(x(1+|\log x|))$ with $x=n_k\sqrt s$ along a dyadic progression, and on the larger side sum $O(1/x)$. The number of iterations is bounded by
$\min(m+1,1+\log_2(1+t/(\sqrt s\, b_s)))$
since the first $i$ untruncated lags add up to $(2^i-1)\sqrt s\, b_s$. We have proved
$$
 \frac{1}{\theta}\log\mathbb E e^{\theta Q_0(s,t)}
 \le C (M_T+b_s)b_s/\sqrt s,\qquad 0<\theta\le c_0 s^2 .
 \tag{T10}
$$

For $1\le K\le m+1$ define the potential restricted to the first $K$ windows on $A$ alone,
$$
 Z_K(s)=\sum_{0\le i<K}F_s(f_{i,A};t).
$$
First $Z_K\le Q_0$, so (T10) applies. Second, for $0<\theta\le \theta_0/K$, ordinary Hölder with $K$ factors and (T6) yield
$$
 \theta^{-1}\log\mathbb E e^{\theta Z_K(s)}
 \le C\sum_{0\le i<K}\min\left(b_s/\sqrt s,T/(n_i s)\right)
 \le C (M_T+b_s)b_s/\sqrt s .
$$
For the last inequality use the first bound up to $n_i\le T/\sqrt s$, then the geometric series. These two tilt ranges combine to give
$$
 \mathbb E\exp\left(\frac{c_2}{d_K(s)}(Z_K(s)-B(s))\right)\le1,\qquad
 d_K(s)=\min(K,s^{-2}),\quad B(s)=C(M_T+b_s)b_s/\sqrt s .
 \tag{T11}
$$
Only the first bound used the extra central windows. They are absent from $Z_K$.

## 5. Integrating the exponential bound

Put
$$
 I_K=\int_0^1 s^{\beta-1} Z_K(s)\,ds,\qquad
 d_K^*=\int_0^1 s^{\beta-1}d_K(s)\,ds .
$$
Splitting at $s=K^{-1/2}$ gives $d_K^*\le C_\beta K^{1-\beta/2}$. Also $\int_0^1 s^{\beta-1} B(s)\,ds\le C_\beta M_T$ since $\beta>1/2$. Apply Jensen to the exponential with probability measure $s^{\beta-1}d_K(s)\,ds/d_K^*$ in (T11), then take expectations and use Tonelli. This gives
$$
 \mathbb E\exp\left(\frac{c_2}{d_K^*}(I_K-C_\beta M_T)\right)\le 1 .
 \tag{T12}
$$
At no point do the random variables indexed by $s$ have to be independent.

We next justify the deterministic entropy comparison
$$
 S_\alpha(t)\le C_\alpha (1+I_{m+1}).
 \tag{T13}
$$
For a rectangular matrix $Y$ write $\Psi_s(Y)=\log\det(I+YY^T/s)$. Put $\chi=\chi_A$ and $Y=(I-\chi)P\chi$. The nonzero eigenvalues of $Y^TY$ are those of $P_A(I-P_A)$ away from zero. The entropy is a sum of binary entropies $h_\alpha(x)$ over eigenvalues $x$ of $P_A$. For $w=x(1-x)$,
$$
 h_\alpha(x)\le C_\alpha\int_0^1 s^{\beta-1}\log(1+w/s)\,ds .
$$
For $1/2<\alpha<1$, the left side is $O_\alpha(w^\alpha)$ and one can restrict the integral to $0<s<w$. For $\alpha\ge1$ use $h_\alpha\le h_1\le Cw(1+|\log w|)$ and the integral at $\beta=1$, equal to $(1+w)\log(1+w)-w\log w$. This proves $S_\alpha\le C_\alpha\int_0^1s^{\beta-1}\Psi_s(Y)\,ds$.

For the windows $f=f_{i,A}$ on $A$, $\chi\le K_0\sum_f f^2$ by bounded overlap and the partition identity. Thus
$$
 YY^T\le K_0 \sum_f Y_fY_f^T,\qquad Y_f=(I-\chi)P f=(I-\chi)[P,f].
$$
For positive matrices the trace of $\log(I+\cdot)$ is increasing and subadditive. For subadditivity, factor $I+B+C$ through $(I+B)^{1/2}$ and use
$\det(I+(I+B)^{-1/2} C(I+B)^{-1/2})=\det(I+C^{1/2}(I+B)^{-1}C^{1/2})\le\det(I+C)$.
Also $\log(1+K_0 x)\le K_0\log(1+x)$. Compression cannot increase singular values, and
$(D+E)(D+E)^T\le2DD^T+2EE^T$. These facts give
$$
\begin{aligned}
 \Psi_s(Y)&\le K_0\sum_f\Psi_s([P,f])\\
 &\le 2 K_0\sum_f \left(2 F_s(f)+\Psi_s([P,R_f])\right).
\end{aligned}
$$
Here $\Psi_s([P,X(f)])=2 F_s(f)$ by the two off-diagonal blocks. For $f$ of scale $n$, the correction has rank $O(n)$ and squared Hilbert–Schmidt norm $O(1/n)$. Its contribution is at most $C n\log(1+C/(n^2s))$. Summed over all the dyadic windows this is $O(1/\sqrt s)$ by the series estimate in Section 4, with finite weighted integral for $\beta>1/2$. This proves (T13).

Combining (T12) at $K=m+1$ and (T13) proves (T1), after changing constants. Decreasing the positive exponent coefficient preserves a bound of one on the exponential moment by Jensen.

## 6. A finite-time alternative to using all scales in the denominator

Fix $0<\delta<2\beta-1$. The expectation version of (T6) follows by Jensen. Taking the geometric interpolation of the two bounds there and integrating gives
$$
 \mathbb E\int_0^1 s^{\beta-1} F_s(f_{i,A};t)\,ds
 \le C_{\beta,\delta}(T/n_i)^\delta
 \int_0^1 s^{\beta-1-(1+\delta)/2} b_s^{1-\delta}\,ds
 \le C'_{\beta,\delta}(T/n_i)^\delta .
$$
Thus if $K<m+1$, $\mathbb E(I_{m+1}-I_K)\le C(T/2^K)^\delta$ by geometric summation. Take
$$
 K=\min\left(m+1,\left\lceil\log_2 T+C_3(q+1)\right\rceil\right)
$$
with $C_3$ large depending only on the fixed model and $\beta,\delta$. If $K=m+1$ the omitted terms vanish. Otherwise Markov's inequality yields
$\mathbb P\{I_{m+1}-I_K>1\}\le e^{-q}/2$.
Since $q\ge1$, (T12) and the exponential Markov inequality give
$$
 \mathbb P\{I_K>C_\beta M_T+C'_\beta q K^{1-\beta/2}\}\le e^{-q}/2
$$
after increasing the constants. We have $K\le C\min(M_*,M_T+q)$, using $m+1\le C M_*$ and distinguishing $T\ge\ell$ from $T<\ell$. A union bound followed by (T13) proves (T2).

## 7. The endpoint at fixed size

For completeness at $\alpha=1/2$ the same entropy comparison uses weight $s^{-1/2}$. At scale $n$ combine (9) of W2 with the deterministic rank bound $F_s(f)\le Cn\log(1+C/s)$ and split at $s=n^{-2}$. This gives
$$
 \int_0^1 s^{-1/2}\,\theta^{-1}\log\mathbb E e^{\theta F_s(f;t)}\,ds
 \le C(1+\log n).
$$
Indeed the part below $n^{-2}$ uses the deterministic bound, and the other part is at most $C\int_{n^{-2}}^1 ds/s$. The deterministic corrections in the proof of (T13) have integral at most $C$ per window by the change of variable $u=n^2 s$ in $n\int_0^1 s^{-1/2}\log(1+C/(n^2s))\,ds$. Thus
$$
 \mathbb E S_{1/2}(t)\le C M_*^2 .
$$
One also has $\mathbb E\exp(c(S_{1/2}(t)-C M_*^2)/M_*)\le1$. For each $s$ apply Hölder to the $m+1$ windows at tilt $\theta/(m+1)$, subtract the sum of their log moment bounds divided by $\theta$, and apply Jensen with probability measure $s^{-1/2}ds/2$. This last result uses only the one-window estimate. It does not extend the single-log mean in (T1) to the endpoint.
