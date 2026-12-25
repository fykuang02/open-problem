# At most exponential purification time at all fixed parameters

Use the full Born law of [PC-90007](https://openrsi.foundation/openrsi-physics/commons/p/PC-090007/). The following argument quantifies a worst-case contraction, even for inputs carrying arbitrarily complicated information in a fixed number sector. It gives no exponential *lower* bound.

Take dimensionless times $t=\gamma t_{\rm phys}$ and let $H$ in this file be the physical Hamiltonian divided by $\gamma$. Subtract any scalar energy and assume $\|H\|\le h L$. For instance $h=(J+|U|/4)/\gamma$ works. For each $0<s<1$ put
$$
 A=\operatorname{arctanh}s,\qquad
 m_0=2-2A/s-\log(1-s^2),\qquad
 D=\frac{A+2\pi h}{s}e^{-m_0}-1,\qquad
 B=\log(1+D)+D\log(1+1/D).
$$
Then for the hitting time in **physical** units,
$$
 \boxed{\displaystyle\limsup_{L\to\infty}\frac{\log(J\tau_P)}{L}
      \le B.} \tag{E1}
$$
The estimate is uniform in the input, needs no locality of $H$ and remains true with the limiting upper bound on $\|H\|/L$ in place of $h$, by continuity. On this ring one may take $h=(2J/\pi+|U|/4)/\gamma$ in (E1). Indeed the free spectrum is made of subset sums of $-2J\cos(2\pi j/L)$ before rescaling, and the positive part and negative part each have mean magnitude $2J/\pi$ in the Riemann-sum limit (dividing by all $L$ sites). The diagonal interaction contributes at most $|U|/4$ per site.

For large $h$, choosing $s=1-1/h$ gives $B=\log(8\pi h/e)+o(1)$ as $m_0\to2-\log 4$. For small $h>0$ take $s=h^{1/5}$. Then $D=O(s^4+h/s)$ by the Taylor series of $A$ and $\log(1-s^2)$, so $B=O(h^{4/5}\log(1/h))$. For the chain at large measurement rates [the crossing argument](lines.md) is stronger.

The two-dimensional area criterion has precedents in quantum trajectory purification. See e.g. [Bompais, Amini, Garrahan and Guţă, Theorem 3.1 and (34)](https://arxiv.org/pdf/2601.14023#page=8), for exponential convergence in time at fixed instrument. For continuous-time products see [Benoist, Fraas, Pautrat and Pellegrini, Lemma 3.3](https://arxiv.org/pdf/1907.08485#page=10) on exterior squares under their purification hypothesis. We use neither theorem as a black box. Here we quantify the contraction's size dependence via a first cover by Poisson measurements, one analytic dilation variable and a logarithmic integral. Forcing all sites to be measured in a window shrinking as $1/L$ would cost $\exp(-L\log L+O(L))$, insufficient for (E1).

## 1. A two-dimensional test

Consider a fixed measurement schedule and its ket operators $K_b$ for each outcome string. Let $V : \mathbb C^2\to\mathbb C^{2^L}$ be an arbitrary isometry. Set
$$
 E_b=V^\dagger K_b^\dagger K_b V,\qquad
 p_b=\operatorname{Tr}E_b/2,\qquad
 \operatorname{spec} E_b=p_b(1\pm s_b)
$$
with $0\le s_b\le1$, setting $s_b=0$ for a zero effect. Since $\sum_b E_b=I_2$, $\sum_b p_b=1$. For any traceless Hermitian contractions $B_b$ of size two,
$$
 f=\tfrac12\sum_b\operatorname{Tr}(B_b E_b),\qquad
 |f|\le \sum_b p_b s_b,\qquad
 \sum_b\sqrt{\det E_b}\le1-\tfrac12|f|^2. \tag{E2}
$$
The trace bound follows by subtracting $p_b I$. Apply $\sqrt{1-s^2}\le1-s^2/2$ and Cauchy–Schwarz for the last inequality. Any further measurements can only decrease the sum of areas. For each partial operator $K_bV$ of rank two, factor it as an isometry times $\sqrt{E_b}$. Apply the bound one to the new isometry and multiply the areas by $\sqrt{\det E_b}$. Rank-deficient branches contribute zero.

## 2. An analytic dilation

Stop at the event that first completes at least one visit to every site. For the moment fix the number $N$ of events, their ordered site labels and their time fractions $0<r_1<\dots<r_N=1$ relative to this stopping time. Take $r_0=0$. Vary the elapsed time $x$ by making the intervals $x(r_i-r_{i-1})$. At $x=0$, the outcome projections commute and their product has rank at most one because every site was visited, possibly repeatedly. Choose
$$
 B_b=2E_b(0)/\operatorname{Tr}E_b(0)-I_2
$$
for each nonzero effect at zero, taking zero otherwise. These are traceless Hermitian contractions and the resulting test in (E2) has $f(0)=1$. Keep the same test matrices for all times. On the whole real line, including negative times, $f$ is real with $|f|\le1$.

Define $W(z)$ by stacking the operators $K_b(z)V$ in a direct sum, using $e^{-iz(r_i-r_{i-1})H}$ for propagation. Each simultaneous stacking of the two projectors of a measurement is an isometry. Thus $\|W(z)\|\le\exp(hL|\operatorname{Im}z|)$. The formula
$$
 f(z)=\tfrac12\sum_b\operatorname{Tr}
     (B_b V^\dagger K_b(\bar z)^\dagger K_b(z)V)
$$
is entire and satisfies $|f(z)|\le\exp(2hL|\operatorname{Im}z|)$ by the Hilbert–Schmidt Cauchy–Schwarz inequality on the two stacked columns with the right multipliers $B_b$ applied separately in each block.

For every $a>0$ we have a one-sided logarithmic estimate
$$
 \int_a^\infty -\log|f(x)|^2\,\frac{dx}{x^{3/2}\sqrt{x-a}}\le4\pi h L. \tag{E3}
$$
Here is the proof. Fix $d>0$. On the plane slit along $(-\infty,-d]$ and $[a,\infty)$ let
$$
 g(z)=f(z)\exp[-2hL\sqrt{(z+d)(a-z)}],
$$
taking the square root positive at zero. This function has modulus at most one. Indeed the real part of the root is at least $|\operatorname{Im}z|$. To check, write the radicand as $r^2-(z-c)^2$ with $c=(a-d)/2$, $r=(a+d)/2$. Its modulus is at least $|z-c|^2-r^2$, and adding its real part gives at least $2|\operatorname{Im}z|^2$.

The variable $w=\sqrt{(z+d)/(a-z)}$ maps the slit domain conformally to the right half-plane, with zero mapped to $w_0=\sqrt{d/a}$. Apply the sub-mean inequality for $\log|g|$ after mapping the unit disk to that half-plane by $w=w_0(1+\zeta)/(1-\zeta)$. Fatou's lemma for $-\log|g|$ bounds its boundary mean above by $-\log|g(0)|=2hL\sqrt{ad}$ in the original variable. The boundary modulus is $|f(x)|$ on both lips of the slits, and all exceptional endpoints have zero harmonic measure. On the imaginary axis $w=iv$ the probability measure is $w_0\,dv/(\pi(w_0^2+v^2))$. Adding both lips at $v=\pm\sqrt{(x+d)/(x-a)}$ gives the density on $x>a$
$$
 \frac{\sqrt{ad}}{\pi x\sqrt{(x+d)(x-a)}}.
$$
Drop the nonnegative contribution from the negative slit, divide by $\sqrt{ad}$ and let $d\downarrow0$ by monotone convergence. This proves (E3) independently of $N$ and of the input plane.

## 3. Integrating over first covers

Fix $a>0$ and $0<s<1$. Run a block of dimensionless duration $ka$, where $k=1/(1-s^2)$. Normalize the weight in (E3) on $[a,ka]$ to a probability measure $\nu$. Set
$$
 Z=\int_a^{ka}\frac{dx}{x^{3/2}\sqrt{x-a}}=\frac{2s}{a},\quad
 M=\mathbb E_\nu x=\frac{aA}{s},\quad
 b_*=\exp(\mathbb E_\nu\log x)=a e^{m_0}.
$$
These identities follow by $x=a/(1-y^2)$, making $y$ uniform on $[0,s]$, and integrating $-\log(1-y^2)$ by parts. The index $b_*$ is a time, distinct from the outcome string $b$.

For a fixed first-cover label word and ordered relative times as in Section 2, the law of the clock until first cover is
$$
 e^{-Lx}x^{N-1}\,dx\,dr_1\cdots dr_{N-1}
$$
by the Poisson density at rate one per site and the dilation Jacobian. In particular there is no restriction on subsequent events. Use only the interval $[a,ka]$ for the first cover. Since $dx=Z x^2 y\,d\nu$ and $\mathbb E_\nu\log y=\log s-1$, (E3) and Jensen's inequality for the exponential give
$$
\begin{aligned}
 \int_a^{ka} e^{-Lx}x^{N-1}|f(x)|^2\,dx
 &\ge (Z b_*^2 s/e)\exp\{-LM+(N-1)\log b_*-4\pi hL/Z\}\\
 &= (Z b_*^2 s/e) e^{-L(M-b_*+4\pi h/Z)} e^{-Lb_*}b_*^{N-1}.
\end{aligned} \tag{E4}
$$
The last two factors involving the Poisson density can now be summed over the first-cover words and integrated over the time fractions. The density of the maximum of $L$ independent first visit times at $b_*$ is exactly
$$
 L e^{-b_*}(1-e^{-b_*})^{L-1}.
$$
Equivalently the last label is the previously missing site and every other label has occurred by $b_*$. The sums converge locally uniformly at positive times by the usual exponential series (word count at most $L^N$ and relative-time simplex volume $1/(N-1)!$).

By (E2)–(E4) the expected area sum for the block is at most $1-\epsilon_L$ for **each** input plane, where
$$
 \epsilon_L=\tfrac12 (Z b_*^2 s/e) L e^{-b_*}(1-e^{-b_*})^{L-1}
               \exp[-L(M-b_*+4\pi h/Z)] . \tag{E5}
$$
The use of the stopped prefix is valid by area monotonicity under further measurements. The other schedules have area sum at most one. All outcomes, including those outside the selected time range, are included in this bound.

The negative logarithm of (E5) per site tends to
$$
 -\log(1-e^{-b_*})+D b_*,
 \qquad D=(M+4\pi h/Z)/b_*-1>0
$$
by the strict arithmetic–geometric mean inequality. This is the $D$ in (E1), independent of $a$. Taking $a$ so that $b_*=\log(1+1/D)$ gives the minimum $B$ asserted there.

## 4. Iteration in physical time

For a density matrix $\rho$ of eigenvalues $\lambda_i$ define
$$
 F(\rho)=\sum_{i<j}\sqrt{\lambda_i\lambda_j}
   =\tfrac12(\exp S_{1/2}(\rho)-1).
$$
For a single outcome, its Born probability times $F$ of the normalized output is the trace norm of $\wedge^2(K_b\sqrt\rho)$, since exterior-square singular values are pair products. Decompose that matrix by columns in the exterior basis of eigenvectors of $\rho$. The triangle inequality bounds the trace norm by the sum of column lengths. The column $i,j$ has length $\sqrt{\lambda_i\lambda_j}\sqrt{\det E_b}$ for the corresponding eigenvector plane. Consequently (E5) bounds the expected output $F$ by $(1-\epsilon_L)F(\rho)$.

Independent increments allow this estimate to be iterated conditionally. Since $F(\rho)\le(2^L-1)/2$, after $m$ blocks the expected second Rényi entropy is at most
$$
 \mathbb E S_{1/2}\le\log(1+2\mathbb E F)
       \le\log(1+(2^L-1)e^{-m\epsilon_L}).
$$
In particular
$$
 \tau_P\le \frac{ka}{\gamma}
   \left\lceil\frac{L\log2-\log(e^{1/4}-1)}{\epsilon_L}\right\rceil.
$$
This proves (E1). Neither monotonicity of the trajectory second Rényi entropy nor any lower bound on the probability of an individual outcome string was used.
