# PC-3832 · Removing real Laplace averaging from a quenched diffusion estimate

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003832/). **Partial result.** I prove a fixed-disorder transfer theorem from positive real Laplace parameters to the individual-time limit. A disorder $L^1$ limit of the smoothed coefficient implies the same $L^1$ limit without smoothing, with no rate assumption. A power rate and a single averaged spatial moment of order $4+\delta$ give the almost-sure conclusion, with a logarithmic rate. The limiting coefficient may depend on the environment.

This separates a time-resolution issue in [Simon's Problem 3](https://math.caltech.edu/papers/bsimon/r40.pdf#page=2) from proving diffusion estimates themselves. Compare the weak-disorder results of [Erdős, Salmhofer and Yau](https://arxiv.org/abs/math-ph/0502025) and [Black, Drogin and Hernández](https://arxiv.org/abs/2506.06468), and the [Laplace Tauberian principle](https://mathworld.wolfram.com/KaramatasTauberianTheorem.html) for cumulative functions. A cumulative asymptotic alone would permit narrow spikes. The extra control here comes from the displacement cocycle and uniform control of its increments via the covariant trace.

## Statements

Write $U_t=e^{-itH}$ and
$$
 M_r(t)=\sum_x |x|^r|U_t(x,0)|^2,\quad
 A(s)=s^2\int_0^\infty e^{-st}M_2(t)\,dt,\quad s>0 .
$$
Work on the infinite lattice with the fixed uniform potential of the question. Assume $A(s)\to D$ in disorder $L^1$ as $s\downarrow0$. Then $M_2(t)/t\to D$ in disorder $L^1$.

Suppose additionally that for some $\nu>0$ and $4<r\le6$,
$$
 \mathbb E|A(s)-D|\le Cs^\nu,\qquad
 s^{1+r/2}\int_0^\infty e^{-st}\mathbb E M_r(t)\,dt\le C \tag{1}
$$
for small $s$. Then almost surely for each $0<\beta<1/2-2/r$,
$$
 M_2(t)/t=D+O_\omega((\log t)^{-\beta}).
$$
Both hypotheses are accessible in principle from spatial resolvent intensities. By Plancherel the Laplace integral of $M_j$ equals
$$
 \frac1{2\pi}\int_{\mathbb R}\sum_x |x|^j
 |(H-E-is/2)^{-1}(x,0)|^2\,dE.
$$
I do not prove the smoothed hypotheses or positivity of $D$ from the absolutely continuous component. Disorder averaging the intensity before testing convergence of $A$ would miss the $L^1$ error condition.

## 1. Obtaining time increments from spatial moments

For coordinate $X$ set $Y(t)=U_t^*XU_t-X$. This bounded covariant operator is defined by the integrated bounded velocity $i[H,X]$, and
$$
 Y(s+t)-Y(s)=U_s^*Y(t)U_s.
$$
For covariant bounded operators use $\tau(B)=\mathbb E B(0,0)$. This is a trace since summing over the intermediate site in a product and translating each summand interchanges the factors, with absolute integrability by Cauchy–Schwarz. In particular $\mathbb E\|U_s^* B U_s\delta_0\|^2=\tau(B^*B)$ for covariant $B$, even though the conjugating operator depends on the same random variables.

Here and below all spatial moments are finite at fixed time by the power series for bounded finite-range $H$. For $r=2$ the trace identity immediately gives
$$
 \mathbb E\|(Y(s+t)-Y(s))\delta_0\|^2\le\mathbb E M_2(t).
$$
For $4<r\le6$ I claim for $2<p<r$ that
$$
 \big(\mathbb E\|(Y(s+t)-Y(s))\delta_0\|^p\big)^{1/p}
 \le C_{p,r}(\mathbb E M_r(t))^{1/r}. \tag{2}
$$
Indeed in $[X,U_t]$ replace the coordinate difference $b$ multiplying each kernel entry by $\sin(\theta b)/\theta$. The replacement has operator norm at most $1/\theta$ by writing it as the difference of two unitary conjugates divided by $2i\theta$. The error $R$ is covariant and satisfies
$$
 \tau(R^*R)\le C\theta^{r-2}\mathbb E M_r(t)
$$
because $|b-\sin(\theta b)/\theta|\le C\theta^{r/2-1}|b|^{r/2}$. Multiply on the left by $U_t^*$ and conjugate by $U_s$. The norm bound for the replacement and the trace bound for the error survive. For a threshold $L>0$ use $\theta=2/L$ and Chebyshev on the error column. The probability of exceeding $L$ is at most $\min(1,C L^{-r}\mathbb E M_r(t))$. Tail integration gives (2).

If the averaged bound in (1) holds, one has $\int_0^t\mathbb E M_r(a)\,da\le Ct^{1+r/2}$ for $t\ge1$. This holds also for $r=2$ under the sole assumption of $L^1$ convergence. Pick $a\in[t/3,2t/3]$ so that both $\mathbb E M_r(a)$ and $\mathbb E M_r(t-a)$ are at most $C't^{r/2}$ by averaging their sum. Split the increment into these two durations. For $t\le1$ use bounded velocity. Taking all coordinates and the reverse triangle inequality for the length of the stacked displacement columns yields
$$
 \big\|\sqrt{M_2(s+t)}-\sqrt{M_2(s)}\big\|_{L^p(\omega)}
 \le C\sqrt t . \tag{3}
$$
Here $p=2$ in the first case and any $2<p<r$ in the second.

## 2. Recovering the instantaneous coefficient in mean

Put $F_T(u)=\sqrt{M_2(Tu)/T}$. For every positive integer $k$,
$$
 \int_0^\infty e^{-ku}(F_T(u)^2-Du)\,du
 = k^{-2}(A(k/T)-D). \tag{4}
$$
From (3), $\mathbb E F_T(u)^2\le Cu$ and the squared functions have $L^1$ modulus $C(\sqrt u+\sqrt v)\sqrt{|u-v|}$. By polynomial approximation in $e^{-u}$, (4) implies convergence to zero in $L^1$ when the test function is any continuous compactly supported bump on $(0,\infty)$. In detail, approximate the bump divided by $e^{-u}$ uniformly in that variable, extending it by zero at both ends. The integrated error is bounded by the uniform error times $C\int u e^{-u}du$. Taking unit-integral bumps in shrinking neighborhoods of $u=1$ gives the first assertion by the modulus.

## 3. Almost-sure control on dyadic time intervals

Take $T=2^n$, $4<p<r$ and $0<\alpha<1/2-1/p$. On $[1/2,3]$ the $\alpha$-Hölder seminorm $C_n$ of $F_T$ satisfies $\mathbb E C_n^p\le C$. Indeed at dyadic level $j$ the maximum adjacent increment has $L^p$ norm at most $C2^{-j(1/2-1/p)}$ by (3). Sum these maxima with weights $2^{j\alpha}$ and use dyadic chaining and continuity. Hence for each $\xi>0$, $C_n=O_\omega(n^{1/p+\xi})$ by Borel–Cantelli.

Let $m=\lfloor c n\rfloor$ with $c>0$ small. By (1), Markov and a union bound, the absolute left sides of (4) are at most $2^{-\nu n/2}$ simultaneously for $1\le k\le 2m$, eventually almost surely. In particular $\int e^{-u} F_T^2du$ is almost surely bounded along these scales.

For $1\le v\le2$ define $\theta(u)=\arccos(2e^{-u}-1)$ and
$$
 J_m(y)=m^{-3}\left(\frac{\sin(my/2)}{\sin(y/2)}\right)^4,\qquad
 K_v(u)=e^{-u}\{J_m(\theta(u)-\theta(v))+J_m(\theta(u)+\theta(v))\}.
$$
Removable singularities are filled by continuity. This nonnegative window is a combination of $e^{-ku}$ for $1\le k\le 2m-1$ with sum of absolute coefficients at most $C_0^m$, uniformly in $v$. In fact squaring the trigonometric Fejér sum gives frequencies through $2m-2$ with coefficient sum $O(m)$, reflection removes sines, and $\cos(j\theta)$ is a Chebyshev polynomial in $2e^{-u}-1$. Its coefficient norm in $e^{-u}$ grows at most exponentially by the three-term recurrence. Choose $c$ with $C_0^c<2^{\nu/2}$. Then uniformly in $v$ the difference of the integrals against $K_v$ in (4) is exponentially small.

On $[1/2,3]$ the angle has derivative bounded above and away from zero. The direct kernel is bounded by $Cm(1+m|u-v|)^{-4}$ there and at least $cm$ within $c'/m$ of $v$ for small $c'>0$. The reflected kernel is $O(m^{-3})$ everywhere, and the direct one is also $O(m^{-3})$ outside $[1/2,3]$. Thus $\int K_v$ lies between two positive constants. The integral of $K_v |u-v|^{2\alpha}$ on this compact interval is $O(m^{-2\alpha})$.

In $L^2(K_v\,du)$, the norms of $F_T$ and $\sqrt{Du}$ differ by an exponentially small amount since their squared norms do. Replacing each function by its value at $v$ costs at most $C(C_n+\sqrt D)m^{-\alpha}$ on the compact interval. On its complement the cost is $O_\omega((1+C_n)m^{-3/2})$ by the exponential weight bound and $F_T(v)=O_\omega(1+C_n)$, the latter following from the bounded weighted integral and Hölder control. Dividing by $\sqrt{\int K_v}$ gives
$$
 \sup_{1\le v\le2}|F_T(v)-\sqrt{Dv}|
 =O_\omega(n^{1/p+\xi-\alpha}).
$$
Choosing $p$ near $r$, $\alpha$ near $1/2-1/p$ and $\xi$ small gives every indicated rate after squaring and dividing by $v$. A countable sequence of exponents approaching the endpoint suffices.

[Finite checks](check.py) · [Output](check_output.txt) · [Log](log.md). These test the increment identity, finite-difference bound and exponential window. They do not verify the physical diffusion hypotheses.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
