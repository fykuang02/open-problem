# PC-11503 · The simultaneous active diameter before diffusive time

**Partial theorem for [the physical-time question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011503/).** For any fixed $\lambda>0$ and any deterministic times $1\le t=t_k=o(k^2)$, put
$$
 m=k/\sqrt t,\qquad
 I_t(y)=y\operatorname{arsinh}(y/t)-\sqrt{t^2+y^2}+t,
 \qquad I_t(r)=\log m,\quad r>0.
$$
The leftmost and rightmost **simultaneously active** particles at time $t$, divided by $r$, converge in probability to $-1$ and $1$. In particular survival has probability tending to one and
$$
 \frac{D_k(t)}{2r}\ \longrightarrow\ 1
$$
in probability, also conditional on survival. The proof uses a heat-equation martingale to find awake particles and a separate trap construction to bound outward spread.

For fixed $t\ge1$ this gives $r\sim\log k/\log\log k$, by the large-argument expansion of $\operatorname{arsinh}$. For $\log m=o(t)$ it gives
$$
 r\sim\sqrt{2t\log(k/\sqrt t)}
$$
by the small-argument expansion. In particular a time $t=k^a$ for $0<a<2$ gives $D_k(t)\sim 2\sqrt{(2-a)t\log k}$ in probability. The factor $2-a$ differs from the Gaussian extreme estimate for $k$ independent walks without sleep. These results do not determine the profile at a fixed positive fraction of $k^2$ or the terminal shrinkage.

This is the observable of [Dickman, Rolla and Sidoravicius, Problem 7](https://arxiv.org/pdf/0910.2725#page=17). [Levine and Silvestri](https://arxiv.org/abs/2011.02535) and [Hoffman, Johnson and Junge, Sec. 8.3.2](https://arxiv.org/pdf/2406.01731#page=65) control spatial spread upon stabilization. To locate awake particles at an intermediate physical time we cannot replace that observable by the range ever visited.

## 1. Upper bound via a reservoir

Each particle uses its own independent symmetric continuous-time random walk at rate one in accumulated active time. The active time is at most $t$. For a rate-one walk $X$, the exponential martingale with exponent $\theta X_s-s(\cosh\theta-1)$ gives
$$
 \mathbb P\{\sup_{s\le t}X_s\ge y\}\le e^{-I_t(y)}
$$
by choosing $\theta=\operatorname{arsinh}(y/t)$. Thus the expected number of **distinct labels** reaching $a=\lceil(1+\epsilon)r\rceil$ by time $t$ is at most $k e^{-I_t(a)}\le\sqrt t\,m^{-\epsilon}$, using convexity and $I_t(0)=0$.

A first-moment estimate of this kind alone allows many visits. We use the following deterministic comparison and spatial probability bound. Fix positive integers $l,N$. On the event that at most $N$ labels reach $a$ by time $t$, the probability cost of any advance to $a+l$ is bounded in the unconditional intersection form
$$
 \mathbb P\{\text{reach }a+l\text{ by }t,\ 
             \#\text{labels reaching }a\le N\text{ by }t\}
 \le \mathbb P\{\operatorname{Bin}(l-1,p)<N\},\qquad
 p=\frac{\lambda}{1+\lambda}. \tag{1}
$$
Here the count in the event refers only to arrivals by $t$.

To prove (1), realize the physical process with independent site stacks. At a site with $j$ active particles ring at rate $(1+\lambda)j$, choosing a particle uniformly and consuming a fresh instruction. An instruction is sleep with probability $p$ and otherwise a symmetric jump. A crowded sleep is ignored. This gives exactly the labelled dynamics. Thus the label bound and the following stack argument concern the same event law, without requiring independence between the label count and the stacks.

Translate $a$ to 0. Use the same stacks on $1,2,\ldots$, with an artificial reservoir initially holding $N$ active particles at 0. Every firing there sends one particle to 1. Departures from 1 to 0 replenish it. Replay the actual firings on the positive sites and fire the reservoir exactly when the actual process enters 1 from 0. These are legal choices whenever the label condition holds. Indeed the number of positive-side particles never exceeds $N$, and just before a new entry it is at most $N-1$. Ignoring activity on the negative side cannot change the positive-site rules.

We now bound every legal sequence in this reservoir model by constructing an acceptable stabilization. Acceptable firings can also fire a sleeper by first waking it. The trap method follows the [one-dimensional construction described by Rolla, Sec. 4](https://projecteuclid.org/journals/probability-surveys/volume-17/issue-none/Activated-Random-Walks-on-mathbbZd/10.1214/19-PS339.pdf#page=22), with reversed orientation and this reflecting reservoir.

Start a barrier at $l$. Process one reservoir particle at a time. Follow a trial path from 0 to the current barrier, skipping sleep instructions and reflecting deterministically at 0. It reaches the barrier almost surely by recurrence on this finite segment. For each intermediate site, the last jump there before reaching the barrier is to the right. Test whether the run of sleeps immediately preceding that jump in the unused stack is nonempty. Conditional on the jump path these tests are independent Bernoulli $p$, since the jump directions are independent of the geometric sleep runs. Search from the barrier downwards for the first success. At that site, execute the path only up to and including the last sleep before its last jump. This deposits one sleeper. Earlier sleep attempts along the path are followed by acceptable firings. Make this site the new barrier. The executed path never reached the old barrier. After the designated last jump the trial path cannot return to its left, so all examined instructions strictly to the left of the new barrier were used. Their remaining stacks are fresh. During returns to 0 only the explorer continues, which is possible by selecting the next reservoir firing.

The successive retreats of the barrier are therefore independent geometric distances of parameter $p$, stopped on running out of intermediate sites. Success for all $N$ has probability $\mathbb P(\operatorname{Bin}(l-1,p)\ge N)$. It produces an acceptable stabilization with no visit to $l$.

For completeness, a legal sequence cannot exceed its firing counts. Immediately before a first excess firing the site has consumed the same instructions as at the end of the acceptable sequence and received at most the same number of arrivals. Its mass is no larger. At a site ending empty this precludes a legal firing. At one ending asleep, equal mass one and the same last sleep instruction force a sleeper also in the legal prefix, since no subsequent arrival is compatible with final mass one after that instruction. This proves the comparison, including at the reservoir, which ends empty. In particular the legal sequence cannot use an instruction entering $l$. The success probability is **unconditional** on the label event. A union bound now gives (1).

Choose $l=\lceil\epsilon r\rceil$ and $N=\lfloor p(l-1)/2\rfloor$. Since $I_t(r)\le r^2/(2t)$, we have $r/\sqrt t\ge\sqrt{2\log m}\to\infty$. Markov's inequality makes the probability of more than $N$ labels reaching $a$ vanish, while the right side of (1) vanishes by binomial concentration. Reflection proves the same upper estimate on the other side. In fact the upper estimate bounds the entire range up to $t$.

## 2. Locating active particles by a backward heat test

Let $N_s,A_s,S_s$ denote the counts of all, active and sleeping particles at each site. Write $N_s(f)=\sum_x N_s(x)f(x)$, and similarly for the others. Crucially $0\le S_s(x)\le1$. Use the discrete generator $Df(x)=[f(x-1)+f(x+1)]/2-f(x)$, heat semigroup $P_s$ and a finitely supported function $0\le f\le1$. Put $u_s=P_{t-s}f$. Since only active particles jump,
$$
 N_t(f)=k P_t f(0)-\int_0^t S_s(Du_s)\,ds+M_t,\qquad
 \left|\int_0^t S_s(Du_s)\,ds\right|\le t\|Df\|_1. \tag{2}
$$
The error bound follows by commutation and $\ell^1$ contraction. The martingale starts at zero and has mean square
$$
 \mathbb E M_t^2=\mathbb E\int_0^t A_s\big(D(u_s^2)-2u_sDu_s\big)\,ds.
$$
There is a sharper estimate than bounding the bracket by $k$ times a uniform gradient bound. Apply the drift formula to $N_s(u_s^2)$, using $\partial_s u_s=-Du_s$. This gives exactly
$$
 \mathbb E M_t^2=\mathbb E N_t(f^2)-k(P_t f(0))^2
                 +2\mathbb E\int_0^t S_s(u_s Du_s)\,ds.
$$
Consequently, applying (2) with $f^2$ too,
$$
 \mathbb E M_t^2\le k P_t f(0)+t\big(\|D(f^2)\|_1+2\|Df\|_1\big). \tag{3}
$$
All identities use bounded tests and the bounded total rate at fixed $k$.

Fix $0<\epsilon<1/4$. Choose $f$ supported in $[(1-2\epsilon)r,r]$, equal to one on the middle half of that interval and linear on each shoulder, restricted to integer points. Then $\|Df\|_1+\|D(f^2)\|_1=O_\epsilon(1/r)$ by summing the changes in slope, and $\sum f=O(r)$. Write $\mu=kP_tf(0)$. We claim $\mu/r\to\infty$.

Tilt a single rate-one walk by $\theta=\operatorname{arsinh}((1-\epsilon)r/t)$. Its mean at $t$ becomes $(1-\epsilon)r$ and its variance is $\sqrt{t^2+(1-\epsilon)^2r^2}\le t+r$. Since $r^2/(t+r)\to\infty$, the walk falls in the middle half with tilted probability tending to one. Throughout that region the original-to-tilted density ratio is at least
$$
 \exp\{-\theta(1-\epsilon/2)r+t(\cosh\theta-1)\}
 \ge e^{-I_t((1-\epsilon/2)r)}
 \ge m^{-1+\epsilon/2}.
$$
Hence $\mu\ge(1-o(1))\sqrt t\,m^{\epsilon/2}$. Conversely $r/\sqrt t\le\log m+1$ by testing the Legendre supremum defining $I_t(r)$ at $1/\sqrt t$ and using $t(\cosh(1/\sqrt t)-1)\le1$ for $t\ge1$. This proves the claim.

Now $t/r=o(r)$, so (2), (3) and Chebyshev give $N_t(f)/\mu\to1$ in probability. Even if every site in the window held a sleeper, it could account for only $O(r)$ of this mass. Therefore an **active** particle lies in the window with probability tending to one. Reflect the argument and combine it with the upper bound. Taking arbitrarily small fixed $\epsilon$ proves the assertion and high-probability survival.

## 3. Boundary of the result

By the sequential form of the theorem, with $D=0$ after extinction, for every $\varepsilon>0$,
$$
 \lim_{\alpha\downarrow0}\limsup_{k\to\infty}
 \mathbb P\left\{\left|\frac{D_k(\alpha k^2)}
 {2k\sqrt{\alpha\log(1/\alpha)}}-1\right|>\varepsilon\right\}=0.
$$
Indeed if it failed, choose a sequence $\alpha\downarrow0$ and $k$ arbitrarily large at each step so that $\log(1/\alpha)=o(\alpha k^2)$ and the error probabilities stay positive. This contradicts the Gaussian regime above. This iterated statement does not supply the full diffusive-time scaling function.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with NumPy and SciPy. An independent active/sleeping count generator on a finite cycle checks the two drift and bracket identities by integrating the exact state probabilities numerically. It also compares solutions of the rate equation with the Gaussian approximation in distinct regimes. The cycle calculation is a check of the local identities only.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
