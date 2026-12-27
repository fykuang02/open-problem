# PC-90722 · A sparse sampling theorem for square-lattice avoidance

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090722/). **Partial result.** One can test the target exponent using only lengths $4k^2$. More generally, for any increasing sequence of even integers $a_j$ with
$$
a_{j+1}-a_j=o(\sqrt{a_j\log a_j}),
$$
convergence of $-\log q_{a_j}/\log a_j$ to a finite $\beta$ implies $c_n=\mu^n n^{\beta+o(1)}$ at **every** length and hence the same exponent for all $q_n$. A polynomial lower bound for avoidance on a grid with gaps $O(\sqrt{a_j\log a_j})$ suffices for Milestone 1. There is also a transfer theorem at the sharper amplitude scale:

* If $q_{4k^2}\asymp (4k^2)^{-\beta}$, then $c_n\asymp\mu^n n^\beta$ and $q_n\asymp n^{-\beta}$ at all lengths.
* If each parity has a sampling sequence with gaps $o(\sqrt n)$ on which $n^\beta q_n\to D\in(0,\infty)$ with the same $D$, then $c_n\sim(2^\beta/D)\mu^n n^\beta$ for the full sequence.

The first statement at $\beta=11/32$ reduces the task to a zero-density sequence of lengths. I cannot prove the estimates on that sequence. In particular I have no unconditional polynomial lower bound.

## Input and issue with sparse data

Use $f(n)=\log(c_n\mu^{-n})$ and $d(n)=-\log q_n=2f(n)-f(2n)$ from [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5711). Direct dyadic iteration generally leaves a sparse sampling set immediately. The key input for interpolating $f$ is the **one-sided** second difference estimate in [Lu, sections 5.3–5.4](https://arxiv.org/pdf/2612.12470v2). I use the local pattern argument, independent of the global counting bound claimed there. In particular the quoted two-step ratio rate alone would lose a subpower factor at the square-root scale.

Here are the details of the needed input. Use the two interchangeable slots in that reference differing by two steps, with fixed orientation, disjoint boxes and unchanged sets of slots on replacement. They are proper patterns. By Kesten's pattern theorem the fraction of walks with fewer than $\kappa n$ of either type is exponentially small for some $\kappa>0$. Write $a,b$ for the numbers of short and long slots in a uniform length-$n$ walk. In a shell of fixed exterior the multiplicity at $n$ is $\binom{a+b}{b}$. Thus for $W=a/(b+1)$ and $z(n)=c_{n+2}/c_n$,
$$
z(n)=\mathbb E W+O(e^{-cn}),\qquad
z(n)z(n+2)=\mathbb E\frac{a(a-1)}{(b+1)(b+2)}+O(e^{-cn}).
$$
Shells first appearing at the target lengths have at most one long slot there. The bounded upper ratios from at most three extensions per step absorb this exceptional term. On the typical event the second integrand differs from $W^2$ by $O(1/n)$, and elsewhere a polynomial bound suffices. Also $z(n)$ is bounded below away from zero by the first formula. Nonnegative variance and logarithms give
$$
f(n+4)-2f(n+2)+f(n)\ge -C/n .
$$
The upper one-step bound and the positive two-step lower bound imply $|f(n+1)-f(n)|\le C$.

For fixed constants $\beta,H$ put $h(n)=f(n)-\beta\log n-H$. The curvature estimate persists with a changed constant. On either parity, for $l\le n\le r\le 2l$ on that parity, putting $\theta=(n-l)/(r-l)$ for $r>l$, this yields
$$
h(n)\le(1-\theta)h(l)+\theta h(r)+ C (r-l)^2/l. \tag{1}
$$
Indeed add a sufficiently large multiple of $n^2/l$ on this interval and use discrete convexity. The sign of (1) gives no direct lower interpolation estimate.

## Bootstrap from the avoidance observable

For the logarithmic conclusion take $H=0$ and $L(n)=\log n$. For amplitudes take $L(n)=1$ and $H=\beta\log2-\log D$ for a specified limiting amplitude (take $H=0$ for mere comparability). At sample points $a$,
$$
2h(a)-h(2a)=d(a)-\beta\log a+\beta\log 2-H=:e(a).
$$
In either regime suppose first that $|e(a)|=O(L(a))$ and gaps are $O(\sqrt{a L(a)})$. I claim $|h(n)|=O(L(n))$ for **all** large even $n$ using only even samples.

For the upper bound bracket $n$ by two samples $l,r$ and apply (1), using the identity for each endpoint. With $h_+=\max(h,0)$ this gives
$$
h_+(n)\le \tfrac12\max(h_+(2l),h_+(2r))+ C L(n).
$$
One can choose the next point equal to twice the maximizing endpoint. Along any such iteration $n_{j+1}=2n_j+O(\sqrt{n_j L(n_j)})$ and $n_j\asymp 2^j n_0$ uniformly for large $n_0$. Indeed $n_j\ge (3/2)^j n_0$ and the relative errors are summable by this growth. Since $h=o(n)$ by the connective constant, the terminal term disappears. Summing the errors gives $h_+(n)=O(L(n))$. This argument only requires an upper bound on $e$. Taking $\beta=H=0$ and using $f\ge0$ proves the Milestone 1 implication.

To control deep dips let $a$ be the first sample at or after $n$. If $a>n$, put $r=n+4(a-n)$, and use (1) on $[n,r]$ at $a$, with the established upper bound at $r$. Thus
$$
h(a)\le \tfrac34 h(n)+C L(n).
$$
For $a=n$ use the exact identity directly. With $h_-=\max(-h,0)$ both cases imply
$$
h_-(n)\le \tfrac23 h_-(2a)+ C L(n).
$$
Iteration is now legitimate because $f\ge0$ already gives $h_-(m)=O(1+\log m)$. This proves the claim. Bounded one-step differences extend the two-sided bounds to odd lengths as well.

## Removing the error

From the claim and the curvature estimate,
$$
|h(n+2)-h(n)|\le C\sqrt{L(n)/n}.
$$
For a positive difference average the next $\lfloor\sqrt{n L(n)}\rfloor$ same-parity differences. Each is at least the starting one minus $O(\sqrt{L(n)/n})$, and the average telescopes. For a negative difference use the preceding differences, each bounded above by the starting one plus the same error.

If gaps are little-oh of $\sqrt{n L(n)}$ and $e(a)=o(L(a))$, comparison with the nearest same-parity sample at $a$ and comparison of $2n$ with $2a$ therefore give $2h(n)-h(2n)=o(L(n))$ throughout the sampled parity. In the logarithmic case bounded one-step differences allow the other parity too. For the precise amplitude assertion both parities were assumed sampled. Finally iterate the dyadic identity, using $\sum_{j\ge0}2^{-j-1}L(2^j n)=O(L(n))$ to obtain $h(n)=o(L(n))$. This proves the statements. No one-step ratio limit or parity identification of a sharp amplitude has been assumed.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
